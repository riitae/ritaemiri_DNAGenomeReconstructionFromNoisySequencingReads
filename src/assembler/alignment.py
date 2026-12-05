# Check each candidate pair with edit distance (dynamic programming).
#
# Edit distance = smallest number of changes (wrong base, extra base,
# missing base) to turn one string into the other.
#   D[x][y] = min(D[x-1][y-1] + (A[x] != B[y]),  D[x-1][y] + 1,  D[x][y-1] + 1)
#
# Banded: we already know the diagonal from the candidate, so we only fill
# a band of cells around it. Cost O(L * band) instead of O(L * L).
# Overlap version: the start and the end of the path are free, so we find
# both "end of A = start of B" overlaps and reads inside other reads.
# Numba turns this function into fast machine code and runs pairs in parallel.

from dataclasses import dataclass

import numba
import numpy as np

from .seq_utils import CODE, reverse_complement

INF = 1 << 30


@numba.njit(cache=True)
def overlap_dp(A, B, d, band):
    # Returns (edits, a_start, b_start, a_end, b_end).
    # We keep only two rows of the band (small memory) and remember for
    # every cell where its path started, so we do not need to walk back.
    n, m = len(A), len(B)
    W = 2 * band + 1
    prev = np.full(W, INF, np.int32)
    prev_sx = np.zeros(W, np.int32)
    prev_sy = np.zeros(W, np.int32)
    cur = np.full(W, INF, np.int32)
    cur_sx = np.zeros(W, np.int32)
    cur_sy = np.zeros(W, np.int32)

    for k in range(W):                     # first row: start anywhere in B for free
        y = k - band - d
        if 0 <= y <= m:
            prev[k] = 0
            prev_sy[k] = y

    best = INF
    bsx = bsy = bex = bey = 0
    for x in range(1, n + 1):
        for k in range(W):
            y = x - d + k - band           # column of this cell
            cur[k] = INF
            if y < 0 or y > m:
                continue
            if y == 0:                     # first column: start anywhere in A for free
                cur[k] = 0
                cur_sx[k] = x
                cur_sy[k] = 0
                continue
            c = INF
            sx = sy = 0
            if prev[k] < INF:              # match or wrong base
                c = prev[k] + (1 if A[x - 1] != B[y - 1] else 0)
                sx, sy = prev_sx[k], prev_sy[k]
            if k + 1 < W and prev[k + 1] + 1 < c:   # base missing in B
                c = prev[k + 1] + 1
                sx, sy = prev_sx[k + 1], prev_sy[k + 1]
            if k > 0 and cur[k - 1] + 1 < c:        # base missing in A
                c = cur[k - 1] + 1
                sx, sy = cur_sx[k - 1], cur_sy[k - 1]
            if c >= INF:
                continue
            cur[k] = c
            cur_sx[k] = sx
            cur_sy[k] = sy
            if (x == n or y == m) and (c < best or (c == best and x - sx > bex - bsx)):
                best, bsx, bsy, bex, bey = c, sx, sy, x, y   # end on last row/column for free
        prev, cur = cur, prev
        prev_sx, cur_sx = cur_sx, prev_sx
        prev_sy, cur_sy = cur_sy, prev_sy
    return best, bsx, bsy, bex, bey


@numba.njit(parallel=True, cache=True)
def _align_batch(seq, rc, offsets, ci, cj, cstrand, cdiag, band, out):
    # Align all candidate pairs at the same time on several CPU cores.
    for p in numba.prange(len(ci)):
        i, j = ci[p], cj[p]
        A = seq[offsets[i]:offsets[i + 1]]
        if cstrand[p] == 0:
            B = seq[offsets[j]:offsets[j + 1]]
        else:
            B = rc[offsets[j]:offsets[j + 1]]
        r = overlap_dp(A, B, cdiag[p], band)
        for t in range(5):
            out[p, t] = r[t]


@dataclass(slots=True)
class Overlap:
    i: int
    j: int
    strand: int        # 0 same strand, 1 read j is reverse-complemented
    a_start: int       # overlap part on read i
    a_end: int
    b_start: int       # overlap part on read j
    b_end: int
    edits: int         # edit distance of the overlap
    length: int        # overlap length
    identity: float    # 1 - edits / length
    kind: str          # 'i->j', 'j->i', 'i_in_j', 'j_in_i'


def encode_all(reads):
    # Put all reads (and their reverse complements) in one big array of numbers.
    table = np.zeros(256, np.uint8)
    for b, c in CODE.items():
        table[ord(b)] = c
    fwd = "".join(r.seq for r in reads)
    rev = "".join(reverse_complement(r.seq) for r in reads)
    seq = table[np.frombuffer(fwd.encode(), np.uint8)]
    rc = table[np.frombuffer(rev.encode(), np.uint8)]
    offsets = np.zeros(len(reads) + 1, np.int64)
    offsets[1:] = np.cumsum([len(r) for r in reads])
    return seq, rc, offsets


def classify(a0, a1, b0, b1, n, m):
    # What kind of overlap is it? We look at which read ends it touches.
    if a0 == 0 and a1 == n:
        return "i_in_j"        # read i is inside read j
    if b0 == 0 and b1 == m:
        return "j_in_i"        # read j is inside read i
    if b0 == 0 and a1 == n:
        return "i->j"          # end of i = start of j
    if a0 == 0 and b1 == m:
        return "j->i"          # end of j = start of i
    return ""                  # only the middle matches (for example a repeat) -> reject


def align_candidates(reads, candidates, band, min_overlap, max_error_rate, threads):
    # Keep only overlaps that are long enough and have few errors.
    numba.set_num_threads(max(1, min(threads, numba.config.NUMBA_NUM_THREADS)))
    seq, rc, offsets = encode_all(reads)
    ci = np.array([c.i for c in candidates], np.int64)
    cj = np.array([c.j for c in candidates], np.int64)
    cs = np.array([c.strand for c in candidates], np.int64)
    cd = np.array([c.diag for c in candidates], np.int64)
    out = np.zeros((len(candidates), 5), np.int64)
    if len(candidates):
        _align_batch(seq, rc, offsets, ci, cj, cs, cd, band, out)

    lengths = np.diff(offsets)
    overlaps = []
    rejected = {"too_short": 0, "too_many_errors": 0, "not_end_to_end": 0}
    for p, c in enumerate(candidates):
        ed, a0, b0, a1, b1 = (int(v) for v in out[p])
        length = max(a1 - a0, b1 - b0)
        if ed >= INF or length < min_overlap:
            rejected["too_short"] += 1
            continue
        if ed > max_error_rate * length:
            rejected["too_many_errors"] += 1
            continue
        kind = classify(a0, a1, b0, b1, int(lengths[c.i]), int(lengths[c.j]))
        if not kind:
            rejected["not_end_to_end"] += 1
            continue
        overlaps.append(Overlap(c.i, c.j, c.strand, a0, a1, b0, b1, ed, length,
                                1.0 - ed / length, kind))

    stats = {
        "alignments": len(candidates),
        "overlaps": len(overlaps),
        "rejected_too_short": rejected["too_short"],
        "rejected_error_rate": rejected["too_many_errors"],
        "rejected_not_end_to_end": rejected["not_end_to_end"],
        "average_identity": float(np.mean([o.identity for o in overlaps])) if overlaps else 0.0,
        "average_overlap_length": float(np.mean([o.length for o in overlaps])) if overlaps else 0.0,
    }
    return overlaps, stats