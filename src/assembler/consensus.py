# Fix sequencing errors with a vote of all reads (consensus).
#
# 1. Put every read on a contig (minimizers + diagonal voting, like Stage 2).
# 2. Align the read to that part of the contig and keep the path (traceback),
#    so we know which contig position each read base belongs to.
# 3. Every contig position collects votes for A, C, G, T or "no base".
#    A vote counts more when the base quality is high (quality / 40).
# 4. The base with the most votes wins. An error is in only 1-2 of ~20 reads,
#    so it loses and is fixed. A real mutation is in almost all reads, so it stays.

from collections import defaultdict
from dataclasses import dataclass

import numba
import numpy as np

from .candidates import best_diagonal
from .index import minimizers
from .seq_utils import CODE, reverse_complement

INF = 1 << 30
BASES5 = "ACGT-"


def encode(seq):
    table = np.zeros(256, np.uint8)
    for b, c in CODE.items():
        table[ord(b)] = c
    return table[np.frombuffer(seq.encode(), np.uint8)]


@numba.njit(cache=True)
def semiglobal_align(A, B, offset, band):
    # Align all of A to a part of B (start and end in B are free), inside a band.
    # Returns (edits, ops). Each row of ops is (op, position in A, position in B):
    #   op 0 = A base sits on B base (same or wrong base)
    #   op 1 = extra base in A (before B[b])
    #   op 2 = B base is missing in A
    # T remembers which step was best, so we can walk back the path at the end.
    n, m = len(A), len(B)
    W = 2 * band + 1
    D = np.full((n + 1, W), INF, np.int32)
    T = np.zeros((n + 1, W), np.uint8)
    for k in range(W):                                 # start anywhere in B for free
        y = offset + k - band
        if 0 <= y <= m:
            D[0, k] = 0
    for x in range(1, n + 1):
        for k in range(W):
            y = x + offset + k - band
            if y < 0 or y > m:
                continue
            best, t = INF, 0
            if y > 0 and D[x - 1, k] < INF:            # same or wrong base
                best = D[x - 1, k] + (1 if A[x - 1] != B[y - 1] else 0)
            if k + 1 < W and D[x - 1, k + 1] + 1 < best:   # up: extra base in A
                best, t = D[x - 1, k + 1] + 1, 1
            if k > 0 and y > 0 and D[x, k - 1] + 1 < best:  # left: missing base in A
                best, t = D[x, k - 1] + 1, 2
            D[x, k] = best
            T[x, k] = t
    best, bk = INF, -1                                 # end anywhere in B for free
    for k in range(W):
        y = n + offset + k - band
        if 0 <= y <= m and D[n, k] < best:
            best, bk = D[n, k], k
    ops = np.empty((2 * n + W + 1, 3), np.int64)       # walk back the path
    cnt, x, k = 0, n, bk
    while x > 0 and bk >= 0:
        y = x + offset + k - band
        t = T[x, k]
        if t == 0:
            ops[cnt, 0], ops[cnt, 1], ops[cnt, 2] = 0, x - 1, y - 1
            x -= 1
        elif t == 1:
            ops[cnt, 0], ops[cnt, 1], ops[cnt, 2] = 1, x - 1, y
            x -= 1
            k += 1
        else:
            ops[cnt, 0], ops[cnt, 1], ops[cnt, 2] = 2, -1, y - 1
            k -= 1
        cnt += 1
    return best, ops[:cnt][::-1]


@dataclass
class ConsensusContig:
    name: str
    seq: str
    support: np.ndarray   # share of the votes that agree with each base
    depth: np.ndarray     # how many reads cover each base
    corrected: int        # how many bases were changed


def place_reads(reads, contigs, k, w, min_votes=3, band=30, max_error_rate=0.15):
    # For every read: find its contig, strand and start, then align it.
    index = defaultdict(list)
    for ci, c in enumerate(contigs):
        for h, p, s in minimizers(c.seq, k, w):
            index[h].append((ci, p, s))

    placed = defaultdict(list)
    n_placed = 0
    for r in reads:
        L = len(r.seq)
        diags = defaultdict(list)
        for h, pr, sr in minimizers(r.seq, k, w):
            for ci, pc, sc in index.get(h, ()):
                rel = sr ^ sc
                diags[(ci, rel)].append(pc - pr if rel == 0 else pc - (L - pr - k))
        best = None
        for key, ds in diags.items():
            if len(ds) >= min_votes:
                d, votes = best_diagonal(ds, band)
                if best is None or votes > best[2]:
                    best = (key, d, votes)
        if best is None or best[2] < min_votes:
            continue
        (ci, rel), d, _ = best
        seq = r.seq if rel == 0 else reverse_complement(r.seq)
        q = r.qual if r.qual is not None else np.full(L, 40, np.uint8)
        q = q if rel == 0 else q[::-1]
        cl = len(contigs[ci].seq)
        lo, hi = max(0, -d), min(L, cl - d)            # cut the part outside the contig
        if hi - lo < 50:
            continue
        seq, q, d = seq[lo:hi], q[lo:hi], d + lo
        ws = max(0, d - band)
        window = contigs[ci].seq[ws:min(cl, d + len(seq) + band)]
        ed, ops = semiglobal_align(encode(seq), encode(window), d - ws, band)
        if ed > max_error_rate * len(seq):
            continue
        weights = np.minimum(q, 40).astype(np.float64) / 40.0   # vote weight from quality
        placed[ci].append((ops, encode(seq), weights, ws))
        n_placed += 1
    return placed, {"reads_placed": n_placed, "reads_total": len(reads)}


def build_consensus(contig, alignments):
    # Count the votes at every position and pick the winner.
    L = len(contig.seq)
    counts = np.zeros((L, 5))                          # votes for A, C, G, T, no base
    depth = np.zeros(L, np.int32)
    ins = defaultdict(lambda: defaultdict(float))      # position -> extra bases -> votes
    for ops, codes, weights, ws in alignments:
        aligned = ops[ops[:, 0] == 0]
        cols = aligned[:, 2] + ws
        np.add.at(counts, (cols, codes[aligned[:, 1]]), weights[aligned[:, 1]])
        np.add.at(depth, cols, 1)
        dels = ops[ops[:, 0] == 2][:, 2] + ws
        np.add.at(counts, (dels, 4), 1.0)
        np.add.at(depth, dels, 1)
        run, run_col, run_w = "", -1, 0.0
        for op, a, b in ops[ops[:, 0] == 1]:            # join extra bases that are next to each other
            col = b + ws
            if col == run_col:
                run += "ACGT"[codes[a]]
                run_w = min(run_w, weights[a])
            else:
                if run:
                    ins[run_col][run] += run_w
                run, run_col, run_w = "ACGT"[codes[a]], col, weights[a]
        if run:
            ins[run_col][run] += run_w

    out, support, dep, changed = [], [], [], 0
    for col in range(L):
        total = counts[col].sum()
        if col in ins:                                  # extra bases before this position?
            s, wsum = max(ins[col].items(), key=lambda kv: kv[1])
            if total > 0 and wsum > 0.5 * total:
                out.append(s)
                changed += len(s)
                support.extend([wsum / total] * len(s))
                dep.extend([depth[col]] * len(s))
        if total == 0:                                  # no read here: keep the old base
            out.append(contig.seq[col])
            support.append(0.0)
            dep.append(0)
            continue
        win = int(np.argmax(counts[col]))
        changed += BASES5[win] != contig.seq[col]
        if win == 4:                                    # most reads say: no base here
            continue
        out.append(BASES5[win])
        support.append(counts[col, win] / total)
        dep.append(depth[col])
    seq = "".join(out)
    return ConsensusContig(contig.name, seq, np.array(support), np.array(dep, np.int32), changed)


def polish(reads, contigs, k, w, band=30, max_error_rate=0.15, rounds=2):
    # Do it twice: the second round uses the already corrected contigs.
    current, corrected = contigs, 0
    for _ in range(rounds):
        placed, st = place_reads(reads, current, k, w, band=band, max_error_rate=max_error_rate)
        current = [build_consensus(c, placed.get(ci, [])) for ci, c in enumerate(current)]
        corrected += sum(c.corrected for c in current)
    st["bases_corrected"] = corrected
    st["mean_depth"] = float(np.mean(np.concatenate([c.depth for c in current]))) if current else 0.0
    st["reads_used_percent"] = 100.0 * st["reads_placed"] / max(1, st["reads_total"])
    return current, st