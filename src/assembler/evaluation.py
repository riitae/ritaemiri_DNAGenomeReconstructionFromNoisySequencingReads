# Compare our contigs with the true genome.
# - banded_edit_distance: edit distance of two long strings, only near the
#   diagonal, so O(n * band) instead of O(n * m). (our own version of edlib)
# - map_contig: find where a contig is on the genome with unique k-mers
#   ("anchors"). If the anchors do not agree, the contig joins wrong parts.

import numba
import numpy as np

from .seq_utils import CODE, reverse_complement

INF = 1 << 30


def encode(seq):
    table = np.zeros(256, np.uint8)
    for b, c in CODE.items():
        table[ord(b)] = c
    return table[np.frombuffer(seq.encode(), np.uint8)]


@numba.njit(cache=True)
def _banded_ed(A, B, band):
    n, m = len(A), len(B)
    if n == 0:
        return m
    prev = np.full(m + 1, INF, np.int32)
    cur = np.full(m + 1, INF, np.int32)
    for y in range(0, min(m, band) + 1):          # first row: D[0][y] = y
        prev[y] = y
    plo, phi = 0, min(m, band)                    # cells used in prev
    clo, chi = 0, -1                              # old cells in cur
    for x in range(1, n + 1):
        c = (x * m) // n                          # follow the line from (0,0) to (n,m)
        lo, hi = max(0, c - band), min(m, c + band)
        for y in range(clo, chi + 1):             # clear old values
            cur[y] = INF
        for y in range(lo, hi + 1):
            best = x if y == 0 else INF           # D[x][0] = x
            if y > 0:
                if prev[y - 1] < INF:
                    best = prev[y - 1] + (1 if A[x - 1] != B[y - 1] else 0)
                if y - 1 >= lo and cur[y - 1] + 1 < best:
                    best = cur[y - 1] + 1
            if prev[y] + 1 < best:
                best = prev[y] + 1
            cur[y] = best
        prev, cur = cur, prev
        clo, chi = plo, phi
        plo, phi = lo, hi
    return prev[m]


def banded_edit_distance(a, b, band=100):
    return int(_banded_ed(encode(a), encode(b), band))


def genome_kmer_index(genome, k=21):
    # k-mer -> position, only for k-mers that appear once in the genome.
    index = {}
    for i in range(len(genome) - k + 1):
        s = genome[i:i + k]
        index[s] = -1 if s in index else i
    return index


def map_contig(seq, index, k=21, step=50):
    # Returns (strand, start on genome, number of anchors, how many anchors agree).
    best = (0, 0, 0, 0.0)
    for strand, s in ((0, seq), (1, reverse_complement(seq))):
        offsets = []
        for p in range(0, len(s) - k + 1, step):
            g = index.get(s[p:p + k], -1)
            if g >= 0:
                offsets.append(g - p)
        if len(offsets) > best[2]:
            offsets.sort()
            med = offsets[len(offsets) // 2]
            agree = sum(abs(o - med) <= 200 for o in offsets) / len(offsets)
            best = (strand, med, len(offsets), agree)
    return best


def evaluate_contigs(contigs, genome, band=100):
    index = genome_kmer_index(genome)
    covered = np.zeros(len(genome), bool)
    total_len = total_ed = mapped = misassembled = 0
    for c in contigs:
        strand, start, anchors, agree = map_contig(c.seq, index)
        if anchors < 3:
            continue
        if agree < 0.9:                                # anchors disagree: wrong join
            misassembled += 1
            continue
        s = c.seq if strand == 0 else reverse_complement(c.seq)
        lo, hi = max(0, start), min(len(genome), start + len(s))
        target = genome[lo:hi]
        ed = banded_edit_distance(s, target, band)
        covered[lo:hi] = True
        mapped += 1
        total_len += len(s)
        total_ed += ed
    return {
        "contigs_mapped": mapped,
        "contigs_misassembled": misassembled,
        "genome_fraction": float(covered.mean()),
        "edit_distance_sum": total_ed,
        "identity": 1 - total_ed / max(1, total_len),
    }