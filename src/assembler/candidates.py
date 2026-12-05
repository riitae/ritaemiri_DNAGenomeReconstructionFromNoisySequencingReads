# Find read pairs that probably overlap, without comparing all pairs.
#
# Each read only looks at reads that share minimizers with it.
# For each shared minimizer we compute the "diagonal" = where read j
# starts inside read i. A real overlap gives many minimizers on the same
# diagonal. A random match gives only one or two. (diagonal voting)

from collections import defaultdict
from dataclasses import dataclass


@dataclass(slots=True)
class Candidate:
    i: int          # first read (i < j)
    j: int          # second read
    strand: int     # 0 = same strand, 1 = read j must be reverse-complemented
    diag: int       # where read j starts inside read i
    shared: int     # how many minimizers agree on this diagonal


def best_diagonal(diags, band):
    # Find the biggest group of diagonals that are close to each other (two pointers).
    diags.sort()
    best_count, best_lo, lo = 0, 0, 0
    for hi in range(len(diags)):
        while diags[hi] - diags[lo] > band:
            lo += 1
        if hi - lo + 1 > best_count:
            best_count, best_lo = hi - lo + 1, lo
    group = diags[best_lo:best_lo + best_count]
    return group[len(group) // 2], best_count          # middle diagonal, number of votes


def find_candidates(reads, read_minis, index, k, min_shared, min_overlap, band):
    lengths = [len(r) for r in reads]
    candidates = []
    seed_hits = 0
    for i, minis in enumerate(read_minis):
        diags = defaultdict(list)                       # (j, strand) -> list of diagonals
        for h, pi, si in minis:
            for j, pj, sj in index.get(h, ()):
                if j <= i:
                    continue                            # look at each pair only once
                seed_hits += 1
                rel = si ^ sj
                if rel == 0:
                    d = pi - pj
                else:                                   # position inside the reverse complement of j
                    d = pi - (lengths[j] - pj - k)
                diags[(j, rel)].append(d)

        for (j, rel), ds in diags.items():
            if len(ds) < min_shared:
                continue
            d, votes = best_diagonal(ds, band)
            if votes < min_shared:
                continue
            overlap = min(lengths[i], d + lengths[j]) - max(0, d)
            if overlap >= 0.8 * min_overlap:            # a bit of room for indels
                candidates.append(Candidate(i, j, rel, d, votes))

    n = len(reads)
    stats = {
        "all_pairs": n * (n - 1) // 2,
        "seed_hits": seed_hits,
        "candidate_pairs": len(candidates),
        "candidate_fraction": len(candidates) / max(1, n * (n - 1) // 2),
    }
    return candidates, stats