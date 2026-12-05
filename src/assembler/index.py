# Minimizer index: for each minimizer, the list of reads that contain it.
#
# A minimizer is the k-mer with the smallest hash in a window of w k-mers.
# Two reads that share a long piece of DNA also share its minimizers,
# so we only keep about 2/(w+1) of all k-mers and still find the overlaps.
#
# We use the smaller of (k-mer, reverse complement), so a read and its
# reverse complement give the same minimizers. We also remember which
# strand it came from.

from collections import deque

from .seq_utils import kmer_codes

MASK64 = (1 << 64) - 1


def hash64(x):
    # Mix the bits so the order of k-mers looks random (not alphabetical).
    x = (x ^ (x >> 31)) * 0x9E3779B97F4A7C15 & MASK64
    return x ^ (x >> 29)


def minimizers(seq, k, w):
    # Returns a list of (hash, position, strand). strand 0 = forward, 1 = reverse.
    fwd, rev = kmer_codes(seq, k)
    n = len(fwd)
    if n == 0:
        return []
    hs, strands = [], []
    for f, r in zip(fwd, rev):
        if f <= r:
            hs.append(hash64(f))
            strands.append(0)
        else:
            hs.append(hash64(r))
            strands.append(1)

    # Sliding window minimum with a deque: the front is always the smallest. O(n).
    w = min(w, n)
    out, window, last = [], deque(), -1
    for i in range(n):
        while window and hs[window[-1]] >= hs[i]:   # bigger values can never be the minimum
            window.pop()
        window.append(i)
        if window[0] <= i - w:                       # the front left the window
            window.popleft()
        if i >= w - 1 and window[0] != last:         # a new minimizer
            last = window[0]
            out.append((hs[last], last, strands[last]))
    return out


def build_index(reads, k, w, filter_fraction):
    # Build the index and remove the most frequent minimizers.
    # Very frequent minimizers come from repeats and would create many useless pairs.
    read_minis = [minimizers(r.seq, k, w) for r in reads]
    index = {}
    for rid, minis in enumerate(read_minis):
        for h, pos, strand in minis:
            index.setdefault(h, []).append((rid, pos, strand))

    counts = sorted((len(v) for v in index.values()), reverse=True)
    n_drop = int(len(counts) * filter_fraction)
    max_occ = counts[n_drop] if n_drop < len(counts) else 1
    max_occ = max(max_occ, 2)
    removed = [h for h, v in index.items() if len(v) > max_occ]
    for h in removed:
        del index[h]

    stats = {
        "minimizers_total": sum(len(m) for m in read_minis),
        "minimizers_distinct": len(counts),
        "minimizers_filtered": len(removed),
        "max_occurrences_kept": max_occ,
    }
    return index, read_minis, stats