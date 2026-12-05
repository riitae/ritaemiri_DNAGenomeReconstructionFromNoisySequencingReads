# Clean the reads before assembly:
# remove reads that are too short and reads that are exact copies.
# A copy can also be on the other strand, so we compare each read
# with its reverse complement too.

from .seq_utils import reverse_complement


def preprocess_reads(reads, min_length):
    seen = set()
    kept = []
    n_short = n_dup = 0
    for r in reads:
        if len(r) < min_length:
            n_short += 1
            continue
        key = min(r.seq, reverse_complement(r.seq))   # same key for both strands
        if key in seen:                                # set lookup is O(1)
            n_dup += 1
            continue
        seen.add(key)
        kept.append(r)
    stats = {"reads_input": len(reads), "reads_too_short": n_short,
             "reads_duplicate": n_dup, "reads_kept": len(kept)}
    return kept, stats