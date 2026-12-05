# Stage 2 check: compare the candidate pairs with the true overlaps.
#   python scripts/check_candidates.py data/small

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.candidates import find_candidates
from assembler.index import build_index
from assembler.io_utils import read_csv, read_reads
from assembler.preprocess import preprocess_reads

data = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
cfg = yaml.safe_load(open(root / "config.yaml"))

reads = read_reads(data / "reads.fastq")
truth = {row["read_id"]: row for row in read_csv(data / "reads_truth.csv")}

t0 = time.perf_counter()
reads, pre = preprocess_reads(reads, cfg["min_overlap"])
t1 = time.perf_counter()
index, minis, idx = build_index(reads, cfg["k"], cfg["w"], cfg["minimizer_filter"])
t2 = time.perf_counter()
cands, cst = find_candidates(reads, minis, index, cfg["k"], cfg["min_shared"],
                             cfg["min_overlap"], cfg["band"])
t3 = time.perf_counter()

# true overlapping pairs: reads that really overlap on the sample genome
info = []
for n, r in enumerate(reads):
    t = truth[r.id]
    info.append((int(t["start"]), int(t["end"]), t["strand"], n))
true_pairs = {}
by_start = sorted(info)
for a in range(len(by_start)):
    s1, e1, _, i = by_start[a]
    for b in range(a + 1, len(by_start)):
        s2, e2, _, j = by_start[b]
        if s2 > e1 - cfg["min_overlap"]:
            break
        if min(e1, e2) - s2 >= cfg["min_overlap"]:
            true_pairs[(min(i, j), max(i, j))] = min(e1, e2) - s2

found = {(c.i, c.j) for c in cands}
hit = found & true_pairs.keys()
strand_ok = diag_ok = 0
for c in cands:
    if (c.i, c.j) not in true_pairs:
        continue
    s1, e1, st1, _ = info[c.i]
    s2, e2, st2, _ = info[c.j]
    strand_ok += c.strand == int(st1 != st2)
    expected = s2 - s1 if st1 == "+" else e1 - e2
    diag_ok += abs(c.diag - expected) <= 15

print(f"reads after preprocessing  {pre['reads_kept']:,}  "
      f"(removed {pre['reads_duplicate']} duplicates, {pre['reads_too_short']} too short)")
print(f"minimizers                 {idx['minimizers_total']:,} total, {idx['minimizers_distinct']:,} distinct, "
      f"{idx['minimizers_filtered']} filtered (>{idx['max_occurrences_kept']} occurrences)")
print(f"all possible pairs         {cst['all_pairs']:,}")
print(f"seed hits examined         {cst['seed_hits']:,}")
print(f"candidate pairs            {cst['candidate_pairs']:,}  "
      f"({100 * cst['candidate_fraction']:.3f}% of all pairs)")
print(f"true overlapping pairs     {len(true_pairs):,}")
print(f"recall                     {100 * len(hit) / max(1, len(true_pairs)):.2f}%")
print(f"precision                  {100 * len(hit) / max(1, len(found)):.2f}%")
print(f"correct orientation        {100 * strand_ok / max(1, len(hit)):.2f}%")
print(f"correct diagonal (+-15)    {100 * diag_ok / max(1, len(hit)):.2f}%")
print(f"time: preprocess {t1 - t0:.2f}s, index {t2 - t1:.2f}s, candidates {t3 - t2:.2f}s")