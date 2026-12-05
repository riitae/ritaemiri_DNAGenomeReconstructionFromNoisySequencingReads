# Stage 3 check: compare the aligned overlaps with the true overlaps.
#   python scripts/check_overlaps.py data/small

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.alignment import align_candidates
from assembler.candidates import find_candidates
from assembler.index import build_index
from assembler.io_utils import read_csv, read_reads
from assembler.preprocess import preprocess_reads

data = Path(sys.argv[1])
cfg = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "config.yaml"))
reads = read_reads(data / "reads.fastq")
truth = {row["read_id"]: row for row in read_csv(data / "reads_truth.csv")}

reads, _ = preprocess_reads(reads, cfg["min_overlap"])
index, minis, _ = build_index(reads, cfg["k"], cfg["w"], cfg["minimizer_filter"])
cands, _ = find_candidates(reads, minis, index, cfg["k"], cfg["min_shared"], cfg["min_overlap"], cfg["band"])
t0 = time.perf_counter()
overlaps, st = align_candidates(reads, cands, cfg["band"], cfg["min_overlap"],
                                cfg["max_error_rate"], cfg["threads"])
t1 = time.perf_counter()

# true overlaps and their real length
pos = sorted((int(truth[r.id]["start"]), int(truth[r.id]["end"]), n) for n, r in enumerate(reads))
true_len = {}
for a in range(len(pos)):
    s1, e1, i = pos[a]
    for b in range(a + 1, len(pos)):
        s2, e2, j = pos[b]
        if s2 > e1 - cfg["min_overlap"]:
            break
        if min(e1, e2) - s2 >= cfg["min_overlap"]:
            true_len[(min(i, j), max(i, j))] = min(e1, e2) - s2

found = {(o.i, o.j): o for o in overlaps}
hit = found.keys() & true_len.keys()
len_ok = sum(abs(found[p].length - true_len[p]) <= max(5, 0.05 * true_len[p]) for p in hit)

print(f"candidate pairs aligned    {st['alignments']:,}")
print(f"accepted overlaps          {st['overlaps']:,}  (rejected: {st['rejected_too_short']:,} short, "
      f"{st['rejected_error_rate']:,} error rate, {st['rejected_not_end_to_end']:,} not end-to-end)")
print(f"overlap recall             {100 * len(hit) / max(1, len(true_len)):.2f}%")
print(f"overlap precision          {100 * len(hit) / max(1, len(found)):.2f}%")
print(f"correct overlap length     {100 * len_ok / max(1, len(hit)):.2f}%  (within 5%)")
print(f"average identity           {st['average_identity']:.4f}")
print(f"average overlap length     {st['average_overlap_length']:.1f}")
print(f"alignment time             {t1 - t0:.2f}s")