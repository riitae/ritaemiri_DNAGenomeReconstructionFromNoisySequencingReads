# Stage 4 check: build and simplify the graph, then check its edges with the truth.
#   python scripts/check_graph.py data/small

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.alignment import align_candidates
from assembler.candidates import find_candidates
from assembler.index import build_index
from assembler.io_utils import read_csv, read_reads
from assembler.overlap_graph import build_graph
from assembler.preprocess import preprocess_reads
from assembler.simplify import simplify

data = Path(sys.argv[1])
cfg = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "config.yaml"))
reads = read_reads(data / "reads.fastq")
truth = {row["read_id"]: row for row in read_csv(data / "reads_truth.csv")}

t0 = time.perf_counter()
reads, _ = preprocess_reads(reads, cfg["min_overlap"])
index, minis, _ = build_index(reads, cfg["k"], cfg["w"], cfg["minimizer_filter"])
cands, _ = find_candidates(reads, minis, index, cfg["k"], cfg["min_shared"], cfg["min_overlap"], cfg["band"])
overlaps, _ = align_candidates(reads, cands, cfg["band"], cfg["min_overlap"], cfg["max_error_rate"], cfg["threads"])
t1 = time.perf_counter()
g, gst = build_graph(reads, overlaps)
t2 = time.perf_counter()
sst = simplify(g)
t3 = time.perf_counter()


def genome_info(node):
    # where the read really is on the genome, and in which direction this node reads it
    t = truth[reads[node >> 1].id]
    forward = (t["strand"] == "+") == (node & 1 == 0)
    return int(t["start"]), int(t["end"]), 1 if forward else -1


correct = total = 0
for u in g.nodes():
    su, eu, du = genome_info(u)
    for v in g.out[u]:
        sv, ev, dv = genome_info(v)
        overlap = min(eu, ev) - max(su, sv)
        ahead = (sv - su) * du > 0 or (ev - eu) * du > 0
        total += 1
        correct += du == dv and overlap > 0 and ahead

print(f"reads used in graph        {gst['graph_reads']:,}  (contained reads removed: {gst['contained_reads']:,})")
print(f"edges (2 per overlap)      {gst['graph_edges']:,}")
print(f"weak edges removed         {sst['weak_edges_removed']:,}")
print(f"transitive edges removed   {sst['transitive_edges_removed']:,}")
print(f"tip reads removed          {sst['tip_nodes_removed']:,}")
print(f"bubbles popped             {sst['bubbles_popped']:,}")
print(f"edges after simplifying    {sst['edges_after']:,}")
print(f"reads after simplifying    {sst['reads_in_graph']:,}")
print(f"linear nodes (in=out=1)    {sst['linear_nodes']:,} of {2 * sst['reads_in_graph']:,} "
      f"({100 * sst['linear_nodes'] / max(1, 2 * sst['reads_in_graph']):.1f}%)")
print(f"branching nodes (repeats)  {sst['branching_nodes']:,}")
print(f"dead ends                  {sst['dead_ends']:,}")
print(f"edges consistent with genome {100 * correct / max(1, total):.2f}%")
print(f"time: overlaps {t1 - t0:.2f}s, build graph {t2 - t1:.2f}s, simplify {t3 - t2:.2f}s")