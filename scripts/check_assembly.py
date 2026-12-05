# Stage 5 check: build the contigs and compare them with the true genome.
#   python scripts/check_assembly.py data/small

import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.alignment import align_candidates
from assembler.assembly import build_contigs
from assembler.candidates import find_candidates
from assembler.evaluation import evaluate_contigs
from assembler.index import build_index
from assembler.io_utils import Read, read_genome, read_reads, write_fasta
from assembler.overlap_graph import build_graph
from assembler.preprocess import preprocess_reads
from assembler.simplify import simplify

data = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
cfg = yaml.safe_load(open(root / "config.yaml"))
reads = read_reads(data / "reads.fastq")
sample = read_genome(data / "sample.fasta")

t0 = time.perf_counter()
reads, _ = preprocess_reads(reads, cfg["min_overlap"])
index, minis, _ = build_index(reads, cfg["k"], cfg["w"], cfg["minimizer_filter"])
cands, _ = find_candidates(reads, minis, index, cfg["k"], cfg["min_shared"], cfg["min_overlap"], cfg["band"])
overlaps, _ = align_candidates(reads, cands, cfg["band"], cfg["min_overlap"], cfg["max_error_rate"], cfg["threads"])
g, gst = build_graph(reads, overlaps, cfg["repeat_degree_factor"])
simplify(g)
t1 = time.perf_counter()
contigs, st = build_contigs(g, cfg["min_contig_length"], cfg["greedy_ratio"])
t2 = time.perf_counter()
ev = evaluate_contigs(contigs, sample)
t3 = time.perf_counter()

out = root / "results"
out.mkdir(exist_ok=True)
write_fasta(out / f"contigs_{data.name}.fasta", [Read(c.name, c.seq) for c in contigs])

print(f"contigs                    {st['contigs']:,}  (short discarded: {st['short_contigs_discarded']})")
print(f"total length               {st['total_length']:,} bp   (true genome {len(sample):,} bp)")
print(f"longest contig             {st['longest_contig']:,} bp")
print(f"N50                        {st['n50']:,} bp")
print(f"reads placed in contigs    {st['reads_in_contigs']:,}")
print(f"repeat reads flagged       {gst['repeat_reads']:,}")
print(f"stops at repeat junctions  {st['stops_at_repeat_junctions']}")
print("--- compared with the true genome ---")
print(f"genome fraction covered    {100 * ev['genome_fraction']:.2f}%")
print(f"contigs mapped / chimeric  {ev['contigs_mapped']} / {ev['contigs_misassembled']}")
print(f"identity (before consensus) {100 * ev['identity']:.3f}%   (edit distance {ev['edit_distance_sum']:,})")
print(f"time: graph {t1 - t0:.2f}s, contigs {t2 - t1:.2f}s, evaluation {t3 - t2:.2f}s")
print(f"contigs written to results/contigs_{data.name}.fasta")