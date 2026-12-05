# Stage 6 check: fix errors with the consensus and find mutations, then compare with the truth.
#   python scripts/check_consensus.py data/small

import sys
import time
from dataclasses import asdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.alignment import align_candidates
from assembler.assembly import build_contigs
from assembler.candidates import find_candidates
from assembler.consensus import polish
from assembler.evaluation import evaluate_contigs
from assembler.index import build_index
from assembler.io_utils import Read, read_csv, read_genome, read_reads, write_csv, write_fasta
from assembler.overlap_graph import build_graph
from assembler.preprocess import preprocess_reads
from assembler.simplify import simplify
from assembler.variants import call_variants, compare_with_truth

data = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
cfg = yaml.safe_load(open(root / "config.yaml"))
all_reads = read_reads(data / "reads.fastq")
sample = read_genome(data / "sample.fasta")
reference = read_genome(data / "reference.fasta")
truth = read_csv(data / "mutations.csv")

t0 = time.perf_counter()
reads, _ = preprocess_reads(all_reads, cfg["min_overlap"])
index, minis, _ = build_index(reads, cfg["k"], cfg["w"], cfg["minimizer_filter"])
cands, _ = find_candidates(reads, minis, index, cfg["k"], cfg["min_shared"], cfg["min_overlap"], cfg["band"])
overlaps, _ = align_candidates(reads, cands, cfg["band"], cfg["min_overlap"], cfg["max_error_rate"], cfg["threads"])
g, _ = build_graph(reads, overlaps, cfg["repeat_degree_factor"])
simplify(g)
contigs, _ = build_contigs(g, cfg["min_contig_length"], cfg["greedy_ratio"])
t1 = time.perf_counter()
cons, cst = polish(reads, contigs, cfg["k"], cfg["w"], cfg["band"], cfg["max_error_rate"])
t2 = time.perf_counter()
variants, vst = call_variants(cons, reference, cfg["min_variant_freq"], cfg["min_variant_cov"])
t3 = time.perf_counter()

before = evaluate_contigs(contigs, sample)
after = evaluate_contigs(cons, sample)
cmp = compare_with_truth(variants, truth)

out = root / "results"
out.mkdir(exist_ok=True)
write_fasta(out / f"consensus_{data.name}.fasta", [Read(c.name, c.seq) for c in cons])
write_csv(out / f"variants_{data.name}.csv", [asdict(v) for v in variants],
          ["ref_pos", "type", "ref", "alt", "contig", "contig_pos", "depth", "support", "status"])

print(f"reads placed on contigs    {cst['reads_placed']:,} of {cst['reads_total']:,} ({cst['reads_used_percent']:.1f}%)")
print(f"mean read depth            {cst['mean_depth']:.1f}")
print(f"bases corrected            {cst['bases_corrected']:,}")
print(f"identity before consensus  {100 * before['identity']:.3f}%  (edit distance {before['edit_distance_sum']:,})")
print(f"identity after consensus   {100 * after['identity']:.3f}%  (edit distance {after['edit_distance_sum']:,})")
print("--- mutations ---")
print(f"variants found             {vst['variants_pass']} PASS ({vst['snp']} SNP, {vst['ins']} INS, {vst['del']} DEL), "
      f"{vst['variants_low']} LOW")
print(f"true mutations             {cmp['true_mutations']}")
print(f"correctly detected         {cmp['correct']}")
print(f"precision                  {100 * cmp['precision']:.1f}%")
print(f"recall                     {100 * cmp['recall']:.1f}%")
print(f"time: assembly {t1 - t0:.2f}s, consensus {t2 - t1:.2f}s, variants {t3 - t2:.2f}s")
print(f"written: results/consensus_{data.name}.fasta, results/variants_{data.name}.csv")