# Make a test dataset.
#   python scripts/simulate.py --preset small --out data/small
#   python scripts/simulate.py --genome-length 200000 --error-rate 0.02 --out data/custom

import argparse
import sys
import time
from dataclasses import asdict, fields
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

from assembler.io_utils import Read, write_csv, write_fasta, write_fastq, write_json
from assembler.simulator import SimConfig, coverage_profile, simulate

PRESETS = {
    "tiny":   dict(genome_length=5_000,   n_snp=5,   n_ins=2,  n_del=2,  repeat_families=1),
    "small":  dict(genome_length=20_000,  n_snp=15,  n_ins=5,  n_del=5,  repeat_families=2),
    "medium": dict(genome_length=100_000, n_snp=60,  n_ins=20, n_del=20, repeat_families=4),
    "large":  dict(genome_length=500_000, n_snp=250, n_ins=80, n_del=80, repeat_families=8),
}

parser = argparse.ArgumentParser()
parser.add_argument("--out", required=True)
parser.add_argument("--preset", choices=PRESETS)
for f in fields(SimConfig):                       # every setting can also be given by hand
    parser.add_argument("--" + f.name.replace("_", "-"), type=type(f.default))
args = parser.parse_args()

params = PRESETS.get(args.preset, {}).copy()
for f in fields(SimConfig):
    if getattr(args, f.name) is not None:
        params[f.name] = getattr(args, f.name)
cfg = SimConfig(**params)

t0 = time.perf_counter()
reference, sample, reads, mutations, truth, repeats = simulate(cfg)
seconds = time.perf_counter() - t0

out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
write_fasta(out / "reference.fasta", [Read("reference", reference)])
write_fasta(out / "sample.fasta", [Read("sample", sample)])        # the right answer
write_fastq(out / "reads.fastq", reads)                             # input for the assembler
write_fasta(out / "reads.fasta", reads)                             # same reads, no quality
write_csv(out / "mutations.csv", [asdict(m) for m in mutations],
          ["ref_pos", "sample_pos", "type", "ref", "alt", "in_repeat"])
write_csv(out / "reads_truth.csv", [asdict(t) for t in truth],
          ["read_id", "start", "end", "strand", "n_errors", "duplicate_of"])
write_csv(out / "repeats.csv", [dict(start=s, end=e, family=f) for s, e, f in repeats],
          ["start", "end", "family"])

cov = coverage_profile(truth, len(sample))
total_bases = sum(len(r) for r in reads)
stats = {
    "reference_length": len(reference),
    "sample_length": len(sample),
    "reads": len(reads),
    "reverse_complement": sum(t.strand == "-" for t in truth),
    "duplicates": sum(bool(t.duplicate_of) for t in truth),
    "read_length_min": min(len(r) for r in reads),
    "read_length_max": max(len(r) for r in reads),
    "mean_coverage": round(total_bases / len(sample), 2),
    "coverage_min": int(cov.min()),
    "coverage_max": int(cov.max()),
    "error_rate": round(sum(t.n_errors for t in truth) / total_bases, 4),
    "snp": cfg.n_snp, "ins": cfg.n_ins, "dels": cfg.n_del,
    "mutations_in_repeats": sum(m.in_repeat for m in mutations),
    "repeat_copies": len(repeats),
    "seconds": round(seconds, 2),
    "config": asdict(cfg),
}
write_json(out / "sim_stats.json", stats)

for key, value in stats.items():
    if key != "config":
        print(f"{key:22s} {value}")
print(f"files written to {out}/")