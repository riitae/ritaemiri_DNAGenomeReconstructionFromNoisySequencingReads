# Run the whole assembler.
#   python scripts/assemble.py --reads data/small/reads.fastq --reference data/small/reference.fasta --out results/small
# Settings come from config.yaml and can be changed here, for example:
#   --k 17 --min-overlap 60 --max-error-rate 0.1

import argparse
import sys
from dataclasses import asdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

import yaml

from assembler.io_utils import Read, read_genome, read_reads, write_csv, write_fasta, write_json
from assembler.pipeline import run_pipeline

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--reads", required=True, help="FASTQ or FASTA file with the reads")
parser.add_argument("--reference", help="reference genome (FASTA), needed to find mutations")
parser.add_argument("--out", required=True, help="folder for the results")
parser.add_argument("--config", default=str(root / "config.yaml"))
parser.add_argument("--k", type=int)
parser.add_argument("--w", type=int)
parser.add_argument("--min-overlap", type=int)
parser.add_argument("--max-error-rate", type=float)
parser.add_argument("--threads", type=int)
args = parser.parse_args()

cfg = yaml.safe_load(open(args.config))
for key in ("k", "w", "min_overlap", "max_error_rate", "threads"):
    if getattr(args, key) is not None:
        cfg[key] = getattr(args, key)

reads = read_reads(args.reads)
reference = read_genome(args.reference) if args.reference else None
contigs, variants, stats = run_pipeline(reads, cfg, reference)
stats["settings"] = cfg

out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
write_fasta(out / "assembly.fasta", [Read(c.name, c.seq) for c in contigs])
write_json(out / "stats.json", stats)
if reference is not None:
    write_csv(out / "variants.csv", [asdict(v) for v in variants],
              ["ref_pos", "type", "ref", "alt", "contig", "contig_pos", "depth", "support", "status"])

# a short report that people can read
lines = ["DNA RECONSTRUCTION REPORT", "=" * 40]
for key, value in stats.items():
    if key not in ("steps", "settings"):
        lines.append(f"{key:30s} {value}")
lines += ["", "TIME AND MEMORY PER STEP", "-" * 40]
for name, s in stats["steps"].items():
    lines.append(f"{name:15s} {s['seconds']:9.2f} s   {s['memory_mb']:9.1f} MB")
if reference is not None:
    lines += ["", "MUTATIONS (PASS = confident, LOW = few reads)", "-" * 40,
              f"{'position':>9}  {'type':4}  {'ref':>6} -> {'alt':6}  {'depth':>5}  {'support':>7}  status"]
    for v in variants:
        lines.append(f"{v.ref_pos:9d}  {v.type:4}  {v.ref or '-':>6} -> {v.alt or '-':6}  "
                     f"{v.depth:5d}  {v.support:7.2f}  {v.status}")
(out / "report.txt").write_text("\n".join(lines) + "\n")

print("\n".join(lines[:len(stats) + 1]))
print(f"\nfiles written to {out}/: assembly.fasta, stats.json, report.txt"
      + (", variants.csv" if reference is not None else ""))