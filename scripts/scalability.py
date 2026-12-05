# Scalability and parameter experiments. Makes tables and plots for the report.
#   python scripts/scalability.py            (all sizes, up to ~133,000 reads, about 10-15 minutes)
#   python scripts/scalability.py --quick    (smaller sizes only, about 3-5 minutes)
# Every run uses the real tools (simulate.py, assemble.py, evaluate.py) in a new process,
# so the memory of one run does not mix with the next one.

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # draw plots to files, no window
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "scale"
RES = ROOT / "results" / "scale"
OUT = ROOT / "docs" / "experiments"        # tables and plots for the report (kept in git)


def run(*args):
    subprocess.run([sys.executable, *map(str, args)], check=True, cwd=ROOT, capture_output=True)


def experiment(name, genome_length, extra=()):
    # simulate -> assemble -> evaluate, return the evaluation numbers
    d, r = DATA / name, RES / name
    run("scripts/simulate.py", "--out", d, "--genome-length", genome_length,
        "--n-snp", max(2, genome_length // 2000), "--n-ins", max(1, genome_length // 6000),
        "--n-del", max(1, genome_length // 6000), "--repeat-families", 1 + genome_length // 60000)
    run("scripts/assemble.py", "--reads", d / "reads.fastq", "--reference", d / "reference.fasta",
        "--out", r, *extra)
    run("scripts/evaluate.py", "--data", d, "--results", r)
    ev = json.load(open(r / "evaluation.json"))
    ev["reads"] = json.load(open(r / "stats.json"))["reads_input"]
    return ev


def save_table(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


parser = argparse.ArgumentParser()
parser.add_argument("--quick", action="store_true")
args = parser.parse_args()
OUT.mkdir(parents=True, exist_ok=True)

# ---------- 1. scalability: more and more reads ----------
sizes = [10_000, 50_000, 100_000, 250_000] + ([] if args.quick else [500_000, 1_000_000])
rows = []
for G in sizes:
    ev = experiment(f"G{G}", G)
    rows.append({"genome_length": G, "reads": ev["reads"], "seconds": ev["execution_seconds"],
                 "peak_memory_mb": ev["peak_memory_mb"], "candidate_pairs": ev["candidate_comparisons"],
                 "all_pairs": ev["all_possible_pairs"], "compared_percent": ev["compared_pairs_percent"],
                 "identity_percent": ev["identity_percent"], "genome_fraction_percent": ev["genome_fraction_percent"],
                 "mutation_recall_percent": ev["mutation_recall_percent"],
                 "mutation_precision_percent": ev["mutation_precision_percent"],
                 "reads_used_percent": ev["reads_used_percent"], "n50": ev["n50"]})
    print(f"{ev['reads']:>8,} reads  {ev['execution_seconds']:7.1f} s  {ev['peak_memory_mb']:7.0f} MB  "
          f"identity {ev['identity_percent']}%  recall {ev['mutation_recall_percent']}%")
save_table(rows, OUT / "scalability.csv")

n = [r["reads"] for r in rows]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
ax[0].plot(n, [r["seconds"] for r in rows], "o-", label="our program")
quad = [rows[0]["seconds"] * (x / n[0]) ** 2 for x in n]           # what O(n^2) would look like
ax[0].plot(n, quad, "--", color="grey", label="O(n²) growth (for comparison)")
ax[0].set_ylim(0, max(r["seconds"] for r in rows) * 1.5)
ax[0].set(title="Execution time", xlabel="number of reads", ylabel="seconds")
ax[0].legend()
ax[1].plot(n, [r["peak_memory_mb"] for r in rows], "o-", color="tab:orange")
ax[1].set(title="Peak memory", xlabel="number of reads", ylabel="MB")
ax[2].loglog(n, [r["all_pairs"] for r in rows], "s--", color="grey", label="all pairs (n²/2)")
ax[2].loglog(n, [r["candidate_pairs"] for r in rows], "o-", color="tab:green", label="pairs we compare")
ax[2].set(title="Read comparisons", xlabel="number of reads", ylabel="pairs (log scale)")
ax[2].legend()
ax[2].xaxis.set_minor_formatter(NullFormatter())      # no crowded labels on the log axis
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "scalability.png", dpi=150)

fig, ax = plt.subplots(figsize=(6, 4.2))
ax.plot(n, [r["identity_percent"] for r in rows], "o-", label="identity with true genome")
ax.plot(n, [r["genome_fraction_percent"] for r in rows], "o-", label="genome fraction rebuilt")
ax.plot(n, [r["mutation_recall_percent"] for r in rows], "o-", label="mutation recall")
ax.plot(n, [r["mutation_precision_percent"] for r in rows], "o-", label="mutation precision")
ax.set(title="Accuracy when the data grows", xlabel="number of reads", ylabel="%")
ax.set_ylim(80, 101)
ax.grid(alpha=0.3)
ax.legend(loc="lower right")
fig.tight_layout()
fig.savefig(OUT / "accuracy.png", dpi=150)

# ---------- 2. parameters: k-mer size and minimum overlap (on the same 100 kb dataset) ----------
params = []
for k in (11, 13, 15, 17, 21):
    ev = experiment("param", 100_000, ("--k", k))
    params.append({"setting": f"k={k}", "seconds": ev["execution_seconds"],
                   "candidate_pairs": ev["candidate_comparisons"], "identity_percent": ev["identity_percent"],
                   "genome_fraction_percent": ev["genome_fraction_percent"],
                   "mutation_recall_percent": ev["mutation_recall_percent"]})
    print(f"k={k:<3} {ev['execution_seconds']:6.1f} s  pairs {ev['candidate_comparisons']:,}  "
          f"fraction {ev['genome_fraction_percent']}%")
for mo in (30, 50, 80, 120):
    ev = experiment("param", 100_000, ("--min-overlap", mo))
    params.append({"setting": f"min_overlap={mo}", "seconds": ev["execution_seconds"],
                   "candidate_pairs": ev["candidate_comparisons"], "identity_percent": ev["identity_percent"],
                   "genome_fraction_percent": ev["genome_fraction_percent"],
                   "mutation_recall_percent": ev["mutation_recall_percent"]})
    print(f"min_overlap={mo:<4} {ev['execution_seconds']:6.1f} s  fraction {ev['genome_fraction_percent']}%")
save_table(params, OUT / "parameters.csv")

fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
ks = [p for p in params if p["setting"].startswith("k=")]
x = [int(p["setting"][2:]) for p in ks]
ax[0].plot(x, [p["seconds"] for p in ks], "o-", label="time (s)")
ax0b = ax[0].twinx()
ax0b.plot(x, [p["genome_fraction_percent"] for p in ks], "s--", color="tab:green", label="genome fraction (%)")
ax[0].set(title="k-mer size: speed vs. accuracy", xlabel="k", ylabel="seconds")
ax0b.set_ylabel("genome fraction %")
mos = [p for p in params if p["setting"].startswith("min_overlap")]
x = [int(p["setting"].split("=")[1]) for p in mos]
ax[1].plot(x, [p["seconds"] for p in mos], "o-", label="time (s)")
ax1b = ax[1].twinx()
ax1b.plot(x, [p["genome_fraction_percent"] for p in mos], "s--", color="tab:green")
ax[1].set(title="Minimum overlap: speed vs. accuracy", xlabel="min_overlap (bases)", ylabel="seconds")
ax1b.set_ylabel("genome fraction %")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "parameters.png", dpi=150)

print(f"\ntables and plots written to {OUT}/")