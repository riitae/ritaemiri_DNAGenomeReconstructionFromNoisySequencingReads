import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([sys.executable, *args], check=True, capture_output=True, cwd=ROOT)


def test_simulate_assemble_evaluate(tmp_path):
    data, res = tmp_path / "data", tmp_path / "res"
    run("scripts/simulate.py", "--preset", "small", "--out", str(data))
    run("scripts/assemble.py", "--reads", str(data / "reads.fastq"),
        "--reference", str(data / "reference.fasta"), "--out", str(res), "--threads", "1")
    run("scripts/evaluate.py", "--data", str(data), "--results", str(res))
    ev = json.load(open(res / "evaluation.json"))
    assert ev["identity_percent"] > 99.0
    assert ev["chimeric_contigs"] == 0
    assert ev["mutation_recall_percent"] > 90
    assert ev["compared_pairs_percent"] < 5