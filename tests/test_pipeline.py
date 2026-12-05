import subprocess
import sys
from pathlib import Path

from assembler.io_utils import Read, write_fasta, write_fastq
from assembler.pipeline import run_pipeline
from assembler.simulator import SimConfig, simulate

ROOT = Path(__file__).resolve().parents[1]
CFG = dict(k=15, w=10, minimizer_filter=0.0002, min_shared=3, min_overlap=50, max_error_rate=0.15,
           band=30, min_contig_length=300, greedy_ratio=1.5, repeat_degree_factor=2.2,
           min_variant_freq=0.6, min_variant_cov=3, threads=1)


def small_data():
    return simulate(SimConfig(genome_length=6_000, n_snp=4, n_ins=2, n_del=2, repeat_families=1, seed=5))


def test_pipeline_gives_all_statistics():
    reference, sample, reads, muts, _, _ = small_data()
    contigs, variants, stats = run_pipeline(reads, CFG, reference)
    for key in ("reads_used", "overlaps_identified", "average_overlap_identity",
                "reconstruction_length", "execution_seconds", "peak_memory_mb", "candidate_comparisons"):
        assert key in stats
    assert stats["reconstruction_length"] > 0.8 * len(sample)
    assert sum(v.status == "PASS" for v in variants) >= 6


def test_pipeline_works_without_quality_and_without_reference():
    _, sample, reads, _, _, _ = small_data()
    no_quality = [Read(r.id, r.seq) for r in reads]          # like a FASTA file
    contigs, variants, stats = run_pipeline(no_quality, CFG)
    assert stats["reconstruction_length"] > 0.8 * len(sample)
    assert variants == []


def test_command_line_writes_all_files(tmp_path):
    reference, _, reads, _, _, _ = small_data()
    write_fastq(tmp_path / "reads.fastq", reads)
    write_fasta(tmp_path / "ref.fasta", [Read("ref", reference)])
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(ROOT / "scripts" / "assemble.py"), "--reads", str(tmp_path / "reads.fastq"),
                    "--reference", str(tmp_path / "ref.fasta"), "--out", str(out), "--threads", "1"],
                   check=True, capture_output=True)
    for name in ("assembly.fasta", "stats.json", "report.txt", "variants.csv"):
        assert (out / name).exists()