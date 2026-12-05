import numpy as np

from assembler.io_utils import Read, read_fasta, read_reads, write_fasta, write_fastq


def test_fasta_roundtrip(tmp_path):
    recs = [Read("r1", "ACGT" * 50), Read("r2", "TTGG")]
    write_fasta(tmp_path / "x.fasta", recs, width=60)
    back = read_fasta(tmp_path / "x.fasta")
    assert [(r.id, r.seq) for r in back] == [("r1", "ACGT" * 50), ("r2", "TTGG")]


def test_fastq_keeps_quality_and_autodetect(tmp_path):
    q = np.array([40, 30, 2, 10], dtype=np.uint8)
    write_fastq(tmp_path / "x.fastq", [Read("r1", "ACGT", q)])
    write_fasta(tmp_path / "x.fasta", [Read("r1", "ACGT", q)])
    assert np.array_equal(read_reads(tmp_path / "x.fastq")[0].qual, q)
    assert read_reads(tmp_path / "x.fasta")[0].qual is None