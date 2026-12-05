import numpy as np

from assembler.candidates import find_candidates
from assembler.index import build_index, minimizers
from assembler.io_utils import Read
from assembler.preprocess import preprocess_reads
from assembler.seq_utils import random_dna, reverse_complement
from assembler.simulator import SimConfig, simulate


def test_preprocess_removes_duplicates_and_short_reads():
    s = random_dna(200, np.random.default_rng(0))
    reads = [Read("a", s), Read("b", s), Read("c", reverse_complement(s)), Read("d", "ACGT")]
    kept, st = preprocess_reads(reads, min_length=50)
    assert [r.id for r in kept] == ["a"]
    assert st["reads_duplicate"] == 2 and st["reads_too_short"] == 1


def test_minimizers_same_for_both_strands():
    s = random_dna(500, np.random.default_rng(1))
    a = {h for h, _, _ in minimizers(s, 15, 10)}
    b = {h for h, _, _ in minimizers(reverse_complement(s), 15, 10)}
    assert len(a & b) / len(a) > 0.9
    assert 0.1 < len(a) / (500 - 14) < 0.3          # density about 2/(w+1)


def test_candidates_find_overlap_strand_and_diagonal():
    g = random_dna(1000, np.random.default_rng(2))
    reads = [Read("r0", g[0:300]),
             Read("r1", reverse_complement(g[200:500])),   # overlaps r0 by 100, other strand
             Read("r2", g[700:1000])]                       # overlaps nobody
    index, minis, _ = build_index(reads, 15, 10, 0.0)
    cands, st = find_candidates(reads, minis, index, 15, 3, 50, 30)
    pairs = {(c.i, c.j): c for c in cands}
    assert set(pairs) == {(0, 1)}
    c = pairs[(0, 1)]
    assert c.strand == 1 and abs(c.diag - 200) <= 2


def test_candidates_avoid_all_pairs_on_simulated_data():
    _, _, reads, _, _, _ = simulate(SimConfig(genome_length=10_000, n_snp=5, n_ins=2, n_del=2,
                                              repeat_families=1, seed=3))
    reads, _ = preprocess_reads(reads, 50)
    index, minis, _ = build_index(reads, 15, 10, 0.0002)
    cands, st = find_candidates(reads, minis, index, 15, 3, 50, 30)
    assert st["candidate_pairs"] < 0.05 * st["all_pairs"]