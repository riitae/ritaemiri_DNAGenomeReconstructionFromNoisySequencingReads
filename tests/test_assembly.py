import numpy as np

from assembler.alignment import align_candidates
from assembler.assembly import build_contigs, n50
from assembler.candidates import find_candidates
from assembler.evaluation import banded_edit_distance, evaluate_contigs
from assembler.index import build_index
from assembler.io_utils import Read
from assembler.overlap_graph import build_graph
from assembler.seq_utils import random_dna, reverse_complement
from assembler.simplify import simplify


def tile(genome, length=200, step=40):
    reads = []
    for n, start in enumerate(range(0, len(genome) - length + 1, step)):
        s = genome[start:start + length]
        reads.append(Read(f"r{n}", s if n % 2 == 0 else reverse_complement(s)))
    return reads


def assemble(reads, repeat_factor=0):
    index, minis, _ = build_index(reads, 15, 10, 0.0)
    cands, _ = find_candidates(reads, minis, index, 15, 3, 50, 30)
    ovs, _ = align_candidates(reads, cands, 30, 50, 0.15, 1)
    g, _ = build_graph(reads, ovs, repeat_factor)
    simplify(g)
    return build_contigs(g, min_length=100)


def test_n50():
    assert n50([100, 50, 30, 20]) == 100          # 100 >= half of 200
    assert n50([40, 30, 30]) == 30


def test_error_free_reads_give_the_genome():
    genome = random_dna(3000, np.random.default_rng(1))
    reads = tile(genome)                          # reads cover the whole genome
    contigs, st = assemble(reads)
    assert st["contigs"] == 1
    seq = contigs[0].seq
    assert seq in (genome, reverse_complement(genome))
    for r, orient, start in contigs[0].layout:    # layout places every read correctly
        s = reads[r].seq if orient == 0 else reverse_complement(reads[r].seq)
        assert seq[start:start + len(s)] == s


def test_repeat_longer_than_reads_is_not_joined_wrongly():
    rng = np.random.default_rng(2)
    rep = random_dna(400, rng)                    # repeat longer than the 200 bp reads
    genome = random_dna(1500, rng) + rep + random_dna(1500, rng) + rep + random_dna(1500, rng)
    contigs, st = assemble(tile(genome, step=30))
    assert st["contigs"] >= 2                     # assembly stops at the repeat
    ev = evaluate_contigs(contigs, genome)
    assert ev["contigs_misassembled"] == 0


def test_banded_edit_distance():
    a = random_dna(2000, np.random.default_rng(3))
    b = a[:500] + "T" + a[500:1200] + a[1201:]    # one insertion, one deletion
    assert banded_edit_distance(a, a) == 0
    assert banded_edit_distance(a, b) == 2