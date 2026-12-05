import numpy as np

from assembler.alignment import align_candidates
from assembler.candidates import find_candidates
from assembler.index import build_index
from assembler.io_utils import Read
from assembler.overlap_graph import OverlapGraph, build_graph
from assembler.seq_utils import random_dna, reverse_complement
from assembler.simplify import pop_bubbles, remove_tips, simplify, transitive_reduction


def add(g, u, v, ovl, identity=0.99):
    # add an edge and its twin on the other strand (all test reads have the same length)
    g.add_edge(u, v, ovl, ovl, identity)
    g.add_edge(v ^ 1, u ^ 1, ovl, ovl, identity)


def fake_graph(n, length=300):
    return OverlapGraph([Read(f"r{i}", "A" * length) for i in range(n)])


def test_transitive_edge_removed():
    g = fake_graph(3)
    add(g, 0, 2, 200)          # read0 -> read1   (extension 100)
    add(g, 2, 4, 200)          # read1 -> read2   (extension 100)
    add(g, 0, 4, 100)          # read0 -> read2   (extension 200 = 100 + 100)
    assert transitive_reduction(g) == 1
    assert 4 not in g.out[0] and 2 in g.out[0]


def test_tip_removed():
    g = fake_graph(5)
    for a, b in [(0, 2), (2, 4), (4, 6)]:        # main path: reads 0 -> 1 -> 2 -> 3
        add(g, a, b, 200)
    add(g, 8, 4, 150)                            # read 4 is a dead-end branch into read 2
    assert remove_tips(g, max_tip=2) == 1
    assert not g.alive[4] and g.alive[2]


def test_bubble_keeps_heavier_path():
    g = fake_graph(4)
    add(g, 0, 2, 200, 0.99)                      # read0 -> read1 -> read3   (good path)
    add(g, 2, 6, 200, 0.99)
    add(g, 0, 4, 200, 0.90)                      # read0 -> read2 -> read3   (worse path)
    add(g, 4, 6, 200, 0.90)
    assert pop_bubbles(g) >= 1
    assert g.alive[1] and not g.alive[2]


def test_error_free_tiling_becomes_one_path():
    genome = random_dna(3000, np.random.default_rng(4))
    reads = []
    for n, start in enumerate(range(0, 2800, 50)):
        s = genome[start:start + 200]
        reads.append(Read(f"r{n}", s if n % 2 == 0 else reverse_complement(s)))
    reads.append(Read("inside", genome[1020:1120]))          # contained read
    index, minis, _ = build_index(reads, 15, 10, 0.0)
    cands, _ = find_candidates(reads, minis, index, 15, 3, 50, 30)
    ovs, _ = align_candidates(reads, cands, 30, 50, 0.15, 1)
    g, gst = build_graph(reads, ovs)
    st = simplify(g)
    assert gst["contained_reads"] >= 1 and not g.alive[len(reads) - 1]
    assert st["transitive_edges_removed"] > 0
    assert st["branching_nodes"] == 0
    assert st["dead_ends"] == 2                   # one start/end per strand: a single linear path