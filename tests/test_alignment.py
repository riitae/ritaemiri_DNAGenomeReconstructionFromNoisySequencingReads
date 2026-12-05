import numpy as np

from assembler.alignment import align_candidates, overlap_dp
from assembler.candidates import Candidate
from assembler.io_utils import Read
from assembler.seq_utils import CODE, random_dna, reverse_complement


def enc(s):
    return np.array([CODE[c] for c in s], np.uint8)


def align(a, b, d, band=20):
    return overlap_dp(enc(a), enc(b), d, band)


G = random_dna(2000, np.random.default_rng(0))


def test_exact_dovetail_overlap():
    a, b = G[0:300], G[200:500]                     # 100 bp overlap
    ed, a0, b0, a1, b1 = align(a, b, 200)
    assert (ed, a0, a1, b0, b1) == (0, 200, 300, 0, 100)


def test_overlap_with_substitution_insertion_deletion():
    a = G[0:300]
    b = list(G[200:500])
    b[10] = "A" if b[10] != "A" else "C"            # substitution
    b.insert(40, "G")                               # insertion
    del b[70]                                       # deletion
    b = "".join(b)
    ed, a0, b0, a1, b1 = align(a, b, 200)
    assert ed <= 3 and a0 == 200 and a1 == 300 and b0 == 0


def test_containment():
    ed, a0, b0, a1, b1 = align(G[0:400], G[100:250], 100)
    assert ed == 0 and (a0, a1, b0, b1) == (100, 250, 0, 150)


def test_pipeline_reverse_complement_and_rejection():
    reads = [Read("r0", G[0:300]),
             Read("r1", reverse_complement(G[180:480])),    # 120 bp overlap, other strand
             Read("r2", random_dna(300, np.random.default_rng(5)))]
    cands = [Candidate(0, 1, 1, 180, 10), Candidate(0, 2, 0, 180, 10)]
    ovs, st = align_candidates(reads, cands, band=20, min_overlap=50, max_error_rate=0.15, threads=1)
    assert len(ovs) == 1
    o = ovs[0]
    assert (o.i, o.j, o.kind, o.edits, o.length) == (0, 1, "i->j", 0, 120)
    assert st["rejected_error_rate"] + st["rejected_too_short"] == 1   # unrelated read rejected


def test_shared_repeat_only_is_rejected():
    rep = G[1000:1100]
    a = G[0:150] + rep + G[300:350]                 # repeat in the middle of both reads,
    b = G[500:550] + rep + G[1500:1650]             # different flanks
    ed, a0, b0, a1, b1 = align(a, b, 100, band=20)
    length = max(a1 - a0, b1 - b0)
    assert ed > 0.15 * length                       # flanks disagree -> too many errors