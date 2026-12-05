import numpy as np

from assembler.alignment import align_candidates
from assembler.assembly import Contig, build_contigs
from assembler.candidates import find_candidates
from assembler.consensus import encode, polish, semiglobal_align
from assembler.index import build_index
from assembler.io_utils import Read
from assembler.overlap_graph import build_graph
from assembler.seq_utils import random_dna, reverse_complement
from assembler.simplify import simplify
from assembler.variants import call_variants, compare_with_truth

RNG = np.random.default_rng(7)


def tile(genome, length=200, step=20):
    reads = []
    for n, start in enumerate(range(0, len(genome) - length + 1, step)):
        s = genome[start:start + length]
        reads.append(Read(f"r{n}", s if n % 2 == 0 else reverse_complement(s)))
    return reads


def test_semiglobal_alignment_with_traceback():
    B = random_dna(300, RNG)
    A = list(B[100:200])
    A[50] = "A" if A[50] != "A" else "C"           # one substitution
    ed, ops = semiglobal_align(encode("".join(A)), encode(B), 100, 10)
    assert ed == 1
    assert ops[0][2] == 100 and ops[-1][2] == 199   # read placed at B[100:200]
    assert (ops[:, 0] == 0).sum() == 100


def test_consensus_fixes_errors_in_draft():
    genome = random_dna(2000, RNG)
    draft = list(genome)
    draft[300] = "A" if draft[300] != "A" else "C"  # substitution error
    del draft[800]                                  # deletion error
    draft.insert(1500, "T")                         # insertion error
    contig = Contig("c1", "".join(draft))
    cons, st = polish(tile(genome), [contig], 15, 10)
    assert cons[0].seq == genome
    assert st["bases_corrected"] >= 3


def test_variants_found_in_mutated_sample():
    ref = random_dna(4000, RNG)
    snp = "A" if ref[1000] != "A" else "C"
    sample = ref[:1000] + snp + ref[1001:2000] + "GATTA" + ref[2000:3000] + ref[3004:]   # SNP, INS, DEL
    reads = tile(sample)
    index, minis, _ = build_index(reads, 15, 10, 0.0)
    cands, _ = find_candidates(reads, minis, index, 15, 3, 50, 30)
    ovs, _ = align_candidates(reads, cands, 30, 50, 0.15, 1)
    g, _ = build_graph(reads, ovs)
    simplify(g)
    contigs, _ = build_contigs(g, 300)
    cons, _ = polish(reads, contigs, 15, 10)
    variants, st = call_variants(cons, ref)
    found = {(v.type, v.ref_pos) for v in variants if v.status == "PASS"}
    assert ("SNP", 1000) in found
    assert any(t == "INS" and abs(p - 2000) <= 5 for t, p in found)
    assert any(t == "DEL" and abs(p - 3000) <= 5 for t, p in found)
    truth = [{"type": "SNP", "ref_pos": 1000}, {"type": "INS", "ref_pos": 2000}, {"type": "DEL", "ref_pos": 3000}]
    assert compare_with_truth(variants, truth)["recall"] == 1.0