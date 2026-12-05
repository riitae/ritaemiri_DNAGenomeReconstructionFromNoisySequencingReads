import numpy as np

from assembler.seq_utils import reverse_complement
from assembler.simulator import SimConfig, add_errors, coverage_profile, simulate


def cfg(**kw):
    base = dict(genome_length=8_000, coverage=15, n_snp=6, n_ins=3, n_del=3, repeat_families=1, seed=7)
    base.update(kw)
    return SimConfig(**base)


def test_reproducible():
    assert simulate(cfg())[1] == simulate(cfg())[1]


def test_mutations_turn_reference_into_sample():
    ref, sample, _, muts, _, _ = simulate(cfg())
    assert len(muts) == 12
    for m in muts:
        assert ref[m.ref_pos:m.ref_pos + len(m.ref)] == m.ref
        assert sample[m.sample_pos:m.sample_pos + len(m.alt)] == m.alt
    assert len(sample) == len(ref) + sum(len(m.alt) - len(m.ref) for m in muts)


def test_error_free_reads_and_orientation():
    _, sample, reads, _, truth, _ = simulate(cfg(error_rate=0.0, duplicate_fraction=0.0))
    by_id = {r.id: r.seq for r in reads}
    minus = 0
    for t in truth:
        frag = sample[t.start:t.end]
        if t.strand == "-":
            minus += 1
            frag = reverse_complement(frag)
        assert by_id[t.read_id] == frag
    assert 0.35 < minus / len(truth) < 0.65


def test_lengths_qualities_duplicates():
    _, _, reads, _, truth, _ = simulate(cfg(duplicate_fraction=0.05))
    assert len({len(r) for r in reads}) > 10
    assert all(len(r.qual) == len(r.seq) for r in reads)
    by_id = {r.id: r.seq for r in reads}
    dups = [t for t in truth if t.duplicate_of]
    assert dups and all(by_id[t.read_id] == by_id[t.duplicate_of] for t in dups)


def test_errors_and_low_quality():
    seq = "ACGT" * 2500
    noisy, qual, n_err = add_errors(seq, SimConfig(error_rate=0.05), np.random.default_rng(0))
    assert 350 < n_err < 650
    assert len(qual) == len(noisy)
    assert (qual < 16).sum() > 0.6 * n_err


def test_uneven_coverage():
    _, sample, _, _, truth, repeats = simulate(cfg(coverage=25, coverage_variation=0.6))
    cov = coverage_profile(truth, len(sample))[200:-200]
    assert cov.max() > 2 * np.median(cov)
    assert len(repeats) == 3