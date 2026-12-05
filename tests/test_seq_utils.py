import numpy as np

from assembler.seq_utils import clean_sequence, kmer_codes, kmer_to_string, random_dna, reverse_complement


def test_reverse_complement():
    assert reverse_complement("AAAC") == "GTTT"
    s = random_dna(500, np.random.default_rng(0))
    assert reverse_complement(reverse_complement(s)) == s


def test_clean_sequence():
    assert clean_sequence("acgn") == "ACGA"


def test_kmer_codes_forward_and_reverse():
    s = random_dna(300, np.random.default_rng(1))
    k = 11
    fwd, rev = kmer_codes(s, k)
    assert len(fwd) == len(s) - k + 1
    for i in (0, 57, len(fwd) - 1):
        assert kmer_to_string(fwd[i], k) == s[i:i + k]
        assert kmer_to_string(rev[i], k) == reverse_complement(s[i:i + k])