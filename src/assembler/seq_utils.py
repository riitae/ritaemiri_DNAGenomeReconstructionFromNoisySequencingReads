# Small helper functions for DNA strings.

BASES = "ACGT"
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}       # each base as a number (2 bits)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq):
    # Read the other DNA strand: reverse the string and swap A<->T, C<->G.
    return seq.translate(_COMPLEMENT)[::-1]


def clean_sequence(seq):
    # Make letters upper case and replace unknown letters (like N) with A.
    seq = seq.upper()
    if set(seq) <= set(BASES):
        return seq
    return "".join(c if c in CODE else "A" for c in seq)


def random_dna(length, rng):
    # Random DNA string with the given length.
    return "".join(BASES[c] for c in rng.integers(0, 4, size=length))


def kmer_codes(seq, k):
    # Turn every k-mer into a number, for both strands.
    # Each new k-mer is made from the previous one in one step (rolling hash),
    # so the whole string costs O(n) instead of O(n*k).
    if len(seq) < k:
        return [], []
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    fwd, rev = [], []
    f = r = 0
    for i, ch in enumerate(seq):
        c = CODE.get(ch, 0)
        f = ((f << 2) | c) & mask            # add the new base on the right
        r = (r >> 2) | ((3 - c) << shift)    # add its complement on the left
        if i >= k - 1:
            fwd.append(f)
            rev.append(r)
    return fwd, rev


def kmer_to_string(code, k):
    # Turn a k-mer number back into letters (used in tests).
    out = []
    for _ in range(k):
        out.append(BASES[code & 3])
        code >>= 2
    return "".join(reversed(out))