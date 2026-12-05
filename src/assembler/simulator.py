# Make test data where we know the right answer.
#   reference = random DNA with some repeated parts
#   sample    = reference + known mutations (SNP, insertion, deletion)
#   reads     = short pieces of the sample with errors, both strands,
#               different lengths, uneven coverage and some duplicates
# The assembler only gets the reads. The sample and the mutation list
# are only used at the end to check the results.

from dataclasses import dataclass

import numpy as np

from .io_utils import Read
from .seq_utils import BASES, random_dna, reverse_complement


@dataclass
class SimConfig:
    genome_length: int = 50_000
    repeat_families: int = 3        # how many different repeats
    repeat_copies: int = 3          # copies of each repeat
    repeat_len: int = 300
    n_snp: int = 30
    n_ins: int = 10
    n_del: int = 10
    coverage: float = 20.0
    read_len_mean: int = 150
    read_len_sd: int = 30
    read_len_min: int = 80
    read_len_max: int = 300
    coverage_variation: float = 0.5  # 0 = even coverage, higher = more uneven
    revcomp_fraction: float = 0.5
    duplicate_fraction: float = 0.03
    error_rate: float = 0.01         # 60% substitutions, 20% insertions, 20% deletions
    seed: int = 42


@dataclass
class Mutation:
    ref_pos: int        # position in the reference
    type: str           # SNP, INS or DEL
    ref: str            # bases in the reference ('' for INS)
    alt: str            # bases in the sample ('' for DEL)
    sample_pos: int = -1
    in_repeat: bool = False


@dataclass
class ReadTruth:
    read_id: str
    start: int          # where the read comes from in the sample
    end: int
    strand: str         # '+' or '-'
    n_errors: int
    duplicate_of: str = ""


def other_base(b, rng):
    return [x for x in BASES if x != b][rng.integers(0, 3)]


def generate_reference(cfg, rng):
    # Random genome. Each repeat is copied to a few places (copies differ a little).
    g = list(random_dna(cfg.genome_length, rng))
    repeats = []
    for fam in range(cfg.repeat_families):
        element = random_dna(cfg.repeat_len, rng)
        placed = 0
        while placed < cfg.repeat_copies:
            start = int(rng.integers(500, cfg.genome_length - 500 - cfg.repeat_len))
            if any(abs(start - s) < cfg.repeat_len + 50 for s, _, _ in repeats):
                continue                                  # do not overlap another repeat
            copy = list(element)
            if placed > 0:
                for i in rng.choice(cfg.repeat_len, size=cfg.repeat_len // 200, replace=False):
                    copy[i] = other_base(copy[i], rng)
            g[start:start + cfg.repeat_len] = copy
            repeats.append((start, start + cfg.repeat_len, fam))
            placed += 1
    return "".join(g), sorted(repeats)


def apply_mutations(ref, cfg, rng, repeats):
    # Put SNPs, insertions and deletions at random places, at least 60 bp apart.
    types = ["SNP"] * cfg.n_snp + ["INS"] * cfg.n_ins + ["DEL"] * cfg.n_del
    rng.shuffle(types)
    positions = []
    while len(positions) < len(types):
        p = int(rng.integers(300, len(ref) - 300))
        if all(abs(p - q) >= 60 for q in positions):
            positions.append(p)
    positions.sort()

    muts = []
    for p, t in zip(positions, types):
        n = int(rng.integers(1, 6))                       # indel length 1-5
        if t == "SNP":
            muts.append(Mutation(p, "SNP", ref[p], other_base(ref[p], rng)))
        elif t == "INS":
            muts.append(Mutation(p, "INS", "", random_dna(n, rng)))
        else:
            muts.append(Mutation(p, "DEL", ref[p:p + n], ""))
        muts[-1].in_repeat = any(s <= p < e for s, e, _ in repeats)

    sample = list(ref)
    for m in reversed(muts):            # go from right to left so positions stay correct
        sample[m.ref_pos:m.ref_pos + len(m.ref)] = list(m.alt)

    shift = 0                           # where each mutation is in the sample
    for m in muts:
        m.sample_pos = m.ref_pos + shift
        shift += len(m.alt) - len(m.ref)
    return "".join(sample), muts


def add_errors(seq, cfg, rng):
    # Add sequencing errors. Wrong bases get a low quality score.
    # We first choose how many errors (binomial), then change only those places.
    n_err = rng.binomial(len(seq), cfg.error_rate)
    good_q = np.clip(rng.normal(35, 3, len(seq)), 20, 41).astype(np.uint8)
    if n_err == 0:
        return seq, good_q, 0
    out, qual, prev = [], [], 0
    for p in np.sort(rng.choice(len(seq), n_err, replace=False)):
        out.append(seq[prev:p])
        qual.extend(good_q[prev:p])
        kind = rng.choice(3, p=[0.6, 0.2, 0.2])
        bad = int(rng.integers(3, 16))
        if kind == 0:                                     # wrong base
            out.append(other_base(seq[p], rng))
            qual.append(bad)
        elif kind == 1:                                   # extra base
            out.append(BASES[rng.integers(0, 4)] + seq[p])
            qual.extend([bad, good_q[p]])
        # kind 2: missing base, so we skip seq[p]
        prev = p + 1
    out.append(seq[prev:])
    qual.extend(good_q[prev:])
    return "".join(out), np.array(qual, dtype=np.uint8), n_err


def generate_reads(sample, cfg, rng):
    G = len(sample)
    n_total = int(cfg.coverage * G / cfg.read_len_mean)
    n_dup = int(n_total * cfg.duplicate_fraction)
    n_unique = n_total - n_dup

    # uneven coverage: every 1000 bp window gets a random weight
    weights = rng.lognormal(0, cfg.coverage_variation, size=G // 1000 + 1)
    windows = rng.choice(len(weights), size=n_unique, p=weights / weights.sum())
    lengths = np.clip(rng.normal(cfg.read_len_mean, cfg.read_len_sd, n_unique),
                      cfg.read_len_min, cfg.read_len_max).astype(int)

    reads, truth = [], []
    for i in range(n_unique):
        ln = int(lengths[i])
        start = min(int(windows[i]) * 1000 + int(rng.integers(0, 1000)), G - ln)
        frag, strand = sample[start:start + ln], "+"
        if rng.random() < cfg.revcomp_fraction:           # read from the other strand
            frag, strand = reverse_complement(frag), "-"
        seq, qual, n_err = add_errors(frag, cfg, rng)
        reads.append(Read(f"read_{i}", seq, qual))
        truth.append(ReadTruth(f"read_{i}", start, start + ln, strand, n_err))

    for j, s in enumerate(rng.choice(n_unique, size=n_dup)):     # exact copies
        rid = f"read_{n_unique + j}"
        reads.append(Read(rid, reads[s].seq, reads[s].qual))
        t = truth[s]
        truth.append(ReadTruth(rid, t.start, t.end, t.strand, t.n_errors, t.read_id))

    order = rng.permutation(len(reads))                   # mix the reads
    return [reads[i] for i in order], [truth[i] for i in order]


def simulate(cfg):
    rng = np.random.default_rng(cfg.seed)
    reference, repeats = generate_reference(cfg, rng)
    sample, mutations = apply_mutations(reference, cfg, rng, repeats)
    reads, truth = generate_reads(sample, cfg, rng)
    return reference, sample, reads, mutations, truth, repeats


def coverage_profile(truth, genome_length):
    # How many reads cover each base: +1 at read start, -1 at read end, then add up.
    diff = np.zeros(genome_length + 1, dtype=int)
    for t in truth:
        diff[t.start] += 1
        diff[t.end] -= 1
    return np.cumsum(diff)[:-1]