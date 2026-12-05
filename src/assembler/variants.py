# Find mutations.
# After the consensus the errors are gone, but real mutations stay.
# So every difference between a corrected contig and the reference is a mutation:
#   1. find where the contig is on the reference (unique k-mers),
#   2. align them,
#   3. read the differences:
#        wrong base             -> SNP
#        extra bases in contig  -> insertion (INS)
#        missing bases          -> deletion (DEL)
#      differences closer than 3 bp are joined into one (the alignment can split one indel)
#   4. PASS if enough reads agree (support) and enough reads cover it (depth), else LOW.

from dataclasses import dataclass

from .consensus import encode, semiglobal_align
from .evaluation import genome_kmer_index, map_contig
from .seq_utils import reverse_complement


@dataclass
class Variant:
    ref_pos: int        # 0-based position on the reference
    type: str           # SNP / MNP / INS / DEL
    ref: str
    alt: str
    contig: str
    contig_pos: int
    depth: int
    support: float
    status: str         # PASS or LOW


def call_variants(cons_contigs, reference, min_freq=0.6, min_cov=3, band=60, pad=100):
    index = genome_kmer_index(reference)
    variants, seen, unmapped = [], set(), 0
    for c in cons_contigs:
        strand, start, anchors, agree = map_contig(c.seq, index)
        if anchors < 3 or agree < 0.9:
            unmapped += 1
            continue
        L = len(c.seq)
        s = c.seq if strand == 0 else reverse_complement(c.seq)
        sup = c.support if strand == 0 else c.support[::-1]
        dep = c.depth if strand == 0 else c.depth[::-1]
        ws = max(0, start - pad)
        B = reference[ws:min(len(reference), start + L + pad)]
        _, ops = semiglobal_align(encode(s), encode(B), start - ws, band)

        # 1) every difference as (ref start, ref end, contig start, contig end)
        raw, i = [], 0
        while i < len(ops):
            op, a, b = ops[i]
            j = i + 1
            if op == 0:
                if s[a] != B[b]:
                    raw.append((b, b + 1, a, a + 1))                   # wrong base
            elif op == 1:
                while j < len(ops) and ops[j][0] == 1:
                    j += 1
                raw.append((b, b, a, ops[j - 1][1] + 1))               # extra bases in contig
            else:
                while j < len(ops) and ops[j][0] == 2:
                    j += 1
                a_next = ops[i - 1][1] + 1 if i > 0 else 0
                raw.append((b, ops[j - 1][2] + 1, a_next, a_next))     # missing bases in contig
            i = j

        # 2) join differences that are closer than 3 bp
        merged = []
        for ev in raw:
            if merged and ev[0] - merged[-1][1] <= 3:
                r0, _, c0, _ = merged[-1]
                merged[-1] = (r0, ev[1], c0, ev[3])
            else:
                merged.append(ev)

        # 3) name each difference and check how many reads support it
        for r0, r1, c0, c1 in merged:
            ref, alt = B[r0:r1], s[c0:c1]
            if len(ref) == len(alt):
                typ = "SNP" if len(ref) == 1 else "MNP"
            else:
                typ = "INS" if len(alt) > len(ref) else "DEL"
            lo, hi = max(0, min(c0, c1 - 1, L - 1)), min(L - 1, max(c0, c1 - 1, 0) + (c0 == c1))
            d = int(dep[lo:hi + 1].min())
            f = float(sup[lo:hi + 1].min())
            key = (ws + r0, typ, alt)
            if key in seen:
                continue
            seen.add(key)
            cpos = c0 if strand == 0 else L - 1 - c0
            status = "PASS" if f >= min_freq and d >= min_cov else "LOW"
            variants.append(Variant(ws + r0, typ, ref, alt, c.name, cpos, d, round(f, 3), status))
    variants.sort(key=lambda v: v.ref_pos)
    stats = {
        "variants_total": len(variants),
        "variants_pass": sum(v.status == "PASS" for v in variants),
        "variants_low": sum(v.status == "LOW" for v in variants),
        "snp": sum(v.type == "SNP" and v.status == "PASS" for v in variants),
        "ins": sum(v.type == "INS" and v.status == "PASS" for v in variants),
        "del": sum(v.type == "DEL" and v.status == "PASS" for v in variants),
        "contigs_not_mapped": unmapped,
    }
    return variants, stats


def compare_with_truth(variants, truth, tolerance=5):
    # How many of our PASS mutations are real (precision) and how many real ones we found (recall).
    called = [v for v in variants if v.status == "PASS"]
    used, tp = set(), 0
    for v in called:
        for n, t in enumerate(truth):
            if n not in used and t["type"] == v.type and abs(int(t["ref_pos"]) - v.ref_pos) <= tolerance:
                used.add(n)
                tp += 1
                break
    return {
        "true_mutations": len(truth),
        "called_pass": len(called),
        "correct": tp,
        "precision": tp / max(1, len(called)),
        "recall": tp / max(1, len(truth)),
    }