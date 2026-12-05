# The whole program in one function: reads in, genome and mutations out.
#   reads -> clean -> index -> candidate pairs -> alignment -> graph
#         -> simplify -> contigs -> consensus -> mutations

from .alignment import align_candidates
from .assembly import build_contigs, n50
from .candidates import find_candidates
from .consensus import polish
from .index import build_index
from .overlap_graph import build_graph
from .preprocess import preprocess_reads
from .simplify import simplify
from .stats import StageTimer, peak_memory_mb
from .variants import call_variants


def run_pipeline(reads, cfg, reference=None):
    timer = StageTimer()
    with timer("preprocess"):
        clean, pre = preprocess_reads(reads, cfg["min_overlap"])
    with timer("index"):
        index, minis, idx = build_index(clean, cfg["k"], cfg["w"], cfg["minimizer_filter"])
    with timer("candidates"):
        cands, cst = find_candidates(clean, minis, index, cfg["k"], cfg["min_shared"],
                                     cfg["min_overlap"], cfg["band"])
        del index, minis                                  # free memory we do not need anymore
    with timer("alignment"):
        overlaps, ost = align_candidates(clean, cands, cfg["band"], cfg["min_overlap"],
                                         cfg["max_error_rate"], cfg["threads"])
        del cands
    with timer("graph"):
        g, gst = build_graph(clean, overlaps, cfg["repeat_degree_factor"])
        sst = simplify(g)
        del overlaps
    with timer("contigs"):
        contigs, ast = build_contigs(g, cfg["min_contig_length"], cfg["greedy_ratio"])
    with timer("consensus"):
        cons, cst2 = polish(clean, contigs, cfg["k"], cfg["w"], cfg["band"], cfg["max_error_rate"])
    variants, vst = [], {}
    if reference is not None:
        with timer("variants"):
            variants, vst = call_variants(cons, reference, cfg["min_variant_freq"], cfg["min_variant_cov"])

    lengths = [len(c.seq) for c in cons]
    stats = {
        "reads_input": pre["reads_input"],
        "reads_after_cleaning": pre["reads_kept"],
        "duplicate_reads_removed": pre["reads_duplicate"],
        "reads_used": cst2["reads_placed"],
        "reads_used_percent": round(cst2["reads_used_percent"], 2),
        "candidate_comparisons": cst["candidate_pairs"],
        "all_possible_pairs": cst["all_pairs"],
        "overlaps_identified": ost["overlaps"],
        "average_overlap_identity": round(ost["average_identity"], 4),
        "average_overlap_length": round(ost["average_overlap_length"], 1),
        "contained_reads": gst["contained_reads"],
        "repeat_reads": gst["repeat_reads"],
        "graph_edges_after_simplify": sst["edges_after"],
        "contigs": len(cons),
        "reconstruction_length": sum(lengths),
        "longest_contig": max(lengths, default=0),
        "n50": n50(lengths),
        "bases_corrected": cst2["bases_corrected"],
        "mean_depth": round(cst2["mean_depth"], 2),
        "variants_pass": vst.get("variants_pass", 0),
        "variants_low": vst.get("variants_low", 0),
        "execution_seconds": timer.total_seconds(),
        "peak_memory_mb": round(peak_memory_mb(), 1),
        "steps": timer.steps,
    }
    return cons, variants, stats