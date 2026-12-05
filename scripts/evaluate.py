# Compare the results of assemble.py with the truth from the simulator.
#   python scripts/evaluate.py --data data/small --results results/small

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # so Python finds our code

from assembler.assembly import Contig
from assembler.evaluation import evaluate_contigs
from assembler.io_utils import read_csv, read_fasta, read_genome, write_json
from assembler.variants import Variant, compare_with_truth

parser = argparse.ArgumentParser()
parser.add_argument("--data", required=True, help="folder made by simulate.py")
parser.add_argument("--results", required=True, help="folder made by assemble.py")
args = parser.parse_args()
data, res = Path(args.data), Path(args.results)

sample = read_genome(data / "sample.fasta")                       # the true genome
truth = read_csv(data / "mutations.csv")                          # the true mutations
contigs = [Contig(r.id, r.seq) for r in read_fasta(res / "assembly.fasta")]
stats = json.load(open(res / "stats.json"))
variants = [Variant(int(v["ref_pos"]), v["type"], v["ref"], v["alt"], v["contig"],
                    int(v["contig_pos"]), int(v["depth"]), float(v["support"]), v["status"])
            for v in read_csv(res / "variants.csv")]

ev = evaluate_contigs(contigs, sample)
cmp = compare_with_truth(variants, truth)
by_type = {}
for t in ("SNP", "INS", "DEL"):                                   # recall for each mutation type
    sub = [m for m in truth if m["type"] == t]
    by_type[t] = round(100 * compare_with_truth(variants, sub)["correct"] / max(1, len(sub)), 1)

result = {
    "genome_length": len(sample),
    "reconstruction_length": stats["reconstruction_length"],
    "contigs": stats["contigs"],
    "n50": stats["n50"],
    "genome_fraction_percent": round(100 * ev["genome_fraction"], 2),
    "identity_percent": round(100 * ev["identity"], 4),
    "edit_distance": ev["edit_distance_sum"],
    "chimeric_contigs": ev["contigs_misassembled"],
    "true_mutations": cmp["true_mutations"],
    "mutations_found_correctly": cmp["correct"],
    "mutation_precision_percent": round(100 * cmp["precision"], 1),
    "mutation_recall_percent": round(100 * cmp["recall"], 1),
    "recall_by_type_percent": by_type,
    "reads_used_percent": stats["reads_used_percent"],
    "candidate_comparisons": stats["candidate_comparisons"],
    "all_possible_pairs": stats["all_possible_pairs"],
    "compared_pairs_percent": round(100 * stats["candidate_comparisons"] / max(1, stats["all_possible_pairs"]), 4),
    "execution_seconds": stats["execution_seconds"],
    "peak_memory_mb": stats["peak_memory_mb"],
}
write_json(res / "evaluation.json", result)
for key, value in result.items():
    print(f"{key:28s} {value}")
print(f"\nwritten: {res}/evaluation.json")