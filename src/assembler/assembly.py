# Build the genome pieces (contigs) by walking through the graph.
#
# Greedy walk: from a read, go to the next read with the strongest edge
# (weight = overlap length * identity). We only take the step if:
#   - the best edge is clearly better than the second one, and
#   - the next read also likes us the most (best incoming edge).
# If not, we stop. This is a repeat where we cannot know the right way,
# and a wrong guess would join pieces that do not belong together.
# We also stop when we reach a read marked as a repeat.
# We walk in both directions from the start read.
#
# Spelling: contig = first read + only the new part of each next read.

from dataclasses import dataclass, field


@dataclass
class Contig:
    name: str
    seq: str
    layout: list = field(default_factory=list)   # (read, strand, start in contig)


def best_out(g, u, visited, ratio):
    # The next node, or None if there is none or the choice is not clear.
    if g.repeat[u >> 1]:
        return None, True                             # repeat read: stop here
    cands = sorted(((g.weight(u, v), v) for v in g.out[u] if not visited[v >> 1]), reverse=True)
    if not cands:
        return None, False
    if len(cands) > 1 and cands[0][0] < ratio * cands[1][0]:
        return None, True                             # two similar choices: stop
    v = cands[0][1]
    best_pred = max(g.inc[v], key=lambda p: g.weight(p, v))
    if best_pred != u and g.weight(best_pred, v) >= ratio * g.weight(u, v):
        return None, True                             # v prefers another read: stop
    return v, False


def walk(g, start, visited, ratio):
    path, cur, stopped_at_junction = [start], start, False
    while True:
        nxt, ambiguous = best_out(g, cur, visited, ratio)
        if nxt is None:
            stopped_at_junction = ambiguous
            break
        visited[nxt >> 1] = True
        path.append(nxt)
        cur = nxt
    return path, stopped_at_junction


def spell(g, path):
    # Join the reads of a path into one sequence. Also save where each read is.
    seq = g.node_seq(path[0])
    layout = [(path[0] >> 1, path[0] & 1, 0)]
    for u, v in zip(path, path[1:]):
        ovl = g.out[u][v][0]                          # bases of v that are already in the contig
        layout.append((v >> 1, v & 1, len(seq) - ovl))
        seq += g.node_seq(v)[ovl:]
    return seq, layout


def build_contigs(g, min_length=300, ratio=1.5):
    visited = [not a for a in g.alive]
    starts = sorted(g.nodes(), key=lambda u: len(g.inc[u]) > 0)   # start at path ends first
    contigs, junctions, short = [], 0, 0
    for s in starts:
        if visited[s >> 1]:
            continue
        visited[s >> 1] = True
        forward, j1 = walk(g, s, visited, ratio)
        backward, j2 = walk(g, s ^ 1, visited, ratio)      # walking the other strand = going back
        path = [u ^ 1 for u in reversed(backward[1:])] + forward
        junctions += j1 + j2
        seq, layout = spell(g, path)
        if len(seq) < min_length:
            short += 1
            continue
        contigs.append(Contig(f"contig_{len(contigs) + 1}", seq, layout))

    contigs.sort(key=lambda c: len(c.seq), reverse=True)
    for n, c in enumerate(contigs, 1):
        c.name = f"contig_{n}"
    lengths = [len(c.seq) for c in contigs]
    stats = {
        "contigs": len(contigs),
        "total_length": sum(lengths),
        "longest_contig": max(lengths, default=0),
        "n50": n50(lengths),
        "reads_in_contigs": sum(len(c.layout) for c in contigs),
        "stops_at_repeat_junctions": junctions,
        "short_contigs_discarded": short,
    }
    return contigs, stats


def n50(lengths):
    # N50 = contig length L such that contigs of length >= L hold half of all bases.
    total, acc = sum(lengths), 0
    for L in sorted(lengths, reverse=True):
        acc += L
        if 2 * acc >= total:
            return L
    return 0