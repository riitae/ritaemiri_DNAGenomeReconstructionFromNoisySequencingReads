# Make the graph simpler.
#   1. Transitive reduction: if A->B, B->C and A->C, then A->C is a shortcut. Remove it.
#   2. Weak edges: if a node has several out-edges, remove the ones that match
#      much worse than the best one (often edges between copies of a repeat).
#   3. Tips: remove short dead-end branches (usually reads with errors).
#   4. Bubbles: two short parallel paths between the same nodes. Keep the stronger one.
# In the end most nodes have one edge in and one edge out (a simple chain).


def remove_weak_edges(g, delta=0.03):
    # Remove out-edges whose identity is more than delta below the best one.
    to_remove = []
    for u in g.nodes():
        outs = g.out[u]
        if len(outs) < 2:
            continue
        best = max(e[2] for e in outs.values())
        to_remove += [(u, v) for v, e in outs.items() if e[2] < best - delta]
    for u, v in to_remove:
        g.remove_edge(u, v)
        g.remove_edge(v ^ 1, u ^ 1)        # same edge on the other strand
    return len(to_remove)


def transitive_reduction(g, fuzz=10):
    # A->C is removed if A->B->C adds the same number of bases (within fuzz).
    # We first find all such edges and remove them at the end.
    to_remove = set()
    for u in g.nodes():
        outs = g.out[u]
        if len(outs) < 2:
            continue
        for v in outs:
            ext_uv = g.extension(u, v)
            for w in g.out[v]:
                if w != v and w in outs:
                    if abs(ext_uv + g.extension(v, w) - g.extension(u, w)) <= fuzz:
                        to_remove.add((u, w))
    for u, w in to_remove:
        g.remove_edge(u, w)
        g.remove_edge(w ^ 1, u ^ 1)        # same edge on the other strand
    return len(to_remove) // 2 if to_remove else 0


def remove_tips(g, max_tip=4):
    # A tip is a short chain (max_tip reads or less) with no start that joins a longer path.
    removed = 0
    for start in list(g.nodes()):
        if not g.alive[start >> 1] or g.inc[start] or len(g.out[start]) != 1:
            continue
        path, cur = [start], start
        while len(path) <= max_tip:
            nxt = next(iter(g.out[cur]))
            if len(g.inc[nxt]) > 1:            # it joins another path
                # only a tip if the other path is longer (it continues backwards)
                if any(p != cur and g.inc[p] for p in g.inc[nxt]):
                    for node in path:
                        g.remove_read(node >> 1)
                    removed += len(path)
                break
            if len(g.out[nxt]) != 1:
                break
            path.append(nxt)
            cur = nxt
    return removed


def pop_bubbles(g, max_steps=6):
    # Two branches from the same node that meet again: remove the weaker branch.
    popped = 0
    for u in list(g.nodes()):
        if not g.alive[u >> 1] or len(g.out[u]) < 2:
            continue
        ends = {}                              # meeting node -> (weight, nodes inside, first node)
        for v in list(g.out[u]):
            if v not in g.out[u]:              # already removed
                continue
            weight, inside, cur = g.weight(u, v), [], v
            while len(inside) < max_steps and len(g.inc[cur]) == 1 and len(g.out[cur]) == 1:
                inside.append(cur)
                nxt = next(iter(g.out[cur]))
                weight += g.weight(cur, nxt)
                cur = nxt
            if cur in ends:                    # two branches meet here: a bubble
                w2, inside2, v2 = ends[cur]
                if (weight, len(inside)) < (w2, len(inside2)):
                    loser, loser_first, keep = inside, v, (w2, inside2, v2)
                else:
                    loser, loser_first, keep = inside2, v2, (weight, inside, v)
                if loser:
                    for node in loser:
                        g.remove_read(node >> 1)
                else:                          # the weaker branch is just one direct edge
                    g.remove_edge(u, loser_first)
                    g.remove_edge(loser_first ^ 1, u ^ 1)
                ends[cur] = keep
                popped += 1
            else:
                ends[cur] = (weight, inside, v)
    return popped


def simplify(g, fuzz=10, max_tip=4, weak_delta=0.03):
    stats = {"edges_before": g.n_edges()}
    stats["transitive_edges_removed"] = transitive_reduction(g, fuzz)
    stats["weak_edges_removed"] = remove_weak_edges(g, weak_delta)
    stats["tip_nodes_removed"] = remove_tips(g, max_tip)
    stats["bubbles_popped"] = pop_bubbles(g)
    stats["transitive_edges_removed"] += transitive_reduction(g, fuzz)
    stats["edges_after"] = g.n_edges()
    nodes = list(g.nodes())
    stats["reads_in_graph"] = len(nodes) // 2
    stats["linear_nodes"] = sum(len(g.inc[u]) == 1 and len(g.out[u]) == 1 for u in nodes)
    stats["branching_nodes"] = sum(len(g.inc[u]) > 1 or len(g.out[u]) > 1 for u in nodes)
    stats["dead_ends"] = sum(len(g.out[u]) == 0 for u in nodes)
    return stats