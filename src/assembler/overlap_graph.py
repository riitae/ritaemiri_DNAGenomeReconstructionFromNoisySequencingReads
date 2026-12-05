# The overlap graph.
#
# Each read has two nodes: the read itself and its reverse complement.
#   node = 2 * read + orientation   (0 = forward, 1 = reverse)
#   the other strand of a node = node ^ 1
# An edge u -> v means: the end of u overlaps the start of v.
# Every overlap gives two edges, one for each strand:
#   u -> v  and  (other strand of v) -> (other strand of u)
#
# Edge data = (overlap on v, overlap length, identity)
# Edge weight (quality) = overlap length * identity

from .seq_utils import reverse_complement


class OverlapGraph:
    def __init__(self, reads):
        self.reads = reads
        self.lengths = [len(r) for r in reads]
        n_nodes = 2 * len(reads)
        self.out = [dict() for _ in range(n_nodes)]   # outgoing edges: u -> {v: edge data}
        self.inc = [set() for _ in range(n_nodes)]    # incoming edges: v -> {u}
        self.alive = [True] * len(reads)              # False = read was removed
        self.repeat = [False] * len(reads)            # True = read looks like a repeat

    def node_len(self, u):
        return self.lengths[u >> 1]

    def node_seq(self, u):
        s = self.reads[u >> 1].seq
        return reverse_complement(s) if u & 1 else s

    def add_edge(self, u, v, ovl_target, length, identity):
        old = self.out[u].get(v)
        if old is None or length * identity > old[1] * old[2]:   # keep the better edge
            self.out[u][v] = (ovl_target, length, identity)
            self.inc[v].add(u)

    def remove_edge(self, u, v):
        if v in self.out[u]:
            del self.out[u][v]
            self.inc[v].discard(u)

    def remove_read(self, r):
        for u in (2 * r, 2 * r + 1):
            for v in list(self.out[u]):
                self.remove_edge(u, v)
            for w in list(self.inc[u]):
                self.remove_edge(w, u)
        self.alive[r] = False

    def extension(self, u, v):
        # How many new bases we add when we go from u to v.
        return self.node_len(v) - self.out[u][v][0]

    def weight(self, u, v):
        _, length, identity = self.out[u][v]
        return length * identity

    def nodes(self):
        for r, a in enumerate(self.alive):
            if a:
                yield 2 * r
                yield 2 * r + 1

    def n_edges(self):
        return sum(len(self.out[u]) for u in self.nodes())


def mark_repeat_reads(g, overlaps, factor):
    # A read inside a repeat overlaps reads from every copy of the repeat,
    # so it has many more overlaps than normal. We mark reads with more than
    # factor * median overlaps. The assembly will stop at them.
    if factor <= 0:
        return 0
    degree = [0] * len(g.reads)
    for o in overlaps:
        degree[o.i] += 1
        degree[o.j] += 1
    median = sorted(degree)[len(degree) // 2]
    for r, d in enumerate(degree):
        g.repeat[r] = d > factor * median
    return sum(g.repeat)


def build_graph(reads, overlaps, repeat_factor=0):
    # Reads that are fully inside another read add nothing new to the path,
    # so they are not put in the graph (they are used later for the consensus).
    contained = set()
    for o in overlaps:
        if o.kind == "i_in_j":
            contained.add(o.i)
        elif o.kind == "j_in_i":
            contained.add(o.j)

    g = OverlapGraph(reads)
    for r in contained:
        g.alive[r] = False
    for o in overlaps:
        if o.kind not in ("i->j", "j->i") or o.i in contained or o.j in contained:
            continue
        I = 2 * o.i                     # read i, forward
        J = 2 * o.j + o.strand          # read j, in the strand used by the alignment
        n_i, n_j = g.lengths[o.i], g.lengths[o.j]
        if o.kind == "i->j":            # end of i = start of j
            g.add_edge(I, J, o.b_end, o.length, o.identity)
            g.add_edge(J ^ 1, I ^ 1, n_i - o.a_start, o.length, o.identity)
        else:                           # end of j = start of i
            g.add_edge(J, I, o.a_end, o.length, o.identity)
            g.add_edge(I ^ 1, J ^ 1, n_j - o.b_start, o.length, o.identity)

    n_repeat = mark_repeat_reads(g, overlaps, repeat_factor)
    stats = {"graph_reads": sum(g.alive), "contained_reads": len(contained),
             "graph_edges": g.n_edges(), "repeat_reads": n_repeat}
    return g, stats