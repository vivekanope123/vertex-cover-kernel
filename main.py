"""Minimum Vertex Cover: Fast Exact Graph Kernel.

Reads a batch of undirected graphs from /input/<id>.in (or
$MAKEFUN_INPUT_DIR under the kit's local process driver) and writes the
exact minimum vertex cover size of each graph, one integer per line, to
/output/<id>.out (or $MAKEFUN_OUTPUT_DIR).

Method, tuned for CPU time (the rank key) on graphs of at most 40
vertices:

- One C-speed parse: the whole input goes through map(int, data.split()).
  Adjacency is one Python-int bitmask per vertex, so repeated edges and
  either orientation collapse for free.
- The graph is split into connected components by bitmask flood fill,
  two-colouring each component as it is found.  A bipartite component is
  answered exactly by Koenig's theorem: a maximum matching (Kuhn
  augmenting paths from the smaller colour class) has the size of a
  minimum vertex cover.  Trees, forests, grids, even cycles and every
  other bipartite component never reach the exponential search.
- A non-bipartite component is solved as a maximum clique problem on
  the complement graph (a minimum vertex cover is the complement of a
  maximum independent set), with a Tomita-style branch and bound over
  bitmasks: greedy colouring of the candidate set gives the bound, and
  branching removes one vertex at a time.  A multi-seed greedy
  independent set (degree order, both directions) supplies the starting
  lower bound.
- Two colouring regimes, chosen by density.  Sparse components are
  first remapped so low-degree vertices get low indices, which makes
  the bitmask colour sort extract far better colour classes; they use
  the full colour sort.  Denser components keep their input indices
  (no remap) and use a colour-cutoff search: only as many colour
  classes are extracted as the bound can prune, the remaining vertices
  are branched on directly with a candidate-count bound.
- The answer file is written and the interpreter exits via os._exit,
  skipping shutdown work the clock would otherwise charge for.
"""
import os

BIT = [1 << i for i in range(40)]


def expand_cut(C, Cnot, depth, P, b):
    """Colour-cutoff maximum-clique search on the complement graph.

    C[v] is v's neighbourhood in the complement graph, Cnot[v] its
    negation (including v itself).  P is the candidate bitmask, depth
    the clique size so far, b the best clique size found anywhere.
    Only b - depth colour classes are extracted: every vertex left in
    R would receive a colour above b - depth in a full colouring, so
    no colour bound could prune it at this node anyway.
    """
    limit = b - depth
    R = P
    k = 0
    while R and k < limit:
        k += 1
        Q = R
        while Q:
            lsb = Q & -Q
            v = lsb.bit_length() - 1
            R ^= lsb
            Q &= Cnot[v]
    # Branch on the surviving vertices, highest index first, peeling
    # them off R by bit_length so no vertex list is allocated.
    while R:
        v = R.bit_length() - 1
        lsb = BIT[v]
        R ^= lsb
        NP = P & C[v]
        if depth + 1 + NP.bit_count() > b:
            if NP:
                b = expand_cut(C, Cnot, depth + 1, NP, b)
            elif depth + 1 > b:
                b = depth + 1
        P &= ~lsb
        if depth + P.bit_count() <= b:
            break
    return b


def expand_full(C, Cnot, depth, P, b):
    """Full colour-sort maximum-clique search (Tomita MCS, bitmask form).

    The candidate set is greedily coloured class by class; vertices are
    branched on in decreasing colour order and a vertex whose colour
    cannot beat the incumbent prunes itself and everything after it.
    """
    order = []
    k = 0
    P0 = P
    while P0:
        k += 1
        Q = P0
        kk = k << 6
        while Q:
            lsb = Q & -Q
            v = lsb.bit_length() - 1
            order.append(kk | v)
            P0 ^= lsb
            Q &= Cnot[v]
    for i in range(len(order) - 1, -1, -1):
        e = order[i]
        if depth + (e >> 6) <= b:
            return b
        v = e & 63
        NP = P & C[v]
        if NP:
            b = expand_full(C, Cnot, depth + 1, NP, b)
        elif depth + 1 > b:
            b = depth + 1
        P &= ~BIT[v]
    return b


def matching_size(adj, left):
    """Maximum matching size from the colour class `left` (Kuhn)."""
    match_to = {}

    def aug(v, seen):
        nb = adj[v]
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if u in seen:
                continue
            seen.add(u)
            if u not in match_to or aug(match_to[u], seen):
                match_to[u] = v
                return True
        return False

    m = 0
    Q = left
    while Q:
        lsb = Q & -Q
        if aug(lsb.bit_length() - 1, set()):
            m += 1
        Q ^= lsb
    return m


def solve(adj, n, edges):
    """Exact minimum vertex cover size of one graph.

    adj[v] is v's neighbour bitmask; edges is a list of packed edge
    endpoints (u << 6 | v) for sparse graphs, else None.
    """
    full = (1 << n) - 1
    deg = None
    order = None
    C = None
    Cnot = None
    total = 0
    unseen = full
    while unseen:
        seed = unseen & -unseen
        unseen ^= seed
        colorA = seed
        colorB = 0
        bip = True
        sideA = True
        frontier = seed
        comp = seed
        while frontier:
            nb = 0
            Q = frontier
            while Q:
                lsb = Q & -Q
                nb |= adj[lsb.bit_length() - 1]
                Q ^= lsb
            if sideA:
                if nb & colorA:
                    bip = False
                new = nb & unseen
                colorB |= new
            else:
                if nb & colorB:
                    bip = False
                new = nb & unseen
                colorA |= new
            comp |= new
            unseen &= ~new
            frontier = new
            sideA = not sideA
        if bip:
            if colorA.bit_count() > colorB.bit_count():
                colorA = colorB
            total += matching_size(adj, colorA)
            continue
        if deg is None:
            deg = [a.bit_count() for a in adj]
            order = sorted(range(n), key=deg.__getitem__)
        sz = comp.bit_count()
        degsum = 0
        Q = comp
        while Q:
            lsb = Q & -Q
            degsum += deg[lsb.bit_length() - 1]
            Q ^= lsb
        if edges is not None and degsum <= 15 * sz // 2:
            # Sparse: remap low-degree vertices to low indices, then run
            # the full colour sort on the remapped complement graph.
            verts = []
            Q = comp
            while Q:
                lsb = Q & -Q
                verts.append(lsb.bit_length() - 1)
                Q ^= lsb
            if comp == full:
                verts.sort(key=deg.__getitem__)
            else:
                verts.sort(key=lambda v: (adj[v] & comp).bit_count())
            pos = [-1] * n
            for i, v in enumerate(verts):
                pos[v] = i
            k = len(verts)
            fsub = (1 << k) - 1
            Csub = [fsub ^ BIT[i] for i in range(k)]
            for e in edges:
                pu = pos[e >> 6]
                if pu >= 0:
                    pv = pos[e & 63]
                    if pv >= 0:
                        Csub[pu] &= ~BIT[pv]
                        Csub[pv] &= ~BIT[pu]
            best = 0
            for o in (range(k), range(k - 1, -1, -1)):
                cand = fsub
                cnt = 0
                for i in o:
                    if (cand >> i) & 1:
                        cnt += 1
                        cand &= Csub[i]
                if cnt > best:
                    best = cnt
            Cnot = [~(Csub[i] | BIT[i]) for i in range(k)]
            total += sz - expand_full(Csub, Cnot, 0, fsub, best)
        else:
            # Dense: no remap, colour-cutoff search on the complement.
            if C is None:
                C = [full & ~adj[v] & ~BIT[v] for v in range(n)]
                Cnot = [~(C[v] | BIT[v]) for v in range(n)]
            best = 0
            for o in (order, order[::-1]):
                blocked = 0
                cnt = 0
                for v in o:
                    bit = BIT[v]
                    if comp & bit and not blocked & bit:
                        cnt += 1
                        blocked |= adj[v] | bit
                if cnt > best:
                    best = cnt
            total += sz - expand_cut(C, Cnot, 0, comp, best)
    return total


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    answers = []
    bit = BIT
    p = 1
    for _ in range(nums[0]):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        edges = [] if 2 * m <= 16 * n else None
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
            if edges is not None:
                edges.append((u << 6) | v)
        answers.append(str(solve(adj, n, edges)))
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(outdir, out_name), "w") as f:
        f.write("\n".join(answers))
        f.write("\n")
    os._exit(0)


main()
