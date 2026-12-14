# vertex-cover-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/vivekanope123/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/vivekanope123/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 undirected graphs of up to 40 vertices, in pure Python 3.13 stdlib, tuned for least CPU: component split with Koenig matching for bipartite parts, and a bitmask Tomita maximum-clique search on the complement graph for the rest — colour-cutoff branching on dense components, degree-remapped full colour sort on sparse ones.

## Run it

```sh
python3.13 main.py   # reads /input/<id>.in, writes /output/<id>.out
```

Input: line 1 is `T`; each graph is a line `N M` followed by `M` lines `u v`. Output: one integer per graph, the size of a minimum vertex cover. Under the kit's local process driver the input/output directories come from `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`.

## How it works

- **One C-speed parse** — the whole input goes through `map(int, data.split())`; adjacency is one Python-int bitmask per vertex, so repeated edges in either orientation collapse for free.
- **Component split + Koenig** — components are found by bitmask flood fill and two-coloured on the way. A bipartite component (trees, forests, grids, even cycles, complete bipartite graphs) is answered by a maximum matching via Kuhn augmenting paths from the smaller colour class, never touching the exponential search. Disjoint unions are solved part by part.
- **Complement clique search** — a minimum vertex cover is the complement of a maximum independent set, i.e. a maximum clique in the complement graph. Non-bipartite components run a Tomita-style branch and bound over bitmasks with a greedy-colouring bound and a multi-seed greedy independent set as the starting lower bound.
- **Density-chosen colouring regime** — sparse components are remapped so low-degree vertices get low indices, making the bitmask colour sort extract far better colour classes, and use the full colour sort. Denser components keep their input indices and use a colour-cutoff search that extracts only as many colour classes as the bound can prune, then branches on the survivors with a candidate-count bound.
- **`os._exit(0)` after writing** — no interpreter shutdown work charged to the clock.

## Local check

All 3 kit examples (brief, edge cases, practice) match the reference outputs exactly. Verified exact against a brute-force oracle on 2,560 random small graphs (including duplicated/reversed edge lines), against an independent subset maximum-independent-set check on 64 graphs of 17–22 vertices, and on structured cases with known answers (complete graphs, cycles, stars, paths, complete bipartite graphs, empty graphs). Practice test runs in ~50 ms wall including Python start on this machine (~17 ms of that is interpreter start).

---

<sub>Entered on [make.fun](https://make.fun/?ref=9mfqd80q&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
