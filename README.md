# Minimum Vertex Cover — Fast Exact Graph Kernel (make.fun entry)

Python 3.13, standard library only. Reads a batch of undirected graphs from
`/input/<id>.in` and writes one integer per graph — the size of a minimum
vertex cover — to `/output/<id>.out`.

## Algorithm

- parse `N M` + edge lines into per-vertex adjacency bitmasks (duplicate and
  reversed edge lines collapse automatically),
- solve each connected component independently,
- iterated leaf/isolated reduction (a leaf's neighbour joins the cover),
- degree-2 folding (a vertex whose two neighbours are non-adjacent folds into
  a single vertex, +1 to the cover),
- bipartite components: exact answer by König's theorem via Kuhn max-matching,
- dense components: maximum independent set on the complement with a
  clique-cover bound,
- everything else: branch & bound on the max-degree vertex (take it, or take
  all its neighbours), pruned by a greedy clique-cover lower bound seeded with
  the branch vertex and a greedy initial upper bound.

Verified against 1,900+ exhaustive brute-force comparisons on random graphs.

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/agay12/vertex-cover-kernel/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/agay12/vertex-cover-kernel/reward.svg)

[Bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · MIT licensed.
