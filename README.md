# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lkk667/min-vertex-cover-01/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/lkk667/min-vertex-cover-01/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An entry for the [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
competition "Minimum Vertex Cover: Fast Exact Graph Kernel": given a batch
of up to 64 undirected graphs of up to 40 vertices, print the exact size of
a minimum vertex cover for each, as fast as possible.

## How it works

`main.py` (Python standard library only) reads the batch from
`/input/<id>.in` and writes one integer per line to `/output/<id>.out`.
Adjacency is kept as integer bitmasks. Each graph is split into connected
components, and each component is solved by whichever exact method suits
its shape:

- bipartite components by a maximum matching (Koenig's theorem);
- sparse components with a low-degree vertex by a maximum independent set
  branch-and-bound that takes degree-at-most-one vertices for free and
  branches on a maximum-degree vertex;
- denser components as a maximum clique problem on the complement graph,
  with a bitset branch-and-bound bounded by a greedy coloring.

A component's cover size is its vertex count minus its maximum independent
set size. Repeated edges and isolated vertices are handled naturally by
the bitmask representation.
