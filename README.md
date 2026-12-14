[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tranquilnaturevista-code/minimum-vertex-cover-fast-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/tranquilnaturevista-code/minimum-vertex-cover-fast-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover — Fast Exact Graph Kernel

Entry for the make.fun bounty
["Minimum Vertex Cover: Fast Exact Graph Kernel"](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
($2, closes 2026-12-18 01:00 UTC).

`main.py` (Python 3.13, standard library only) reads the batch file
`/input/<id>.in` — first integer `T` (1–64), then per graph `N M`
(`N` ≤ 40) followed by `M` edge lines `u v`, edges possibly repeated
in either order — and writes one line per graph to
`/output/<id>.out`: the exact size of a minimum vertex cover.
Least CPU time wins among entries that pass every hidden test.

## Approach

A minimum vertex cover is the complement of a maximum independent
set, so the solver computes α(G) per graph and answers `N − α(G)`,
with all adjacency kept in Python int bitmasks:

- **Kernel:** isolated and leaf vertices are taken into the
  independent set (a leaf lies in some maximum independent set),
  deleting the leaf and its neighbour, until the minimum degree is
  at least 2. This dissolves trees and forests completely.
- **Components:** the remainder is split into connected components
  by bitset frontier expansion and solved independently (disjoint
  unions of cycles/cliques stay trivial); a simple-cycle component
  contributes ⌊k/2⌋, and a complete graph answers `N − 1` directly.
- **Bipartite components** (two-coloured during the same frontier
  expansion) are solved by König's theorem: cover = maximum
  matching, found by a greedy matching plus Kuhn augmenting paths.
- **General components:** Tomita-style branch and bound for a
  maximum clique in the complement graph, with greedy colouring of
  the complement as the upper bound, a greedy independent set as the
  initial lower bound, and vertices renumbered by ascending degree
  when the component is sparse enough for the ordering to pay for
  the remapping.

Parsing is C-level (`bytes.split()` + `map(int, ...)`), with edge
endpoints consumed by strided zip slices.

All three public examples pass (brief sample, 64 edge cases, and
the 38-graph random-regular practice batch, ~35 ms locally for the
practice batch in-process); the solver also matches brute force on
thousands of randomized small graphs, including duplicated and
reversed edges.

## Run

```sh
python3 -P -s main.py
cat /output/*.out
```

## License

MIT — see [LICENSE](LICENSE).
