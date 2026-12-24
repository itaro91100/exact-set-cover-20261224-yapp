# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/itaro91100/exact-set-cover-20261224-yapp/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/itaro91100/exact-set-cover-20261224-yapp/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty "Exact Set Cover Benchmark (Python)":
find the exact minimum number of subsets covering the universe for
every instance in a batch (U up to 40, M up to 64, T up to 64), or
-1 when some element is in no subset, as fast as possible.

## Method

Subsets are Python int bitmasks. Per instance: drop empty/duplicate
and dominated (non-maximal) subsets, take essential sets (an element
covered by exactly one subset), then bound the remainder above by
greedy covers (including deterministic randomised restarts) and
below by dual-feasible element weights (each subset's weights sum
to at most 1, raised until tight) plus a packing bound (uncovered
elements pairwise sharing no subset each need a distinct subset).
When the bounds meet, that is the answer. Otherwise a branch-and-
bound search branches on the uncovered element of smallest degree,
trying each maximal subset holding it, pruning with both lower
bounds and memoising visited uncovered sets. Input is read from
`MAKEFUN_INPUT_DIR` (fallback `/input`) and the answer written to
`MAKEFUN_OUTPUT_DIR` (fallback `/output`) with mode 0644.

## Licence

MIT — see `LICENSE`.
