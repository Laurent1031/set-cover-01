# set-cover-01

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=set-cover-01)
[![make.fun rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Laurent1031/set-cover-01/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=set-cover-01)
[![make.fun reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/Laurent1031/set-cover-01/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=set-cover-01)

Entry for the make.fun "Exact Set Cover Benchmark (Python)" bounty: `main.py` reads the batch in `/input/<id>.in` (or `$MAKEFUN_INPUT_DIR`) and writes the exact minimum cover size per instance to `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`).

Method: bitmask subsets, duplicate/domination removal, elements renumbered by ascending degree, greedy upper bound, then DFS descending from that bound with subset-size and packing lower bounds (cheap greedy packing per node, precomputed maximal packings in tight nodes), branching on the uncovered element contained in the fewest subsets, memoising failed uncovered masks.
