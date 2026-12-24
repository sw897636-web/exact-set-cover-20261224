# Exact Set Cover Benchmark (Python)

[![make.fun bounty](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/sw897636-web/exact-set-cover-20261224/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/sw897636-web/exact-set-cover-20261224/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the [make.fun](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
exact set cover bounty: `main.py` reads the batch in `/input`, and for each
instance writes the exact minimum number of subsets covering the universe
(or `-1`) to `/output`.

Method: rarest-first element renumbering, dominated-subset removal, integer
dual-weight and packing lower bounds, greedy plus beam-search upper bounds,
then an increasing-`k` partition branch-and-bound decision search with
top-`k` gain, packing, dual-weight and low-gain exclusion pruning.
Python 3.13 standard library only.
