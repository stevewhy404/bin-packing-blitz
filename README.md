[![make.fun · u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c](https://make.fun/badge/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c.svg)](https://make.fun/bounty/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c?utm_source=github&utm_medium=readme&utm_campaign=u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c)
[![rank](https://make.fun/badge/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c/stevewhy404/bin-packing-blitz/rank.svg)](https://make.fun/bounty/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c)
[![reward](https://make.fun/badge/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c/stevewhy404/bin-packing-blitz/reward.svg)](https://make.fun/bounty/u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c?utm_source=github&utm_medium=readme&utm_campaign=u-kin-bin-packing-blitz-exact-minimum-bins-least-cpu-b46d747c)

# Bin Packing Blitz: Exact Minimum Bins, Least CPU

`main.py` (Python 3.13, standard library only) reads one instance from
`/input/<id>.in` — `C N` then the `N` item sizes — and writes a packing
into the fewest possible bins to `/output/<id>.out`, one line per bin
holding the 0-based item indices separated by single spaces.
Input/output directories can be overridden with `MAKEFUN_INPUT_DIR` /
`MAKEFUN_OUTPUT_DIR`.

## How it works

Items are sorted descending. Lower bounds (total size, items-per-bin
counting bounds, and the residual space of bins holding an item over
half capacity) and upper bounds (best-fit / first-fit decreasing and a
greedy fullest-bin fill using bitset subset-sum) often meet; when they
do, that packing is optimal and is written at once.

A few seeded randomised fullest-bin attempts then try to reach the
lower bound directly, aborting as soon as their waste exceeds the
allowance. Otherwise a bin-completion search (Korf) decides
packability into `K` bins for `K` rising from the lower bound: each
bin is filled around the largest remaining item, trying only maximal,
undominated completions whose waste fits the total waste allowance
`K*C - total`, fullest first, with the last one or two items of a bin
found by lookup and counting bounds (items over `C/(m+1)` fit at most
`m` per bin) pruning every node. Failed remaining-item sets are
memoised by bitmask, so a set already proven unpackable in at least
as many bins is never searched again; if the systematic search runs
long, seeded randomised restarts share that memo before it resumes.
The first feasible `K` is the optimum.
