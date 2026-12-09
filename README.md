# 0/1 Knapsack Blitz — exact, picks the cheapest method per case

[![bounty](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/indrazif/makefun-knap-pip9/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/indrazif/makefun-knap-pip9/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Bounty: https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313

Entry: `main.py` (Python 3.13, standard library only). For every case it writes the
largest total value of items, each taken at most once, with total weight at most W.

## How it works

1. Drop items heavier than W and items worth 0. If the rest all fit, answer their sum.
2. When W is small next to n, keep only the best `W // w` items of each weight `w`.
3. Reduce with the LP (Dantzig) bound against the greedy solution: items that every
   optimal set must hold are fixed in, items no optimal set can hold are dropped.
   Random cases usually shrink to a handful of items.
4. Solve what is left with the cheapest exact method by cost estimate:
   DP over capacities (n·W, windowed, one C-level `map` per item), DP over values
   (n·total value, least weight per value), or meet in the middle (Pareto-pruned
   half sums, two pointers).

## Tested

- 23,500 random cases against independent exact checkers (every subset, a Pareto
  list, textbook DP loops over capacities and values, branch and bound), including
  N = 0, W = 0, all items too heavy, exact fits, zero values, equal items, greedy
  traps, W = 10^18 and strongly correlated items.
- Each method (capacity DP, value DP, meet in the middle) also checked on its own.
- Batches shaped like every hidden test listed in the brief ran in 0.01–0.08 s of
  CPU each beyond Python's start.

## Run

```
python3 main.py            # reads /input/<id>.in, writes /output/<id>.out
INDIR=./in OUTDIR=./out python3 main.py   # local folders
```

License: MIT.
