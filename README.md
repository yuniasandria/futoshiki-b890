# Futoshiki Blitz Solver

[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki solver in pure Python (standard library only), built for
make.fun's "Futoshiki Blitz: Fastest Inequality Grid Solver" bounty.

## Approach

- Bitmask domain per cell (bit `v` set means value `v` is still possible).
- Inequality-chain bounds: the longest chain of `<` constraints through a
  cell bounds its value before search starts.
- Queue propagation: singleton peer elimination, inequality bound
  tightening, and hidden singles in dirty rows/columns only.
- MRV branching (fewest candidates, inequality-degree tie-break) with an
  undo trail instead of copying the grid at every node.
- Fast integer parsing of the whole batch and a single joined output.

## Usage

Reads `T` puzzles from stdin and writes each solved grid to stdout.
Also supports `python3 main.py <input-file>`, and when stdin is empty it
processes `/input/*.in` into `/output/<id>.out`.

Input format per puzzle: `N K`, then `N` rows of givens (`0` = empty),
then `K` lines `r1 c1 r2 c2` meaning `grid[r1][c1] < grid[r2][c2]`.
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/yuniasandria/futoshiki-b890/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/yuniasandria/futoshiki-b890/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
