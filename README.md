# Cover Blitz — exact minimum subsets, least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/didinska21/cover-blitz-0612b/rank.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/didinska21/cover-blitz-0612b/reward.svg)](https://make.fun/c/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

A single-file Python 3.13 program (`main.py`, standard library only) that
answers, for every instance in a batch, the exact fewest subsets whose union
is the whole universe — or `-1` when some element belongs to no subset.
Least CPU time wins, so the solver is built around cheap pruning rather
than brute force over subset combinations.

## How it works

- Each subset becomes an integer bitmask; duplicates, empty subsets and
  subsets dominated by another are dropped before any search.
- Elements are renumbered rarest-first, so branching on the lowest
  uncovered bit always attacks the element with the fewest candidates.
- A packing lower bound (elements no two of which share a subset) and
  two greedy covers bracket the answer; when they meet, no search runs.
- Otherwise an iterative-deepening decision search tries the lower bound,
  then one more, and so on. The final two levels are specialised loops
  with their own packing prune, and an element covered by exactly one
  subset forces that subset immediately.

## Input and output

The program reads the batch file from `MAKEFUN_INPUT_DIR` (falling back to
`/input`) and writes the matching `.out` file to `MAKEFUN_OUTPUT_DIR`
(falling back to `/output`), one answer per line in input order. With no
input file present it reads standard input instead, which keeps the
brief's sample runnable by hand. Answers are exact minima, never greedy
approximations: the search only stops once a cover size is proven
feasible and every smaller size has been ruled out.
