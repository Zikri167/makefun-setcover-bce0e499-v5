# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Zikri167/makefun-setcover-bce0e499-v5/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Zikri167/makefun-setcover-bce0e499-v5/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover for batches of instances, in pure Python 3
(standard library only), tuned for least CPU time. Entry for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

## Method

- Subsets are bitmasks; empty, duplicate and dominated subsets are
  dropped. An element in no subset means the answer is -1.
- Elements are relabelled by ascending degree (ties by largest
  containing subset), so the branch element is the lowest set bit.
- A root lower bound combines the largest-subset size prefix, a greedy
  packing of pairwise-incompatible elements, and fractional weights
  `1 / (largest subset holding the element)`.
- A decision search then asks "is there a cover with k subsets?" for
  k = lower bound, lower bound + 1, and so on, branching on the lowest
  uncovered element, trying its subsets largest-gain first, dropping
  dominated branches, and forbidding earlier candidates in later
  branches so each cover is counted once.
- Current subset gains live in a packed byte-per-subset integer; a
  SWAR top-k gain bound prunes every node without unpacking the gains.

The answer is always the exact optimum; nothing is approximated.

## Running

The grader runs `python3 -P -s main.py` with no arguments: the program
reads the single file in `/input/` (`<id>.in`) and writes the answers,
one per line, to `/output/<id>.out`. If `/input/` does not exist it
falls back to standard input and standard output, so locally:

```sh
python3 main.py < sample.txt
```

Input: first line T, then per instance a line `U M` followed by M lines
`k e1 ... ek`. Output: T lines, the minimum number of subsets covering
all elements, or -1 when some element is in no subset.
