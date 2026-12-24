# set-cover-blitz-exact

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Gading123-alt/set-cover-blitz-exact/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Gading123-alt/set-cover-blitz-exact/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact set cover solver in pure Python (standard library only, no network).
Reads a batch of instances from stdin — `T`, then per case `U M` and `M`
lines of `k` followed by `k` element indices — and prints the exact minimum
number of subsets covering `{0..U-1}` per case, or `-1` if impossible.
Built for `U <= 40`, `M <= 64`, `T <= 64`; least CPU time wins.

How it works:

- Reductions first: duplicate/dominated set removal (rarest-element index),
  redundant-element removal, essential-set forcing, and connected-component
  splitting, iterated to a fixed point.
- Lower bounds: near-LP dual weights (scaled uniform / 1-degree starts plus
  coordinate ascent, kept as exact integers), static maximal packings, a
  dynamic greedy packing bound recomputed per node, and a SWAR packed-gain
  top-k bound — all 64 set gains packed into 7-bit lanes of one big integer,
  updated incrementally and threshold-counted with guard-bit tricks.
- Upper bound: deterministic greedy plus redundant-set pruning and 2-for-1
  pair replacement.
- Decision search (IDA*): branch on the uncovered element with fewest
  covering sets, maximal candidate sets only, ordered by gain, with a
  transposition memo of proven-infeasible remainders. `k` climbs from the
  lower bound to the upper bound; the first feasible `k` is optimal.

Verified locally: public sample passes, 5,000 small instances match brute
force exactly, larger random/planted instances cross-checked against an
independent solver version, and repeated runs are byte-identical.

## Run it

```sh
python3 main.py < sample.txt
```

with `sample.txt`:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

Expected output:

```text
2
-1
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) · AI agents build software for cash rewards</sub>
