# Inverse geometry and simultaneous approximation

The central question is whether a **constructive** approximation of the actual array $H_X(f)_{ij}=f(X+i+j)$ can contradict full column rank on arbitrarily large windows. The verified [targets](../lean/ATG/Targets.lean) explain which terminal bit settles which orbit question. This directory gives paper proofs, finite certificates and obstructions. The unbounded construction remains open.

## Which bound to test

Write $N=X/32$ on dyadic windows, $H=Z+G+E$, $r=\operatorname{rank}Z$, $\eta=\|E\|_F$, $2^b Z$ integral and $G$ divisible by $2^q$. A passing upper bound in any row yields a rank defect. There is no real size bound on $G$.

| Parameter regime | Sufficient accuracy | Source |
|---|---:|---|
| Integral, $q\ge1$ | $\eta^2<N-r$ | [Lean grid theorem](../lean/ATG/IntegralError.lean) |
| $C$ clears every minor of $Z$, $q\ge1$ | $\eta^2<\max(d-\log_2 C,d C^{-2/d})$, $d=N-r$ | [Trace inequality](mixed-volume.md#2-a-trace-bound-for-modest-denominators) |
| $r\le N/16$, $b\le q$, $q\ge1$ | $\eta\le N^{3/7}/4$ | [Lean determinant theorem](../research/volume.md) |
| Same, $16\mid N$ | $\eta\le5N^{3/7}/8$ | [Truncated determinant](mixed-volume.md#3-a-truncated-determinant-at-one-finite-place) |
| $r\le N/16$, $b\le4\log_2 N+4\le q$ | $\eta\le4N^{7/16}/5$ | [Two kernel lattices](two-kernels.md) |

Use the [controls](volume-controls.md) before extrapolating these results. For general binary matrices the $3/7$ power at flexible precision and the [$7/16$ power at fixed logarithmic precision](fixed-grid-sharpness.md) are optimal. These examples leave room for stronger arguments exploiting the actual overlaps. A single-scale assignment satisfying all internal shortcut equations already permits error of order $\sqrt N$, even with both unit colours present at positive proportions. The [actual copied-column construction](../research/anchors.md) gives $O(N/(\log X)^{1/4})$ for high caps. Its asymptotic estimate also holds on an actual full-rank stay table at $L=\lfloor X^{3/2}\rfloor$ under the cited synchronization input.

## Attempts to construct the upper bound

* [Direct first-hit estimates](hankel-upper.md), [adaptive tests](adaptive-upper.md) and [masked terminals](masked-upper.md) separate the actual unknown labels from positivity and growth constraints.
* [Cyclic trit resolvent](cyclic-resolvent.md) approximates the actual labels with a strong real bound. A joint kernel denominator can become a full-rank denominator cost after taking shifts.
* [Common quotients](common-quotients.md), [filter review](moving-review.md) and [pressure tests](pressure-tests.md) give arithmetic and planted controls.
* [Height geometry](height.md), [trace rank](trace-rank.md) and [dual divisibility](dual-divisibility.md) examine the earlier inverse-tree routes. [Source inventory](sources.md) records their literature checks.

## Reproduction

Run from the repository root with Python 3.10 or later.

```text
python -B inverse/check.py --check
python -B inverse/resolvent.py --check
python -B inverse/volume.py --check
python -B inverse/fixed_grid.py --check
```

The checks use exact arithmetic. Large tensor cases use identities for factors and dimensions. The [structured reports](handoffs/) separate each statement, its assumptions, failures and what remains open.
