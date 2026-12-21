# Inverse geometry and simultaneous approximation

The central question is whether a **constructive** approximation of the actual array $H_X(f)_{ij}=f(X+i+j)$ can contradict full column rank on arbitrarily large windows. The verified [targets](../lean/ATG/Targets.lean) explain which terminal bit settles which orbit question. This directory gives paper proofs, finite certificates and obstructions. The unbounded construction remains open.

For boundedness alone see [the penalized crossing test](critical-origin.md) and [the record bound](../research/record-cap.md). These use the actual rank-one approximation at a high cap and a vanishing relative error criterion.

[Small radicals in short windows](radical-windows.md) uses the truncated Vojta inequality to restrict which positive origins need to be tested. The growth constants in the paper argument are ineffective.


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

## Relative accuracy with free low-rank fits

The [relative volume criterion](relative-volume.md) uses a fixed component and the actual overlap equations. It permits $o(N)$ error at **any fixed rank**, with arbitrary multiples of $2^q$, $q\ge1$, $b=O(q)$ and any $L\ge3X$ on one unbounded sequence. The argument directly excludes fixed exceptional components. Full column rank alone would be insufficient.

At the copied-column norm $O(N/k^{1/4})$, $k=\log_2 X$, $b\le q$, $q\ge4\log_2 N+4$, a rank bound $O(k^a)$ on all large dyadic windows with $a<1/8$ suffices. The same adjacent synchronization estimate used for the copied columns increases the sufficient rank to $o(\sqrt{k})$. The [local recurrence argument](local-period.md) gives the first growing-rank result without that synchronization input. Both use [positive predecessor counts with a cap](prefix-cap.md), derived on paper from the interior of the public Lean predecessor proof. The gap to the current $N/16$ upper rank remains large.

## Adaptive blocks

With $r\le N/16$ contiguous groups and arbitrary real centres per row, even corrections allowed, [the variable-width threshold](block-scale.md) compares the squared relative error against $\sqrt{(1+\log(N/r))/k}$. The construction gives big-oh at high caps under synchronization. Little-oh on one unbounded sequence suffices under the fixed-label pair law W. A summable version avoids W. The proof also handles a controlled cost for changes in the representative itself outside a small set of offsets.

## Staying inside a finite cap

* [Power bound on heavy entries](record-upper.md) controls every contribution from large record origins together and gives a constant entropy cost for the short records. The remaining finite weighted sum requires strict parity prefixes.

* [One interval at a single trit depth](shell-return.md) gives a positive upper using finite return times in $[Y,3Y/2)$. It includes an exact formula for the limiting defect and an equivalent Shannon entropy test.

* [Periodic signs](periodic-trace.md) give a signed finite test with one binary conductor. Testing the last odd departure below a height cutoff allows the positive interval to grow arbitrarily slowly relative to the trit depth.

* [Finite trace comparison](finite-trace.md) bounds actual late mass by an average trace deficit plus $O(1/m)$ for any $m$ depths through $k$. Stopping at sparse marks gives summable excess above the limiting trace and an independent forward clock for a second finite test.

* [Harmonic integer trace](harmonic-trace.md) gives a single limiting scalar controlling the late mass from above. A lower bound on a sum over arbitrarily slowly growing positive representatives would prove boundedness. Its depth-by-depth version already fails at 13.

* [Exact exit dates](exit-clock.md) give a uniform $O(k^{-1/2})$ bound on the sum of date maxima by exit. At one fixed starting integer, five specified dates suffice for the matching lower bound if the start exits at large scales. Little-oh would give boundedness.

* [Minimum decomposition](minimum-tail.md) bounds actual late exits avoiding a growing initial segment by a power of that cutoff. Every fixed candidate origin left over has a positive first-arrival coefficient.
* [Overlapping clocks](overlap-tail.md) extend the high-minimum estimate to all cutoffs up to $X$ and give an actual light-exit mass bound $O(t^{0.041})$ at threshold $t$.

* [Binary upper masks](binary-mask.md) retain genuine first exits only. Their rank can grow arbitrarily slowly while the relative prefix error vanishes. The late term remains separate.
* [Variable-width layers](variable-layers.md) compare the actual stay bit with a sum of disjoint corrections at every cap. The [surviving-entry test](active-relative.md) permits ignoring all addresses that exit through $6k$ when fitting a free low-rank prediction.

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
python -B inverse/relative_volume.py --check
python -B inverse/block_scale.py --check
python -B inverse/binary_mask.py --check
python -B inverse/minimum_tail.py --check
python -B inverse/overlap_tail.py --check
python -B inverse/exit_clock.py --check
python -B inverse/harmonic_trace.py --check
python -B inverse/finite_trace.py --check
python -B inverse/periodic_trace.py --check
python -B inverse/shell_return.py --check
python -B inverse/record_upper.py --check
```

The checks use exact arithmetic. Large tensor cases use identities for factors and dimensions. The [structured reports](handoffs/) separate each statement, its assumptions, failures and what remains open.
