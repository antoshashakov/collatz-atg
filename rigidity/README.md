# Overlapping windows, short clocks and the deferred bit

Both official steps are open. The central issue is whether orbit identities can actually **construct** a simultaneous low-rank approximation of the overlapping matrix. The [repository leaderboard](../LEADERBOARD.md) covers the other approaches. This page compares the estimates and their directions in this directory.

## Boundedness and absolute late mass

[Separated even steps](sparse-winners.md) can pass the maximal-gain comparison with a uniform gap against all competitors. The result includes every prescribed word in the class on ordinary shells up to a stated fraction of the binary length. It leaves the arithmetic of one fixed start at later dates unresolved.

The [negative lifts](negative-lifts.md) use the signed dynamics to remove an interval longer than the input period. The [stationary argument for odd progressions](odd-ap.md) and [stronger one-octave estimate](../atg/odd-factor.md) supply comparisons to real finite exits. [Widening the inputs](lift-annulus.md) leaves an explicit finite annulus. The [moving progression comparison](adjacent-lifts.md) cancels actual signed pairs on each octave of the [shorter interval](../atg/critical-cut.md). Its two exit clocks differ by a prescribed amount, with identical odd counts. The remaining positive charge still needs an upper bound.

[The trit concentration test](spectral-test.md) rules out making the three Fourier penalties in the [finite upper](../atg/spectral-penalty.md) vanish simultaneously, even if split arbitrarily. A residual that also uses the mean penalty must have a sufficiently concentrated part.

The [fixed shortcut clock](shortcut-trace.md) allows a separate parity test at **one binary Fourier denominator**, moved arbitrarily far forward. Its [odd-clock companion](primitive-trace.md) gives a short-window bound at a displacement of 0.43 times the odd date. These are tests for a signed upper. A single escaping component would violate the desired cancellation.

The [alternating harmonic trace](alternating-trace.md) uses every positive lift of an odd source. An upper bound tending to zero for its normalized signed sum on even one sequence of growing short intervals would imply boundedness. The proof keeps all signs until it groups sources within each escaping component. The upper bound remains open.

[The first-exit atom estimate](exit-atoms.md) bounds the flow carried by individually small exit values with the actual Hankel multiplicities. A second compact rational distribution propagates between all larger caps with summable change in absolute mass, also after taking fractional powers. If one positive outcome keeps a fixed share, the [remaining comparison](exit-atoms.md#5-what-remains-after-small-atoms-have-been-removed) needs definite absorption or merging. These are paper bounds. The [late-test implication](../research/late.md) is the separate formal result.

The [guarded snapshot](guarded-snapshot.md) controls a prescribed clock for a target with no quick return, or a first hit of any target. The [guarded exit-clock estimates](guarded-exit-clock.md) allow the most favorable date to be chosen separately at each possible exit. Both save a power in the minimum of the path as well as the square-root factor in the time scale. A full-sized atom therefore requires actual visits to a fixed finite group of small inputs.

## Shortest route through the copied-column test

1. Use the [actual first-exit layers](../research/layers.md) at $X=2^k$, $N=X/32$, with the stay or cycle bit and a cap $L_k\ge3X$. They give rank at most $N/16$, no denominator or divisible error, and $A_k=\eta^2/(XN)=O(k^{-1/2})$ under the quoted synchronization estimate. A deterministic power saving already holds for moving and omitting the masks.
2. The [anti-diagonal identity](layer-pairs.md) cancels every first-exit correction inside a disjoint pair. Consequently the original residual pays for all adjacent changes of the delayed bit, at cost $D_k/2^k\le8A_k+O(2^{-ck})$. There is also a [constructive bound in the other direction](layer-pairs.md#4-a-constructive-bound-in-the-other-direction) if the delayed changes on the whole window save a power. The [dyadic terminal bound](dyadic-terminal.md) avoids the exponential length of the original shifts by using changes on a family of decimations.
3. For nondecreasing caps, proving $\sum_k A_k/\sqrt k<\infty$ suffices. This would follow from **any additional fixed inverse-log power** in the original norm estimate. The [one-point transport theorem](local-transport.md) compares the high and low profiles, while [the cap summability argument](cap-flux.md) permits different caps at the two dates. These proofs use [a short trit estimate derived from Tao](../atg/tao-clock.md) and the positive predecessor theorem. They do not require a two-orbit limit.
4. Under the stronger [unrefereed fixed-label pair law](copy-threshold.md#3-explicit-external-inputs-and-prior-work), even $\liminf_k\sqrt k\,A_k=0$ suffices for the actual layers with arbitrary caps. The [width-16 test](copy-threshold.md) separately establishes this threshold for the elementary fixed-block copy.
5. The stay test yields boundedness. The cycle test excludes nontrivial periodic orbits. In either case the official step would imply a constant matrix at the appropriate caps, and hence the [exact Lean targets](../lean/ATG/Targets.lean). The new upper needed in step 3 or 4 has no proof here.

## Where to construct an upper

| Route | Actual output | Missing estimate |
|---|---|---|
| [Adaptive comparison of cuts](cap-flux.md#3-adaptive-cut-comparison-with-losses-on-selected-scales) | First entrance of each arm at its own date, followed by delayed endpoint identifications. All projection losses are summable. | A comparison factor $1-c/\sqrt k$ with summable additive cost, or fixed contraction at square indices and nonexpansion elsewhere. |
| [Fixed-cap cut comparison](cut-flow.md) | Polynomially small omitted mass and a smaller weighted graph. A fixed contraction between scales would give a genuine power saving. | Bound the excess of every permitted cut. Short path overlaps alone fail the finite test. |
| [First-return system](first-return.md) | An exact terminal-aware graph with $O(L^{H_2(\log_3 2)}(\log L)^{-3/2})$ active rows. [Real overlaps](active-families.md) remove explicit families. | Invert the remaining cycle system or annihilate the exit vector on all queried inputs. The number of graph rows is not a Hankel rank. |
| [Moving filters](moving-filter.md) | Decode every low adjacent difference from a binary affine recurrence, with at most 14 low changes per failed high row. | Construct a recurrence with sufficiently few failed rows on the larger interval, controlling every phase. |
| [Two-column detector](affine-detector.md) and [three-site tensor](hankel-tensor.md) | Exact lower bounds forced by one exceptional component and sufficient upper tests with two simultaneous errors. | Produce the required cheap decomposition including denominator and real-error costs. |

The fixed-cap and adaptive cut formulations are alternatives. Their projections and cap quantifiers differ. Neither requires that an initial parity word by itself decide the true labels.

## Rank tests and obstructions

* [Full linear rank on late octaves](hankel-windows.md) is proved over every field, with the [formal proof](../lean/ATG/Octaves.lean). The paper extension treats [arbitrary fixed progressions in relative intervals](hankel-progressions.md).
* [Aligned recurrences](overlap.md) can fail after stacking their overlapping phases. The control avoiding 3 gives exactly one exceptional value per octave. Avoiding 5 has two positive-density classes. A valid global construction must exclude the one-defect mechanism.
* [The mixed-rank threshold](mixed-rank.md) and [growing width](hankel-precision.md) separate actual approximation cost from what a determinant can detect. The [newer arithmetic volume estimates](../inverse/mixed-volume.md) and [Lean checks](../research/volume.md) supersede some of the older constants.
* [Sources, priorities and limitations](literature.md) identifies manuscript inputs, prior criteria, control failures and the searches used here. Standalone records under [handoffs](handoffs/) use the project reporting format. Their compact fields refer back to the full derivations.

## Replaying the arithmetic

From the repository root use `python rigidity/checks/<name>.py --check` for `hankel`, `hankel_tensor`, `progression`, `moving_filter`, `mixed_rank`, `overlap`, `first_return`, `clock_graph`, `copy_threshold`, `cut_flow`, `cap_flux`, `layer_pairs`, `dyadic_terminal`, `exit_atoms`, `guarded_snapshot`, `guarded_exit_clock`, `alternating_trace`, `primitive_trace`, `shortcut_trace`, `spectral_test` and `negative_lifts`. They use the Python standard library and compare with [the checked-in integer data](evidence/). Some scripts also compare the parent [layer counts](../evidence/layers.json) or [late counts](../evidence/late.json). These are finite tests. No asymptotic upper or external manuscript theorem is certified by them.
