# Arithmetic tensor geometry and Collatz

**Open research · 20 December 2026** &nbsp; [Read the four preprints](preprints/README.md) · [Research log](PROGRESS.md) · [Reporting](REPORTING.md) · [Principia campaign](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5)

Can a tensor inequality detect **one** exceptional positive integer? We are studying whether the two-error bounds and adelic comparisons in [OpenAI's Arithmetic tensor geometry](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026) can be used or adapted to settle Collatz. Both proof obligations remain open.

For the ordinary map $C(n)=n/2$ on even inputs and $C(n)=3n+1$ on odd inputs, the goals are

* **noDivergentOrbit.** Every positive orbit is bounded. Equivalently, if a positive start escapes, there must be a smaller positive escaping start. A least one would contradict this implication.
* **noNontrivialCycle.** Every positive periodic point belongs to $\{1,2,4\}$. A bounded orbit repeats, so together these statements imply the conjecture.

Where we use the shortcut map $T$, its odd branch is $(3n+1)/2$. The odd-to-odd map $S$ removes **all** factors of two after $3n+1$. The choice changes the clocks.

## Primary target

**The cost of a small start.** The [improved estimate](research/cone-continuation.md) raises the power in the linear-cap remainder from $0.025$ to $0.0345$. It also removes all records divisible by three from the unknown term. For [every remaining record through $X^{7/10}$](research/two-ended.md), its share of the actual late cells lies between two positive constants times $1/a$. Thus merely improving the count of paths into each such start cannot make that term disappear. These results are on paper.

**New bound for one exit group.** A [short interval shared by starts with the same clocks](research/clock-fibres.md) improves the reciprocal-mass bound from $O(B^{-0.0691})$ to $O(B^{-0.1334})$ at minimum height $B$. The latter also bounds the share of actual cells exiting at one date and value. [Lean checks the elementary count](lean/ATG/ClockScreen.lean) and [the reduction to small grouped energy](lean/ATG/GroupEnergy.lean). A fixed low start that escapes would still contribute to this energy.

**Leading estimate for boundedness, 21 December UTC.** At $L=X^2$ our [latest paper bound](research/record-cap.md) controls the rank-one squared error divided by $XN$ by a constant times $C_L(H)+H^{-0.0691}$. The price $C_L(H)$ includes $1/a$ only when the odd start $a\le H$ exits and has $317 p_j(a)>200j$ at every positive prefix through first exit. Here $p_j$ counts odd departures. The stated power uses a campaign manuscript. Elementary prefix counting gives $0.05$ with the same clock estimate. [Lean verifies the partition](lean/ATG/RecordEntries.lean) and [the implication from small prices](lean/ATG/RecordPrice.lean). Proving that the price tends to zero is open.

[The joint radical bound](inverse/radical-windows.md) limits how often a trajectory can approach fractions with unusually few prime factors. It yields a version of the error estimate using only starts free of such encounters for a growing time. The remaining case is a trajectory that continues to grow with few or no encounters. [Proof in Principia](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-5308730f65)

**Current focus, 21 December UTC · Boundedness.** The [one-time test](research/snapshot.md) takes $X=2^k$ and observes each address at exactly $\lfloor k/(1-\tfrac12\log_2 3)\rfloor$ shortcuts. Among $M<y\le4M$ with no return within $\sqrt k$ steps, the largest probability is $O(k^{-1/2})$. Proving $o(k^{-1/2})$ for even one sequence $M,k\to\infty$, $M\le\sqrt k$, would close **noDivergentOrbit**. The two bounds supporting this test are on paper. No cycle classification enters.

Two further tests use actual boundedness data. The [formal long-suffix criterion](research/long-suffix.md) asks for a bounded clipped average of multiplicative gains on the original inputs. The [one-interval estimate](inverse/shell-return.md) on paper asks for vanishing mass on unusually large entries of one trit row, weighted by time to the next return. [The leaderboard](LEADERBOARD.md) separates these targets from complete-period averages and records the one-sided estimates that failed.

**[First-exit blocks](research/exit-block.md), checked in Lean.** One may take the maximum mass for one exit value and one interval of $27k+1$ dates after the first $k$ steps. A vanishing maximum at any chosen caps $L\ge3X$ along unbounded scales suffices. The [five-time test](inverse/exit-clock.md) on paper centers the dates at exit from a fixed small input. The [tilted residue test](atg/late-trace.md) gives a different upper bound via positive representatives. The outstanding case is a trajectory that comes down to a fixed small integer and then escapes.

**[Quantitative leaderboard](LEADERBOARD.md)** · [Thresholds by precision](inverse/README.md) · [Missed mergers and the smaller required improvement](rigidity/copy-threshold.md) · [Exact errors at a fixed cap](atg/cap-profile.md)

**Upper bound at linear caps.** [Separate copies for first exits](research/layers.md) now give $r\le N/16$ and $\eta=O(N/(\log X)^{1/4})$ all the way down to $L=3X$ for either finite label. The prefix alone has a polynomial saving. The delayed outcomes still cost the logarithmic term. [Exact overlapping errors](evidence/layers.json)

**Late exits, checked in Lean.** [Relative error against the first $k$ shortcuts](research/late.md) suffices for boundedness, even at $L=3X$. The [formal proof](lean/ATG/LateStay.lean) includes the cost of lifting smaller starts into the window. The error term for starts that survive this prefix and exit later is still open.

**Stronger determinant threshold, checked in Lean.** [The new theorem](research/volume.md) allows $\eta\le N^{3/7}/4$ at $r\le N/16$, $b\le q$ and any $q\ge1$. The integral test allows $\eta^2<N-r$. Both applications remain conditional on constructing the approximation for arbitrarily large $X$. [Lean source](lean/ATG/MixedError.lean) · [Axiom reports](lean/axioms.txt)

**Rank-one alternative, checked in Lean.** For the **specified** all-ones matrix, [relative error tending to zero suffices](research/ones.md). The stay and cycle tests have different cap quantifiers. [A linear prescribed climb](atg/linear-anchors.md) reduces the number of inputs in the upper estimate under an external mixing theorem. The weighted failure rate remains open.

**New upper estimate.** [Copying blocks and comparing smaller starts](research/anchors.md) preserves all row phases. The first approximation achieves rank $N/16$ with relative error tending to zero for sufficiently high caps. The second bounds the all-ones error by a weighted failure rate on a much shorter list of starts of the form $2^h a-1$. Proving that rate goes to zero would suffice. [Cap and planted controls](evidence/anchors.json) test the distinction.

For $X\ge512$ put $N=\lfloor X/32\rfloor$. Let $H_X(f)_{ij}=f(X+i+j)$ for $0\le i<X$ and $0\le j<N$. The challenge is to **construct even one nonzero linear relation among these $N$ columns**, over any field, for arbitrarily large $X$.

**Verified obstruction.** If two positive starts $m,n$ have different labels and the labels agree across every shortcut edge internal to $[1,3X]$, then $H_X(f)$ has full column rank for every $X\ge\max(512,64m,64n)$. The result holds for every field. See the [paper argument](rigidity/hankel-windows.md), [Lean proof](lean/ATG/Octaves.lean), [replay](lean/README.md) and [axioms](lean/axioms.txt).

| Label | A rank defect at unbounded scales would prove |
|---|---|
| Reaches 1 | Both open steps |
| Reaches 1 or exits the finite box of height $3X$ | No nontrivial cycle |
| Stays in the box of a chosen finite height $L\ge3X$ | No divergent orbit |

All three arrows above are [checked in Lean](lean/ATG/Targets.lean), including [the finite cutoff](lean/ATG/FiniteLabels.lean). [Moving filters](rigidity/moving-filter.md) seek a direct dependence. [Simultaneous real and divisible approximation](rigidity/hankel-precision.md) uses a determinant test. [Overlapping labels](rigidity/hankel-tensor.md) admit a three-leg ATG test. **The constructive bound is open in all three cases.** A [single planted break](rigidity/overlap.md) defeats the inference from low rank at each phase to low rank after stacking the phases.

## Other results to check

* [What ATG actually supplies](atg/README.md) includes the full main proof reconstruction. [Short capped histories](atg/cap-network.md) decide the finite cycle-matrix rank in sublinear time at a fixed cap.
* [Adaptive inverse sums](inverse/adaptive-upper.md) keep the real, dyadic and ternary estimates on one object. [Controls](inverse/pressure-tests.md) test the missing step from trit averages to the positive integers.

* [One bad start produces a diagonal](research/first-exception.md) by a separable quadratic weight. Its exact modular identity is elementary. A strict cost upper bound remains open.
* [Cyclic addition under two errors](research/cyclic-transfer.md) uses one Fourier trace across several copies to preserve divisibility. This is a paper deduction conditional on ATG. [Isolated outcomes](research/isolation.md) explains why it could apply and where present predictors fail.
* [Exact checks](checks/) and [their outputs](evidence/) include an eight-start control around 16. Run `python checks/diagonal.py` and `python checks/trace.py`.

## What we are trying

| Question | Critical test |
|---|---|
| Can an affine comparison of basin labels force a rank defect? | Specify the rows, denominator, precision and exceptional set. Check that one bad label cannot be permuted away. |
| Can an inverse tree through a single minimum supply independent information? | Count *distinct* integer inputs and check the cost of carrying the minimum. Separate positivity, admissibility and strict descent. |
| Can a cycle supply a low-cost adelic approximation? | Keep the actual integer identity at each rotation. Test repeated laps of the trivial orbit and related maps with known cycles. |
| Can simultaneous local measurements see a constrained path? | Verify the sampling hypotheses at the very places where the savings are claimed. A full-ring assertion needs a transfer to orbit data. |

Start with [Mali's assessment and correction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9ee44e45c1), [Hart's compatibility test, §15](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b8d79e1e71), the [existing proof inventory](https://github.com/PrincipiaMathOrg/collatz-approach-rating) and [theorem bridges](https://github.com/PrincipiaMathOrg/collatz-theorem-bridges). Some Principia links require project access. The [simultaneous comparison paper](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026) is a separate source.

This repository develops independent arguments and checks. External manuscript claims retain their hypotheses and status. A finite check only covers its stated inputs. Only a successful comparator run on the official solution would establish the project goal.
