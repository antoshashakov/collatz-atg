# What the existing results pay for

This inventory concerns arithmetic progressions, orbit labels, synchronization, coding, rank and the transition from a small mean error to a statement about **one integer**. It complements [the repository inventory](../README.md). A cited project note is attributed as a paper claim unless a specific checked theorem is linked. A proof dependency is distinguished from a route suggestion. Some project attachments may require a Principia login.

## 1. Four different tasks

| Problem | Useful result or obstruction | What still has to be proved |
|---|---|---|
| Detect one missed start | [The formalized Mazur predecessor theorem](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean#L6-L9) gives a positive lower density for each positive target prime to 3. The [linear Hankel theorem](../lean/ATG/Octaves.lean) detects opposite fixed labels locally over every field. | A proof that the bad proportion tends to zero or the required rank deficiency actually occurs. The predecessor constant can depend on the target. |
| Control a whole copy of the matrix | [First-exit layers](../research/layers.md) give a logarithmic norm saving at rank $N/16$. [Anti-diagonal pairs](layer-pairs.md) connect the original error to the delayed variation. | Win enough on surviving comparisons for [the aggregate test](local-transport.md) or [a single subsequence with W](copy-threshold.md). A cap-independent prefix estimate still leaves the terminal colors. |
| Use actual discrete paths | [The first-return graph](first-return.md) compresses the finite terminal calculation. [Joined active families](active-families.md) permit distinct stopping dates. | Acyclicity away from the trivial component, or exclusion of the exit status on the actual inputs. A clock comparison must terminate before invoking an equality of first-hit times. |
| Use the tensor theorem | [ATG Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L432-L518) supplies the determinant mechanism with simultaneous ordinary and divisibility errors. The [three-leg test](hankel-tensor.md) uses the planar bound on shared indices. | A cheap realization of the simultaneous approximant. Neither a low-dimensional state graph nor separately cheap aligned phases supplies it. [An exact obstruction](overlap.md) distinguishes these assertions. |

## 2. Earlier criteria and negative tests

### Arithmetic progressions, functional equations and Hankel rank

[Monks, *The Sufficiency of Arithmetic Progressions for the 3x+1 Conjecture*](https://monks.scranton.edu/content/pubs/SufficiencyRev4.pdf) proves that an arithmetic progression can reach every orbit component. This gives a global sufficient set. The [single-progression Mahler criterion](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-548baea14e) asks for algebraicity in characteristic 2 or 3, or a corresponding Mahler equation in characteristic zero, for the series of the actual reaches-one labels on one fixed progression. Its reductions use finite affine sections. [The local progression argument](hankel-progressions.md) instead allows the recurrence to change with the position and the width, and needs a rank defect on an unbounded sequence. The required upper is still missing in each formulation.

[Berg and Meinardus, *Functional Equations Connected With The Collatz Problem*](https://doi.org/10.1007/BF03323136) is an earlier functional-equation approach. [Neklyudov, *Functional analysis approach to the Collatz conjecture*, Lemmas 1.1 and 2.4 and Theorem 2.3](https://arxiv.org/pdf/2106.11859) discusses polynomial fixed points from cycles, fixed points associated with a hypothetical divergent trajectory and additional fixed points. Deciding which fixed points correspond to a genuine orbit is a separate requirement. An eigenvector calculation alone does not provide a low-degree numerical recurrence on a prescribed late interval.

### Pair comparisons and the direction of the inequality

The [affine comparison paper](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-66b66b0cfd) strips forced parity steps from both affine inputs, then distinguishes equality of the reduced maps from genuinely different pairs. Under its paper inputs a single implication on a tail of a nonidentical pair suffices. Its claimed asymptotic loss differs according to whether the factors of the slopes prime to 6 agree. The [sparse disagreement paper](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-4288a9e6f3), [moving four-tap predictors](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-06a325f652) and [sharp question](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-11392007ec) concern related finite clocks and label discrepancies. Our [moving-filter identity](moving-filter.md) goes from high recurrence errors to a count of low changes, with a one-sided factor of 14 and an interval expanded by the filter width. It does not construct the low-error recurrence.

[Leen, *Exact rates in Collatz synchronization*, Theorem 2.11](https://doi.org/10.5281/zenodo.23268751) and [Petojević and Tamura, Theorems 13.19 and 13.49](https://arxiv.org/pdf/2611.39424#page=4) are the manuscript sources used for the merger upper in [the original copy calculation](../research/anchors.md). The event of meeting with equal clocks and equal odd counts depends only on the low residue. The colors after a missed meeting are not determined by that event.

The [aggregate criterion](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-221245c85d) uses summability over scales. The [two-point law W](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-94f0448673), [audit with correction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9426eb962d) and [criterion ledger with both addenda](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9776958819) support a sharper test along a single sequence. [Our audit of the needed hypotheses](copy-threshold.md#3-explicit-external-inputs-and-prior-work) uses only fixed target basins in W. In contrast, [local transport](local-transport.md) gives a one-point proof of a series criterion using interval means, the short clock assertion and a positive predecessor theorem. [Changing caps](cap-flux.md) is a separate source of error.

### One defect and two controls

The [one-defect obstruction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-178f647b57) and [its audit](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-7b45e09683) show why a proof unchanged after a low edge is removed cannot force the needed upper. The exception at 3 is delicate. Its predecessors are just 3 times powers of 2, so it does not meet the positive-density hypothesis. For the example avoiding 5 the two disjoint hitting sets of 5 and 21 both have positive lower density. The corrected surgery statement keeps the original failure set as well. For an altered map sending a selected input to a new root, an earlier original failure cannot simply be dropped. [The harmonic-series critique and erratum](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-a10c11b27c) examine analogous obstructions to an aggregate mass estimate. [Our overlap tests](overlap.md) use the sparse exception for rank and the dense one for disagreement. The signed map and the shift $+5$ additionally test arithmetic dependence. Neither is interchangeable with the positive-shift result.

### Entropy, inverse trees and exceptional orbits

[Terras, *A stopping time problem on the positive integers*](https://doi.org/10.4064/aa-30-3-241-252) is an early source for finite stopping times. The [survivor-exponent attribution](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-f7fde0caab) traces the binary entropy $H_2(\log_3 2)$ in later counts. [Ordinary binary weight versus parity survival](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b8d79e1e71) addresses simultaneous constraints. The [parity-complexity argument](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-7ef280b0ee) requires many distinct factors in long hypothetical escaping words, with the scale exclusions specified there. Multiplicity in all words and the complexity of a single orbit have different quantifiers. For the graph calculation here a tilted ballot count gives the number of possible active words. That count does not decide their terminal values.

[Tao, *Almost all orbits of the Collatz map attain almost bounded values*, Proposition 7.3, equation (7.10)](https://arxiv.org/pdf/1909.03562v7#page=35) supplies a positive majorant for conditional Fourier cancellation. [The short clock derivation](../atg/tao-clock.md) retains the clock and permits a logarithmic number of extra trits. [The much larger linear prescription](../atg/linear-anchors.md) uses the separate [entropy-threshold manuscript](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3682918bba). It cannot assign an arbitrary offset after inspecting all low digits. The [first-entrance estimate](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-470c81cb72) and [the later uniform landing manuscript](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-960dbcb247) bound rare hits and timing errors. Finiteness of the cutoff leaves a terminal term. In [the graph argument](cut-flow.md#2-polynomial-cost-of-stopping-short) a positive power of the initial scale suffices for the cutoff, so the direct elementary bound applies.

The [one-family comparison report](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-c29118c2e6) and [relative phase-minimum rule](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-ec8f5180a0) illustrate the difference between improved comparison families and a universal well-founded descent. [The active-row joins](active-families.md) here operate on a different finite graph. They do not discharge a request on a separate campaign rank.

### First exits and concentrated mass

[Earlier work on small exit weights](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-af5d7fa1d0) separates a bare existential weight criterion from a quantitative estimate on popular sites. [The uniform-decay discussion](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-3247ba5f55) notes the possible role of backward rays when asking for all predecessor densities to decay. [Critical summability of simple paths](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-67f5835100) and [first-contact estimates](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-8f03e05c5c) control sparse selected positions. [The arithmetic trace along a fixed ray](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-6df0f718b3) uses the exact recursion on gap rows and summability of side weights. These are paper comparisons, each with its own hypotheses. The [finite first-exit estimates](exit-atoms.md) here use a different distribution of sources. They give a power bound for the total carried by small atoms and a summable change of source as the cap grows. They still allow persistent mass on one individual exit.

## 3. ATG precedents and twists

The [earlier ATG scouting note, including the lap correction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9ee44e45c1) separates improvements to period and logarithm estimates from a genuine orbit upper. A radical bounded on repeated laps of a trivial cycle cannot alone control tuples of unbounded length. [The framework review](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9b3ea4da8d) also explains the dependence of the many-term estimates on the number of terms. A period or height inequality that is true for the signed and shifted controls still needs a positive-integer argument specific to the desired dynamics.

The [twisted-label note](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-60cb323e26) uses $f(2n)=2f(n)$ and $3f(2n+1)=2f(3n+2)$. Following a cycle of $k$ steps and $m$ odd departures gives torsion killed by $2^k-3^m$. A divergent component supplies a free scalar over the rationals. Reduction at 2 is blind to that scalar in the integral system, while characteristic $p\ge5$ can detect torsion when $p$ divides the cycle difference. A low Hankel rank can come from a linear label in shifted controls. The missing arithmetic input is exclusion of the nonzero component scalar or control of its ranks **with the shift fixed at 1**. The ordinary binary labels in this directory have no twisted multiplier.

## 4. Literature lookup log

Mali's literature command was used with `lit corpus` and `--brief`. This environment fell back to the public abstract and citation index without locally indexed theorem statements. The queries below are recorded for reproducibility. A metadata match alone is not a proof citation. Bibliographic leads were checked separately when used as mathematical inputs. No claim of priority or exhaustive full-text coverage follows from this log.

- `Hart affine bidirectionality`
- `Tilted 3-adic Syracuse laws`
- `Collatz generating function`
- `Collatz entropy coding parity sequences`
- `Collatz automatic sequence parity complexity`
- `Collatz stopping time distribution`
- `Collatz 2-adic integration`
- `Weaver Collatz affine`
- `tensor rank Collatz`
- `Collatz conjugacy`
- `Collatz inverse measure 3-adic`
- `Collatz generating functions eigenvalues Neklyudov`
- `Collatz 3-adic power series functional equations`
- `Collatz Mahler functional equations`
- `Collatz concentration first passage natural density`
- `Collatz synchronization arithmetic progression`
- `Collatz self-affine tile real 3-adic natural extension`
- `Collatz upper odd density divergent trajectory`
- `Collatz unbounded orbit density inverse predecessors`
- `Collatz first hitting distribution overshoot unbounded`
- `Collatz scaling critical branching stochastic first passage`
- `Syracuse inverse tree tilted transfer self similar singular measure 3 adic residue classes Tao parity acceleration`
- `Collatz odd even alternating harmonic residue trit cylinder parity weighted occupation`
- `Collatz shortcut transfer operator parity binary valuation invariant measures logarithmic frequency`
- `Syracuse inverse trit energy L2 harmonic multiplier collision critical transfer operator`
- `Collatz biased parity Bernoulli measure dyadic integer expansion tilted entropy carry`
- `Collatz positive transfer composition Hilbert Dirichlet norm weighted operator contraction invariant measures`
- `Collatz invariant positive labels arithmetic progression density odd modulus asymptotic mixing`
- `Collatz sparse affine pairs 3x−1 two starting values fixed shifts coalescence clock residue first entry`
- `Collatz sibling pressure hitting probability side branches 4x+1 inverse tree divergent ray`
- `Collatz bounded gaps exponential growth parity word 2-adic conjugacy divergent trajectories`
- `Mahler Pisot fractional part rational powers (3/2)^n density one integer approximations sparse digits`
- `Collatz sparse S-unit sums many terms p-adic valuation 2 positivity effective bounded trit height 3`
- `Collatz canonical maximal gain inverse competitor sparse parity separated evens complete winners ternary`
