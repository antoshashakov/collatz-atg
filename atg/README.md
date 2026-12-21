# Arithmetic tensor geometry as a source of Collatz arguments

[Four source PDFs](../preprints/README.md) · [Project overview](../README.md) · [Evidence reports](handoffs/)

The decisive problem is to build a **strictly cheaper representation of actual orbit labels**. The [local rank theorem](../rigidity/hankel-windows.md) and [the three-leg version](../rigidity/hankel-tensor.md) state explicit contradiction thresholds. A certificate for a permutation of all possible paths will miss the required distinction.

## Reading and proof index

| Resource | What is established or assumed | Where it can enter |
| --- | --- | --- |
| [Power sums of actual arrivals](arrival-power.md) | A duration-adjusted best path bounds the whole powered row. At separated words the exact time row has tail $O(3^{-0.091K})$ in lost odd count. | Compares all arrivals to a specified high-growth path. The size of that path remains uncontrolled. |
| [Moving orbit barrier](orbit-barrier.md) | At maximal ordinary growth the restricted row has compulsory jumps. With two odds between evens every late unrestricted phase minimum follows the actual path. | Sharp finite suffix ties distinguish the compulsory pairs. No exclusion of separated growth is proved. |
| [Sparse switches of the lowest occupied count](sparse-boundary.md) | At maximal bottom growth a normalized phase mass must jump by at least 1/5 in the limit superior. The proof identifies bounded cells with a negative basin. | Excludes a slowly varying phase profile at that edge, even without a global bound on width. |
| [Moving minima and exact phase packets](phase-packets.md) | Packs all future times using disjoint inverse branches and controls signed trit errors across the high-count cells. | At true corrected minima a compulsory second branch forces normalized mass at least 59/27. |
| [Finite weighted winners](maximal-arrivals.md) | The actual stay error and sum of peak probabilities are bounded by a power of the least winning origin among all first exits. | It remains to rule out bounded winners. |
| [Short interval for the actual flux](critical-cut.md) | Removes both extremes of the negative lifts and computes the remaining density in absolute harmonic error. | Actual first exits must still cancel the model charge on a log interval of length $0.20752…D$. |
| [Sparse odd progressions and sharp cutoffs](odd-factor.md) | Tests actual weights on each class of any odd modulus up to a small power of the input scale. | Leaves a signed sum of logarithmic length for negative lifts at a single finite cap. |
| [Signed pairs at the last trit](singular-bands.md) | A denominator test survives signed averaging of dates up to the fixed-margin entropy threshold. | The actual terminal weights are needed on concentrated tests. |
| [Short affine blocks](thin-blocks.md) | Simultaneous clock savings improve the tail cost of a length-$M$ block to $O(n^{1/4}\sqrt{3^n/M})$. | A diffuse part of a signed trial may be paid at this rate. |
| [First-period costs for trit impulses](binary-impulses.md) | A prescribed large binary valuation gives grouped first cost below $8/3^n$. | The separate mean penalty rules out treating the positive impulses independently. |
| [Costs for trit characters and negative blocks](spectral-penalty.md) | Averaging over both clocks gives a tail cost of order $n^{1/4}$ for one character. The bound for a negative block of length $M$ is $O(\sqrt{n3^n/M})$. | Refines the finite signed upper. Individual impulses resist this averaging. |
| [Finite cap and trit flux](finite-flux.md) | A finite signed upper uniform over trit weights, including individual classes. The all-integer version needs only a centered sign modulo three. | Vanishing upper on signed sums for actual first exits would prove boundedness. |
| [Linear optimization of trit flux](trit-flux.md) | A finite signed linear program converges from above in the limit to the weighted escape mass. Any actual first-exit grouping can improve the cost. | Feasible costs tending to zero would prove boundedness. Includes an entropy proof of the clock estimate needed here. |
| [One clock table at 2 and 3](clock-determinants.md) | A determinant test on shifted powers of two, including the first surviving digit at each prime. | Further restricts the words in the late-exit upper. The needed uniform volume control remains open. |
| [Late exits and shifted numerators](late-trace.md) | Upper for actual late errors from a sparse set of tilted trit depths. It removes small and very large columns and tests positive decompositions via Evertse's inequality. | A uniform upper on the remaining positive representatives would give boundedness. |
| [One list of smaller starts](isolated-probes.md) | Both limiting errors are determined by the signs of isolated graph increments on a single unweighted list of arbitrary slowly growing size. | A vanishing fraction of positive signs would suffice. Each sign can be read from a smaller start with a prescribed rise. |
| [Signed growth over neighboring caps](cap-growth.md) | Exact asymptotic comparison of squared component sizes on all caps and on multiples of six. | A strict improvement on the factor $6.2132453297675\ldots$ would supply the required upper for the selected step. |
| [Incoming branches and the receiving component](cap-transfer.md) | The short branch contribution is explicit. Absorption contributes $o(X^2)$ to the signed comparison. | Charging late terms cannot repair a failed comparison on the first 22 steps. |
| [Exact linear-cap error](cap-profile.md) | Gives the limiting coefficients of both unknown component densities using Tao's estimate. | At cap $3X$ the stay test allows an explicit squared error of about $0.412626 XN$. The missing upper bound is the excess above that baseline. |
| [Clock estimate from Tao](tao-clock.md) | Retains the total clock while resampling any fixed multiple of logarithmically many upper trits. | Removes the December manuscript assumption for renewal and logarithmic reference prescriptions. |
| [Linear prescribed climb](linear-anchors.md) | Conditional on a joint trit and clock mixing estimate, with a separate positive-density input for the contradiction. | The rank-one error is controlled by a weighted set of much smaller inputs. Repeated substitutions justify the relative-error cycle criterion at cap $3X$. |
| [Uniform finite cap graph](cap-network.md) | Every surviving history passes through an enumerable set in $O(\log L\log\log L)$ clocks. | Exact sublinear preprocessing for both cap bits, all late state kernels and the finite cycle-matrix rank decision. |
| [Cap-aware digit network](aligned-network.md) | Exact upper bound, uniform in the cap, across binary places. | Strict saving on rows of large stride. A planted one-edge defect shows why a common filter still needs global information. |
| [Main proof reconstruction](main-proof.md) | Follows the 11 December manuscript, §§1–17 and appendices. Upstream claims are external inputs. | Wire prices, two errors, high-dimensional simulation, field traces and certificates for circuits. |
| [Simultaneous comparison](simultaneous.md) | Reconstructs §§1–3 of the 14 December companion. | One law for all tensors, Newton cuts, separating taps and a common sector. |
| [Exact cone test](local-tests.md) | Conditional on the stated cone rules. | Deterministic labels at commonly ordered sites have zero local loss. |
| [Irregular supports](entropy-cut.md) | A paper extension of the lower side of Appendix A using conditional coding and exact deletion. | Mixed records with no full reader. |
| [Guarded arrival records](orbit-records.md) | A paper reduction with two external inputs. | A single failed integer forces a dense table whose signed price cannot be reduced by the required amount. |
| [Weighted excursions](cycle-pressure.md) | A path bound with an exact finite verifier. The cycle version uses one of two separate period inputs. | Quantitative restrictions on occupation and reciprocal means for one long path. |

The main paper and [Simultaneous ATG](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026) are distinct. The former generally prices in bits and uses an ordinary spectral supremum. The latter uses natural logarithms and one common geometric functional with local laws. A low value for a particular functional does not by itself bound the supremum.

### Tool catalogue by role

| Tool | Primary location | Transfer constraint |
| --- | --- | --- |
| Mixed real and divisible matrix errors | [A, Theorem 2.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L517) | Use a common approximation at both places. |
| Copying and block entropy | [A, Corollary 4.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L738-L799) | A control must already be readable locally. |
| Width of a shared index | [A, Theorem 4.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L828-L882) | A three-way shared index costs half the perimeter per bit. |
| Modular preorders and high-precision labels | [A, §§5–6](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L946-L1600) | Check lattice precision before using powers. |
| Boundary decoding and two-error barriers | [A, §§7–8](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1601-L2304) | A direction or frequency index can carry a hidden selector cost. |
| Compression and simulation | [A, §§9–15](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2305-L5560) | A contraction for a tensor space is a separate input to the simulation argument. |
| Arithmetic transfer | [A, §16](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L5560-L6110) | A trace must retain the denominator and norm budgets. |
| Products with copied outputs | [A, §17](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6100-L6955) | Identify the untouched registers and the ranks of every correction. |
| Gaussian cut computation | [A, Appendix A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L7023-L7049) | The exact formula assumes affine abelian code support. |
| Simultaneous comparison and first losses | [S, Theorem 1.3](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L215-L251), [Corollary 2.2](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L998-L1044) | A fixed tensor and common samples are required. |
| Gauss extensions, Newton cuts | [S, Proposition 2.5](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1087-L1110), [Theorem 2.11](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L1402-L1417) | Use intact nested groups, with strict margin. |
| Entropy of copying a tap | [S, Proposition 3.17](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L2234-L2251) | Include every assignment with separating records. |
| Local window for a polynomial | [S, Theorem 13.7](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L9823-L9870) | Independent fresh variables in a common sector. A single residue is insufficient. |

### Provenance and replay

Source references pin [OpenAI's public tree](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2). The main TeX and companion sources were compared with their Git blob identifiers in that tree. The [upstream family 382 scope](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/382.md) distinguishes the period results from the general geometric inequalities, and [family 385](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/385.md) describes related applications. No upstream build or Collatz comparator claim is made here.

From the repository root use Python 3.10 or later. No third-party packages are required.

~~~sh
python atg/cycle_pressure.py
python atg/orbit_records.py
python atg/aligned_network.py
python atg/cap_network.py
python atg/linear_anchors.py
python atg/cap_profile.py
python atg/cap_growth.py
python atg/cap_transfer.py
python atg/isolated_probes.py
python atg/late_trace.py
python atg/clock_determinants.py
python atg/trit_flux.py
python atg/finite_flux.py
python atg/spectral_penalty.py
python atg/binary_impulses.py
python atg/thin_blocks.py
python atg/singular_bands.py
~~~

The first command checks [14 rational bounds](cycle-pressure.json). The second emits the [small identity checks](orbit-records.json). The third recomputes [digit states and ranks](aligned-network.json). The fourth checks the [compressed return graph](cap-network.json). The fifth checks the [stopped comparison](linear-anchors.json). The sixth certifies [linear-cap coefficients](cap-profile.json) with rational inequalities. The seventh checks [signed cap increments](cap-growth.json) and the ballot threshold. The eighth checks the [incoming branches and absorptions](cap-transfer.json) separately. The ninth checks [isolated cap signs](isolated-probes.json) against smaller starts. The tenth checks [tilted words and shifted integer numerators](late-trace.json). The eleventh checks [clock determinants and local expansions](clock-determinants.json). The twelfth reconstructs [both sides of four linear programs](trit-flux.json). The thirteenth checks [finite signed flux identities](finite-flux.json). The fourteenth checks [retained clock laws and impulses](spectral-penalty.json). The fifteenth checks [grouped charges for trit impulses](binary-impulses.json). The sixteenth checks [doubling correlations](thin-blocks.json). The seventeenth checks [signed trit cylinders](singular-bands.json). Limit transitions, external theorem inputs and the proof of a universal upper bound cannot be verified by these runs.

The literature review used [Mali's literature CLI](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md) with local searches for *arithmetic tensor geometry*, *inverse trajectory collatz*, *entropy* and *parity vector*. Combined local queries included *asymptotic spectrum*, *Collatz small cycles*, *Collatz generating functions Hankel*, *Collatz transfer operator 3-adic inverse*, *Collatz transfer inverse operator poles* and *Collatz sublinear algorithm stopping time sieve*. Corpus hits were leads only. The local index has incomplete coverage. Claims in the research documents link to the actual manuscripts, code or campaign notes. Some notes require project access.
