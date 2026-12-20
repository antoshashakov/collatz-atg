# Arithmetic tensor geometry and Collatz

**Open research · 20 December 2026** &nbsp; [Read the four preprints](preprints/README.md) · [Research log](PROGRESS.md) · [Reporting](REPORTING.md) · [Principia campaign](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5)

Can a tensor inequality detect **one** exceptional positive integer? We are studying whether the two-error bounds and adelic comparisons in [OpenAI's Arithmetic tensor geometry](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Arithmetic-tensor-geometry-December-11-2026) can be used or adapted to settle Collatz. Both proof obligations remain open.

For the ordinary map $C(n)=n/2$ on even inputs and $C(n)=3n+1$ on odd inputs, the goals are

* **noDivergentOrbit.** Every positive orbit is bounded. Equivalently, if a positive start escapes, there must be a smaller positive escaping start. A least one would contradict this implication.
* **noNontrivialCycle.** Every positive periodic point belongs to $\{1,2,4\}$. A bounded orbit repeats, so together these statements imply the conjecture.

Where we use the shortcut map $T$, its odd branch is $(3n+1)/2$. The odd-to-odd map $S$ removes **all** factors of two after $3n+1$. The choice changes the clocks.

## What we are trying

| Question | Critical test |
|---|---|
| Can an affine comparison of basin labels force a rank defect? | Specify the rows, denominator, precision and exceptional set. Check that one bad label cannot be permuted away. |
| Can an inverse tree through a single minimum supply independent information? | Count *distinct* integer inputs and check the cost of carrying the minimum. Separate positivity, admissibility and strict descent. |
| Can a cycle supply a low-cost adelic approximation? | Keep the actual integer identity at each rotation. Test repeated laps of the trivial orbit and related maps with known cycles. |
| Can simultaneous local measurements see a constrained path? | Verify the sampling hypotheses at the very places where the savings are claimed. A full-ring assertion needs a transfer to orbit data. |

Start with [Mali's assessment and correction](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-9ee44e45c1), [Hart's compatibility test, §15](https://principia-math.com/projects/21101d29c1c16bddbe4be7f9951c8db5/notes?note=n-b8d79e1e71), the [existing proof inventory](https://github.com/PrincipiaMathOrg/collatz-approach-rating) and [theorem bridges](https://github.com/PrincipiaMathOrg/collatz-theorem-bridges). Some Principia links require project access. The [simultaneous comparison paper](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026) is a separate source.

This repository develops independent arguments and checks. External manuscript claims retain their hypotheses and status. A finite check only covers its stated inputs. Only a successful comparator run on the official solution would establish the project goal.
