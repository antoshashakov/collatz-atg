# Local Lean ledger

**Campaign acceptance.** The seven Hankel modules were also accepted as [Collatz/Community/Ledger/ATGHankel.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGHankel.lean&raw=1) on 20 December 2026. [Receipt](landed.json) · [Check the merged source](../checks/landed.py). The full rank result is unconditional under the stated label hypotheses. Each implication to an official open step still assumes a cofinal upper bound.

Checks on the campaign server in an isolated namespace, 20 December 2026. The printed dependency lists for all results below contain only `propext`, `Classical.choice` and `Quot.sound`. [Replay procedure](README.md) · [Output](axioms.txt)

| Module | Result checked | Use and remaining hypotheses |
|---|---|---|
| [FirstException](ATG/FirstException.lean) | `modularDiagonal`, `stays_diagonal`, `diagonal_iff`, `open_steps_of_finiteTest` | A weighted diagonal detects finite survival. The final reduction assumes a failed diagonal test for every odd start greater than one. |
| [Substitutions](ATG/Substitutions.lean) | `substitutions` | Finite translate dimension and the two affine identities force constancy over any field. |
| [Propagation](ATG/Propagation.lean) | `propagate` | A block of $2d$ consecutive equalities propagates in a reversible space of dimension at most $d$. |
| [Extension](ATG/Extension.lean) | `extension` | Dependence gives a reversible extension agreeing on $[X+N-1,2X)$ with dimension below $N$. |
| [LocalHankel](ATG/LocalHankel.lean) | `constant_on_units`, `local_hankel` | For $X\ge512$, variation on the units in the interior and internal invariance up to $3X$ give full rank. |
| [Octaves](ATG/Octaves.lean) | `full_rank`, `prefix_constant` | Two distinct labels at positive $m,n$ imply full rank for $X\ge\max(512,64m,64n)$, cap $L\ge3X$. A dependence forces the first $\lfloor X/64\rfloor$ positive labels to agree. |
| [FiniteLabels](ATG/FiniteLabels.lean) | `stay_spec`, `cycle_spec`, `compare_steps` | $L+1$ states suffice for the two finite tests. The ordinary trajectory is bounded by twice a shortcut bound. |
| [Targets](ATG/Targets.lean) | `noDivergentOrbit_of_stay`, `noNontrivialCycle_of_cycle`, `open_steps_of_hankel` | Each conclusion assumes its own cofinal column dependence. A different field may be used at each scale. |

**Run register.** Direct three-thread Lean invocations in the isolated `atg-public-20dec` directory compiled the source files above. Run `replay-octaves` recompiled the first six modules and `replay-targets` recompiled all eight, using `check.sh --prepared` in separate directories. All three input hashes and respectively 11 and 17 printed axiom reports matched. No shared solution file changed. [Proof handoff](handoffs/hankel.json)
