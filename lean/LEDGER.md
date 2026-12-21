# Local Lean ledger

**Campaign acceptance.** The seven Hankel modules were also accepted as [Collatz/Community/Ledger/ATGHankel.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGHankel.lean&raw=1) on 20 December 2026. [Receipt](landed.json) · [Check the merged source](../checks/landed.py). The full rank result is unconditional under the stated label hypotheses. Each implication to an official open step still assumes a cofinal upper bound.

Principia also accepted [ATGMixedError.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGMixedError.lean&raw=1) and [ATGOnesError.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGOnesError.lean&raw=1) on 20 December. The [mixed receipt](mixed-receipt.json) covers 39 declarations and the [relative error receipt](ones-receipt.json) covers 17, counting generated equations. The returned sources match the local assemblies. These implications require an upper bound for the indicated matrices.

The [ATGLateStay.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGLateStay.lean&raw=1) [receipt](late-receipt.json) covers 29 further declarations including generated equations. This verifies the implication from a vanishing proportion of first exits after $k$ and the early counting lemma. The finite extension through $6k$ remains a paper result.

Principia accepted [ATGExitBlock.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGExitBlock.lean&raw=1) on 21 December 2026. All 45 declarations in the [receipt](exit-receipt.json) have standard dependencies. The [block criterion](../research/exit-block.md) is conditional on the maximum mass tending to zero. It uses a [restricted predecessor census](ATG/ShelteredCount.lean) adapted from the [Mazur port](attribution/README.md).

The later acceptances comprise [ATGLongSuffix](suffix-receipt.json), with 19 declarations for the suffix criterion, and the record argument below.

On 21 December Principia accepted [ATGRecordPrice.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGRecordPrice.lean&raw=1). Its [receipt](record-receipt.json) accounts for 23 declarations with only standard dependencies. The seven files together cover 231 declarations including generated equations. The exact partition and implication from a vanishing price are checked. The arithmetic estimate forcing such a price remains open.

Principia accepted [ATGClockFibre.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGClockFibre.lean&raw=1) after a separate dry run. The [receipt](fibre-receipt.json) covers 19 declarations with only standard dependencies. This includes one defining equation for the imported record set. The eight receipts cover 250 declarations. The short interval, elementary local power and implication from small grouped energy are checked. Estimating the energy from small starts is open.

Principia accepted [ATGBox214.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGBox214.lean&raw=1) on 21 December. The [receipt](box-receipt.json) covers 32 declarations including projections and generated equations. The source returned by the campaign matches the local assembly. The [finite cover](../research/tripling-walks.md) uses a single cap for all ordinary departures.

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
| [IntegralError](ATG/IntegralError.lean) | `grid_error`, `cycle_of_grid`, `stay_of_grid` | A zero residual column lifts odd volume. Grid denominator $d$ permits $r+d^2\eta^2<N$. |
| [DetVolume](ATG/DetVolume.lean) | `det_sq_energy`, `low_sum_lt` | Scaling residual rows before applying the Gram trace bound makes the low sum small. |
| [DetDivisible](ATG/DetDivisible.lean) | `high_even`, `low_integral` | Each term with more than $2r$ selected rows is even. The sum on the remaining rows has absolute value at least one on an odd minor. |
| [MixedError](ATG/MixedError.lean) | `power_defect`, `mixed_window_defect`, `stay_of_mixed`, `cycle_of_high_mixed` | A single simultaneous approximation with $16r\le N$ and $\eta\le N^{3/7}/4$ suffices. At unbounded scales either finite label gives its own official step, including with cap $L\ge3X$. |
| [RelativeError](ATG/RelativeError.lean) | `trim_left`, `lift_count`, `fail_rate` | If $4K^4 E_X\le X^2$, the failed prefix count is at most $3X/K$ for $K\ge32$, $X\ge K^2$. |
| [OnesError](ATG/OnesError.lean) | `errors_eq_normSq`, `stay_of_relative`, `cycle_of_relative`, `direct_of_relative` | Positive predecessor mass applies to the all-ones test. For the cycle conclusion this version requires arbitrarily high caps at fixed selected scales. |
| [SlopeStop](ATG/SlopeStop.lean) | `early_bound`, `wealth_sum` | Among the first $Y=2^d$ positive starts, at most $Y/B$ cross $L\ge(B+1)Y$ within $d$ shortcuts for $B\ge1$. |
| [LateStay](ATG/LateStay.lean) | `late_mass_lower`, `stay_of_small_late_mass` | Relative error against the first $k$ shortcuts at $X=2^k$, $L\ge3X$ suffices for boundedness. The late-exit estimate remains open. |
| [TiltCount](ATG/TiltCount.lean) | `steep_bound`, `height_40` | Outside a set of at most $Y/B$ starts through $Y=2^{40u}$, the value at time $40u$ is at most $2^{35u+1}$ when $6B\le u$. |
| [CappedRise](ATG/CappedRise.lean) | `band_iterate`, `sheltered_prepend` | A concatenation of Syracuse blocks pays only two local growth factors on a subsegment. |
| [MazurPath](ATG/MazurPath.lean) | `packet_grow`, `terminal_shelter` | Applies the growth and clock budgets to every selected terminal path. |
| [ShelteredCount](ATG/ShelteredCount.lean) | `sheltered_source_count`, `sheltered_anchor` | Positive fraction with a single anchor reached by a specified linear time and with the growth controls. [Attribution](attribution/README.md) |
| [ExitBlock](ATG/ExitBlock.lean) | `exit_before_cap`, `anchor_hit`, `mark_lift` | The selected sources reach the same first exit inside a short range of dates. |
| [ExitMass](ATG/ExitMass.lean) | `sheltered_mass`, `stay_of_small_exit_blocks` | A vanishing maximum over late-exit blocks on any cofinal sequence with one cap per scale would suffice for boundedness. |
| [LongSuffix](ATG/LongSuffix.lean) | `growing_multiplier`, `stay_of_tight_suffix` | Tightness of the largest slope at a freely chosen common late time suffices for boundedness. |
| [SuffixMoment](ATG/SuffixMoment.lean) | `gain_period`, `complete_period_upper` | Exact square-root sum and exponential upper on a complete parity period. |
| [SuffixTable](ATG/SuffixTable.lean) | `clipped_cost`, `stay_of_table_moment` | A bounded clipped mean on actual overlapping cells implies boundedness. |
| [RecordCut](ATG/RecordCut.lean) | `split_suffix_nonpos`, `exit_to_record` | Split any true exit at the last parity-score minimum. |
| [RecordEntries](ATG/RecordEntries.lean) | `unique_record_entry`, `errors_as_records` | Every failed cell is counted at exactly one forward record with an internal arrival. |
| [RecordPrice](ATG/RecordPrice.lean) | `record_price_bound`, `stay_of_record_price` | Finite implication given the entry and tail estimates. A separate direct proof that small cofinal prices imply boundedness. |
| [ClockWidth](ATG/ClockWidth.lean) | `InClockFibre.width`, `short_card`, `strict_clock_card` | A shared endpoint and both clocks put starts in one interval. Short histories need no count hypothesis. |
| [ClockScreen](ATG/ClockScreen.lean) | `local_record_power`, `strict_fibre_power` | Tilting the dyadic moment by $12/7$ gives $M^{20}\le17^{20}2^{19K}$ for strict starts in a group with correction budget below $2^K$. |
| [GroupEnergy](ATG/GroupEnergy.lean) | `record_price_sq_le_groups`, `stay_of_small_group_energy` | The sum of squared prices, with arbitrary tags, controls each shorter list. Cofinal vanishing of this sum is open. |
| [Box214Core](ATG/Box214Core.lean) | `acceptL_sound`, `smaller_of_root` | Rebuild the verifier with an upper bound on each ordinary departure and an explicit price on each comparison. |
| [Box214Cert](ATG/Box214Cert.lean) | `finite_cover` | All positive inputs through $H$ are covered in one box using the indicated profile comparisons. |
| [Box214Labels](ATG/Box214Labels.lean) | `outside214`, `screen214_tail`, `stay_of_profile214`, `cycle_of_profile214` | A first disagreement cannot reach the protected interval via earlier comparisons. Equality on surviving tests is open. |
| [RecordHorizon](ATG/RecordHorizon.lean) | `high_descent`, `record_factor` | With the initial stay interval, strict records factor into a logarithmic prefix test and the actual exit bit. |
| [RecordFace214](ATG/RecordFace214.lean) | `exit_localRecord214`, `stay_of_localBalance214` | A first disagreement yields an actual record in fewer than $1{,}704{,}192$ steps. Mark equality on disconnected pairs is open. |

**Run register.** Direct three-thread Lean invocations in the isolated `atg-public-20dec` directory compiled the source files above. Run `replay-octaves` recompiled the first six modules and `replay-targets` recompiled all eight, using `check.sh --prepared` in separate directories. All three input hashes and respectively 11 and 17 printed axiom reports matched. No shared solution file changed. [Proof handoff](handoffs/hankel.json)

Run `replay-mixed` on the same server recompiled all twelve modules on 20 December. All three pinned inputs and 40 printed dependencies matched. The four additional modules were first checked individually, including the new error thresholds. [Mixed-error report](../research/handoffs/volume.json)

Run `replay-relative` checked all fourteen modules on 20 December after individual three-thread tests. The six input hashes and 49 axiom reports matched, including the imported positive predecessor theorem. [Rank-one report](../research/handoffs/ones.json)

Run `replay-late` on 20 December checked all sixteen modules after individual three-thread tests. All six input hashes and 58 printed reports matched. The new argument counts the actual first exits. [Late-exit report](../research/handoffs/late.json)

Run `replay-exit` on 21 December checked all 22 modules after individual three-thread tests. The six input hashes and 72 printed axiom reports matched. [Common exit proof](../research/exit-block.md) · [Report](../research/handoffs/exit-block.json)

Run `replay-suffix` on 21 December rechecked all 25 modules, eight pinned inputs and 83 printed axiom reports. The last three modules were also tested individually with three threads. The [complete-period result](../research/long-suffix.md) is unconditional. The transfer to the actual cell distribution remains open. [Report](../research/handoffs/long-suffix.json)

Run `replay-records` on 21 December rechecked 28 modules, eight pinned inputs and 100 printed axiom reports. Each new module was first checked individually with three threads. The [arithmetic estimates](../research/record-cap.md) for the arrival mass and tail are on paper. [Report](../research/handoffs/record-cap.json)

Run `replay-fibres` on 21 December rechecked all 31 modules, nine pinned inputs and 116 printed reports on the campaign EC2. Each of the three new modules was also tested separately with three threads. The count at the local scale is checked with a rational tilt. The [power after summing the inverse clocks](../research/clock-fibres.md) is on paper.

Run `replay-box214` on 21 December checked 34 modules, eleven input hashes and 129 printed axiom reports. Run `replay-records214` checked all 36 modules against the same hashes, with 139 matching reports. Each new module was also checked individually on EC2 with three threads. The [signed price formula](../research/tripling-walks.md#3-signed-coefficients-for-the-remaining-upper) is a paper result. [Report](../research/handoffs/tripling-walks.json)
