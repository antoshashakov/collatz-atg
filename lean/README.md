# Formal arguments

[Ledger](LEDGER.md) · [Printed axiom dependencies](axioms.txt) · [Source files](ATG/) · [Paper proof of rigidity](../rigidity/hankel-windows.md)

**Scope.** Lean 4.36.0 checks these auxiliary results against the campaign definitions. The Collatz conjecture remains open. These files are independent of the ATG and isolation manuscripts.

**Campaign result.** Principia accepted the seven Hankel modules together as [ATGHankel.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGHankel.lean&raw=1). [The receipt](landed.json) covers 59 declarations including generated equation lemmas. The readback matched the combined source. Run `python checks/landed.py` to compare the local source hash with the recorded fingerprint and inspect the dependency lists, or append `--source` to print the combined file. A receipt check is separate from recompiling the proofs. FirstException was checked separately on the server and is outside this ledger entry.

Principia also accepted [ATGMixedError.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGMixedError.lean&raw=1) and [ATGOnesError.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGOnesError.lean&raw=1) on 20 December. The [mixed receipt](mixed-receipt.json) covers 39 declarations and the [relative error receipt](ones-receipt.json) covers 17, counting generated equations. The returned sources match the local assemblies. These implications require an upper bound for the indicated matrices.

The [ATGLateStay.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGLateStay.lean&raw=1) [receipt](late-receipt.json) covers 29 further declarations including generated equations. This verifies the implication from a vanishing proportion of first exits after $k$ and the early counting lemma. The finite extension through $6k$ remains a paper result.

Principia accepted [ATGExitBlock.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGExitBlock.lean&raw=1) on 21 December 2026. All 45 declarations in the [receipt](exit-receipt.json) have standard dependencies. The [block criterion](../research/exit-block.md) is conditional on the maximum mass tending to zero. It uses a [restricted predecessor census](ATG/ShelteredCount.lean) adapted from the [Mazur port](attribution/README.md). Run `python checks/landed.py` to verify the receipts or use `--source exit` for that combined file.

The [long-suffix test](../research/long-suffix.md) was recompiled on the campaign machine in `replay-suffix`. [LongSuffix](ATG/LongSuffix.lean) uses the public endpoint and final-visit results to obtain the reciprocal-slope limit of the campaign's `HLScopeScore.small_pull`. [SuffixMoment](ATG/SuffixMoment.lean) covers a full parity period, and [SuffixTable](ATG/SuffixTable.lean) gives a conditional implication for the actual addresses.

Principia accepted [ATGLongSuffix.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGLongSuffix.lean&raw=1) on 21 December. Its [receipt](suffix-receipt.json) covers 19 declarations, with no placeholders and only standard dependencies. The six files cover 208 declarations including equation lemmas. Use `python checks/landed.py --source suffix` for the combined file and omit both options to check every receipt.

On 21 December Principia accepted [ATGRecordPrice.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGRecordPrice.lean&raw=1). Its [receipt](record-receipt.json) accounts for 23 declarations with only standard dependencies. The seven files together cover 231 declarations including generated equations. The exact partition and implication from a vanishing price are checked. The arithmetic estimate forcing such a price remains open. Run `python checks/landed.py --source record` to inspect the combined source.

The eighth file, [ATGClockFibre](fibre-receipt.json), brings the total to 250 declarations including generated equations. It contains the short-interval calculation, elementary local count and implication of small grouped energy. Run `python checks/landed.py --source fibre` to inspect the assembly.

Principia accepted [ATGBox214.lean](https://principia-math.com/api/collatz/file?path=Collatz%2FCommunity%2FLedger%2FATGBox214.lean&raw=1) on 21 December. The [receipt](box-receipt.json) covers 32 declarations including projections and generated equations. The source returned by the campaign matches the local assembly. The [finite cover](../research/tripling-walks.md) uses a single cap for all ordinary departures.

## Reproduce on a prepared Linux host

Use a separate checkout of [collatz-low-clocks](https://github.com/PrincipiaMathOrg/collatz-low-clocks/tree/ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1). With Elan, Lean and the Mathlib dependencies available, from this repository run

```bash
git clone https://github.com/PrincipiaMathOrg/collatz-low-clocks.git ../collatz-low-clocks
git -C ../collatz-low-clocks checkout --detach ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1
(cd ../collatz-low-clocks && lake exe cache get)
bash lean/check.sh ../collatz-low-clocks
```

On a host with the imported Collatz and Mazur modules already built, append `--prepared`. The script verifies eleven source hashes and the toolchain, compiles the [modules in dependency order](modules.txt) in temporary storage, and diffs every printed dependency against the recorded output. The pinned checkout specifies the remaining transitive inputs. A cold build of the density theorem can be substantial.

## What the independence assertion says

`LinearIndependent K (column f X (X/32))` means that the $\lfloor X/32\rfloor$ vectors over $K$, each indexed by $\operatorname{Fin} X$, are linearly independent. The displayed rank defect targeted by this project is its negation. `Internal f L` requires $f(n)=f(T n)$ only at positive $n$ where both endpoints are at most $L$. The entries at zero never matter.

The [reversible extension](ATG/Extension.lean) differs from the two-sided paper argument. First extend in the forward direction with the last nonzero coefficient, then discard a transient bounded by the recurrence order. The stable image allows the origin to be shifted back to zero. All indices used in Lean are naturals.

The [transport proof](ATG/Octaves.lean) moves any positive $z\le X/64$ to a representative in the interior, coprime to 3. After reaching a unit $u\le 2z$, choose $v\in\{4u,8u,16u,32u\}$ with $2v\equiv4,7\pmod 9$. The point $y=2(2v-1)/3$ has the same label and $7/6\le y/v\le4/3$. Double the pair together. When $v$ first reaches the octave, either it or its companion is in the interior. All the edges used stay below the cap. This proves a uniform threshold even for labels that change with the cap.

An official solution would still need both unconditional open steps and a successful comparator run on the campaign target. No comparator claim is made here.
