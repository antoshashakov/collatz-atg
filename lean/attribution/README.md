# Sources and notices for the predecessor proof

[ShelteredCount.lean](../ATG/ShelteredCount.lean) adapts parts of two Lean proofs by Lech Mazur, *Positive Lower Density of Collatz Predecessors* (2026), as ported to Lean 4.36 in the low-clocks project. This adaptation restricts the counted sources to ones with explicit bounds on elapsed time and intermediate heights. The new bounds, their arithmetic proofs and the use of a common exit value and time interval are given in [the ledger](../LEDGER.md).

The port is from Eric Hou, Alexander Kolpakov, Christian Kudeba, Anton Shakov, Sven Ullrich and the contributors to the Collatz project on Principia, *Collatz from the low clocks*, [revision 2d8cad26](https://github.com/PrincipiaMathOrg/collatz-low-clocks/tree/2d8cad26beeb2b62f22a27d91456a613001bb32a). See their [citation file](CITATION.cff), [license](LICENSE) and [notice](NOTICE).

The two proof sources are [GeneralTargetPredecessorCount.lean](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPredecessorCount.lean) and [GeneralTargetPositiveDensity.lean](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean).

Upstream license and notice copies for the [baseline](mazur-upstream-notices/baseline-v2.1/) and [extension](mazur-upstream-notices/extension-v1.1/) are retained here. The reproduction script imports the full upstream libraries from a prepared checkout.
