# Sources and notices for the predecessor proof

[ShelteredCount.lean](../ATG/ShelteredCount.lean) adapts parts of two Lean proofs by Lech Mazur, *Positive Lower Density of Collatz Predecessors* (2026), as ported to Lean 4.36 in the low-clocks project. This adaptation restricts the counted sources to ones with explicit bounds on elapsed time and intermediate heights. The new bounds, their arithmetic proofs and the use of a common exit value and time interval are given in [the ledger](../LEDGER.md).

The port is from Eric Hou, Alexander Kolpakov, Christian Kudeba, Anton Shakov, Sven Ullrich and the contributors to the Collatz project on Principia, *Collatz from the low clocks*, [revision 2d8cad26](https://github.com/PrincipiaMathOrg/collatz-low-clocks/tree/2d8cad26beeb2b62f22a27d91456a613001bb32a). See their [citation file](CITATION.cff), [license](LICENSE) and [notice](NOTICE).

The two proof sources are [GeneralTargetPredecessorCount.lean](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPredecessorCount.lean) and [GeneralTargetPositiveDensity.lean](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/2d8cad26beeb2b62f22a27d91456a613001bb32a/Erdos1135/ND/PositiveDensity/GeneralTargetPositiveDensity.lean).

Upstream license and notice copies for the [baseline](mazur-upstream-notices/baseline-v2.1/) and [extension](mazur-upstream-notices/extension-v1.1/) are retained here. The reproduction script imports the full upstream libraries from a prepared checkout.

## The finite-height one-profile checker

[Box214Core](../ATG/Box214Core.lean) and [Box214Cert](../ATG/Box214Cert.lean) adapt [OneFamilyReductionCore](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1/Collatz/Community/Ledger/OneFamilyReductionCore.lean) and [OneFamilyReduction](https://github.com/PrincipiaMathOrg/collatz-low-clocks/blob/ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1/Collatz/Community/Ledger/OneFamilyReduction.lean) from *Collatz from the low clocks* by the same project at revision ba6e2764. The [license](LICENSE) and [notice](NOTICE) apply. The upstream files identify the underlying certificate as *Collatz reduces to one profile*, Theorem 1, archive SHA-256 `97e2c265183cfca8ef666a8cce2a2dc2272774dbd3344aa2bf8fc7a322895088`.

The words and grammar are imported from upstream. The adapted checker accounts for the intermediate heights of ordinary moves as well as the original comparisons. The finite label application and its [independent arithmetic replay](../../checks/tripling_walks.py) are in this repository.
