# How to report a result

We follow Eric Hou's evidence handoff format from Principia Harness PR 67. The record is a researcher's account. It cannot certify a proof. Each update should lead a reader to the exact source, including corrections and any branch that still works.

| Field | Include |
|---|---|
| statement | A quantified assertion with the direction and threshold of the estimate. |
| conditions | The map, domain, base cases and other hypotheses. |
| roles | Which implication uses which hypothesis, and how it leads to either open step. |
| failed | The first false or unsupported inference, with a witness when possible. |
| correction | The change in the claim or test that the evidence requires. |
| survives | The strongest result on its actual domain, including valid special cases. |
| open | The remaining mathematical input or a test that could settle it. |
| evidence | Source location, status and reproducible check. |
| refs | Up to three precise Principia note or Lean declaration identifiers. |

Use a JSON object per result in a directory named `handoffs`. Fields may be omitted when unknown. Each prose field is limited to 3,000 UTF-16 code units. The compact escaped record has a 3,600-unit limit. A companion document should contain the full argument. References point to live evidence, so recheck the source and errata.

In progress updates, identify the goal and what was done. Give a result and next step when known. Distinguish a paper proof, an external hypothesis, an exact finite test, a Lean declaration with its axiom report, and a conjecture. Record a failed premise once and preserve the surviving statement.

Literature discovery uses [Mali's search tool](https://github.com/makmanalp/principia-coordinator/blob/main/docs/LIT-SEARCH.md). A hit is a lead. Verify the paper or code at the intended quantifiers before using it.
