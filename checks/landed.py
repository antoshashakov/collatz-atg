"""Reassemble the seven Hankel files and verify the Principia receipt."""
from __future__ import annotations
import hashlib
import json
import re
import sys
from pathlib import Path

lean = Path(__file__).resolve().parents[1] / "lean"


def assemble() -> str:
    source = "import Collatz.Reduction\nimport Collatz.Ledger.MixedResiduesMore\n\n"
    modules = ["Substitutions", "Propagation", "Extension", "LocalHankel",
               "Octaves", "FiniteLabels", "Targets"]
    for name in modules:
        part = (lean / "ATG" / f"{name}.lean").read_text(encoding="utf-8")
        source += "\n".join(line for line in part.splitlines()
                             if not line.startswith(("import ", "#print axioms"))).strip() + "\n"
        if "\nnoncomputable section\n" in part:
            source += "end\n"
        source += "\n"
    return source.strip() + "\n"


def main() -> None:
    receipt = json.loads((lean / "landed.json").read_text(encoding="utf-8"))
    source = assemble()
    digest = hashlib.sha256(source.encode()).hexdigest()
    if "--source" in sys.argv:
        sys.stdout.buffer.write(source.encode())
        return
    assert receipt["ok"] and receipt["landed"]
    assert digest.startswith(receipt["sha256_prefix"]), digest
    assert len({t["name"] for t in receipt["theorems"]}) == 59
    for t in receipt["theorems"]:
        assert not t["sorry"]
        assert set(t["axioms"]) <= {"propext", "Quot.sound", "Classical.choice"}
        name = t["name"].removeprefix("CollatzConjecture.ATG.Hankel.")
        kind = "def" if name.endswith(".eq_1") else "theorem"
        stem = name.removesuffix(".eq_1")
        assert re.search(r"\b" + kind + r"\s+" + re.escape(stem) + r"\b", source), name
    print(f"Checked 59 declarations against the recorded receipt, merged source SHA-256 {digest}")


if __name__ == "__main__":
    main()
