"""Reassemble landed modules and verify the local Principia receipts."""
from __future__ import annotations
import argparse
import hashlib
import json
import re
from pathlib import Path

lean = Path(__file__).resolve().parents[1] / "lean"
files = {"hankel": ("landed.json", 59), "mixed": ("mixed-receipt.json", 39),
         "ones": ("ones-receipt.json", 17), "late": ("late-receipt.json", 29),
         "exit": ("exit-receipt.json", 45), "suffix": ("suffix-receipt.json", 19),
         "record": ("record-receipt.json", 23), "fibre": ("fibre-receipt.json", 19),
         "box": ("box-receipt.json", 32)}
base_imports = ["Collatz.Reduction", "Collatz.Ledger.MixedResiduesMore"]
base_modules = ["Substitutions", "Propagation", "Extension", "LocalHankel",
                "Octaves", "FiniteLabels", "Targets"]


def assemble(receipt: dict) -> str:
    source = "".join(f"import {s}\n" for s in receipt.get("imports", base_imports)) + "\n"
    for name in receipt.get("modules", base_modules):
        part = (lean / "ATG" / f"{name}.lean").read_text(encoding="utf-8")
        source += "\n".join(line for line in part.splitlines()
                            if not line.startswith(("import ", "#print axioms"))).strip() + "\n"
        if "\nnoncomputable section\n" in part and name != "IntegralError":
            source += "end\n"
        source += "\n"
    return source.strip() + "\n"


def check(key: str, emit: bool) -> None:
    import sys
    filename, count = files[key]
    receipt = json.loads((lean / filename).read_text(encoding="utf-8"))
    source = assemble(receipt)
    digest = hashlib.sha256(source.encode()).hexdigest()
    assert receipt["ok"] and receipt["landed"]
    assert digest.startswith(receipt["sha256_prefix"]), digest
    assert len(receipt["theorems"]) == len({t["name"] for t in receipt["theorems"]}) == count
    for t in receipt["theorems"]:
        assert not t["sorry"]
        assert set(t["axioms"]) <= {"propext", "Quot.sound", "Classical.choice"}
        name = t["name"].removeprefix("CollatzConjecture.ATG.")
        name = name.removeprefix("Hankel.").removeprefix("Volume.").removeprefix("Box214.")
        stem = re.sub(r"\.eq_[0-9]+$", "", name)
        kind = "def" if name != stem else "theorem"
        # A defining equation may be generated on first use in a later module.
        scope = source
        if kind == "def":
            for filename0, _ in files.values():
                earlier = json.loads((lean / filename0).read_text(encoding="utf-8"))
                path = earlier["path"].removesuffix(".lean").replace("/", ".")
                if path in receipt.get("imports", []):
                    scope += assemble(earlier)
        # Propositional structure fields are also reported as theorems.
        if kind == "theorem" and "." in stem:
            parent, field = stem.rsplit(".", 1)
            body = re.search(r"^structure " + re.escape(parent) +
                             r"\b[^\n]* where\n((?:  .*\n)+)", scope, re.M)
            if body and re.search(r"^  " + re.escape(field) + r"\s*:", body[1], re.M):
                continue
        assert re.search(r"\b" + kind + r"\s+" + re.escape(stem) + r"\b", scope), name
    if emit:
        sys.stdout.buffer.write(source.encode())
    else:
        print(f"Checked {count} declarations for {key}, merged source SHA-256 {digest}")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", choices=list(files), nargs="?", const="hankel")
    args = p.parse_args()
    if args.source:
        check(args.source, True)
    else:
        for key in files:
            check(key, False)


if __name__ == "__main__":
    main()
