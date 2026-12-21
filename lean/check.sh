#!/usr/bin/env bash
# Usage: lean/check.sh /path/to/collatz-low-clocks [--prepared]
# Pass --prepared only when the imported Collatz and Mazur modules are built.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
cd "${1:?supply a checkout of collatz-low-clocks}"
sha256sum --check <<'EOF'
3f95de509caf1979ee02639c15c6eb28db2ba72050067cbecbf73202e195f463  Challenge.lean
00a2624805a8eb1bfca80f702dae37ae312e9c073d86172610f6895ac27d7de9  Collatz/Reduction.lean
af36d53afaf122ca4d0e82772706b5a4e3ece6c30f9c28b8ef5606da5ac4875b  Collatz/Ledger/MixedResiduesMore.lean
464f1e12f416a6c0f93a2bcbee11e066417c2e7bff4e8cebd9fad57a69dd3278  Collatz/Ledger/BoundedOrbitDensity.lean
f6ded408a5beac308d71330eca27f53699d87de8c21aa27a3c33b05b88214051  Collatz/Ledger/MazurPredecessorDensity.lean
65599b0b2db2eb054e7b45431b5e1eea68bafa14dc933cd47c39ce71aaa66ac8  Collatz/Ledger/BasinDensityBridge.lean
2c15ea97df157d2f2c3e9f1e9241959f33ffc08b2d64203743c69a83b8f1e9c5  Collatz/Ledger/MinimumShortcutScore.lean
96618d9930c851fd97ec3e208bd8f7ff0b67e1fafe966ec938ccf30810c0bfaf  Collatz/Ledger/LastExit.lean
ae425b88c612c5792a19820768dec213e7e1502c7d07c0c4b6cd08d8d241f11c  Collatz/Ledger/ShortcutOddCountMoment.lean
1cd0767d6773fa3317fb73856eafef0014076dfed2e2038b7b744ffd40062124  Collatz/Community/Ledger/OneFamilyReduction.lean
5f5fb54935191609b96c9aa6773b690e5b9b0627996f19aa4df6c4a2dce8f080  Collatz/Community/Ledger/OneFamilyReductionCore.lean
EOF
grep -Fxq 'leanprover/lean4:v4.36.0' lean-toolchain
if [[ ${2:-} != --prepared ]]; then
    lake build Collatz.Reduction Collatz.Ledger.MixedResiduesMore \
      Collatz.Ledger.MazurPredecessorDensity Collatz.Ledger.BoundedOrbitDensity \
      Collatz.Ledger.MinimumShortcutScore Collatz.Ledger.LastExit \
      Collatz.Ledger.ShortcutOddCountMoment Collatz.Community.Ledger.OneFamilyReduction
fi
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
mkdir -p "$out/ATG"
export root out
lake env bash -eu -o pipefail <<'EOF'
export LEAN_PATH="$out:${LEAN_PATH:-}"
while IFS= read -r module; do
    echo "$module.lean"
    lean -j 3 -R "$root" -o "$out/ATG/$module.olean" "$root/ATG/$module.lean"
    echo
done < "$root/modules.txt" | tee "$out/actual"
EOF
diff -u <(cat "$root/axioms.txt"; echo) "$out/actual"
echo "Auxiliary proofs and axiom reports matched."
