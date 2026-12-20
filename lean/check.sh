#!/usr/bin/env bash
# Usage: lean/check.sh /path/to/collatz-low-clocks [--prepared]
# Pass --prepared only when the two imported Collatz modules are built.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
cd "${1:?supply a checkout of collatz-low-clocks}"
sha256sum --check <<'EOF'
3f95de509caf1979ee02639c15c6eb28db2ba72050067cbecbf73202e195f463  Challenge.lean
00a2624805a8eb1bfca80f702dae37ae312e9c073d86172610f6895ac27d7de9  Collatz/Reduction.lean
af36d53afaf122ca4d0e82772706b5a4e3ece6c30f9c28b8ef5606da5ac4875b  Collatz/Ledger/MixedResiduesMore.lean
EOF
grep -Fxq 'leanprover/lean4:v4.36.0' lean-toolchain
if [[ ${2:-} != --prepared ]]; then
    lake build Collatz.Reduction Collatz.Ledger.MixedResiduesMore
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
