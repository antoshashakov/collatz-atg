import ATG.Box214Core

/-!
# Kernel checks of the finite-height profile 214 cover

Uses the same residue partition and data as OneFamilyReduction, with the
revised budgets of Box214Core. The public statement quantifies only over
ordinary moves inside the cap. No assumption about higher inputs enters.
-/

namespace CollatzConjecture.ATG.Box214

open OneFamilyReduction (grammar wordStream treeStream Smaller)

set_option maxRecDepth 4096
set_option maxHeartbeats 4500000

/-- Kernel check of 3,173 leaf classes: the subtrees at the listed (address, r, h). -/
theorem ok0 : acceptL grammar 1015 wordStream treeStream [(49062, 0, 2)] = true := by decide +kernel

/-- Kernel check of 2,713 leaf classes: the subtrees at the listed (address, r, h). -/
theorem ok1 : acceptL grammar 1015 wordStream treeStream [(138258, 15, 24)] = true := by decide +kernel

/-- Kernel check of 2,693 leaf classes: the subtrees at the listed (address, r, h). -/
theorem ok2 : acceptL grammar 1015 wordStream treeStream [(178724, 7, 12), (16365, 11, 12)] = true := by decide +kernel

/-- Kernel check of 3,609 leaf classes: the subtrees at the listed (address, r, h). -/
theorem ok3 : acceptL grammar 1015 wordStream treeStream [(81758, 1, 4), (89992, 3, 24)] = true := by decide +kernel

/-- The root row: the whole residue tree is certified. -/
theorem root_row {P : ℕ → Prop} : AtRow P 0 1 :=
  (splitTwo (r := 0) (h := 1) (acceptL_sound ok0 49062 0 2 (by simp)) (splitTwo (r := 1) (h := 2) (acceptL_sound ok3 81758 1 4 (by simp)) (splitThree (r := 3) (h := 4) (splitTwo (r := 3) (h := 12) (acceptL_sound ok3 89992 3 24 (by simp)) (acceptL_sound ok1 138258 15 24 (by simp))) (acceptL_sound ok2 178724 7 12 (by simp)) (acceptL_sound ok2 16365 11 12 (by simp)))))

theorem smaller {P : ℕ → Prop} {n : ℕ} (hn : n % 4 = 3)
    (g : GateBelow P n) : Smaller P n := smaller_of_root root_row n hn g

theorem finite_cover {P : ℕ → Prop} (N : ℕ)
    (inside : ∀ x, 0 < x → x < 2985985 * N → (P x ↔ P (shortcutStep x)))
    (buyers : ∀ k, 144*k + 10 < 196609 * N → (P (144*k+10) ↔ P (1296*k+89))) :
    ∀ n : ℕ, 0 < n → n ≤ N → (P n ↔ P 1) := by
  have g : GateBelow P N := by
    intro X hx
    constructor
    · intro k hk
      by_cases z : k = 0
      · subst k
        simp
      have h := inside (2*k) (by omega) (by omega)
      simpa [shortcutStep] using h
    · intro k hk
      have h := inside (2*k+1) (by omega) (by omega)
      rw [show shortcutStep (2*k+1) = 3*k+2 by
        change (if Even (2*k+1) then _ else _) = _
        rw [ite_eq_right (by rw [Nat.even_iff]; omega)]
        omega] at h
      exact h
    · intro k hk
      exact buyers k (by omega)
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    intro pos hN
    by_cases first : n = 1
    · rw [first]
    have L := g (2*N) (by omega)
    have small : Smaller P n := by
      by_cases he : n % 2 = 0
      · have hnk : n = 2 * (n / 2) := by omega
        refine ⟨n / 2, by omega, by omega, ?_⟩
        calc P n ↔ P (2 * (n / 2)) := by rw [← hnk]
          _ ↔ P (n / 2) := L.even _ (by omega)
      · have hc : n = 4 * (n / 4) + 1 ∨ n = 4 * (n / 4) + 3 := by omega
        rcases hc with h1 | h3
        · have hodd : n = 2 * (2 * (n / 4)) + 1 := by omega
          have hend : 3 * (2 * (n / 4)) + 2 = 2 * (3 * (n / 4) + 1) := by ring
          refine ⟨3 * (n / 4) + 1, by omega, by omega, ?_⟩
          calc P n ↔ P (2 * (2 * (n / 4)) + 1) := by rw [← hodd]
            _ ↔ P (3 * (2 * (n / 4)) + 2) := L.odd _ (by omega)
            _ ↔ P (2 * (3 * (n / 4) + 1)) := by rw [hend]
            _ ↔ P (3 * (n / 4) + 1) := L.even _ (by omega)
        · exact smaller_of_root root_row n (by omega)
            (fun k hk => g k (lt_of_lt_of_le hk (Nat.mul_le_mul_left 2985985 hN)))
    obtain ⟨m, hm, hmn, heq⟩ := small
    exact heq.trans (ih m hmn hm (hmn.le.trans hN))

#print axioms root_row
#print axioms finite_cover
end CollatzConjecture.ATG.Box214
