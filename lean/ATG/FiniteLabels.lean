import ATG.Octaves
import Collatz.Reduction

/-!
# Finite labels and the two official steps

A box test at height L uses only L+1 states, including the starting state.
-/

namespace CollatzConjecture.ATG.Hankel
open Function

theorem shortcut_pos {n : ℕ} (hn : 0 < n) (i : ℕ) : 0 < shortcutStep^[i] n := by
  obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i n
  rw [← hj]
  exact iterate_collatzStep_pos hn j

/-- A prefix of length L+1 in a set of at most L positive values contains
a repeat. Any first failure of P after that prefix occurs earlier as well. -/
theorem in_box_iff (P : ℕ → Prop) {L n : ℕ} (hn : 0 < n)
    (hp : ∀ y, P y → y ≤ L) :
    (∀ i : Fin (L+1), P (shortcutStep^[i.val] n)) ↔
      ∀ i, P (shortcutStep^[i] n) := by
  classical
  refine ⟨fun h => ?_, fun h i => h _⟩
  by_contra! bad
  let k := Nat.find bad
  have hk : ¬ P (shortcutStep^[k] n) := Nat.find_spec bad
  have hlo : L < k := by
    by_contra! e
    exact hk (h ⟨k,by omega⟩)
  let v : Fin (L+1) → Fin L := fun i =>
    ⟨shortcutStep^[i.val] n - 1, by
      have ht := hp _ (h i)
      have ht' := shortcut_pos hn i.val
      omega⟩
  have hni : ¬ Injective v := by
    intro e
    have hcard := Fintype.card_le_of_injective v e
    simp at hcard
  unfold Injective at hni
  push Not at hni
  obtain ⟨a,b,he,hne⟩ := hni
  have he' := congrArg Fin.val he
  simp only [v] at he'
  have ha := shortcut_pos hn a.val
  have hb := shortcut_pos hn b.val
  have hs : shortcutStep^[a.val] n = shortcutStep^[b.val] n := by omega
  have step : ∀ i j, i < j → j ≤ L →
      shortcutStep^[i] n = shortcutStep^[j] n → False := by
    intro i j hij hj hh
    have heq : shortcutStep^[k-j+i] n = shortcutStep^[k] n := by
      rw [iterate_add_apply, hh, ← iterate_add_apply, Nat.sub_add_cancel (by omega : j ≤ k)]
    exact Nat.find_min bad (show k-j+i < k by omega) (heq.symm ▸ hk)
  rcases lt_or_gt_of_ne hne with e|e
  · exact step a.val b.val e (by omega) hs
  · exact step b.val a.val e (by omega) hs.symm

/-- Stay forever in the cap, decided by a finite universal test. -/
def stayBit (L n : ℕ) : Bool :=
  decide (∀ i : Fin (L+1), shortcutStep^[i.val] n ≤ L)

/-- Exit the cap or reach 1, decided by the complementary finite test. -/
def cycleBit (L n : ℕ) : Bool :=
  !decide (∀ i : Fin (L+1), shortcutStep^[i.val] n ≤ L ∧ shortcutStep^[i.val] n ≠ 1)

theorem stay_spec (L : ℕ) {n : ℕ} (hn : 0 < n) :
    stayBit L n = true ↔ ∀ i, shortcutStep^[i] n ≤ L := by
  rw [stayBit, decide_eq_true_eq]
  exact in_box_iff (· ≤ L) hn fun _ hy => hy

theorem cycle_spec (L : ℕ) {n : ℕ} (hn : 0 < n) :
    cycleBit L n = false ↔ ∀ i, shortcutStep^[i] n ≤ L ∧ shortcutStep^[i] n ≠ 1 := by
  simp only [cycleBit, Bool.not_eq_false', decide_eq_true_eq]
  exact in_box_iff (fun y => y ≤ L ∧ y ≠ 1) hn fun _ hy => hy.1

theorem tail_iff (P : ℕ → Prop) (n : ℕ) (hp : P n) :
    (∀ i, P (shortcutStep^[i] n)) ↔ ∀ i, P (shortcutStep^[i] (shortcutStep n)) := by
  refine ⟨fun h i => h (i+1), ?_⟩
  rintro h (_|i)
  · exact hp
  · exact h i

theorem stay_internal (L n : ℕ) (hn : 0 < n) (hb : n ≤ L) :
    stayBit L n = stayBit L (shortcutStep n) := by
  have hpos : 0 < shortcutStep n := shortcut_pos hn 1
  apply Bool.eq_iff_iff.mpr
  rw [stay_spec _ hn, stay_spec _ hpos]
  exact tail_iff (· ≤ L) n hb

theorem cycle_internal (L n : ℕ) (hn : 0 < n) (hb : n ≤ L) :
    cycleBit L n = cycleBit L (shortcutStep n) := by
  have hpos : 0 < shortcutStep n := shortcut_pos hn 1
  suffices e : cycleBit L n = false ↔ cycleBit L (shortcutStep n) = false by
    cases h₁ : cycleBit L n <;> cases h₂ : cycleBit L (shortcutStep n) <;>
      simp_all
  rw [cycle_spec _ hn, cycle_spec _ hpos]
  by_cases e : n = 1
  · subst n
    exact ⟨fun hh => False.elim ((hh 0).2 rfl),
      fun hh => False.elim ((hh 1).2 (by decide))⟩
  exact tail_iff (fun y => y ≤ L ∧ y ≠ 1) n ⟨hb,e⟩

/-- Restoring the omitted even steps costs at most a factor of two. -/
theorem compare_steps (n m : ℕ) : ∃ i, collatzStep^[m] n = shortcutStep^[i] n ∨
    collatzStep^[m] n = 2 * shortcutStep^[i] n := by
  induction m with
  | zero => exact ⟨0, Or.inl rfl⟩
  | succ m ih =>
    obtain ⟨i, hi|hi⟩ := ih
    · refine ⟨i+1, ?_⟩
      rw [iterate_succ_apply', hi, iterate_succ_apply', collatzStep, shortcutStep]
      split
      · exact Or.inl rfl
      · rename_i h
        rw [Nat.even_iff] at h
        omega
    · refine ⟨i, Or.inl ?_⟩
      rw [iterate_succ_apply', hi]
      simp [collatzStep]

#print axioms stay_spec
#print axioms cycle_spec
#print axioms compare_steps

end CollatzConjecture.ATG.Hankel
