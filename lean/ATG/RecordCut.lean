import ATG.LongSuffix

/-!
# Cutting an actual exit at the last minimum of the parity score

The reverse part has nonpositive score on every suffix. The forward part
is odd at its start and has strictly positive score through first exit.
The denominator 200 is chosen so 2^317 > 3^200. All tests are finite.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

def parityScore (t x : ℕ) : ℤ :=
  317 * (shortcutOddCount t x : ℤ) - 200 * t

def LastLow (x t i : ℕ) : Prop :=
  i ≤ t ∧ (∀ j ≤ i, parityScore i x ≤ parityScore j x) ∧
    ∀ j, i < j → j ≤ t → parityScore i x < parityScore j x

def fullRecord (L a : ℕ) : Bool :=
  decide (0 < a ∧ Odd a ∧ ∃ t : Fin (L+1),
    firstExit L (shortcutStep^[t.val] a) t.val a = true ∧
    ∀ j : Fin t.val, 0 < parityScore (j.val+1) a)

theorem parityScore_zero (x : ℕ) : parityScore 0 x = 0 := by
  simp [parityScore,shortcutOddCount]

theorem parityScore_add (i j x : ℕ) :
    parityScore (i+j) x = parityScore i x + parityScore j (shortcutStep^[i] x) := by
  have h : ∀ i x, shortcutOddCount (i+j) x =
      shortcutOddCount i x + shortcutOddCount j (shortcutStep^[i] x) := by
    intro n
    induction n with
    | zero => intro y; simp [shortcutOddCount]
    | succ n ih =>
      intro y
      rw [Nat.succ_add,shortcutOddCount,shortcutOddCount,iterate_succ_apply,ih]
      omega
  unfold parityScore
  rw [h]
  push_cast
  ring

theorem exists_last_low (x t : ℕ) : ∃ i, LastLow x t i := by
  induction t with
  | zero =>
    refine ⟨0,le_rfl,fun j hj => ?_,fun j hj hj' => by omega⟩
    have : j = 0 := by omega
    rw [this]
  | succ t ih =>
    obtain ⟨i,hi,hl,hr⟩ := ih
    by_cases h : parityScore (t+1) x ≤ parityScore i x
    · refine ⟨t+1,le_rfl,fun j hj => ?_,fun j hj hj' => by omega⟩
      rcases eq_or_lt_of_le hj with e|e
      · rw [e]
      rcases le_or_gt j i with hji|hji
      · exact h.trans (hl j hji)
      exact h.trans (hr j hji (by omega)).le
    refine ⟨i,by omega,hl,fun j hj hj' => ?_⟩
    rcases eq_or_lt_of_le hj' with e|e
    · exact e.symm ▸ lt_of_not_ge h
    exact hr j hj (by omega)

theorem split_suffix_nonpos {x t i : ℕ} (h : LastLow x t i) {d : ℕ} (hd : d ≤ i) :
    parityScore d (shortcutStep^[i-d] x) ≤ 0 := by
  have h1 := h.2.1 (i-d) (by omega)
  have h2 := parityScore_add (i-d) d x
  rw [Nat.sub_add_cancel hd] at h2
  omega

theorem split_prefix_pos {x t i : ℕ} (h : LastLow x t i) {d : ℕ}
    (hd : 0 < d) (he : d ≤ t-i) : 0 < parityScore d (shortcutStep^[i] x) := by
  have h1 := h.2.2 (i+d) (by omega) (by have := h.1; omega)
  rw [parityScore_add] at h1
  omega

theorem record_start_odd {a : ℕ} (h : 0 < parityScore 1 a) : Odd a := by
  by_contra hn
  have : Even a := (Nat.not_odd_iff_even).mp hn
  simp [parityScore,shortcutOddCount,this] at h

theorem record_spec {L a : ℕ} :
    fullRecord L a = true ↔ 0 < a ∧ Odd a ∧ ∃ t : ℕ,
      firstExit L (shortcutStep^[t] a) t a = true ∧
      ∀ j, 0 < j → j ≤ t → 0 < parityScore j a := by
  rw [fullRecord,decide_eq_true_eq]
  constructor
  · rintro ⟨ha,ho,t,he,hp⟩
    refine ⟨ha,ho,t.val,he,fun j hj hj' => ?_⟩
    obtain _|j := j
    · omega
    exact hp ⟨j,by omega⟩
  rintro ⟨ha,ho,t,he,hp⟩
  have ht := exit_before_cap ha he
  exact ⟨ha,ho,⟨t,by omega⟩,he,fun j => hp (j.val+1) (by omega) j.isLt⟩

theorem exit_to_record {x y t L i : ℕ} (hx : 0 < x) (hl : x ≤ L)
    (he : firstExit L y t x = true) (hi : LastLow x t i) :
    i < t ∧ fullRecord L (shortcutStep^[i] x) = true ∧
      firstExit L y (t-i) (shortcutStep^[i] x) = true := by
  obtain ⟨hly,hy,hpre⟩ := (exit_spec _ _ _ _).mp he
  have hit : i < t := by
    have hi' := hi.1
    by_contra! h
    have e : i = t := by omega
    subst i
    cases t with
    | zero => simp at hy; omega
    | succ t =>
      have hs := hpre t (by omega)
      have hp : ¬Even (shortcutStep^[t] x) := by
        intro hpar
        rw [iterate_succ_apply',shortcutStep,ite_eq_left hpar] at hy
        omega
      have hsc := hi.2.1 t (by omega)
      rw [parityScore_add] at hsc
      have hstep : parityScore 1 (shortcutStep^[t] x) = 117 := by
        simp [parityScore,shortcutOddCount,hp]
      omega
  have hs : shortcutStep^[t-i] (shortcutStep^[i] x) = y := by
    rw [← iterate_add_apply,Nat.sub_add_cancel hit.le,hy]
  have he' : firstExit L y (t-i) (shortcutStep^[i] x) = true := by
    refine (exit_spec _ _ _ _).mpr ⟨hly,hs,fun j hj => ?_⟩
    rw [← iterate_add_apply]
    exact hpre _ (by omega)
  refine ⟨hit,record_spec.mpr ⟨shortcut_pos hx i,record_start_odd
    (split_prefix_pos hi (by omega) (by omega)),t-i,?_,fun _ => split_prefix_pos hi⟩, he'⟩
  rw [hs]
  exact he'

#print axioms parityScore_add
#print axioms exists_last_low
#print axioms split_suffix_nonpos
#print axioms split_prefix_pos
#print axioms record_spec
#print axioms exit_to_record
end CollatzConjecture.ATG.Hankel
