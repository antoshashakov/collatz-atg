import ATG.ExitBlock

/-!
# A finite common endpoint and clock test for the boundedness obligation

At each scale one may choose any L ≥ 3X. It suffices for every entry of a
table indexed by an exit value and a clock interval of 27k+1 steps to have
small mass. No assumptions about the existence or type of cycles are used.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

def SmallExitBlocks : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M : ℕ, ∃ k L : ℕ, M ≤ k ∧ 3*2^k ≤ L ∧
    ∀ y j : ℕ, L < y → y ≤ 2*L → j ≤ L →
    RelativeAt (missBlock L k y j) (2^k) ε

theorem first_exit_range {x y j L : ℕ} (hx : x ≤ L)
    (he : firstExit L y j x = true) : L < y ∧ y ≤ 2*L := by
  obtain ⟨hl,hx',hpre⟩ := (exit_spec _ _ _ _).mp he
  refine ⟨hl,?_⟩
  cases j with
  | zero => simp at hx'; omega
  | succ i =>
    have hv := hpre i (by omega)
    rw [iterate_succ_apply',shortcutStep] at hx'
    split at hx' <;> omega

theorem sheltered_mass {δ : ℝ} {a u L B s : ℕ} (ha : 0 < a)
    (hb : 4 < (B:ℝ)*δ) (hu : 6*B ≤ u) (hs : B ≤ s)
    (hl : 3*2^(40*u+s) ≤ L)
    (hm : δ * (↑(2^(40*u) : ℕ) : ℝ) ≤ ((shelteredStarts a u).card : ℝ))
    {y j : ℕ} (he : firstExit L y j a = true) :
    ∃ S : Finset ℕ, (∀ i ∈ S, i < 2^(40*u+s) ∧
       liftBit (2^(40*u+s)) (missBlock L (40*u+s) y j) (i+1) = false) ∧
      δ / (2*(2:ℝ)^s) ≤ (S.card : ℝ) / (↑(2^(40*u+s) : ℕ) : ℝ) := by
  classical
  let U := shelteredStarts a u
  let S := U \ (steep u ∪ early L (40*u))
  refine ⟨S,?_,?_⟩
  · intro i hi
    obtain ⟨hi,hno⟩ := mem_sdiff.mp hi
    obtain ⟨h0,h1⟩ := mem_filter.mp hi
    have hx := mem_range.mp h0
    have ht : oddCount (40*u) (i+1) ≤ 22*u := le_of_not_gt fun h =>
      hno (mem_union_left _ (mem_filter.mpr ⟨h0,h⟩))
    have hp : safePrefix L (40*u) (i+1) := by
      by_contra hh
      exact hno (mem_union_right _ (mem_filter.mpr ⟨h0,hh⟩))
    exact ⟨lt_of_lt_of_le hx (Nat.pow_le_pow_right (by decide) (by omega)),
      mark_lift ha he (by omega) hx hl hp ht h1⟩
  have hcap : (B+1)*2^(40*u) ≤ L := by
    have hle : B+1 ≤ 2^s := by have := Nat.lt_two_pow_self (n := s); omega
    rw [pow_add] at hl
    nlinarith [Nat.mul_le_mul_right (2^(40*u)) hle]
  have hE : (B:ℝ) * (early L (40*u)).card ≤ (2:ℝ)^(40*u) := by
    exact_mod_cast early_bound hcap
  have hT : (B:ℝ) * (steep u).card ≤ (2:ℝ)^(40*u) := by
    exact_mod_cast steep_bound hu
  have hU : (U.card : ℝ) ≤ S.card + ((steep u).card : ℝ) + (early L (40*u)).card := by
    have hsub : U ⊆ S ∪ (steep u ∪ early L (40*u)) := by
      intro x hx
      by_cases e : x ∈ steep u ∪ early L (40*u)
      · exact mem_union_right _ e
      · exact mem_union_left _ (mem_sdiff.mpr ⟨hx,e⟩)
    rw [add_assoc]
    exact_mod_cast (card_le_card hsub).trans ((card_union_le _ _).trans
      (Nat.add_le_add_left (card_union_le _ _) _))
  have hb' : 0 < (B:ℝ) := by
    have hz : 0 < B := Nat.pos_of_ne_zero fun e => by rw [e] at hb; norm_num at hb
    positivity
  have hU' : δ*(2:ℝ)^(40*u) ≤ U.card := by push_cast at hm; exact hm
  have hS : δ * (2:ℝ)^(40*u) ≤ 2*S.card := by
    apply le_of_mul_le_mul_left _ hb'
    nlinarith only [hE,hT,mul_le_mul_of_nonneg_left (hU'.trans hU) hb'.le,
      mul_lt_mul_of_pos_right hb (by positivity : 0 < (2:ℝ)^(40*u))]
  push_cast
  rw [pow_add,div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith only [mul_le_mul_of_nonneg_right hS (by positivity : 0 ≤ (2:ℝ)^s)]

theorem unit_step {x : ℕ} (hx : 0 < x) :
    ∃ i, 0 < collatzStep^[i] x ∧ ¬3 ∣ collatzStep^[i] x := by
  induction x using Nat.strong_induction_on with
  | ind x ih =>
    by_cases h : Even x
    · have := Nat.even_iff.mp h
      obtain ⟨i,hi⟩ := ih (x/2) (by omega) (by omega)
      refine ⟨i+1,?_⟩
      rwa [iterate_succ_apply,collatzStep,ite_eq_left h]
    · refine ⟨1,?_⟩
      rw [iterate_one,collatzStep,ite_eq_right h,Nat.dvd_iff_mod_eq_zero]
      omega

theorem stay_of_small_exit_blocks (h : SmallExitBlocks) : NoDivergentOrbit := by
  intro n hn
  change HasBoundedOrbit n
  by_contra hu
  have hd := (hasUnboundedOrbit_iff_not_hasBoundedOrbit n).mpr hu
  obtain ⟨i,hi,hthree⟩ := unit_step hn
  obtain ⟨a,ha,⟨r,hr⟩,δ,hδ,u₀,hm⟩ := sheltered_anchor hi hthree
  have ha' : HasUnboundedOrbit a := by
    intro R
    obtain ⟨t,ht⟩ := hasUnboundedOrbit_iterate hd i R
    exact ⟨t+r,by rwa [iterate_add_apply,hr]⟩
  obtain ⟨B,hB⟩ := exists_nat_gt (4/δ)
  have hb : 4 < (B:ℝ)*δ := (div_lt_iff₀ hδ).mp hB
  obtain ⟨K,hk,hK⟩ := pick_K (by positivity : 0 < δ / (2*(2:ℝ)^(B+40)))
  have hkpos : 0 < K := by omega
  obtain ⟨k,L,hk',hl,hs⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity) (40*(6*B+u₀)+B+K^2+a)
  have hx : k < 2^k := Nat.lt_two_pow_self
  obtain ⟨y,j,he⟩ := exits_of_unbounded ha' L
  obtain ⟨hy,hy'⟩ := first_exit_range (by omega) he
  have hsmall := hs y j hy hy' (exit_before_cap ha he)
  let u := (k-B)/40
  let s := k-40*u
  have hk0 : 40*u+s = k := by dsimp [s,u]; omega
  have hu : 6*B+u₀ ≤ u := by dsimp [u]; omega
  have hs' : B ≤ s ∧ s ≤ B+40 := by dsimp [s,u]; omega
  rw [← hk0] at hl hsmall
  obtain ⟨S,hS,hrate⟩ := sheltered_mass ha hb (by omega : 6*B ≤ u)
    hs'.1 hl (hm u (by omega)) he
  have hK' : 3 < (K:ℝ) * (δ / (2*(2:ℝ)^s)) := by
    refine hK.trans_le (mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _))
    exact div_le_div_of_nonneg_left hδ.le (by positivity)
      (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by norm_num) hs'.2) (by norm_num))
  refine relative_contradiction hk hK' (by rw [hk0]; omega)
    _ (liftBit_double _ _) S hS hrate ?_
  exact le_trans (by exact_mod_cast liftBit_errors (2^(40*u+s)) (missBlock L (40*u+s) y j)) hsmall

#print axioms first_exit_range
#print axioms sheltered_mass
#print axioms stay_of_small_exit_blocks
end CollatzConjecture.ATG.Hankel
