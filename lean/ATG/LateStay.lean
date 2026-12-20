import ATG.OnesError
import ATG.SlopeStop

/-!
# Relative error after correcting every early exit

Arbitrarily small relative mass of trajectories which survive the first k
shortcuts and later exit, for one chosen L ≥ 3·2^k at each selected scale,
implies the official boundedness step. This only uses the formal positive
predecessor theorem and the finite slope bound.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

def prefixBit (L k x : ℕ) : Bool :=
  decide (∀ i : Fin (k+1), shortcutStep^[i.val] x ≤ L)

theorem prefix_spec (L k x : ℕ) : prefixBit L k x = true ↔ safePrefix L k x := by
  rw [prefixBit,decide_eq_true_eq]
  exact ⟨fun h i hi => h ⟨i,by omega⟩, fun h i => h i.val (by omega)⟩

def matchPrefix (L k x : ℕ) : Bool := (prefixBit L k x == stayBit L x)

theorem late_iff {x : ℕ} (L k : ℕ) (hx : 0 < x) :
    matchPrefix L k x = false ↔ safePrefix L k x ∧ stayBit L x = false := by
  have h : stayBit L x = true → prefixBit L k x = true := fun h =>
    (prefix_spec _ _ _).mpr (fun i _ => (stay_spec L hx).mp h i)
  rw [matchPrefix,← prefix_spec]
  cases h₁ : prefixBit L k x <;> cases h₂ : stayBit L x <;> simp_all

theorem safe_double {L k x : ℕ} (h : safePrefix L k x) (hx : 2*x ≤ L) :
    safePrefix L (k+1) (2*x) := by
  rintro (_|i) hi
  · exact hx
  · rw [iterate_succ_apply,shortcutStep,ite_eq_left (show Even (2*x) from ⟨x,by omega⟩),
      Nat.mul_div_cancel_left _ (by omega)]
    exact h i (by omega)

theorem safe_shift {L k x : ℕ} (s : ℕ) (h : safePrefix L k x) (hx : 2^s*x ≤ L) :
    safePrefix L (k+s) (2^s*x) := by
  induction s with
  | zero => simpa using h
  | succ s ih =>
    rw [pow_succ',mul_assoc] at hx ⊢
    exact safe_double (ih (by omega)) hx

open scoped Classical in
noncomputable def liftBit (X : ℕ) (b : ℕ → Bool) (x : ℕ) : Bool :=
  !decide (∃ i : ℕ, X ≤ 2^i*x ∧ 2^i*x < 2*X ∧ b (2^i*x) = false)

theorem liftBit_off (X : ℕ) (b : ℕ → Bool) (x : ℕ) :
    liftBit X b x = false ↔ ∃ i : ℕ, X ≤ 2^i*x ∧ 2^i*x < 2*X ∧ b (2^i*x) = false := by
  simp [liftBit]

theorem liftBit_double (X : ℕ) (b : ℕ → Bool) (x : ℕ) (_ : 0 < x) (hx : x < X) :
    liftBit X b (2*x) = liftBit X b x := by
  suffices liftBit X b (2*x) = false ↔ liftBit X b x = false by
    cases ha : liftBit X b (2*x) <;> cases hb : liftBit X b x <;> simp_all
  rw [liftBit_off,liftBit_off]
  constructor
  · rintro ⟨i,h⟩
    exact ⟨i+1,by rwa [pow_succ,mul_assoc]⟩
  · rintro ⟨_|i,h⟩
    · simp only [pow_zero,one_mul] at h
      omega
    · exact ⟨i,by rwa [pow_succ,mul_assoc] at h⟩

theorem liftBit_errors (X : ℕ) (b : ℕ → Bool) :
    (errors (liftBit X b) X).card ≤ (errors b X).card := by
  apply card_le_card
  rintro ⟨i,j⟩ h
  obtain ⟨hij,hx⟩ := mem_filter.mp h
  apply mem_filter.mpr
  refine ⟨hij,?_⟩
  obtain ⟨_|t,_,ht,hb⟩ := (liftBit_off X b (X+i+j)).mp hx
  · simpa using hb
  · rw [pow_succ',mul_assoc] at ht
    have hp : X+i+j ≤ 2^t*(X+i+j) := Nat.le_mul_of_pos_left _ (by positivity)
    omega

theorem stay_scale {x L : ℕ} (hx : 0 < x) (s : ℕ) (hs : 2^s*x ≤ L) :
    stayBit L (2^s*x) = stayBit L x := by
  induction s with
  | zero => simp
  | succ s ih =>
    rw [pow_succ',mul_assoc] at hs ⊢
    rw [stay_internal L _ (by positivity) hs,shortcutStep,
      ite_eq_left (show Even (2*(2^s*x)) from ⟨2^s*x,by omega⟩),
      Nat.mul_div_cancel_left _ (by omega)]
    exact ih (by omega)

theorem liftBit_late {x L d s : ℕ} (hx : 0 < x) (hy : x ≤ 2^d)
    (hl : 3*2^(d+s) ≤ L) (hs : safePrefix L d x) (hu : HasUnboundedOrbit x) :
    liftBit (2^(d+s)) (matchPrefix L (d+s)) x = false := by
  have ha : 2^s*x ≤ 2^(d+s) := by
    rw [add_comm,pow_add]
    exact Nat.mul_le_mul_left _ hy
  have hp : 0 < 2^s*x := by positivity
  have hk : 2^(d+s) < (2^(d+s)+1)*(2^s*x) :=
    lt_of_lt_of_le (Nat.lt_succ_self _) (Nat.le_mul_of_pos_right _ hp)
  obtain ⟨_,hlo,hhi,_⟩ := liftTime_spec (fun _ => false) (fun _ _ _ => rfl) hp ha hk rfl
  let t := liftTime (2^(d+s)) (2^s*x)
  have h0 : 2^(d+s) ≤ 2^(s+t)*x := by rwa [add_comm s t,pow_add (2:ℕ) t s,mul_assoc]
  have h1 : 2^(s+t)*x < 2*2^(d+s) := by rwa [add_comm s t,pow_add,mul_assoc]
  have h2 : 2^(s+t)*x ≤ L := by omega
  apply (liftBit_off _ _ _).mpr
  refine ⟨s+t,h0,h1,(late_iff _ _ (by positivity)).mpr ⟨?_,?_⟩⟩
  · exact fun i hi => safe_shift (s+t) hs h2 i (by omega)
  · rw [stay_scale hx _ h2]
    by_contra! e
    have hb := (stay_spec L hx).mp (by simpa using e)
    obtain ⟨j,hj⟩ := hu (2*L)
    obtain ⟨a,ha|ha⟩ := compare_steps x j <;> have := hb a <;> omega

def SmallLateMass : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M : ℕ, ∃ k L : ℕ, M ≤ k ∧ 3*2^k ≤ L ∧
    RelativeAt (matchPrefix L k) (2^k) ε

theorem late_mass_lower {δ : ℝ} {s d L : ℕ}
    (hδ : 2 < (2:ℝ)^s*δ)
    (hl : 3*2^(d+s) ≤ L) (hm : δ ≤ positiveStartsFraction HasUnboundedOrbit (2^d)) :
    ∃ S : Finset ℕ, (∀ j ∈ S, j < 2^(d+s) ∧
       liftBit (2^(d+s)) (matchPrefix L (d+s)) (j+1) = false) ∧
      δ / (2*(2:ℝ)^s) ≤ (S.card : ℝ) / (↑(2^(d+s) : ℕ) : ℝ) := by
  classical
  let U := (range (2^d)).filter (fun j => HasUnboundedOrbit (j+1))
  let S := U \ early L d
  refine ⟨S,?_,?_⟩
  · intro j hj
    obtain ⟨hu,he⟩ := mem_sdiff.mp hj
    obtain ⟨h0,h1⟩ := mem_filter.mp hu
    have hd := mem_range.mp h0
    have hs : safePrefix L d (j+1) := by
      by_contra hh
      exact he (mem_filter.mpr ⟨h0,hh⟩)
    exact ⟨lt_of_lt_of_le hd (Nat.pow_le_pow_right (by decide) (by omega)),
      liftBit_late (by omega) hd hl hs h1⟩
  have hcap : (2^s+1)*2^d ≤ L := by
    have hp : 0 < 2^s := by positivity
    have h := Nat.mul_le_mul_right (2^d) (show 2^s+1 ≤ 3*2^s by omega)
    rw [pow_add] at hl
    nlinarith
  have he : (2:ℝ)^s * (early L d).card ≤ (2:ℝ)^d := by exact_mod_cast early_bound hcap
  have hm' : δ ≤ (U.card : ℝ) / (↑(2^d : ℕ) : ℝ) := hm
  push_cast at hm'
  have hu := (le_div_iff₀ (by positivity)).mp hm'
  have hs : (U.card : ℝ) ≤ (S.card : ℝ) + (early L d).card := by
    have hsub : U ⊆ S ∪ early L d := by
      intro x hx
      by_cases hh : x ∈ early L d
      · exact mem_union_right _ hh
      · exact mem_union_left _ (mem_sdiff.mpr ⟨hx,hh⟩)
    exact_mod_cast (card_le_card hsub).trans (card_union_le _ _)
  have hf : 2 * ((early L d).card : ℝ) ≤ δ * (2:ℝ)^d := by
    apply le_of_mul_le_mul_left _ (by positivity : 0 < (2:ℝ)^s)
    nlinarith [mul_lt_mul_of_pos_right hδ (by positivity : 0 < (2:ℝ)^d)]
  push_cast
  rw [pow_add,div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right
    (show δ * (2:ℝ)^d ≤ 2*S.card by linarith) (by positivity : 0 ≤ (2:ℝ)^s)]

theorem stay_of_small_late_mass (h : SmallLateMass) : NoDivergentOrbit := by
  intro n hn
  change HasBoundedOrbit n
  by_contra hu
  have hd := (hasUnboundedOrbit_iff_not_hasBoundedOrbit n).mpr hu
  obtain ⟨δ,hδ,M,hm⟩ :=
    unboundedOrbitFraction_eventually_lower_bound positiveUnitPredecessorMass_fromMazur hn hd
  obtain ⟨s,_,hs⟩ := pick_K hδ
  have hp : 2 < (2:ℝ)^s*δ := by
    have ht : (s:ℝ) < (2:ℝ)^s := by exact_mod_cast Nat.lt_two_pow_self (n := s)
    linarith [mul_lt_mul_of_pos_right ht hδ]
  obtain ⟨K,hk,hK⟩ := pick_K (by positivity : 0 < δ / (2*(2:ℝ)^s))
  have hk0 : 0 < K := by omega
  obtain ⟨k,L,hk',hl,he⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity) (M+K^2+s)
  have haux : ∀ i : ℕ, i < 2^i := fun _ => Nat.lt_two_pow_self
  let d := k-s
  have hdk : d+s = k := by dsimp [d]; omega
  rw [← hdk] at hl he
  obtain ⟨S,hS,hr⟩ := late_mass_lower hp hl (hm (2^d) (by have := haux d; omega))
  refine relative_contradiction hk hK (by have := haux (d+s); omega)
    _ (liftBit_double _ _) S hS hr ?_
  exact le_trans (by exact_mod_cast liftBit_errors (2^(d+s)) (matchPrefix L (d+s))) he

#print axioms late_iff
#print axioms late_mass_lower
#print axioms stay_of_small_late_mass
#print axioms liftBit_late
#print axioms liftBit_errors
end CollatzConjecture.ATG.Hankel
