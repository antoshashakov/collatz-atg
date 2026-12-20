import ATG.Targets

/-!
# Relative error for the all-ones approximation

The squared Frobenius error counts pairs, including repeated occurrences
of the same failed input in a Hankel window. This finite argument moves
small failed starts into the octave without a logarithmic loss.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset

def failures (b : ℕ → Bool) (X : ℕ) : Finset ℕ :=
  (range X).filter (fun i => b (X+i) = false)

def errors (b : ℕ → Bool) (X : ℕ) : Finset (ℕ × ℕ) :=
  ((range X) ×ˢ (range (X/32))).filter (fun ij => b (X+ij.1+ij.2) = false)

theorem trim_left (b : ℕ → Bool) {X B : ℕ} (hb : B ≤ X/32) :
    B * (failures b X).card ≤ B^2 + (errors b X).card := by
  let s := failures b X
  have hlo : (s.filter (fun i => i < B)).card ≤ B := by
    conv_rhs => rw [← card_range B]
    exact card_le_card fun _ hi => mem_range.mpr (mem_filter.mp hi).2
  let t := s.filter (fun i => ¬ i < B)
  have hhi : B * t.card ≤ (errors b X).card := by
    rw [← card_range B, ← card_product]
    apply card_le_card_of_injOn (fun ji => (ji.2-ji.1, ji.1))
    · rintro ⟨j,i⟩ h
      obtain ⟨hj,hi⟩ := mem_product.mp h
      have hj' : j < B := mem_range.mp hj
      obtain ⟨hf,hb'⟩ := mem_filter.mp hi
      obtain ⟨hx,he⟩ := mem_filter.mp hf
      have hx' : i < X := mem_range.mp hx
      apply mem_filter.mpr
      constructor
      · exact mem_product.mpr ⟨mem_range.mpr (by dsimp; omega),mem_range.mpr (by dsimp; omega)⟩
      · change b (X+(i-j)+j) = false
        change b (X+i) = false at he
        change ¬i < B at hb'
        rwa [show X+(i-j)+j = X+i by omega]
    · rintro ⟨j,i⟩ h ⟨j',i'⟩ h' he
      simp only [mem_coe, t, mem_product, mem_range, mem_filter] at h h'
      simp only [Prod.mk.injEq] at he ⊢
      omega
  have ht := card_filter_add_card_filter_not (s := s) (fun i => i < B)
  change B * s.card ≤ _
  rw [← ht, Nat.mul_add, pow_two]
  exact Nat.add_le_add (Nat.mul_le_mul_left B hlo) hhi

open scoped Classical in
noncomputable def liftTime (X y : ℕ) : ℕ :=
  if h : ∃ t : ℕ, X ≤ 2^t * y then Nat.find h else 0

theorem liftTime_spec (b : ℕ → Bool) {X y K : ℕ}
    (hd : ∀ z, 0 < z → z < X → b (2*z) = b z)
    (hy : 0 < y) (hx : y ≤ X) (hk : X < K*y) (hbad : b y = false) :
    liftTime X y < K ∧ X ≤ 2^liftTime X y * y ∧
      2^liftTime X y * y < 2*X ∧ b (2^liftTime X y * y) = false := by
  have hk0 : 0 < K := Nat.pos_of_mul_pos_right (by omega : 0 < K*y)
  have hk1 : K ≤ 2^(K-1) := by
    have := Nat.lt_two_pow_self (n := K-1)
    omega
  have ht : X ≤ 2^(K-1)*y := le_trans hk.le (Nat.mul_le_mul_right _ hk1)
  have h : ∃ t : ℕ, X ≤ 2^t * y := ⟨K-1,ht⟩
  rw [liftTime, dite_eq_left h]
  refine ⟨lt_of_le_of_lt (Nat.find_min' h ht) (by omega), Nat.find_spec h, ?_, ?_⟩
  · cases e : Nat.find h with
    | zero => simp only [pow_zero,one_mul]; omega
    | succ j =>
      have hj : 2^j*y < X := lt_of_not_ge (Nat.find_min h (show j < Nat.find h by omega))
      rw [pow_succ',mul_assoc]
      omega
  · suffices ∀ i, i ≤ Nat.find h → b (2^i*y) = false from this _ le_rfl
    intro i
    induction i with
    | zero => intro _; simpa using hbad
    | succ i ih =>
      intro hi
      have hi' : 2^i*y < X := lt_of_not_ge (Nat.find_min h hi)
      rw [pow_succ',mul_assoc,hd _ (by positivity) hi']
      exact ih (by omega)

theorem lift_count (b : ℕ → Bool) {X K : ℕ} (hk : 0 < K)
    (hd : ∀ z, 0 < z → z < X → b (2*z) = b z)
    (s : Finset ℕ) (hs : ∀ j ∈ s, j < X ∧ b (j+1) = false) :
    s.card ≤ X/K + K * (failures b X).card := by
  have hlo : (s.filter (fun j => K*(j+1) ≤ X)).card ≤ X/K := by
    rw [← card_range (X/K)]
    apply card_le_card
    intro j hj
    apply mem_range.mpr
    apply (Nat.le_div_iff_mul_le hk).mpr
    rw [mul_comm]
    exact (mem_filter.mp hj).2
  let t := s.filter (fun j => ¬K*(j+1) ≤ X)
  have spec : ∀ j ∈ t, liftTime X (j+1) < K ∧ X ≤ 2^liftTime X (j+1) * (j+1) ∧
      2^liftTime X (j+1) * (j+1) < 2*X ∧ b (2^liftTime X (j+1) * (j+1)) = false := by
    intro j hj
    obtain ⟨hs',he⟩ := mem_filter.mp hj
    obtain ⟨h1,h2⟩ := hs j hs'
    exact liftTime_spec b hd (by omega) h1 (by omega) h2
  have hhi : t.card ≤ K * (failures b X).card := by
    rw [← card_range K, ← card_product]
    apply card_le_card_of_injOn (fun j =>
      (liftTime X (j+1),2^liftTime X (j+1) * (j+1)-X))
    · intro j hj
      obtain ⟨ha,hb,hc,hf⟩ := spec j hj
      apply mem_product.mpr
      refine ⟨mem_range.mpr ha,mem_filter.mpr ⟨mem_range.mpr (by dsimp; omega), ?_⟩⟩
      dsimp
      rwa [Nat.add_sub_of_le hb]
    · intro i hi j hj h
      have hi' := (spec i hi).2.1
      have hj' := (spec j hj).2.1
      obtain ⟨he,hf⟩ := Prod.mk.inj h
      rw [he] at hi' hf
      have : 2^liftTime X (j+1)*(i+1) = 2^liftTime X (j+1)*(j+1) := by omega
      exact Nat.add_right_cancel (Nat.mul_left_cancel (by positivity) this)
  rw [← card_filter_add_card_filter_not (s := s) (fun j => K*(j+1) ≤ X)]
  exact Nat.add_le_add hlo hhi

/-- Every failed input in the prefix costs error in the overlapping window.
K may be large but remains fixed as X grows. -/
theorem fail_rate (b : ℕ → Bool) {X K : ℕ} (hk : 32 ≤ K) (hx : K^2 ≤ X)
    (hd : ∀ z, 0 < z → z < X → b (2*z) = b z)
    (s : Finset ℕ) (hs : ∀ j ∈ s, j < X ∧ b (j+1) = false)
    (he : 4*K^4 * (errors b X).card ≤ X^2) :
    K*s.card ≤ 3*X := by
  let B := X / (K^2)
  have hk0 : 0 < K := by omega
  have h2 : 0 < K^2 := by positivity
  have hb0 : 0 < B := Nat.div_pos hx h2
  have hb : B ≤ X/32 := Nat.div_le_div_left (by nlinarith) (by decide)
  have hB : K^2 * B ≤ X := Nat.mul_div_le X _
  have hX : X ≤ 2*K^2*B := by
    have h1 : X < K^2*(B+1) := Nat.lt_mul_div_succ X h2
    have h2 := Nat.mul_le_mul_left (K^2) (show B+1 ≤ 2*B by omega)
    nlinarith
  have he' : (errors b X).card ≤ B^2 := by
    apply Nat.le_of_mul_le_mul_left _ (by positivity : 0 < 4*K^4)
    calc
      _ ≤ X^2 := he
      _ ≤ (2*K^2*B)^2 := Nat.pow_le_pow_left hX _
      _ = _ := by ring
  have htrim := trim_left b hb
  have hf : (failures b X).card ≤ 2*B := by
    apply Nat.le_of_mul_le_mul_left _ hb0
    nlinarith
  have hcard := lift_count b hk0 hd s hs
  calc
    _ ≤ K*(X/K + K*(2*B)) := Nat.mul_le_mul_left _ (hcard.trans
      (Nat.add_le_add_left (Nat.mul_le_mul_left K hf) _))
    _ = K*(X/K) + 2*(K^2*B) := by ring
    _ ≤ _ := by have := Nat.mul_div_le X K; omega

/-- Squared Frobenius error can be relatively arbitrarily small
along a cofinal sequence of windows. -/
def SmallOnesError (b : ℕ → ℕ → Bool) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M : ℕ, ∃ X, M ≤ X ∧
    ((errors (b X) X).card : ℝ) ≤ ε * X * ((X/32 : ℕ) : ℝ)

/-- A uniform comparison with any failed fraction δ. -/
theorem relative_contradiction {δ : ℝ} {K X : ℕ}
    (hk : 32 ≤ K) (hkδ : 3 < (K : ℝ)*δ) (hx : K^2 ≤ X)
    (b : ℕ → Bool) (hd : ∀ z, 0 < z → z < X → b (2*z) = b z)
    (s : Finset ℕ) (hs : ∀ j ∈ s, j < X ∧ b (j+1) = false)
    (hm : δ ≤ (s.card : ℝ) / X)
    (he : ((errors b X).card : ℝ) ≤ (1 / (4*(K : ℝ)^4)) * X * ((X/32 : ℕ) : ℝ)) :
    False := by
  have hk' : 0 < K := by omega
  have hx' : 0 < (X : ℝ) := by exact_mod_cast lt_of_lt_of_le (by positivity : 0 < K^2) hx
  have hN : ((X/32 : ℕ) : ℝ) ≤ X := by exact_mod_cast Nat.div_le_self X 32
  have hε := he.trans (mul_le_mul_of_nonneg_left hN (by positivity))
  have hn : 4*K^4 * (errors b X).card ≤ X^2 := by
    have hd' : 0 < 4*(K : ℝ)^4 := by positivity
    have hmul := mul_le_mul_of_nonneg_left hε hd'.le
    have he' : 4*(K : ℝ)^4 * (1/(4*(K : ℝ)^4) * X * X) = (X : ℝ)^2 := by field_simp
    rw [he'] at hmul
    exact_mod_cast hmul
  have hh : (K : ℝ) * s.card ≤ 3 * (X : ℝ) := by
    exact_mod_cast fail_rate b hk hx hd s hs hn
  have h1 := mul_le_mul_of_nonneg_left ((le_div_iff₀ hx').mp hm) (Nat.cast_nonneg K)
  have h2 := mul_lt_mul_of_pos_right hkδ hx'
  linarith

theorem pick_K {δ : ℝ} (hδ : 0 < δ) : ∃ K : ℕ, 32 ≤ K ∧ 3 < (K : ℝ)*δ := by
  obtain ⟨k,hk⟩ := exists_nat_gt (3/δ)
  refine ⟨k+32, by omega, (div_lt_iff₀ hδ).mp ?_⟩
  push_cast
  linarith

#print axioms relative_contradiction
#print axioms fail_rate
#print axioms lift_count
#print axioms trim_left
end CollatzConjecture.ATG.Hankel
