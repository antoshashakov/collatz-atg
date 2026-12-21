import ATG.RecordPrice

/-!
# One interval for every start with the same endpoint and both clocks

The cost used here is the sum of inverse heights over the actual segment.
The short-clock bound uses only strictness. A local count for longer
words is a separate explicit hypothesis.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

noncomputable def clockCentre (d p y : ℕ) : ℝ := (2:ℝ)^d * y / 3^p

noncomputable def pathBill (d x : ℕ) : ℝ :=
  ∑ i ∈ range d, (1:ℝ)/(3*(shortcutStep^[i] x : ℝ))

def InClockFibre (d p y x : ℕ) : Prop :=
  0 < x ∧ shortcutStep^[d] x = y ∧ shortcutOddCount d x = p

def StrictTo (d x : ℕ) : Prop := ∀ i, 0 < i → i ≤ d → 0 < parityScore i x

theorem InClockFibre.score {d p y x : ℕ} (h : InClockFibre d p y x) :
    shortcutEndpointScore d x = clockCentre d p y := by
  rw [shortcutEndpointScore,h.2.1,h.2.2,clockCentre]

theorem InClockFibre.above {d p y x : ℕ} (h : InClockFibre d p y x) :
    (x:ℝ) ≤ clockCentre d p y := by
  rw [← h.score]
  have hh := shortcutEndpointScore_mono x (Nat.zero_le d)
  simpa [shortcutEndpointScore, shortcutOddCount] using hh

theorem InClockFibre.width {d p y x : ℕ} (h : InClockFibre d p y x) :
    clockCentre d p y - x ≤ clockCentre d p y * pathBill d x := by
  have hz : 0 ≤ clockCentre d p y := (Nat.cast_nonneg x).trans h.above
  conv_lhs => rw [← h.score, shortcutEndpointScore_eq_sum, add_sub_cancel_left]
  rw [pathBill,mul_sum]
  refine sum_le_sum fun i hi => ?_
  have hx : (0:ℝ) < shortcutStep^[i] x := by exact_mod_cast shortcut_pos h.1 i
  have hb : shortcutEndpointScore i x ≤ clockCentre d p y :=
    (shortcutEndpointScore_mono x (mem_range.mp hi).le).trans h.score.le
  split
  · positivity
  calc
    _ = shortcutEndpointScore i x * (1 / (3*(shortcutStep^[i] x : ℝ))) := by
      rw [shortcutEndpointScore, pow_succ]
      field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_right hb (by positivity)

theorem clock_interval {d p y : ℕ} {S : Finset ℕ} {D : ℝ}
    (hs : ∀ x ∈ S, InClockFibre d p y x)
    (hb : ∀ x ∈ S, pathBill d x ≤ D) :
    ∀ x ∈ S, ∀ z ∈ S, (x:ℝ) - z ≤ clockCentre d p y * D := by
  intro x hx z hz
  have hp : 0 ≤ clockCentre d p y := (Nat.cast_nonneg x).trans (hs x hx).above
  exact le_trans (sub_le_sub (hs x hx).above (le_refl (z:ℝ)))
    ((hs z hz).width.trans (mul_le_mul_of_nonneg_left (hb z hz) hp))

theorem short_summand {K d i x : ℕ} (hd : d ≤ 5*K/3) (hi : i < d)
    (h : StrictTo d x) :
    (2:ℝ)^i / 3^(shortcutOddCount i x + 1) ≤ 2^(K/4+1) := by
  have hv : 2*i ≤ 3*(shortcutOddCount i x + 1) + 2*(K/4+1) := by
    by_cases hh : i = 0
    · omega
    have hp := h i (by omega) hi.le
    unfold parityScore at hp
    omega
  let n := shortcutOddCount i x + 1
  have hnat : (2^i : ℕ)^2 ≤ (3^n * 2^(K/4+1))^2 := by
    calc
      _ = 2^(2*i) := by rw [← pow_mul,mul_comm]
      _ ≤ 2^(3*n+2*(K/4+1)) := Nat.pow_le_pow_right (by decide) hv
      _ = (2^3)^n*(2^(K/4+1))^2 := by
        rw [pow_add, pow_mul, mul_comm 2 (K/4+1), pow_mul]
      _ ≤ (3^2)^n*(2^(K/4+1))^2 :=
        Nat.mul_le_mul_right _ (Nat.pow_le_pow_left (by decide) n)
      _ = _ := by rw [mul_pow,← pow_mul,← pow_mul,mul_comm 2 n,pow_mul 3 n 2]
  have hn : 2^i ≤ 3^n * 2^(K/4+1) := (Nat.pow_le_pow_iff_left (by decide : 2 ≠ 0)).mp hnat
  rw [div_le_iff₀ (by positivity),mul_comm]
  dsimp [n] at hn
  exact_mod_cast hn

theorem short_width {K d p y x : ℕ} (hd : d ≤ 5*K/3)
    (hf : InClockFibre d p y x) (h : StrictTo d x) :
    clockCentre d p y - x ≤ (16:ℝ) * 2^(K/2) := by
  rw [← hf.score, shortcutEndpointScore_eq_sum, add_sub_cancel_left]
  calc
    _ ≤ ∑ _i ∈ range d, (2:ℝ)^(K/4+1) := by
      refine sum_le_sum fun i hi => ?_
      split
      · positivity
      exact short_summand hd (mem_range.mp hi) h
    _ = (d:ℝ)*2^(K/4+1) := by simp
    _ ≤ _ := by
      have hl := Nat.lt_two_pow_self (n:=K/4)
      have hd' : d ≤ 8*2^(K/4) := by omega
      have hp : d*2^(K/4+1) ≤ 16*2^(K/2) := by
        calc
          _ ≤ 8*2^(K/4)*2^(K/4+1) := Nat.mul_le_mul_right _ hd'
          _ = 16*2^(K/4+K/4) := by rw [pow_succ, pow_add]; ring
          _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) (by omega))
      exact_mod_cast hp

def LocalRecordCount (K C : ℕ) : Prop :=
  ∀ S : Finset ℕ, (∀ x ∈ S, ∀ z ∈ S, x < z + 2^K) →
    (∀ x ∈ S, StrictTo (5*K/3) x) → S.card ≤ C

theorem short_card {K d p y : ℕ} {S : Finset ℕ}
    (hd : d ≤ 5*K/3) (hf : ∀ x ∈ S, InClockFibre d p y x)
    (hs : ∀ x ∈ S, StrictTo d x) : S.card ≤ 16*2^(K/2)+1 := by
  rcases S.eq_empty_or_nonempty with he|hn
  · simp [he]
  let z := S.min' hn
  have hz : z ∈ S := S.min'_mem hn
  have hsub : S ⊆ Icc z (z + 16*2^(K/2)) := by
    intro x hx
    refine mem_Icc.mpr ⟨S.min'_le x hx,?_⟩
    have hw := short_width hd (hf z hz) (hs z hz)
    have ha := (hf x hx).above
    have hu : (x:ℝ) ≤ z + 16*2^(K/2) := by linarith
    exact_mod_cast hu
  have hc := card_le_card hsub
  rw [Nat.card_Icc] at hc
  omega

theorem strict_clock_card {K C d p y : ℕ} {S : Finset ℕ} {D : ℝ}
    (hm : LocalRecordCount K C) (hf : ∀ x ∈ S, InClockFibre d p y x)
    (hs : ∀ x ∈ S, StrictTo d x) (hb : ∀ x ∈ S, pathBill d x ≤ D)
    (hz : clockCentre d p y * D < 2^K) :
    S.card ≤ max C (16*2^(K/2)+1) := by
  by_cases ht : d ≤ 5*K/3
  · exact (short_card ht hf hs).trans (le_max_right _ _)
  apply le_trans _ (le_max_left _ _)
  apply hm S
  · intro x hx z hz'
    have h := (clock_interval hf hb x hx z hz').trans_lt hz
    have h' : (x:ℝ) < z + 2^K := by linarith
    exact_mod_cast h'
  intro x hx j hj hi
  exact hs x hx j hj (by omega)

#print axioms short_card
#print axioms strict_clock_card

#print axioms InClockFibre.score
#print axioms InClockFibre.above
#print axioms InClockFibre.width
#print axioms clock_interval
#print axioms short_summand
#print axioms short_width
end CollatzConjecture.ATG.Hankel
