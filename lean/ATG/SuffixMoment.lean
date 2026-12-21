import ATG.LongSuffix

/-!
# A square root moment on final parity words

The terminal quantity has genuinely overlapping addresses. The identity
on complete periods does not assert that later bits on the initial X starts
are distributed like the complete period.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

noncomputable def gain (d x : ℕ) : ℝ :=
  Real.sqrt (3 ^ shortcutOddCount d x / 2 ^ d : ℝ)

noncomputable def suffixCost (k t x : ℕ) : ℝ :=
  ∑ i ∈ range (27*k+1), gain (t-i) (shortcutStep^[i] x)

noncomputable def drift : ℝ := (1 + Real.sqrt 3) / (2 * Real.sqrt 2)

theorem drift_pos : 0 < drift := by unfold drift; positivity

theorem drift_lt_one : drift < 1 := by
  unfold drift
  rw [div_lt_iff₀ (by positivity)]
  have h1 : Real.sqrt 3 < 7/4 := by
    rw [Real.sqrt_lt (by norm_num) (by norm_num)]; norm_num
  have h2 : 7/5 < Real.sqrt 2 := by
    rw [Real.lt_sqrt (by norm_num)]; norm_num
  linarith

theorem shortcut_count_end (d x : ℕ) : shortcutOddCount (d+1) x =
    shortcutOddCount d x + if Even (shortcutStep^[d] x) then 0 else 1 := by
  induction d generalizing x with
  | zero => simp [shortcutOddCount]; congr 1
  | succ d ih =>
      rw [shortcutOddCount,ih,iterate_succ_apply]
      conv => rhs; lhs; rw [shortcutOddCount]
      omega

theorem shortcut_count_eq (d x : ℕ) : shortcutOddCount d x = oddCount d x := by
  induction d with
  | zero => rfl
  | succ d ih => rw [shortcut_count_end,oddCount,ih]

theorem gain_nonneg (d x : ℕ) : 0 ≤ gain d x := Real.sqrt_nonneg _

theorem gain_step (d x : ℕ) :
    gain (d+1) x =
      (if Even (shortcutStep^[d] x) then 1 else Real.sqrt 3) *
        gain d x / Real.sqrt 2 := by
  unfold gain
  rw [shortcut_count_end,pow_add,pow_succ,Real.sqrt_div (by positivity),
      Real.sqrt_mul (by positivity),Real.sqrt_mul (by positivity),
      Real.sqrt_div (by positivity)]
  split <;> simp <;> ring

theorem gain_pair (i d x : ℕ) :
    gain (d+1) (shortcutStep^[i] x) +
    gain (d+1) (shortcutStep^[i] (x+2^(i+d))) =
      2 * drift * gain d (shortcutStep^[i] x) := by
  have hv := (mult_lift i x (2^d)).2
  rw [← pow_add] at hv
  have hp := (mult_lift d (shortcutStep^[i] x) (mult i x))
  rw [hv,mul_comm (mult i x),gain_step,gain_step,hp.2]
  have hc : gain d (shortcutStep^[i] x + 2^d * mult i x) = gain d (shortcutStep^[i] x) := by
    have hc' := hp.1
    rw [mult_eq_count d,mult_eq_count d] at hc'
    have ho := Nat.pow_right_injective (by decide : 2 ≤ 3) hc'
    simp only [gain,shortcut_count_eq,ho]
  rw [hc]
  have he : (mult d (shortcutStep^[i] x) * mult i x) % 2 = 1 := by
    rw [Nat.mul_mod,mult_odd,mult_odd]
  unfold drift
  simp only [Nat.even_iff]
  split_ifs <;> first | omega | ring

theorem gain_period (i d : ℕ) :
    ∑ j ∈ range (2^(i+d)), gain d (shortcutStep^[i] (j+1)) = 2^(i+d) * drift^d := by
  induction d with
  | zero => simp [gain,shortcutOddCount]
  | succ d ih =>
      rw [← add_assoc,pow_succ (2:ℕ),mul_two,sum_range_add,← sum_add_distrib]
      calc
        _ = ∑ j ∈ range (2^(i+d)), 2 * drift * gain d (shortcutStep^[i] (j+1)) := by
          apply sum_congr rfl
          intro j _
          simpa only [show 2^(i+d)+j+1 = j+1+2^(i+d) by omega] using gain_pair i d (j+1)
        _ = _ := by rw [← mul_sum,ih,pow_succ,pow_succ]; ring

theorem suffixCost_nonneg (k t x : ℕ) : 0 ≤ suffixCost k t x :=
  sum_nonneg fun _ _ => gain_nonneg _ _

theorem complete_period_upper {k t : ℕ} (ht : 28*k ≤ t) :
    ∑ j ∈ range (2^t), suffixCost k t (j+1) ≤
      (↑(27*k+1 : ℕ) : ℝ) * (2^t * drift^(t-27*k)) := by
  unfold suffixCost
  rw [sum_comm]
  have he : (↑(27*k+1 : ℕ) : ℝ) * (2^t * drift^(t-27*k)) =
      ∑ _i ∈ range (27*k+1), 2^t * drift^(t-27*k) := by
    rw [sum_const,card_range,nsmul_eq_mul]
  rw [he]
  apply sum_le_sum
  intro i hi
  have hi' := mem_range.mp hi
  have h := gain_period i (t-i)
  rw [Nat.add_sub_of_le (by omega : i ≤ t)] at h
  rw [h]
  exact mul_le_mul_of_nonneg_left
    (pow_le_pow_of_le_one drift_pos.le drift_lt_one.le (by omega)) (by positivity)

#print axioms complete_period_upper
#print axioms drift_lt_one
#print axioms gain_pair
#print axioms gain_period
end CollatzConjecture.ATG.Hankel
