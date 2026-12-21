import ATG.ClockWidth
import Collatz.Ledger.ShortcutOddCountMoment

/-!
# A local count for a strict clock group, without a mixed moment assumption

Each word in the group lives in a single interval controlled by its
reciprocal cost. We bound the number of strict words using the complete
dyadic moment. The finite bound is expressed with integer exponents.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset

theorem local_mod_inj {K : ℕ} {S : Finset ℕ} (hw : ∀ x ∈ S, ∀ z ∈ S, x < z + 2^K) :
    Set.InjOn (fun x => x % 2^K) (↑S : Set ℕ) := by
  intro x hx z hz he
  change x % 2^K = z % 2^K at he
  have hxz := hw x hx z hz
  have hzx := hw z hz x hx
  have ax := Nat.mod_add_div x (2^K)
  have az := Nat.mod_add_div z (2^K)
  rcases lt_trichotomy (x/2^K) (z/2^K) with h|h|h
  · have hh := Nat.mul_le_mul_left (2^K) (Nat.succ_le_of_lt h)
    rw [Nat.mul_succ] at hh
    omega
  · rw [he,h] at ax
    omega
  have hh := Nat.mul_le_mul_left (2^K) (Nat.succ_le_of_lt h)
  rw [Nat.mul_succ] at hh
  omega

theorem local_record_moment {K : ℕ} {S : Finset ℕ}
    (hw : ∀ x ∈ S, ∀ z ∈ S, x < z + 2^K)
    (hs : ∀ x ∈ S, StrictTo K x) :
    (S.card : ℝ) * (12/7:ℝ)^((200*K+316)/317) ≤ (19/7:ℝ)^K := by
  let a : ℝ := 12/7
  have ha : 1 ≤ a := by norm_num [a]
  let A := S.image (fun x => x % 2^K)
  have hsub : A ⊆ range (2^K) := by
    intro y hy
    obtain ⟨x, _, rfl⟩ := mem_image.mp hy
    exact mem_range.mpr (Nat.mod_lt _ (by positivity))
  calc
    _ = ∑ _x ∈ S, a^((200*K+316)/317) := by rw [sum_const,nsmul_eq_mul]
    _ ≤ ∑ x ∈ S, a^shortcutOddCount K x := by
      refine sum_le_sum fun x hx => pow_le_pow_right₀ ha ?_
      by_cases hK : K = 0
      · simp [hK]
      have hh := hs x hx K (by omega) le_rfl
      unfold parityScore at hh
      omega
    _ = ∑ x ∈ A, a^shortcutOddCount K x := by
      unfold A
      rw [sum_image (local_mod_inj hw)]
      simp only [shortcutOddCount_mod_pow]
    _ ≤ ∑ x ∈ range (2^K), a^shortcutOddCount K x :=
      sum_le_sum_of_subset_of_nonneg hsub (fun _ _ _ => pow_nonneg (by linarith) _)
    _ = _ := by
      have eq := sum_shortcutOddCount_pow_dyadic a K 1
      rw [mul_one,one_smul,show 1+a=(19/7:ℝ) by norm_num [a]] at eq
      exact eq

set_option exponentiation.threshold 6500 in
set_option maxHeartbeats 1200000 in
theorem tilt_power_comparison :
    (19/7:ℝ)^6340 ≤ 2^6023*(12/7:ℝ)^4000 := by
  have h : (19:ℕ)^6340 * 7^4000 ≤ 2^6023 * 12^4000 * 7^6340 := by decide
  rw [div_pow, div_pow, ← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
  exact_mod_cast h

theorem local_record_power {K : ℕ} {S : Finset ℕ}
    (hw : ∀ x ∈ S, ∀ z ∈ S, x < z + 2^K)
    (hs : ∀ x ∈ S, StrictTo K x) :
    S.card^6340 ≤ 2^(6023*K) := by
  have he := pow_le_pow_left₀ (by positivity) (local_record_moment hw hs) 6340
  rw [mul_pow,← pow_mul,← pow_mul, mul_comm K 6340] at he
  have hi := pow_le_pow_left₀ (by positivity) tilt_power_comparison K
  rw [mul_pow,← pow_mul,← pow_mul,← pow_mul] at hi
  have hh : (S.card : ℝ)^6340 ≤ 2^(6023*K) := by
    apply le_of_mul_le_mul_right _ (by positivity : (0:ℝ) < (12/7:ℝ)^(4000*K))
    refine le_trans ?_ (he.trans hi)
    exact mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by norm_num) (by omega)) (by positivity)
  exact_mod_cast hh


set_option exponentiation.threshold 6500 in
theorem strict_fibre_power {K d p y : ℕ} {S : Finset ℕ} {D : ℝ}
    (hf : ∀ x ∈ S, InClockFibre d p y x)
    (hs : ∀ x ∈ S, StrictTo d x) (hb : ∀ x ∈ S, pathBill d x ≤ D)
    (hz : clockCentre d p y * D < 2^K) :
    S.card^20 ≤ 17^20 * 2^(19*K) := by
  by_cases ht : d ≤ 5*K/3
  · have hcard : S.card ≤ 17*2^(K/2) := by
      have hp : 0 < (2:ℕ)^(K/2) := by positivity
      have hc := short_card ht hf hs
      omega
    apply le_trans (Nat.pow_le_pow_left hcard 20)
    rw [mul_pow,← pow_mul]
    exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by decide) (by omega))
  have hw : ∀ x ∈ S, ∀ z ∈ S, x < z + 2^K := by
    intro x hx z hz'
    have h := (clock_interval hf hb x hx z hz').trans_lt hz
    have h' : (x:ℝ) < z + 2^K := by linarith
    exact_mod_cast h'
  have hc := local_record_power hw (fun x hx j hj hi => hs x hx j hj (by omega))
  have h : S.card^20 ≤ 2^(19*K) := by
    apply (Nat.pow_le_pow_iff_left (by decide : 317 ≠ 0)).mp
    rw [← pow_mul,← pow_mul,show 19*K*317=6023*K by omega]
    exact hc
  exact h.trans (Nat.le_mul_of_pos_left _ (by positivity))

#print axioms strict_fibre_power
#print axioms local_mod_inj
#print axioms local_record_moment
#print axioms tilt_power_comparison
#print axioms local_record_power
end CollatzConjecture.ATG.Hankel
