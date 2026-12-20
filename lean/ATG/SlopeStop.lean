import ATG.FiniteLabels

/-!
# A finite first-exit bound by stopping the shortcut slope

For Y = 2^d and a cap L ≥ (B+1)Y, at most Y/B of the first Y positive
inputs cross L in the first d steps. Every input has its actual low word.
The proof only sums integers over a finite dyadic interval.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

def factor (x : ℕ) := if Even x then 1 else 3

def mult : ℕ → ℕ → ℕ
  | 0, _ => 1
  | t+1, x => factor (shortcutStep^[t] x) * mult t x

theorem factor_step (x h : ℕ) :
    factor (x + 2*h) = factor x ∧
    shortcutStep (x + 2*h) = shortcutStep x + factor x * h := by
  simp only [factor, shortcutStep, Nat.even_iff]
  split_ifs <;> omega

theorem mult_lift (t x q : ℕ) :
    mult t (x+2^t*q) = mult t x ∧
    shortcutStep^[t] (x+2^t*q) = shortcutStep^[t] x + mult t x * q := by
  induction t generalizing q with
  | zero => simp [mult]
  | succ t ih =>
    obtain ⟨ha,hb⟩ := ih (2*q)
    rw [pow_succ, mul_assoc, mult, mult, iterate_succ_apply', iterate_succ_apply',
      ha,hb, show mult t x * (2*q) = 2*(mult t x*q) by ring]
    obtain ⟨hc,hd⟩ := factor_step (shortcutStep^[t] x) (mult t x*q)
    rw [hc,hd,mul_assoc]
    exact ⟨rfl,rfl⟩

theorem mult_odd (t x : ℕ) : mult t x % 2 = 1 := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [mult,Nat.mul_mod,ih]
    simp only [factor]
    split <;> decide

theorem split_mult (t x : ℕ) :
    mult (t+1) x + mult (t+1) (x+2^t) = 4*mult t x := by
  have h := mult_lift t x 1
  simp only [mul_one] at h
  rw [mult,mult,h.1,h.2,← Nat.add_mul]
  have he : factor (shortcutStep^[t] x) + factor (shortcutStep^[t] x + mult t x) = 4 := by
    have ho := mult_odd t x
    simp only [factor,Nat.even_iff]
    split_ifs <;> omega
  rw [he]

theorem mult_bound (t x : ℕ) :
    2^t * shortcutStep^[t] x ≤ mult t x * x + (2^t)^2 := by
  induction t with
  | zero => simp [mult]
  | succ t ih =>
    have h : 2 * shortcutStep (shortcutStep^[t] x) ≤
        factor (shortcutStep^[t] x) * shortcutStep^[t] x + 1 := by
      simp only [factor,shortcutStep]
      split <;> omega
    have hp : 0 < 2^t := by positivity
    have hsq : 2^t ≤ (2^t)^2 := by nlinarith
    rw [pow_succ,iterate_succ_apply',mult]
    have hu := Nat.mul_le_mul_left (2^t) h
    have hf := Nat.mul_le_mul_left (factor (shortcutStep^[t] x)) ih
    by_cases hh : Even (shortcutStep^[t] x)
    · simp only [factor,ite_eq_left hh] at hu hf ⊢
      nlinarith
    · simp only [factor,ite_eq_right hh] at hu hf ⊢
      nlinarith

def crossed (B t x : ℕ) : Prop := ∃ i ≤ t, B*2^i ≤ mult i x

open scoped Classical in
noncomputable def wealth (B t x : ℕ) : ℕ :=
  if crossed B t x then B*2^t else mult t x

theorem wealth_caps (B t x : ℕ) : wealth B t x ≤ B*2^t := by
  rw [wealth]
  split
  · exact le_rfl
  · rename_i h
    exact le_of_not_ge fun hh => h ⟨t,le_rfl,hh⟩

theorem wealth_le_mult {B t x : ℕ} (h : ¬ crossed B t x) :
    wealth B (t+1) x ≤ mult (t+1) x := by
  rw [wealth]
  split
  · rename_i hc
    obtain ⟨i,hi,hb⟩ := hc
    rcases Nat.eq_or_lt_of_le hi with rfl|hlt
    · exact hb
    · exact False.elim (h ⟨i,by omega,hb⟩)
  · exact le_rfl

theorem split_wealth (B t x : ℕ) :
    wealth B (t+1) x + wealth B (t+1) (x+2^t) ≤ 4*wealth B t x := by
  by_cases h : crossed B t x
  · have ha := wealth_caps B (t+1) x
    have hb := wealth_caps B (t+1) (x+2^t)
    rw [show wealth B t x = B*2^t by rw [wealth,ite_eq_left h]]
    rw [pow_succ] at ha hb
    nlinarith
  · have hd : ¬ crossed B t (x+2^t) := by
      rintro ⟨i,hi,hc⟩
      have hh := (mult_lift i x (2^(t-i))).1
      rw [← pow_add,Nat.add_sub_of_le hi] at hh
      exact h ⟨i,hi,hh ▸ hc⟩
    rw [show wealth B t x = mult t x by rw [wealth,ite_eq_right h],← split_mult]
    exact Nat.add_le_add (wealth_le_mult h) (wealth_le_mult hd)

theorem wealth_sum (B t : ℕ) :
    ∑ j ∈ range (2^t), wealth B t (j+1) ≤ (2^t)^2 := by
  induction t with
  | zero =>
    simp only [pow_zero,range_one,sum_singleton,zero_add,wealth,mult]
    split
    · rename_i h
      obtain ⟨i,h,hb⟩ := h
      have : i = 0 := by omega
      subst i
      simpa [mult] using hb
    · simp
  | succ t ih =>
    rw [pow_succ,mul_two,sum_range_add,← sum_add_distrib]
    calc
      _ ≤ ∑ j ∈ range (2^t), 4*wealth B t (j+1) := by
        apply sum_le_sum
        intro j hj
        simpa only [show 2^t+j+1 = j+1+2^t by omega] using split_wealth B t (j+1)
      _ ≤ _ := by rw [← mul_sum]; nlinarith

def safePrefix (L t x : ℕ) : Prop := ∀ i ≤ t, shortcutStep^[i] x ≤ L

theorem no_cross_safe {B L t x : ℕ} (hl : (B+1)*2^t ≤ L) (hx : x ≤ 2^t)
    (hc : ¬ crossed B t x) : safePrefix L t x := by
  intro i hi
  have hm : mult i x ≤ B*2^i := le_of_not_ge fun h => hc ⟨i,hi,h⟩
  have h2 : 2^i ≤ 2^t := Nat.pow_le_pow_right (by decide) hi
  apply Nat.le_of_mul_le_mul_left _ (by positivity : 0 < 2^i)
  have ha := Nat.mul_le_mul hm hx
  have hb := Nat.mul_le_mul_left (2^i) h2
  have hd := Nat.mul_le_mul_left (2^i) hl
  nlinarith [mult_bound i x]

open scoped Classical in
noncomputable def early (L t : ℕ) : Finset ℕ :=
  (range (2^t)).filter (fun j => ¬ safePrefix L t (j+1))

theorem early_bound {B L t : ℕ} (hl : (B+1)*2^t ≤ L) :
    B * (early L t).card ≤ 2^t := by
  classical
  apply Nat.le_of_mul_le_mul_right _ (by positivity : 0 < 2^t)
  calc
    _ = ∑ _j ∈ early L t, B*2^t := by rw [sum_const,smul_eq_mul]; ring
    _ ≤ ∑ j ∈ early L t, wealth B t (j+1) := by
      apply sum_le_sum
      intro j hj
      obtain ⟨hj,hf⟩ := mem_filter.mp hj
      have h : crossed B t (j+1) :=
        of_not_not fun hc => hf (no_cross_safe hl (mem_range.mp hj) hc)
      rw [wealth,ite_eq_left h]
    _ ≤ ∑ j ∈ range (2^t), wealth B t (j+1) :=
      sum_le_sum_of_subset (filter_subset _ _)
    _ ≤ _ := by simpa only [sq] using wealth_sum B t

#print axioms early_bound

#print axioms split_mult
#print axioms mult_bound
#print axioms wealth_sum
end CollatzConjecture.ATG.Hankel
