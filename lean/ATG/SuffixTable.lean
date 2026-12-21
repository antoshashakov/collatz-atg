import ATG.SuffixMoment

/-!
# The moment on actual matrix addresses

The sum at each cell may be clipped at a scale tending to infinity. It suffices
for the mean of their sum to stay bounded by one fixed constant along
arbitrarily large matrix sizes and clocks.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

noncomputable def tableMoment (k t : ℕ) : ℝ :=
  ∑ p ∈ (range (2^k)) ×ˢ (range (2^k/32)),
    min (k : ℝ) (suffixCost k t (2^k+p.1+p.2))

def BoundedTableMoment : Prop :=
  ∃ C : ℝ, 0 < C ∧ ∀ M : ℕ, ∃ k t : ℕ, M ≤ k ∧ 28*k ≤ t ∧
    tableMoment k t ≤ C * (↑(2^k : ℕ) : ℝ) * (↑(2^k/32 : ℕ) : ℝ)

theorem cost_large {k t x b : ℕ} (h : suffixPass k t (b^2) x = false) :
    (b:ℝ) ≤ suffixCost k t x := by
  unfold suffixPass at h
  rw [decide_eq_false_iff_not] at h
  push Not at h
  obtain ⟨i,hi⟩ := h
  have h' : (b:ℝ)^2 * 2^(t-i.val) <
      (3:ℝ)^shortcutOddCount (t-i.val) (shortcutStep^[i.val] x) := by exact_mod_cast hi
  have hl : (b:ℝ) < gain (t-i.val) (shortcutStep^[i.val] x) := by
    rw [gain,Real.lt_sqrt (by positivity),lt_div_iff₀ (by positivity)]
    exact h'
  exact hl.le.trans (single_le_sum (f := fun j => gain (t-j) (shortcutStep^[j] x))
    (fun _ _ => gain_nonneg _ _) (mem_range.mpr i.isLt))

theorem clipped_cost {k t b : ℕ} (hb : b ≤ k) :
    (b:ℝ) * ((errors (suffixPass k t (b^2)) (2^k)).card : ℝ) ≤ tableMoment k t := by
  let f : ℕ × ℕ → ℝ := fun p => min (k:ℝ) (suffixCost k t (2^k+p.1+p.2))
  calc
    _ = ∑ _p ∈ errors (suffixPass k t (b^2)) (2^k), (b:ℝ) := by
      rw [sum_const,nsmul_eq_mul,mul_comm]
    _ ≤ ∑ p ∈ errors (suffixPass k t (b^2)) (2^k), f p := by
      apply sum_le_sum
      intro p hp
      exact le_min (by exact_mod_cast hb) (cost_large (mem_filter.mp hp).2)
    _ ≤ tableMoment k t := by
      unfold tableMoment
      exact sum_le_sum_of_subset_of_nonneg (filter_subset _ _)
        (fun _ _ _ => le_min (by positivity) (suffixCost_nonneg _ _ _))

theorem tight_of_table_moment (h : BoundedTableMoment) : TightSuffix := by
  obtain ⟨C,hC,h⟩ := h
  intro ε hε
  obtain ⟨b,hb⟩ := exists_nat_gt (C/ε)
  have hb' : (0:ℝ) < b := (div_pos hC hε).trans hb
  have hc := (div_lt_iff₀ hε).mp hb
  refine ⟨b^2,by exact_mod_cast pow_pos hb' 2,?_⟩
  intro M
  obtain ⟨k,t,hk,ht,hk'⟩ := h (M+b)
  refine ⟨k,t,by omega,ht,?_⟩
  apply le_of_mul_le_mul_left _ hb'
  refine (clipped_cost (t:=t) (by omega : b ≤ k)).trans (hk'.trans ?_)
  rw [← mul_assoc,← mul_assoc]
  gcongr

theorem stay_of_table_moment (h : BoundedTableMoment) : NoDivergentOrbit :=
  stay_of_tight_suffix (tight_of_table_moment h)

#print axioms cost_large
#print axioms clipped_cost
#print axioms tight_of_table_moment
#print axioms stay_of_table_moment
end CollatzConjecture.ATG.Hankel
