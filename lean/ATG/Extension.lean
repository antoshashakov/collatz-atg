import ATG.Propagation

/-!
# A reversible extension of a locally dependent Hankel block
-/
noncomputable section
namespace CollatzConjecture.ATG.Hankel
open Module Finset
variable {K : Type*} [Field K]

/-- The column indexed by j has the X entries indexed from X to 2X-1. -/
def column (f : ℕ → K) (X N : ℕ) (j : Fin N) (i : Fin X) : K := f (X+i.val+j.val)

theorem dependence {f : ℕ → K} {X N : ℕ}
    (h : ¬ LinearIndependent K (column f X N)) :
    ∃ E : LinearRecurrence K, E.order < N ∧
      ∀ n < X, f (X+n+E.order) = ∑ j, E.coeffs j * f (X+n+j.val) := by
  classical
  obtain ⟨c, hc, he⟩ := Fintype.not_linearIndependent_iff.mp h
  obtain ⟨u, hu, hut⟩ := last_support c he
  let a : ℕ → K := fun j => if hj : j < N then c ⟨j, hj⟩ else 0
  let E : LinearRecurrence K := ⟨u.val,fun j => -(c u)⁻¹ * a j.val⟩
  refine ⟨E, u.isLt, ?_⟩
  intro n hn
  have hc' := congrFun hc (⟨n, hn⟩ : Fin X)
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, column, Pi.zero_apply] at hc'
  let b := fun j => a j * f (X+n+j)
  have hrange : ∑ j ∈ range N, b j = 0 := by
    rw [← Fin.sum_univ_eq_sum_range]
    simpa only [b, a, Fin.isLt, dite_true, Fin.eta] using hc'
  have hsmall : ∑ j ∈ range (u.val+1), b j = ∑ j ∈ range N, b j := by
    apply sum_subset (range_mono u.isLt)
    intro j hj hj'
    have hjN := mem_range.mp hj
    have hjl := mt mem_range.mpr hj'
    have hzero : c ⟨j,hjN⟩ = 0 := by
      by_contra bad
      have := hut ⟨j,hjN⟩ bad
      simp at this
      omega
    simp [b,a,hjN,hzero]
  rw [← hsmall, sum_range_succ] at hrange
  have hu' : b u.val = c u * f (X+n+u.val) := by simp [b,a]
  rw [hu'] at hrange
  change f (X+n+u.val) = ∑ j : Fin u.val, (-(c u)⁻¹ * a j.val) * f (X+n+j.val)
  simp_rw [mul_assoc]
  rw [← Finset.mul_sum]
  change f (X+n+u.val) = -(c u)⁻¹ * ∑ j : Fin u.val, b j.val
  rw [Fin.sum_univ_eq_sum_range, eq_neg_of_add_eq_zero_left hrange,
    neg_mul_neg, ← mul_assoc, inv_mul_cancel₀ hu, one_mul]

theorem extend_forward (f : ℕ → K) (X : ℕ) (E : LinearRecurrence K)
    (h : ∀ n < X, f (X+n+E.order) = ∑ j, E.coeffs j * f (X+n+j.val)) :
    ∃ g ∈ E.solSpace, ∀ n < X, g n = f (X+n) := by
  let init : Fin E.order → K := fun j => f (X+j.val)
  let g := E.mkSol init
  have hg : E.IsSolution g := E.is_sol_mkSol _
  refine ⟨g, hg, ?_⟩
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    intro hn
    by_cases he : n < E.order
    · exact E.mkSol_eq_init init ⟨n, he⟩
    obtain ⟨m, rfl⟩ : ∃ m, n = m + E.order := ⟨n - E.order, by omega⟩
    rw [hg m, ← add_assoc, h m (by omega)]
    apply sum_congr rfl
    intro i _
    rw [add_assoc, ih (m+i.val) (by omega) (by omega)]

theorem sol_shift (E : LinearRecurrence K) : E.solSpace.map (pick 1 1) ≤ E.solSpace := by
  rintro _ ⟨g,hg,rfl⟩
  change E.IsSolution g at hg
  intro n
  calc
    pick 1 1 g (n+E.order) = g (n+1+E.order) := by simp; congr 1; omega
    _ = _ := hg (n+1)
    _ = _ := by
      apply sum_congr rfl
      intro j _
      simp [add_assoc,add_comm,add_left_comm]

/-- Any dependence gives a reversible extension agreeing on the full interior
including X+N-1. Its dimension is strictly smaller than the width. -/
theorem extension {f : ℕ → K} {X N : ℕ} (h : ¬ LinearIndependent K (column f X N)) :
    ∃ W : Submodule K (ℕ → K), FiniteDimensional K W ∧ Reversible W ∧
      finrank K W < N ∧ ∃ g ∈ W, ∀ n, X+N ≤ n+1 → n < 2*X → g n = f n := by
  obtain ⟨E, hN, he⟩ := dependence h
  obtain ⟨g, hg, hf⟩ := extend_forward f X E he
  let _ : FiniteDimensional K E.solSpace :=
    FiniteDimensional.of_injective E.toInit.toLinearMap E.toInit.injective
  have hr : finrank K E.solSpace = E.order := by
    rw [E.toInit.finrank_eq, finrank_pi, Fintype.card_fin]
  obtain ⟨W, hw, hrev, hle⟩ := stabilize E.order E.solSpace hr.le (sol_shift E)
  have hm : pick 1 E.order g ∈ W := hle ⟨g, hg, rfl⟩
  have hm' : pick 1 E.order g ∈ W.map (pick 1 (X+E.order)) := by
    rw [hrev.shift]
    exact hm
  obtain ⟨k,hk,heq⟩ := hm'
  refine ⟨W, FiniteDimensional.of_injective (Submodule.inclusion hw)
      (Submodule.inclusion_injective hw), hrev,
      lt_of_le_of_lt (Submodule.finrank_mono hw) (hr.trans_lt hN), k, hk, ?_⟩
  intro n hn hn'
  have e := congrFun heq (n-(X+E.order))
  simp only [pick_apply,one_mul] at e
  rw [Nat.sub_add_cancel (by omega : X + E.order ≤ n), hf _ (by omega)] at e
  simpa only [show X+(n-(X+E.order)+E.order) = n by omega] using e

#print axioms extension
end CollatzConjecture.ATG.Hankel
