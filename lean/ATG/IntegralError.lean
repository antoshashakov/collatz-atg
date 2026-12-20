import ATG.Targets

/-!
# An integral determinant test with exact column restrictions

A left inverse over the binary field lifts to an integer matrix. Its product
with an integral candidate has odd determinant on the chosen columns.
This argument puts no height bound on the even part of the error.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Matrix
noncomputable section

variable {m n : Type} [Fintype m] [Fintype n]

theorem lift_odd_det (Z : Matrix m n ℤ)
    (h : LinearIndependent (ZMod 2) (Z.map (Int.castRingHom (ZMod 2))).col) :
    Fintype.card n ≤ (Z.map (Int.castRingHom ℚ)).rank := by
  classical
  let A := Z.map (Int.castRingHom (ZMod 2))
  have hs : ∀ j : n, ∃ v, Matrix.vecMul v A = (1 : Matrix n n (ZMod 2)) j :=
    fun j => h.vecMul_surjective _
  choose v hv using hs
  let B : Matrix n m ℤ := Matrix.of fun j i => ((v j i).val : ℤ)
  have hb : B.map (Int.castRingHom (ZMod 2)) * A = 1 := by
    ext j k
    have e := congrFun (hv j) k
    simpa [Matrix.mul_apply, Matrix.vecMul, dotProduct, B] using e
  have hdet : (B * Z).det ≠ 0 := by
    intro he
    have hn := congrArg (Int.castRingHom (ZMod 2)) he
    rw [RingHom.map_det, map_zero] at hn
    change ((B * Z).map (Int.castRingHom (ZMod 2))).det = 0 at hn
    rw [Matrix.map_mul, hb, Matrix.det_one] at hn
    exact one_ne_zero hn
  have he : ((B * Z).map (Int.castRingHom ℚ)).det ≠ 0 := by
    change ((Int.castRingHom ℚ).mapMatrix (B * Z)).det ≠ 0
    rw [← RingHom.map_det]
    change ((B * Z).det : ℚ) ≠ 0
    exact_mod_cast hdet
  rw [Matrix.map_mul] at he
  exact (Matrix.rank_of_det_ne_zero he).symm.le.trans (Matrix.rank_mul_le_right _ _)

/-- The clean columns can have arbitrary even integral discrepancy. -/
theorem clean_columns (A : Matrix m n (ZMod 2)) (Z : Matrix m n ℚ)
    (s : Finset n)
    (hc : ∀ j ∈ s, ∀ i, ∃ z : ℤ, Z i j = z ∧ A i j = z)
    (h : LinearIndependent (ZMod 2) A.col) : s.card ≤ Z.rank := by
  classical
  have he : ∀ i, ∀ j : ↥s, ∃ z : ℤ, Z i j = z ∧ A i j = z :=
    fun i j => hc j j.property i
  choose z hz using he
  let B : Matrix m (↥s) ℤ := Matrix.of z
  have hc' : (B.map (Int.castRingHom (ZMod 2))).col = A.col ∘ Subtype.val := by
    funext j i
    exact (hz i j).2.symm
  have hi : LinearIndependent (ZMod 2) (B.map (Int.castRingHom (ZMod 2))).col := by
    rw [hc']
    exact h.comp _ Subtype.val_injective
  have hb : B.map (Int.castRingHom ℚ) = Z.submatrix id Subtype.val := by
    ext i j
    exact (hz i j).1.symm
  have hg := lift_odd_det B hi
  rw [Fintype.card_coe, hb] at hg
  exact hg.trans (Z.rank_submatrix_le _ _)

/-- Squared Frobenius error multiplied by the square of the grid denominator.
Only the residual has to lie on this grid. -/
theorem grid_error (A : Matrix m n (ZMod 2)) (Z E : Matrix m n ℚ)
    (D : ℚ) (e : Matrix m n ℤ)
    (hgrid : ∀ i j, D * E i j = e i j)
    (hc : ∀ i j, e i j = 0 → ∃ z : ℤ, Z i j = z ∧ A i j = z)
    (h : LinearIndependent (ZMod 2) A.col) :
    (Fintype.card n : ℚ) ≤ (Z.rank : ℚ) + D^2 * ∑ j, ∑ i, (E i j)^2 := by
  classical
  let p := fun j => ∀ i, e i j = 0
  have hg := clean_columns A Z (univ.filter p) (by
    intro j hj i
    exact hc i j ((mem_filter.mp hj).2 i)) h
  have hl : (↑(univ.filter (fun j => ¬ p j)).card : ℚ) ≤
      D^2 * ∑ j, ∑ i, (E i j)^2 := by
    rw [← Finset.sum_boole, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    rw [Finset.mul_sum]
    by_cases hbad : ¬ p j
    · rw [ite_eq_left hbad]
      unfold p at hbad
      push Not at hbad
      obtain ⟨i,hi⟩ := hbad
      have hone : (1 : ℤ) ≤ e i j ^ 2 := by
        rcases lt_or_gt_of_ne hi with h0|h0
        · nlinarith [show e i j ≤ -1 by omega]
        · nlinarith [show 1 ≤ e i j by omega]
      apply le_trans _ (Finset.single_le_sum
        (f := fun i => D^2 * (E i j)^2) (fun i _ => by positivity) (mem_univ i))
      rw [← mul_pow, hgrid]
      exact_mod_cast hone
    · rw [ite_eq_right hbad]
      exact Finset.sum_nonneg fun _ _ => by positivity
  have hsum := Finset.card_filter_add_card_filter_not (s := univ) p
  rw [card_univ] at hsum
  conv_lhs => rw [← hsum, Nat.cast_add]
  exact add_le_add (by exact_mod_cast hg) hl

/-- The criterion only uses one factor of two in the divisible part.
Take D = 1 for integral representatives, or D = 2^b for a dyadic grid. -/
def GridApproximation (label : ℕ → Bool) (X : ℕ) : Prop :=
  ∃ (D : ℕ) (Z E : Matrix (Fin X) (Fin (X/32)) ℚ)
    (G e : Matrix (Fin X) (Fin (X/32)) ℤ), 0 < D ∧
    (∀ i j, (D : ℚ) * E i j = e i j) ∧
    (∀ i j, column (entries ℚ label) X (X/32) j i =
      Z i j + 2 * (G i j : ℚ) + E i j) ∧
    (Z.rank : ℚ) + (D : ℚ)^2 * (∑ j, ∑ i, (E i j)^2) < ((X/32 : ℕ) : ℚ)

theorem defect_of_grid {label : ℕ → Bool} {X : ℕ} (ha : GridApproximation label X) :
    Defect label X := by
  obtain ⟨D,Z,E,G,e,hD,hgrid,hs,ht⟩ := ha
  refine ⟨ZMod 2, inferInstance, ?_⟩
  intro h
  let A : Matrix (Fin X) (Fin (X/32)) (ZMod 2) :=
    Matrix.of fun i j => column (entries (ZMod 2) label) X (X/32) j i
  have hc : ∀ i j, e i j = 0 → ∃ z : ℤ, Z i j = z ∧ A i j = z := by
    intro i j he
    have he' : E i j = 0 := (mul_eq_zero.mp (show (D : ℚ) * E i j = 0 by
      rw [hgrid,he,Int.cast_zero])).resolve_left (by positivity)
    let v : ℤ := if label (X + i.val + j.val) then 1 else 0
    refine ⟨v - 2 * G i j, ?_, ?_⟩
    · have hv : (v : ℚ) = column (entries ℚ label) X (X/32) j i := by
        simp [v, column, entries, apply_ite]
      rw [Int.cast_sub, Int.cast_mul, Int.cast_ofNat, hv, hs, he']
      ring
    · have h2 : (2 : ZMod 2) = 0 := by decide
      simp [A,v,column,entries,apply_ite,h2]
  have hn := grid_error A Z E D e hgrid hc h
  rw [Fintype.card_fin] at hn
  exact ht.not_ge hn

theorem stay_of_grid
    (h : ∀ M, ∃ X L, M ≤ X ∧ 3*X ≤ L ∧ GridApproximation (stayBit L) X) :
    NoDivergentOrbit := by
  apply noDivergentOrbit_of_stay
  intro M
  obtain ⟨X,L,hx,hl,ha⟩ := h M
  exact ⟨X,L,hx,hl,defect_of_grid ha⟩

theorem cycle_of_grid
    (h : ∀ M, ∃ X, M ≤ X ∧ GridApproximation (cycleBit (3*X)) X) :
    NoNontrivialCycle := by
  apply noNontrivialCycle_of_cycle
  intro M
  obtain ⟨X,hx,ha⟩ := h M
  exact ⟨X,hx,defect_of_grid ha⟩

#print axioms defect_of_grid
#print axioms stay_of_grid
#print axioms cycle_of_grid
#print axioms lift_odd_det
#print axioms clean_columns
#print axioms grid_error
end
end CollatzConjecture.ATG.Hankel
