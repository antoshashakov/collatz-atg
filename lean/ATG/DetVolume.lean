import Mathlib

/-!
# Arithmetic volume for the mixed-error criterion

An elementary bound on the square of a determinant in terms of the sum of
squares of entries. The proof uses the arithmetic-geometric mean applied to
the eigenvalues of the Gram matrix.
-/
noncomputable section
namespace CollatzConjecture.ATG.Volume
open Matrix Finset
variable {n m : Type} [Fintype n] [Fintype m]

def energy (A : Matrix m n ℝ) : ℝ := ∑ i, ∑ j, (A i j)^2

theorem energy_nonneg (A : Matrix m n ℝ) : 0 ≤ energy A :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem prod_le_mean [Nonempty n] (a : n → ℝ) (h : ∀ i, 0 ≤ a i) :
    ∏ i, a i ≤ ((∑ i, a i) / (Fintype.card n : ℝ)) ^ Fintype.card n := by
  have hp : 0 < (Fintype.card n : ℝ) := by positivity
  have he := Real.geom_mean_le_arith_mean univ (fun _ => 1) a (fun _ _ => le_rfl.trans zero_le_one)
    (by simpa using hp) (fun i _ => h i)
  simp only [Real.rpow_one, sum_const, card_univ, nsmul_eq_mul, mul_one, one_mul] at he
  have hv := pow_le_pow_left₀ (Real.rpow_nonneg (prod_nonneg (fun i _ => h i)) _) he (Fintype.card n)
  rw [Real.rpow_inv_natCast_pow (prod_nonneg (fun i _ => h i)) (by positivity)] at hv
  exact hv

theorem det_sq_energy [Nonempty n] [DecidableEq n] (A : Matrix n n ℝ) :
    A.det ^ 2 ≤ (energy A / (Fintype.card n : ℝ)) ^ Fintype.card n := by
  have p := Matrix.posSemidef_conjTranspose_mul_self A
  have h := p.isHermitian
  have hd : A.det ^ 2 = ∏ i, h.eigenvalues i := by
    have he := h.det_eq_prod_eigenvalues
    simpa [Matrix.det_mul, pow_two] using he
  have ht : energy A = ∑ i, h.eigenvalues i := by
    have he := h.trace_eq_sum_eigenvalues
    unfold energy
    rw [Finset.sum_comm]
    simpa [Matrix.trace, Matrix.diag, Matrix.mul_apply, pow_two] using he
  rw [hd,ht]
  exact prod_le_mean _ p.eigenvalues_nonneg

def selectRows {K : Type} (f : n → Bool) (A B : Matrix n n K) : Matrix n n K :=
  Matrix.of fun i j => if f i then A i j else B i j

theorem det_add [DecidableEq n] {K : Type} [CommRing K] (A B : Matrix n n K) :
    (A+B).det = ∑ f : n → Bool, (selectRows f A B).det := by
  let g := fun i (b : Bool) => if b then A i else B i
  have he : (fun i => ∑ b : Bool, g i b) = (A+B : Matrix n n K) := by
    funext i j
    simp [g]
  have hp := (Matrix.detRowAlternating : (n → K) [⋀^n]→ₗ[K] K).toMultilinearMap.map_sum g
  rw [he] at hp
  refine hp.trans ?_
  refine sum_congr rfl fun f _ => ?_
  have en : (fun i => g i (f i)) = (selectRows f A B : n → n → K) := by
    funext i j
    simp [g,selectRows,ite_apply]
  rw [en]
  rfl

/-- Number of rows taken from the first matrix. -/
def chosen (f : n → Bool) : ℕ := (univ.filter (fun i => f i = true)).card

theorem complementary_count (f : n → Bool) :
    chosen f + (univ.filter (fun i => ¬ f i = true)).card = Fintype.card n := by
  simpa only [card_univ, chosen] using
    Finset.card_filter_add_card_filter_not (s := univ) (fun i => f i = true)

theorem select_energy (U E : Matrix n n ℝ) (f : n → Bool) (T : ℝ) :
    energy (selectRows f U (T • E)) ≤ energy U + T^2 * energy E := by
  unfold energy
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun j _ => ?_
  cases h : f i
  · simp [selectRows,h,mul_pow, sq_nonneg]
  · simp [selectRows,h]
    positivity

theorem selected_volume [Nonempty n] [DecidableEq n]
    (U E : Matrix n n ℝ) (f : n → Bool) (T : ℝ) (ht : 1 ≤ T)
    {J : ℕ} (hs : chosen f ≤ J) :
    ((selectRows f U E).det)^2 * (T ^ (Fintype.card n - J))^2 ≤
      ((energy U + T^2 * energy E) / Fintype.card n)^Fintype.card n := by
  let d := fun i => if ¬ f i = true then T else 1
  have he : selectRows f U (T • E) =
      Matrix.of fun i j => d i * selectRows f U E i j := by
    ext i j
    by_cases h : f i = true <;> simp [selectRows,d,h]
  have hle : Fintype.card n - J ≤ (univ.filter fun i => ¬ f i = true).card := by
    have := complementary_count f
    omega
  have hd : (selectRows f U (T • E)).det =
      T ^ (univ.filter fun i => ¬ f i = true).card * (selectRows f U E).det := by
    rw [he, det_mul_column]
    simp only [d, ← Finset.prod_filter, prod_const]
  calc
    _ ≤ (selectRows f U (T • E)).det ^ 2 := by
      rw [hd, mul_comm _ (selectRows f U E).det, mul_pow]
      have ht' : 0 ≤ T := by linarith
      exact mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (by positivity) (pow_le_pow_right₀ ht hle) 2) (by positivity)
    _ ≤ _ := (det_sq_energy _).trans (pow_le_pow_left₀
      (div_nonneg (energy_nonneg _) (Nat.cast_nonneg _))
      (div_le_div_of_nonneg_right (select_energy U E f T) (Nat.cast_nonneg _)) _)

theorem low_sum_lt [Nonempty n] [DecidableEq n]
    (U E : Matrix n n ℝ) (T : ℝ) (ht : 1 ≤ T) {J : ℕ}
    (hs : (2^(Fintype.card n) : ℝ)^2 *
      ((energy U + T^2 * energy E) / Fintype.card n)^Fintype.card n <
      (T ^ (Fintype.card n - J))^2) :
    |∑ f : n → Bool, if chosen f ≤ J then (selectRows f U E).det else 0| < 1 := by
  let c : ℝ := 2^(Fintype.card n)
  let d := fun f : n → Bool => if chosen f ≤ J then (selectRows f U E).det else 0
  have hc : 0 < c := by unfold c; positivity
  have hm : ∀ f, |d f| * c < 1 := by
    intro f
    by_cases h : chosen f ≤ J
    · have hv := selected_volume U E f T ht h
      have hz : (|d f| * c)^2 * (T ^ (Fintype.card n - J))^2 <
          1^2 * (T ^ (Fintype.card n - J))^2 := by
        simp only [d, h, ↓reduceIte, mul_pow, sq_abs, one_pow, one_mul]
        rw [mul_comm _ (c^2), mul_assoc]
        exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left hv (sq_nonneg c)) hs
      exact lt_of_pow_lt_pow_left₀ 2 (by norm_num) (lt_of_mul_lt_mul_right hz (sq_nonneg _))
    · simp [d,h]
  change |∑ f, d f| < 1
  suffices |∑ f, d f| * c < 1 * c from lt_of_mul_lt_mul_right this hc.le
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_right (abs_sum_le_sum_abs d univ) hc.le)
  rw [Finset.sum_mul]
  refine lt_of_lt_of_eq (sum_lt_sum_of_nonempty univ_nonempty fun f _ => hm f) ?_
  simp [c]

theorem restriction_energy (E : Matrix m n ℝ) (a : n → m) (ha : Function.Injective a) :
    energy (E.submatrix a id) ≤ energy E := by
  classical
  let w := fun i => ∑ j, (E i j)^2
  change ∑ i, w (a i) ≤ ∑ i, w i
  rw [← Finset.sum_image (f := w) (g := a) ha.injOn]
  exact sum_le_sum_of_subset_of_nonneg (subset_univ _) (by
    intro i _ _
    exact sum_nonneg fun j _ => sq_nonneg _)

theorem binary_energy (U E : Matrix n n ℝ) (T : ℝ)
    (hb : ∀ i j, U i j + E i j = 0 ∨ U i j + E i j = 1) :
    energy U + T^2 * energy E ≤
      2 * (Fintype.card n : ℝ)^2 + (T^2 + 2) * energy E := by
  have ha : energy U ≤ 2 * (Fintype.card n : ℝ)^2 + 2 * energy E := by
    calc
      _ ≤ ∑ i, ∑ j, (2 + 2 * (E i j)^2) := by
        refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
        rcases hb i j with h|h
        · rw [show U i j = -E i j by linarith]
          nlinarith [sq_nonneg (E i j)]
        · rw [show U i j = 1 - E i j by linarith]
          nlinarith [sq_nonneg (E i j + 1)]
      _ = _ := by
        simp only [sum_add_distrib, sum_const, card_univ, nsmul_eq_mul, ← mul_sum, energy]
        ring
  nlinarith

#print axioms binary_energy
#print axioms restriction_energy
#print axioms low_sum_lt
#print axioms selected_volume
#print axioms det_sq_energy
#print axioms det_add
end CollatzConjecture.ATG.Volume
