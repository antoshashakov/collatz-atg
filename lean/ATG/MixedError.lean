import ATG.DetDivisible
import ATG.Targets

/-!
# A sufficient threshold for genuinely simultaneous arithmetic and real errors

The main hypothesis after the rank budget is (16 * energy E)^7 ≤ N^6.
This is the norm budget N^(3/7)/4. The general criterion permits any
nonzero even D clearing the entries of Z and dividing all the entries of G.
-/
noncomputable section
namespace CollatzConjecture.ATG.Volume
open Matrix Finset
variable {m n : Type} [Fintype m] [Fintype n]

theorem exists_minor {K : Type} [Field K] [DecidableEq n] (A : Matrix m n K)
    (h : LinearIndependent K A.col) :
    ∃ a : n → m, Function.Injective a ∧ (A.submatrix a id).det ≠ 0 := by
  classical
  have hs : ∀ j : n, ∃ v, Matrix.vecMul v A = (1 : Matrix n n K) j :=
    fun j => h.vecMul_surjective _
  choose v hv using hs
  let g := fun i t => v i t • A.row t
  have he : (fun i => ∑ t, g i t) = (1 : Matrix n n K) := by
    funext i
    simpa only [g, Matrix.vecMul_eq_sum, Matrix.row_def] using hv i
  have hp := (Matrix.detRowAlternating : (n → K) [⋀^n]→ₗ[K] K).toMultilinearMap.map_sum g
  rw [he] at hp
  have hne : (∑ a : n → m, (Matrix.of fun i j => g i (a i) j).det) ≠ 0 := by
    change (1 : Matrix n n K).det = (∑ a : n → m, (Matrix.of fun i j => g i (a i) j).det) at hp
    rw [← hp, Matrix.det_one]
    exact one_ne_zero
  obtain ⟨a,_,ha⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
  change (Matrix.of fun i j => v i (a i) * (A.submatrix a id) i j).det ≠ 0 at ha
  rw [Matrix.det_mul_column] at ha
  have hd := right_ne_zero_of_mul ha
  refine ⟨a, ?_, hd⟩
  intro i j hij
  by_contra hne'
  apply hd
  exact Matrix.det_zero_of_row_eq hne' (by funext k; simp [hij])

theorem exists_odd_minor [DecidableEq n] (H : Matrix m n ℤ)
    (h : LinearIndependent (ZMod 2) (H.map (Int.castRingHom (ZMod 2))).col) :
    ∃ a : n → m, Function.Injective a ∧ ¬ 2 ∣ (H.submatrix a id).det := by
  obtain ⟨a,ha,hd⟩ := exists_minor _ h
  refine ⟨a,ha,?_⟩
  have hm : ((H.submatrix a id).det : ZMod 2) ≠ 0 := by
    change (Int.castRingHom (ZMod 2)) ((H.submatrix a id).det) ≠ 0
    rw [RingHom.map_det]
    exact hd
  intro hh
  apply hm
  exact (ZMod.intCast_zmod_eq_zero_iff_dvd _ 2).mpr (by norm_num; exact hh)

theorem mixed_defect [Nonempty n] [DecidableEq n]
    (H G W : Matrix m n ℤ) (Z E : Matrix m n ℝ)
    {D : ℤ} (hd : D ≠ 0) (he : 2 ∣ D)
    (hz : ∀ i j, (D : ℝ) * Z i j = W i j)
    (hh : Z + (D : ℝ) • realM G + E = realM H)
    (hb : ∀ i j, H i j = 0 ∨ H i j = 1)
    {J : ℕ} (hj : 2 * Z.rank ≤ J) (T : ℝ) (ht : 1 ≤ T)
    (hsmall : (2^(Fintype.card n) : ℝ)^2 *
      ((2 * (Fintype.card n : ℝ)^2 + (T^2 + 2) * energy E) /
        Fintype.card n)^Fintype.card n < (T ^ (Fintype.card n - J))^2) :
    ¬ LinearIndependent (ZMod 2) (H.map (Int.castRingHom (ZMod 2))).col := by
  intro hi
  obtain ⟨a,ha,ho⟩ := exists_odd_minor H hi
  let A := Z.submatrix a id
  let F := E.submatrix a id
  let U := A + (D : ℝ) • realM (G.submatrix a id)
  have hU : U + F = realM (H.submatrix a id) := by
    ext i j
    exact congrArg (fun M : Matrix m n ℝ => M (a i) j) hh
  have hr : 2 * A.rank ≤ J :=
    le_trans (Nat.mul_le_mul_left 2 (Z.rank_submatrix_le a id)) hj
  have h1 := low_integral _ _ (W.submatrix a id) A U F hd he
    (fun i j => hz (a i) j) rfl hU ho hr
  apply h1.not_gt
  apply low_sum_lt _ _ T ht
  apply lt_of_le_of_lt _ hsmall
  apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
  apply pow_le_pow_left₀ (by
    have := energy_nonneg U
    have := energy_nonneg F
    positivity)
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  have hb' : ∀ i j, U i j + F i j = 0 ∨ U i j + F i j = 1 := by
    intro i j
    rw [← Matrix.add_apply, hU,realM_apply]
    exact_mod_cast hb (a i) j
  exact (binary_energy U F T hb').trans (add_le_add_right
    (mul_le_mul_of_nonneg_left (restriction_energy E a ha) (by positivity)) _)

theorem power_budget {N J : ℕ} (hp : 0 < N) (hj : 8*J ≤ N) (e : ℝ) (he : 0 ≤ e)
    (hs : (16 * e)^7 ≤ (N : ℝ)^6) :
    ∃ T : ℝ, 1 ≤ T ∧ (2^N : ℝ)^2 * ((2*(N : ℝ)^2 + (T^2+2)*e)/N)^N <
      (T^(N-J))^2 := by
  have hn : 0 < (N : ℝ) := by exact_mod_cast hp
  let t := (N : ℝ) ^ ((7 : ℝ)⁻¹)
  have ht : t^7 = (N : ℝ) := by
    simpa [t] using Real.rpow_inv_natCast_pow hn.le (by decide : 7 ≠ (0 : ℕ))
  have ht1 : 1 ≤ t := by
    apply Real.one_le_rpow (by exact_mod_cast hp) (by norm_num)
  have ht0 : 0 < t := lt_of_lt_of_le zero_lt_one ht1
  let T := 8*t^4
  have ht' : 1 ≤ T := by
    have hpow := one_le_pow₀ (n := 4) ht1
    unfold T
    linarith
  have hη : 16 * e ≤ t^6 := by
    apply le_of_pow_le_pow_left₀ (by decide : 7 ≠ (0 : ℕ)) (by positivity)
    rw [← pow_mul, Nat.mul_comm 6 7, pow_mul, ht]
    exact hs
  have hB : (2*(N : ℝ)^2 + (T^2+2)*e)/N ≤ 7 * N := by
    rw [div_le_iff₀ hn, ← ht]
    have h4 : 1 ≤ t^8 := one_le_pow₀ ht1
    have h6 : 0 ≤ t^6 := by positivity
    have h1 := mul_le_mul_of_nonneg_left hη (show 0 ≤ t^8 by positivity)
    have h2 := mul_le_mul_of_nonneg_right h4 he
    unfold T
    nlinarith
  have h4 : (28 * (N : ℝ))^4 < T^7 := by
    rw [← ht]
    unfold T
    nlinarith [show 0 < t^28 by positivity]
  have hx : (28 * (N : ℝ))^N < (T^(N-J))^2 := by
    apply lt_of_pow_lt_pow_left₀ 4 (sq_nonneg _)
    conv_lhs => rw [← pow_mul, Nat.mul_comm N 4, pow_mul]
    conv_rhs => rw [← pow_mul, ← pow_mul]
    apply lt_of_lt_of_le (pow_lt_pow_left₀ h4 (by positivity) hp.ne')
    rw [← pow_mul]
    exact pow_le_pow_right₀ ht' (by omega)
  refine ⟨T,ht',lt_of_le_of_lt ?_ hx⟩
  rw [← pow_mul, Nat.mul_comm N 2, pow_mul, ← mul_pow]
  apply pow_le_pow_left₀ (by positivity)
  linarith

theorem power_defect [Nonempty n] [DecidableEq n]
    (H G W : Matrix m n ℤ) (Z E : Matrix m n ℝ)
    {D : ℤ} (hd : D ≠ 0) (he : 2 ∣ D)
    (hz : ∀ i j, (D : ℝ) * Z i j = W i j)
    (hh : Z + (D : ℝ) • realM G + E = realM H)
    (hb : ∀ i j, H i j = 0 ∨ H i j = 1)
    (hr : 16 * Z.rank ≤ Fintype.card n)
    (hs : (16 * energy E)^7 ≤ (Fintype.card n : ℝ)^6) :
    ¬ LinearIndependent (ZMod 2) (H.map (Int.castRingHom (ZMod 2))).col := by
  obtain ⟨T,ht,hsT⟩ := power_budget (N := Fintype.card n) (J := 2 * Z.rank)
    Fintype.card_pos (by omega) _ (energy_nonneg E) hs
  exact mixed_defect H G W Z E hd he hz hh hb le_rfl T ht hsT

#print axioms power_defect
#print axioms mixed_defect
end CollatzConjecture.ATG.Volume

namespace CollatzConjecture.ATG.Hankel
open CollatzConjecture.ATG.Volume

def intWindow (label : ℕ → Bool) (X : ℕ) : Matrix (Fin X) (Fin (X/32)) ℤ :=
  Matrix.of fun i j => if label (X + i.val + j.val) then 1 else 0

/-- D = 2^q works for every b ≤ q, q ≥ 1. Both W and G are integral. -/
def MixedApproximation (label : ℕ → Bool) (X : ℕ) : Prop :=
  ∃ (D : ℤ) (G W : Matrix (Fin X) (Fin (X/32)) ℤ)
    (Z E : Matrix (Fin X) (Fin (X/32)) ℝ), D ≠ 0 ∧ 2 ∣ D ∧
    (∀ i j, (D : ℝ) * Z i j = W i j) ∧
    Z + (D : ℝ) • realM G + E = realM (intWindow label X) ∧
    16 * Z.rank ≤ X/32 ∧ (16 * energy E)^7 ≤ ((X/32 : ℕ) : ℝ)^6

theorem mixed_window_defect {label : ℕ → Bool} {X : ℕ}
    (hx : 32 ≤ X) (h : MixedApproximation label X) : Defect label X := by
  have : NeZero (X/32) := ⟨by omega⟩
  obtain ⟨D,G,W,Z,E,hd,he,hz,hh,hr,hs⟩ := h
  have hb : ∀ i j, intWindow label X i j = 0 ∨ intWindow label X i j = 1 := by
    intro i j
    simp only [intWindow, Matrix.of_apply]
    split <;> simp
  have hi := power_defect _ G W Z E hd he hz hh hb
    (by rwa [Fintype.card_fin]) (by rwa [Fintype.card_fin])
  refine ⟨ZMod 2,inferInstance,?_⟩
  have hv : ((intWindow label X).map (Int.castRingHom (ZMod 2))).col =
      column (entries (ZMod 2) label) X (X/32) := by
    funext j i
    simp [intWindow, column, entries, apply_ite]
  rwa [hv] at hi

theorem stay_of_mixed
    (h : ∀ M, ∃ X L, M ≤ X ∧ 3*X ≤ L ∧ MixedApproximation (stayBit L) X) :
    NoDivergentOrbit := by
  apply noDivergentOrbit_of_stay
  intro M
  obtain ⟨X,L,hx,hl,ha⟩ := h (M+32)
  exact ⟨X,L,by omega,hl,mixed_window_defect (by omega) ha⟩

theorem cycle_of_mixed
    (h : ∀ M, ∃ X, M ≤ X ∧ MixedApproximation (cycleBit (3*X)) X) :
    NoNontrivialCycle := by
  apply noNontrivialCycle_of_cycle
  intro M
  obtain ⟨X,hx,ha⟩ := h (M+32)
  exact ⟨X,by omega,mixed_window_defect (by omega) ha⟩

/-- The original N^(1/3)/2 request implies the new criterion from N = 2048. -/
theorem original_budget {e : ℝ} {N : ℕ} (hn : 2048 ≤ N) (he : 0 ≤ e)
    (hs : (4*e)^3 ≤ (N : ℝ)^2) : (16*e)^7 ≤ (N : ℝ)^6 := by
  have hh : (4 : ℝ)^21 ≤ (N : ℝ)^4 := by
    calc
      _ ≤ (2048 : ℝ)^4 := by norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) (by exact_mod_cast hn) _
  apply le_of_pow_le_pow_left₀ (by decide : 3 ≠ (0 : ℕ)) (by positivity)
  calc
    _ = (4:ℝ)^21 * ((4*e)^3)^7 := by ring
    _ ≤ (N:ℝ)^4 * ((N:ℝ)^2)^7 :=
      mul_le_mul hh (pow_le_pow_left₀ (by positivity) hs 7) (by positivity) (by positivity)
    _ = _ := by ring

open Function in
theorem cycle_of_high_mixed
    (ht : ∀ M, ∃ X L, M ≤ X ∧ 3*X ≤ L ∧ MixedApproximation (cycleBit L) X) : NoNontrivialCycle := by
  intro n p hn hp he
  let B := ∑ j ∈ Finset.range p, collatzStep^[j] n
  have hB : ∀ j, collatzStep^[j] n ≤ B := by
    intro j
    induction j using Nat.strong_induction_on with
    | ind j ih =>
      by_cases h : j < p
      · exact Finset.single_le_sum (f := fun j => collatzStep^[j] n)
          (fun _ _ => Nat.zero_le _) (Finset.mem_range.mpr h)
      have eh : collatzStep^[j-p+p] n = collatzStep^[j-p] n := by
        rw [iterate_add_apply,he]
      rw [Nat.sub_add_cancel (by omega : p ≤ j)] at eh
      rw [eh]
      exact ih _ (by omega)
  obtain ⟨X,L,hx,hl,ha⟩ := ht (512+64*n+B)
  have hd := mixed_window_defect (by omega) ha
  have h1 : cycleBit L 1 = true := by
    by_contra! bad
    have ht' := (cycle_spec _ (by decide : 0 < 1)).mp (by simpa using bad)
    exact (ht' 0).2 rfl
  have hs := hd.propagate (by omega) hl (cycle_internal L) h1 n hn (by omega)
  have hh : ∃ i, shortcutStep^[i] n = 1 := by
    by_contra! bad
    have he' : cycleBit L n = false := by
      apply (cycle_spec _ hn).mpr
      intro i
      obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i n
      exact ⟨by rw [← hj]; have := hB j; omega,bad i⟩
    simp [hs] at he'
  obtain ⟨i,hi⟩ := hh
  obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i n
  have hpt : IsPeriodicPt collatzStep p n := he
  have hjp : collatzStep^[p*j] n = n := (hpt.mul_const j).eq
  have hle : j ≤ p*j := Nat.le_mul_of_pos_left j hp
  have htail : collatzStep^[p*j-j] 1 = n := by
    rw [← hi, ← hj, ← iterate_add_apply, Nat.sub_add_cancel hle, hjp]
  rw [← htail]
  exact iterate_one_mem _

#print axioms cycle_of_high_mixed
#print axioms original_budget
#print axioms mixed_window_defect
#print axioms stay_of_mixed
#print axioms cycle_of_mixed
end CollatzConjecture.ATG.Hankel
