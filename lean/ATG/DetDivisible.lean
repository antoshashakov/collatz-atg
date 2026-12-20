import ATG.DetVolume

/-!
# The high terms of the determinant expansion

Here D may be any nonzero even integer. A selected row contributes a factor
D from G unless it uses the rank budget on Z, which costs at most one factor D.
-/
noncomputable section
namespace CollatzConjecture.ATG.Volume
open Matrix Finset
variable {m n : Type} [Fintype m] [Fintype n]

def realM (A : Matrix m n ℤ) : Matrix m n ℝ := A.map (Int.castRingHom ℝ)

omit [Fintype m] [Fintype n] in
@[simp] theorem realM_apply (A : Matrix m n ℤ) (i j) :
    realM A i j = (A i j : ℝ) := rfl

def EvenInt (t : ℝ) : Prop := ∃ a : ℤ, t = ((2*a : ℤ) : ℝ)

theorem EvenInt.zero : EvenInt 0 := ⟨0, by simp⟩

theorem EvenInt.sum {α : Type} (s : Finset α) (f : α → ℝ)
    (h : ∀ i ∈ s, EvenInt (f i)) : EvenInt (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction with
  | empty => simpa using EvenInt.zero
  | @insert a s ha ih =>
    obtain ⟨v,hv⟩ := h a (mem_insert_self _ _)
    obtain ⟨w,hw⟩ := ih (fun i hi => h i (mem_insert_of_mem hi))
    refine ⟨v+w, ?_⟩
    rw [sum_insert ha, hv, hw, mul_add, Int.cast_add]

theorem chosen_rows_rank [DecidableEq n] (A Z : Matrix n n ℝ)
    (g : n → Bool) (hs : ∀ i, g i = true → ∃ c : ℝ, A.row i = c • Z.row i)
    (hd : A.det ≠ 0) : chosen g ≤ Z.rank := by
  classical
  let s := univ.filter fun i => g i = true
  let W := Submodule.span ℝ (Set.range Z.row)
  have he : ∀ i : ↥s, A.row i ∈ W := by
    intro i
    obtain ⟨c,hc⟩ := hs i (mem_filter.mp i.property).2
    rw [hc]
    exact W.smul_mem _ (Submodule.subset_span ⟨_,rfl⟩)
  let v : ↥s → W := fun i => ⟨A.row i,he i⟩
  have hv : LinearIndependent ℝ v :=
    LinearIndependent.of_comp W.subtype
      ((Matrix.linearIndependent_rows_of_det_ne_zero hd).comp _ Subtype.val_injective)
  have hm := hv.fintype_card_le_finrank
  rw [Fintype.card_coe] at hm
  rw [Matrix.rank_eq_finrank_span_row]
  exact hm

def paid (f g : n → Bool) (i : n) : Bool := f i && !(g i)

theorem paid_count (f g : n → Bool) : chosen f ≤ chosen g + chosen (paid f g) := by
  classical
  unfold chosen
  apply le_trans _ (card_union_le _ _)
  apply card_le_card
  intro i hi
  have hf := (mem_filter.mp hi).2
  by_cases hg : g i = true
  · exact mem_union_left _ (mem_filter.mpr ⟨mem_univ _,hg⟩)
  · exact mem_union_right _ (mem_filter.mpr ⟨mem_univ _, by simp [paid,hf,hg]⟩)

theorem scaled_even [DecidableEq n] (A : Matrix n n ℝ) (B : Matrix n n ℤ)
    (g p : n → Bool) {D : ℤ} (hd : D ≠ 0) (he : 2 ∣ D)
    (heq : ∀ i j, (if g i then (D : ℝ) else 1) * A i j =
      (if p i then (D : ℝ) else 1) * realM B i j)
    (hc : chosen g < chosen p) : EvenInt A.det := by
  have hm : (Matrix.of fun i j => (if g i then (D : ℝ) else 1) * A i j) =
      Matrix.of fun i j => (if p i then (D : ℝ) else 1) * realM B i j :=
    Matrix.ext heq
  have h := congrArg Matrix.det hm
  rw [det_mul_column, det_mul_column] at h
  simp only [← prod_filter, prod_const] at h
  change (D : ℝ)^chosen g * A.det = (D : ℝ)^chosen p * (realM B).det at h
  have hd' : (D : ℝ) ≠ 0 := by exact_mod_cast hd
  have hi : (realM B).det = (B.det : ℝ) := ((Int.castRingHom ℝ).map_det B).symm
  let k := chosen p - (chosen g + 1)
  have hk : chosen p = chosen g + (k+1) := by unfold k; omega
  rw [hk, pow_add, mul_assoc, hi] at h
  have ht := mul_left_cancel₀ (pow_ne_zero (chosen g) hd') h
  obtain ⟨d,hdv⟩ := he
  refine ⟨d * D^k * B.det, ?_⟩
  rw [ht, pow_succ, show (2 * (d * D^k * B.det)) = D^k * D * B.det by rw [hdv]; ring]
  push_cast
  rfl

/-- High terms are individually even, including when a row in E uses Z. -/
theorem high_even [DecidableEq n] (H G W : Matrix n n ℤ) (Z U E : Matrix n n ℝ)
    {D : ℤ} (hd : D ≠ 0) (he : 2 ∣ D)
    (hz : ∀ i j, (D : ℝ) * Z i j = W i j)
    (hu : U = Z + (D : ℝ) • realM G) (hh : U + E = realM H)
    (f : n → Bool) (hf : 2 * Z.rank < chosen f) :
    EvenInt (selectRows f U E).det := by
  let A := selectRows f Z (-Z)
  let B := selectRows f ((D : ℝ) • realM G) (realM H - (D : ℝ) • realM G)
  have hAB : selectRows f U E = A + B := by
    have e : E = realM H - U := by rw [← hh]; abel
    ext i j
    cases hi : f i <;> simp [A,B,selectRows,hi,e,hu]
    ring
  rw [hAB,det_add]
  apply EvenInt.sum
  intro g _
  by_cases h : (selectRows g A B).det = 0
  · rw [h]
    exact EvenInt.zero
  have hb : chosen g ≤ Z.rank := by
    apply chosen_rows_rank _ Z g _ h
    intro i hi
    refine ⟨if f i then 1 else -1, ?_⟩
    funext j
    cases e : f i <;> simp [A,selectRows,hi,e]
  let C : Matrix n n ℤ := Matrix.of fun i j =>
    if g i then (if f i then W i j else -W i j)
    else (if f i then G i j else H i j - D * G i j)
  apply scaled_even _ C g (paid f g) hd he
  · intro i j
    cases hi : f i <;> cases hj : g i <;>
      simp [A,B,C,selectRows,paid,hi,hj,hz]
  · have := paid_count f g
    omega

/-- The low sum in the two-error expansion has nonzero integral volume
when the chosen binary minor has odd determinant. -/
theorem low_integral [DecidableEq n] (H G W : Matrix n n ℤ) (Z U E : Matrix n n ℝ)
    {D : ℤ} (hd : D ≠ 0) (he : 2 ∣ D)
    (hz : ∀ i j, (D : ℝ) * Z i j = W i j)
    (hu : U = Z + (D : ℝ) • realM G) (hh : U + E = realM H)
    (hodd : ¬ 2 ∣ H.det) {J : ℕ} (hj : 2 * Z.rank ≤ J) :
    1 ≤ |∑ f : n → Bool, if chosen f ≤ J then (selectRows f U E).det else 0| := by
  let F := fun f : n → Bool => (selectRows f U E).det
  let L := fun f => if chosen f ≤ J then F f else 0
  let B := fun f => if chosen f ≤ J then 0 else F f
  have hB : EvenInt (∑ f, B f) := by
    apply EvenInt.sum
    intro f _
    by_cases h : chosen f ≤ J
    · simpa [B,h] using EvenInt.zero
    · simp only [B, ite_eq_right h, F]
      exact high_even H G W Z U E hd he hz hu hh f (by omega)
  obtain ⟨a,ha⟩ := hB
  have ht : (∑ f, L f) + (∑ f, B f) = (H.det : ℝ) := by
    have hs : ∀ f, L f + B f = F f := by intro f; unfold L B; split <;> simp
    rw [← sum_add_distrib]
    simp only [hs,F,← det_add,hh]
    exact ((Int.castRingHom ℝ).map_det H).symm
  rw [ha] at ht
  have ht' : (∑ f, L f) = ((H.det - 2*a : ℤ) : ℝ) := by
    rw [Int.cast_sub]
    linarith
  have hn : H.det - 2*a ≠ 0 := fun e => hodd ⟨a,sub_eq_zero.mp e⟩
  change 1 ≤ |∑ f, L f|
  rw [ht']
  exact_mod_cast Int.one_le_abs hn

#print axioms high_even
#print axioms low_integral
#print axioms scaled_even
#print axioms chosen_rows_rank
end CollatzConjecture.ATG.Volume
