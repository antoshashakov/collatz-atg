import ATG.Substitutions

/-!
# From a short dependence to a reversible sequence

A linear combination of columns may have zero initial coefficients. We extend
forwards first, then remove the transient by passing to the stable image. This
also handles an order-zero recurrence, including a single nonzero coefficient.
-/

noncomputable section
namespace CollatzConjecture.ATG.Hankel
open Module Finset
variable {K : Type*} [Field K]

theorem image_comp (W : Submodule K (ℕ → K)) (A B : Module.End K (ℕ → K)) :
    (W.map A).map B = W.map (B.comp A) := by
  ext y
  constructor
  · rintro ⟨_,⟨x,hx,rfl⟩,rfl⟩
    exact ⟨x,hx,rfl⟩
  · rintro ⟨x,hx,rfl⟩
    exact ⟨A x,⟨x,hx,rfl⟩,rfl⟩

def Reversible (W : Submodule K (ℕ → K)) : Prop := W.map (pick 1 1) = W

theorem Reversible.shift {W : Submodule K (ℕ → K)} (hw : Reversible W) (s : ℕ) :
    W.map (pick 1 s) = W := by
  induction s with
  | zero =>
    rw [show (pick 1 0 : Module.End K (ℕ → K)) = LinearMap.id by ext; simp]
    exact Submodule.map_id W
  | succ s ih =>
    rw [show (pick 1 (s+1) : Module.End K (ℕ → K)) = (pick 1 1).comp (pick 1 s) by
      ext; simp; congr 1; omega, ← image_comp, ih]
    exact hw

theorem Reversible.progression {W : Submodule K (ℕ → K)} (hw : Reversible W)
    (p a : ℕ) : Reversible (W.map (pick p a)) := by
  rw [Reversible, image_comp,
    show (pick 1 1).comp (pick p a) = (pick p a).comp (pick 1 p : Module.End K (ℕ → K)) by
      ext; simp; congr 1; ring,
    ← image_comp, hw.shift]

theorem Reversible.sup {W U : Submodule K (ℕ → K)}
    (hw : Reversible W) (hu : Reversible U) : Reversible (W ⊔ U) := by
  unfold Reversible at *
  rw [Submodule.map_sup, hw, hu]

theorem Reversible.shift_span_finite {W : Submodule K (ℕ → K)} [FiniteDimensional K W]
    (hw : Reversible W) {g : ℕ → K} (hg : g ∈ W) :
    FiniteDimensional K (shifts g 1) := by
  have hle : shifts g 1 ≤ W := by
    apply Submodule.span_le.mpr
    rintro _ ⟨j,rfl⟩
    exact map_into (hw.shift _) hg
  exact FiniteDimensional.of_injective (Submodule.inclusion hle)
    (Submodule.inclusion_injective hle)

/-- A shift-invariant space becomes reversible after at most its dimension
many one-place shifts. -/
theorem stabilize (d : ℕ) (W : Submodule K (ℕ → K)) [FiniteDimensional K W]
    (hd : finrank K W ≤ d) (h : W.map (pick 1 1) ≤ W) :
    ∃ V : Submodule K (ℕ → K), V ≤ W ∧ Reversible V ∧ W.map (pick 1 d) ≤ V := by
  induction d generalizing W with
  | zero =>
    refine ⟨W, le_rfl, Submodule.eq_of_le_of_finrank_le h (hd.trans (Nat.zero_le _)), ?_⟩
    rw [show (pick 1 0 : Module.End K (ℕ → K)) = LinearMap.id by ext; simp,
      Submodule.map_id]
  | succ d ih =>
    by_cases e : W.map (pick 1 1) = W
    · exact ⟨W, le_rfl, e, ((show Reversible W from e).shift _).le⟩
    have hlt := Submodule.finrank_lt_finrank_of_lt (lt_of_le_of_ne h e)
    obtain ⟨V, hv, hrev, hds⟩ := ih (W.map (pick 1 1)) (by omega) (Submodule.map_mono h)
    refine ⟨V, hv.trans h, hrev, ?_⟩
    rw [image_comp,
      show (pick 1 d).comp (pick 1 1) = (pick 1 (d+1) : Module.End K (ℕ → K)) by
        ext; simp; congr 1] at hds
    exact hds

/-- Last nonzero index in a nonzero finite coefficient family. -/
theorem last_support {d : ℕ} (c : Fin d → K) (h : ∃ j, c j ≠ 0) :
    ∃ j, c j ≠ 0 ∧ ∀ i, c i ≠ 0 → i.val ≤ j.val := by
  classical
  have hn : (univ.filter fun j => c j ≠ 0).Nonempty := by
    obtain ⟨j,hj⟩ := h
    exact ⟨j,mem_filter.mpr ⟨mem_univ _,hj⟩⟩
  obtain ⟨j,hj,hj'⟩ := exists_max_image _ Fin.val hn
  exact ⟨j,(mem_filter.mp hj).2, fun i hi => hj' i (mem_filter.mpr ⟨mem_univ _,hi⟩)⟩

/-- An initial zero interval of length at least the dimension suffices.
At the first putative nonzero coordinate the shifted vectors are triangular. -/
theorem initial_zero {W : Submodule K (ℕ → K)} [FiniteDimensional K W]
    (hw : Reversible W) {g : ℕ → K} (hg : g ∈ W)
    {D : ℕ} (hd : finrank K W ≤ D) (hz : ∀ t < D, g t = 0) : g = 0 := by
  classical
  by_contra hbad
  have hn : ∃ t, g t ≠ 0 := by
    by_contra! e
    exact hbad (funext e)
  let k := Nat.find hn
  have hk : g k ≠ 0 := Nat.find_spec hn
  have hdk : D ≤ k := le_of_not_gt fun h => hk (hz k h)
  let v : Fin (D+1) → W := fun i => ⟨pick 1 i.val g, map_into (hw.shift i.val) hg⟩
  have hdep : ¬ LinearIndependent K v := by
    intro e
    have hcard := e.fintype_card_le_finrank
    simp only [Fintype.card_fin] at hcard
    omega
  obtain ⟨c, hc, hc'⟩ := Fintype.not_linearIndependent_iff.mp hdep
  obtain ⟨j, hj, hj'⟩ := last_support c hc'
  have hsum := congrArg W.subtype hc
  rw [map_sum,map_zero] at hsum
  have he := congrFun hsum (k-j.val)
  simp only [map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Submodule.subtype_apply,
    v, pick_apply, one_mul, Pi.zero_apply] at he
  rw [Finset.sum_eq_single j] at he
  · rw [Nat.sub_add_cancel (by omega : j.val ≤ k)] at he
    exact mul_ne_zero hj hk he
  · intro i _ hij
    by_cases hci : c i = 0
    · rw [hci,zero_mul]
    have hle := hj' i hci
    have hne : i.val ≠ j.val := fun h => hij (Fin.ext h)
    have hz' : g (k-j.val+i.val) = 0 :=
      not_ne_iff.mp (Nat.find_min hn (show k-j.val+i.val < k by omega))
    rw [hz',mul_zero]
  · simp

theorem block_zero {W : Submodule K (ℕ → K)} [FiniteDimensional K W]
    (hw : Reversible W) {g : ℕ → K} (hg : g ∈ W)
    {D : ℕ} (hd : finrank K W ≤ D) (s : ℕ) (hz : ∀ t < D, g (t+s) = 0) :
    g = 0 := by
  apply cancel_map (hw.shift s) hg W.zero_mem
  rw [map_zero]
  apply initial_zero hw (map_into (hw.shift s) hg) hd
  intro t ht
  simpa using hz t ht

/-- Finite propagation of an affine equality in a reversible space. -/
theorem propagate {W : Submodule K (ℕ → K)} [FiniteDimensional K W]
    (hw : Reversible W) {g : ℕ → K} (hg : g ∈ W) {d : ℕ} (hd : finrank K W ≤ d)
    (p a q b s : ℕ)
    (h : ∀ t < 2*d, g (p*(t+s)+a) = g (q*(t+s)+b)) :
    ∀ t, g (p*t+a) = g (q*t+b) := by
  let A := pick p a (K := K)
  let B := pick q b (K := K)
  have hw' := (hw.progression p a).sup (hw.progression q b)
  have hm : A g - B g ∈ W.map A ⊔ W.map B := by
    apply Submodule.sub_mem
    · exact (le_sup_left : W.map A ≤ W.map A ⊔ W.map B) ⟨g,hg,rfl⟩
    · exact (le_sup_right : W.map B ≤ W.map A ⊔ W.map B) ⟨g,hg,rfl⟩
  have hd' : finrank K ↥(W.map A ⊔ W.map B) ≤ 2*d := by
    have hs := Submodule.finrank_sup_add_finrank_inf_eq (W.map A) (W.map B)
    have ha := Submodule.finrank_map_le A W
    have hb := Submodule.finrank_map_le B W
    omega
  have he : A g - B g = 0 := block_zero hw' hm hd' s fun t ht =>
    sub_eq_zero.mpr (h t ht)
  exact fun t => congrFun (sub_eq_zero.mp he) t

#print axioms propagate
end CollatzConjecture.ATG.Hankel
