import Mathlib

/-!
# Two substitutions on a finite-dimensional translate space

The variables are positive-characteristic or characteristic-zero field elements.
All sequence indices are natural numbers, and all the identities are one-sided.
-/
noncomputable section
namespace CollatzConjecture.ATG.Hankel
open Module

variable {K : Type*} [Field K]

/-- Restriction to an arithmetic progression. -/
def pick (a b : ℕ) : Module.End K (ℕ → K) where
  toFun f n := f (a*n+b)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

@[simp] theorem pick_apply (a b : ℕ) (f : ℕ → K) (n : ℕ) :
    pick a b f n = f (a*n+b) := rfl

/-- Span of shifts by multiples of a fixed stride. -/
def shifts (f : ℕ → K) (s : ℕ := 1) : Submodule K (ℕ → K) :=
  Submodule.span K (Set.range (fun j => pick 1 (s*j) f))

theorem in_shifts (f : ℕ → K) (s j : ℕ) : pick 1 (s*j) f ∈ shifts f s :=
  Submodule.subset_span ⟨j, rfl⟩

theorem in_all (f : ℕ → K) (j : ℕ) : pick 1 j f ∈ shifts f 1 := by
  simpa only [one_mul] using in_shifts f 1 j

theorem self_mem (f : ℕ → K) : f ∈ shifts f 1 := by
  have : pick 1 0 f = f := by ext; simp
  simpa only [this] using in_all f 0

/-- If a subspace of W maps onto a superset of W, all three spaces
have equal dimension, and both inclusions are equalities. -/
theorem full_image {W P : Submodule K (ℕ → K)} [FiniteDimensional K W]
    {L : Module.End K (ℕ → K)} (hP : P ≤ W) (hL : W ≤ P.map L) :
    P = W ∧ P.map L = W := by
  let _ : FiniteDimensional K P := FiniteDimensional.of_injective
    (Submodule.inclusion hP) (Submodule.inclusion_injective hP)
  have hd := Submodule.finrank_map_le L P
  exact ⟨Submodule.eq_of_le_of_finrank_le hP ((Submodule.finrank_mono hL).trans hd),
    (Submodule.eq_of_le_of_finrank_le hL (hd.trans (Submodule.finrank_mono hP))).symm⟩

theorem cancel_map {W : Submodule K (ℕ → K)} [FiniteDimensional K W]
    {L : Module.End K (ℕ → K)} (hL : W.map L = W)
    {x y : ℕ → K} (hx : x ∈ W) (hy : y ∈ W) (hxy : L x = L y) : x = y := by
  have hm : ∀ x ∈ W, L x ∈ W := fun x h =>
    hL ▸ (show L x ∈ W.map L from ⟨x, h, rfl⟩)
  let R : Module.End K W := L.restrict hm
  have hs : Function.Surjective R := by
    rintro ⟨z, hz⟩
    obtain ⟨a, ha, rfl⟩ : z ∈ W.map L := hL.symm ▸ hz
    exact ⟨⟨a, ha⟩, rfl⟩
  have hi : Function.Injective R := LinearMap.injective_iff_surjective.mpr hs
  exact congrArg Subtype.val (hi (a₁ := ⟨x,hx⟩) (a₂ := ⟨y,hy⟩) (Subtype.ext hxy))

theorem map_into {W : Submodule K (ℕ → K)} {L : Module.End K (ℕ → K)}
    (hL : W.map L = W) {x : ℕ → K} (hx : x ∈ W) : L x ∈ W := by
  rw [← hL]
  exact ⟨x, hx, rfl⟩

/-- Rigidity from two identities. No periodicity assumption, no restriction
on characteristic, and no divisibility assumption on the coefficients. -/
theorem substitutions (f : ℕ → K) [FiniteDimensional K (shifts f 1)]
    (hf : ∀ t, f (4*t+2) = f t) (hg : ∀ t, f (3*t) = f (4*t)) :
    ∀ t, f t = f 0 := by
  let W := shifts f 1
  let U : Module.End K (ℕ → K) := pick 4 0
  let V : Module.End K (ℕ → K) := pick 3 0
  have hU : W.map U = W := by
    apply (full_image le_rfl _).2
    apply Submodule.span_le.mpr
    rintro _ ⟨j,rfl⟩
    refine ⟨pick 1 (4*j+2) f, in_all f _, ?_⟩
    ext n
    simpa [U, mul_add, add_assoc] using hf (n+j)
  have h4 : shifts f 4 = W := by
    have hh : shifts f 4 ≤ W := by
      apply Submodule.span_le.mpr
      rintro _ ⟨j,rfl⟩
      exact in_all f _
    apply (full_image (L := U.comp (pick 1 2)) hh _).1
    apply Submodule.span_le.mpr
    rintro _ ⟨j,rfl⟩
    refine ⟨pick 1 (4*j) f, in_shifts f 4 j, ?_⟩
    ext n
    simpa [U, mul_add, add_assoc, add_comm, add_left_comm] using hf (n+j)
  have hV : W.map V = W := by
    apply (full_image le_rfl _).2
    calc
      W = (shifts f 4).map U := by rw [h4,hU]
      _ ≤ W.map V := by
        rw [shifts, Submodule.map_span]
        apply Submodule.span_le.mpr
        rintro _ ⟨_,⟨j,rfl⟩,rfl⟩
        refine ⟨pick 1 (3*j) f, in_all f _, ?_⟩
        ext n
        simpa [U,V,mul_add] using hg (n+j)
  have h2 : U (pick 1 2 f) = f := by ext n; simpa [U] using hf n
  have hv2 : V (pick 1 2 f) = f := by
    apply cancel_map hU (map_into hV (in_all _ _)) (self_mem _)
    calc
      U (V (pick 1 2 f)) = V (U (pick 1 2 f)) := by
        ext n
        simp [U,V]
        ring_nf
      _ = U f := by rw [h2]; ext n; simpa [U,V] using hg n
  have hk : ∀ n, f (3*n+2) = f n := by
    intro n
    simpa [V] using congrFun hv2 n
  have h8 : pick 1 8 f = pick 1 10 f := by
    apply cancel_map hU (in_all _ _) (in_all _ _)
    apply cancel_map hV (map_into hU (in_all _ _)) (map_into hU (in_all _ _))
    ext n
    simp [U,V]
    rw [show 4*(3*n)+8 = 3*(4*n+2)+2 by ring,
        show 4*(3*n)+10 = 4*(3*n+2)+2 by ring, hk, hf n, hf, hk]
  have he : ∀ n, f (2*n+10) = f 10 := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      have h := congrFun h8 (2*n+2)
      simp at h
      rw [show 2*(n+1)+10 = 2*n+2+10 by omega, ← h,
        show 2*n+2+8 = 2*n+10 by omega, ih]
  have ha : ∀ n, f n = f 10 := by
    intro n
    rw [← hf n, ← hf (4*n+2), show 4*(4*n+2)+2 = 2*(8*n)+10 by omega]
    exact he _
  exact fun t => (ha t).trans (ha 0).symm

#print axioms substitutions

end CollatzConjecture.ATG.Hankel
