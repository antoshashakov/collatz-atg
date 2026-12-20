import ATG.LocalHankel

/-!
# Transport to every large octave

A dependence forces equality of all labels already below X/64, even
if the labels are only invariant in a box.
-/
noncomputable section
namespace CollatzConjecture.ATG.Hankel

variable {K : Type*} {f : ℕ → K} {X L : ℕ}

theorem Internal.to_unit (h : Internal f L) (z : ℕ) (hz : 0 < z) (hb : 2*z ≤ L) :
    ∃ u, 0 < u ∧ u ≤ 2*z ∧ u % 3 ≠ 0 ∧ f u = f z := by
  induction z using Nat.strong_induction_on with
  | ind z ih =>
    rcases (show z = 2*(z/2) ∨ z = 2*(z/2)+1 by omega) with e | e
    · obtain ⟨u,hu,hu',hu3,hf⟩ := ih (z/2) (by omega) (by omega) (by omega)
      refine ⟨u,hu,by omega,hu3,hf.trans ?_⟩
      exact ((congrArg f e).trans (h.even _ (by omega) (by omega))).symm
    · exact ⟨3*(z/2)+2,by omega,by omega,by omega,
        ((congrArg f e).trans (h.odd _ (by omega))).symm⟩

/-- Two representatives of a colour whose ratio lies in [7/6,4/3].
Choosing r in {4,8,16,32} makes 2ru congruent to 4 or 7 modulo 9. -/
theorem Internal.pair (h : Internal f L) (u : ℕ) (hu : 0 < u)
    (hu3 : u % 3 ≠ 0) (hb : 64*u ≤ L) :
    ∃ x y, 0 < x ∧ x ≤ 32*u ∧ x%3 ≠ 0 ∧ y%3 ≠ 0 ∧
      7*x ≤ 6*y ∧ 3*y ≤ 4*x ∧ f x = f u ∧ f y = f u := by
  have h2 : f (2*u) = f u := h.even _ hu (by omega)
  have h4 : f (4*u) = f u := by
    rw [show 4*u = 2*(2*u) by omega, h.even _ (by omega) (by omega), h2]
  have h8 : f (8*u) = f u := by
    rw [show 8*u = 2*(4*u) by omega, h.even _ (by omega) (by omega), h4]
  have h16 : f (16*u) = f u := by
    rw [show 16*u = 2*(8*u) by omega, h.even _ (by omega) (by omega), h8]
  have h32 : f (32*u) = f u := by
    rw [show 32*u = 2*(16*u) by omega, h.even _ (by omega) (by omega), h16]
  have hv : ∃ v, 4*u ≤ v ∧ v ≤ 32*u ∧ (2*v%9 = 4 ∨ 2*v%9 = 7) ∧ f v = f u := by
    have ho : (2*(4*u)%9 = 4 ∨ 2*(4*u)%9 = 7) ∨
        (2*(8*u)%9 = 4 ∨ 2*(8*u)%9 = 7) ∨
        (2*(16*u)%9 = 4 ∨ 2*(16*u)%9 = 7) ∨
        (2*(32*u)%9 = 4 ∨ 2*(32*u)%9 = 7) := by
      have hm : u%9 < 9 := Nat.mod_lt _ (by decide)
      interval_cases hcase : u%9 <;> omega
    rcases ho with ho|ho|ho|ho
    · exact ⟨4*u,by omega,by omega,ho,h4⟩
    · exact ⟨8*u,by omega,by omega,ho,h8⟩
    · exact ⟨16*u,by omega,by omega,ho,h16⟩
    · exact ⟨32*u,by omega,by omega,ho,h32⟩
  obtain ⟨v,hv0,hv1,hv3,hf⟩ := hv
  let w := (2*v-1)/3
  have he : w = 2*(w/2)+1 ∧ 3*(w/2)+2 = v := by dsimp [w]; omega
  refine ⟨v,2*w,by omega,hv1,by omega,?_,?_,?_,hf,?_⟩
  · dsimp [w]; omega
  · dsimp [w]; omega
  · dsimp [w]; omega
  rw [h.even w (by omega) (by omega)]
  exact (congrArg f he.1).trans ((h.odd _ (by omega)).trans ((congrArg f he.2).trans hf))

/-- Double the pair together until one member reaches the interior. -/
theorem Internal.lift_pair (h : Internal f L) (hl : 3*X ≤ L) (c : K)
    (x y : ℕ) (hx : 0 < x) (hb : x < 2*X) (hx3 : x%3 ≠ 0) (hy3 : y%3 ≠ 0)
    (hs : 7*x ≤ 6*y) (ht : 3*y ≤ 4*x) (hfx : f x = c) (hfy : f y = c) :
    ∃ n, Inside X n ∧ n%3 ≠ 0 ∧ f n = c := by
  by_cases e : X ≤ x
  · by_cases hx' : X+X/32 ≤ x+1
    · exact ⟨x, ⟨hx',hb⟩, hx3, hfx⟩
    exact ⟨y, ⟨by omega,by omega⟩, hy3, hfy⟩
  exact Internal.lift_pair h hl c (2*x) (2*y) (by omega) (by omega) (by omega) (by omega)
    (by omega) (by omega) ((h.even x hx (by omega)).trans hfx)
    ((h.even y (by omega) (by omega)).trans hfy)
termination_by X-x
decreasing_by omega

theorem Internal.represent (h : Internal f L) (hl : 3*X ≤ L)
    (z : ℕ) (hz : 0 < z) (hb : 64*z ≤ X) :
    ∃ n, Inside X n ∧ n%3 ≠ 0 ∧ f n = f z := by
  obtain ⟨u,hu,hb',hu3,hf⟩ := h.to_unit z hz (by omega)
  obtain ⟨x,y,hx,hx',hx3,hy3,hs,ht,hfx,hfy⟩ := h.pair u hu hu3 (by omega)
  exact h.lift_pair hl _ x y hx (by omega) hx3 hy3 hs ht (hfx.trans hf) (hfy.trans hf)

variable [Field K]

theorem full_rank {m n : ℕ} (h : Internal f L) (hx : 512 ≤ X) (hl : 3*X ≤ L)
    (hm : 0 < m) (hm' : 64*m ≤ X) (hn : 0 < n) (hn' : 64*n ≤ X) (hne : f m ≠ f n) :
    LinearIndependent K (column f X (X/32)) := by
  obtain ⟨u,hu,hu3,hfu⟩ := h.represent hl m hm hm'
  obtain ⟨v,hv,hv3,hfv⟩ := h.represent hl n hn hn'
  apply local_hankel hx hl h hu hu3 hv hv3
  rwa [hfu,hfv]

theorem prefix_constant (h : Internal f L) (hx : 512 ≤ X) (hl : 3*X ≤ L)
    (hd : ¬ LinearIndependent K (column f X (X/32))) (n : ℕ) (hn : 0 < n)
    (hn' : 64*n ≤ X) : f n = f 1 := by
  by_contra e
  exact hd (full_rank h hx hl hn hn' (by decide) (by omega) e)

#print axioms full_rank
#print axioms prefix_constant
end CollatzConjecture.ATG.Hankel
