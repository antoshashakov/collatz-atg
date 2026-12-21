import ATG.LateStay

/-!
# Height control for a chain of Syracuse blocks

In each block count only the odd steps. With nonincreasing block endpoints,
the maximum after an intermediate shortcut state is paid by two block
budgets, independently of the total number of blocks.
-/
namespace CollatzConjecture.ATG.Hankel
open Function
open Erdos1135.Tao

def RiseBand (d x y : ℕ) : Prop :=
  ∃ t : ℕ, shortcutStep^[t] x = y ∧ 2^t * y ≤ 2^(2*d) * x ∧
    ∀ i j : ℕ, i ≤ j → j ≤ t → shortcutStep^[j] x ≤ 2^d * shortcutStep^[i] x

theorem band_same (x : ℕ) : RiseBand 0 x x := by
  refine ⟨0,rfl,by simp,?_⟩
  intro i j hi hj
  have : i = j := by omega
  simp [this]

theorem band_step {d x : ℕ} (hx : shortcutStep x ≤ 2^d*x)
    (hs : 2 * shortcutStep x ≤ 2^(2*d)*x) :
    RiseBand d x (shortcutStep x) := by
  refine ⟨1,rfl,by simpa using hs,?_⟩
  intro i j hi hj
  rcases hi.eq_or_lt with h|h
  · subst i
    exact Nat.le_mul_of_pos_left _ (by positivity)
  · rwa [show i = 0 by omega, show j = 1 by omega,iterate_zero, id_eq, iterate_one]

theorem band_concat {d e x y z : ℕ} (h : RiseBand d x y) (g : RiseBand e y z) :
    RiseBand (d+e) x z := by
  obtain ⟨t,ht,hc,h⟩ := h
  obtain ⟨s,hs,gc,g⟩ := g
  refine ⟨s+t,by rw [iterate_add_apply,ht,hs],?_,?_⟩
  · rw [pow_add,mul_add,pow_add]
    nlinarith only [Nat.mul_le_mul_left (2^t) gc, Nat.mul_le_mul_left (2^(2*e)) hc]
  intro i j hi hj
  have hf : ∀ a, t ≤ a → shortcutStep^[a] x = shortcutStep^[a-t] y := by
    intro a ha
    rw [← ht, ← iterate_add_apply,Nat.sub_add_cancel ha]
  rcases le_total j t with h1|h1
  · exact (h _ _ hi h1).trans
      (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) (by omega)))
  rcases le_total t i with h2|h2
  · rw [hf i h2,hf j h1]
    exact (g (i-t) (j-t) (by omega) (by omega)).trans
      (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) (by omega)))
  · have hu := h _ _ h2 le_rfl
    rw [ht] at hu
    rw [hf j h1,add_comm d e,pow_add,mul_assoc]
    exact (g 0 (j-t) (by omega) (by omega)).trans (Nat.mul_le_mul_left _ hu)

theorem band_power (a x : ℕ) : RiseBand 0 (2^a*x) x := by
  induction a with
  | zero => simpa using band_same x
  | succ a ih =>
    rw [pow_succ',mul_assoc]
    have hh : shortcutStep (2*(2^a*x)) = 2^a*x := by
      rw [shortcutStep,ite_eq_left (show Even (2*(2^a*x)) from ⟨2^a*x,by omega⟩),
        Nat.mul_div_cancel_left _ (by omega)]
    have hr : RiseBand 0 (2*(2^a*x)) (2^a*x) := by
      have h := band_step (d := 0) (x := 2*(2^a*x)) (by rw [hh,pow_zero]; omega)
        (by rw [hh]; simp)
      rwa [hh] at h
    exact band_concat hr ih

theorem band_syracuse {x : ℕ} (hx : Odd x) : RiseBand 1 x (syracuse x) := by
  have hodd := Nat.not_even_iff_odd.mpr hx
  have hpos := hx.pos
  have hs : shortcutStep x ≤ 2^1*x := by
    rw [shortcutStep,ite_eq_right hodd,pow_one]
    omega
  have ha := two_pow_syracuseExponent_mul_syracuse x
  have hn := syracuseExponent_pos_of_odd hx
  let a := syracuseExponent x - 1
  have he : syracuseExponent x = a+1 := by dsimp [a]; omega
  rw [he,pow_succ',mul_assoc] at ha
  have hh : shortcutStep x = 2^a * syracuse x := by
    rw [shortcutStep,ite_eq_right hodd]
    omega
  have h := band_step hs (by norm_num at hs ⊢; omega)
  rw [hh] at h
  exact band_concat h (band_power a _)

theorem band_iterate {x : ℕ} (hx : Odd x) (d : ℕ) :
    RiseBand d x (syracuse^[d] x) := by
  induction d with
  | zero => exact band_same x
  | succ d ih =>
    rw [iterate_succ_apply']
    exact band_concat ih (band_syracuse (syracuse_iterate_odd_trajectory d x hx))

/-- An actual path to the anchor, with separate total and local budgets. -/
def Sheltered (a D b x : ℕ) : Prop :=
  ∃ t : ℕ, shortcutStep^[t] x = a ∧ 2^t * a ≤ 2^(2*b) * x ∧
    (∀ i ≤ t, shortcutStep^[i] x ≤ 2^D*x) ∧
    ∀ i j : ℕ, i ≤ j → j ≤ t → shortcutStep^[j] x ≤ 2^(2*D)*shortcutStep^[i] x

theorem sheltered_base (a D b : ℕ) : Sheltered a D b a := by
  refine ⟨0,rfl,?_,?_,?_⟩
  · simp only [pow_zero,one_mul]
    exact Nat.le_mul_of_pos_left _ (by positivity)
  · intro i hi
    rw [show i = 0 by omega,iterate_zero, id_eq]
    exact Nat.le_mul_of_pos_left _ (by positivity)
  · intro i j hi hj
    rw [show i = j by omega]
    exact Nat.le_mul_of_pos_left _ (by positivity)

theorem sheltered_prepend {a D b b' d x y : ℕ}
    (hy : Sheltered a D b y) (hxy : y ≤ x)
    (hd : d ≤ D) (hb : d+b ≤ b') (p : RiseBand d x y) : Sheltered a D b' x := by
  obtain ⟨t,ht,hc,h⟩ := p
  obtain ⟨s,ht',hc',hstart,hall⟩ := hy
  have hf : ∀ v, t ≤ v → shortcutStep^[v] x = shortcutStep^[v-t] y := by
    intro v hv
    rw [← ht, ← iterate_add_apply,Nat.sub_add_cancel hv]
  have hs : ∀ i j, i ≤ j → j ≤ t →
      shortcutStep^[j] x ≤ 2^D * shortcutStep^[i] x := by
    intro i j hi hj
    exact (h _ _ hi hj).trans (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) hd))
  refine ⟨s+t,by rw [iterate_add_apply,ht,ht'],?_,?_,?_⟩
  · have hle : 2^(s+t)*a ≤ 2^(2*(d+b))*x := by
      rw [pow_add,mul_add,pow_add]
      nlinarith only [Nat.mul_le_mul_left (2^t) hc', Nat.mul_le_mul_left (2^(2*b)) hc]
    exact hle.trans (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) (by omega)))
  · intro i hi
    rcases le_total i t with hi'|hi'
    · exact hs 0 i (by omega) hi'
    · rw [hf i hi']
      exact (hstart _ (by omega)).trans (Nat.mul_le_mul_left _ hxy)
  · intro i j hi hj
    rcases le_total j t with hj'|hj'
    · exact (hs i j hi hj').trans (Nat.mul_le_mul_right _
        (Nat.pow_le_pow_right (by decide) (show D ≤ 2*D by omega)))
    rw [hf j hj']
    rcases le_total t i with he|he
    · rw [hf i he]
      exact hall _ _ (by omega) (by omega)
    · have hu := hs i t he le_rfl
      rw [ht] at hu
      rw [two_mul,pow_add,mul_assoc]
      exact (hstart _ (by omega)).trans (Nat.mul_le_mul_left _ hu)

#print axioms band_iterate
#print axioms sheltered_prepend
end CollatzConjecture.ATG.Hankel
