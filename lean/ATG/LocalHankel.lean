import ATG.Extension
import Collatz.Ledger.MixedResiduesMore

/-!
# Local rigidity of the Hankel matrix of Collatz labels
-/
noncomputable section
namespace CollatzConjecture.ATG.Hankel
open Module
variable {K : Type*}

def Inside (X n : ℕ) : Prop := X + X/32 ≤ n+1 ∧ n < 2*X

/-- The edge condition is local. It has no implications for an edge crossing
the upper boundary. -/
def Internal (f : ℕ → K) (L : ℕ) : Prop :=
  ∀ n, 0 < n → n ≤ L → shortcutStep n ≤ L → f n = f (shortcutStep n)

theorem step_even (t : ℕ) : shortcutStep (2*t) = t := by
  simp [shortcutStep]

theorem step_odd (t : ℕ) : shortcutStep (2*t+1) = 3*t+2 := by
  rw [shortcutStep, ite_eq_right (by rw [Nat.even_iff]; omega)]
  omega

theorem Internal.even {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (ht : 0 < t) (hl : 2*t ≤ L) : f (2*t) = f t := by
  simpa only [step_even] using h (2*t) (by omega) hl (by rw [step_even]; omega)

theorem Internal.odd {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (hl : 3*t+2 ≤ L) : f (2*t+1) = f (3*t+2) := by
  simpa only [step_odd] using h (2*t+1) (by omega) (by omega) (by rwa [step_odd])

theorem Internal.raise_one {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (hl : 6*t+2 ≤ L) : f (4*t+1) = f (6*t+2) := by
  simpa only [← mul_assoc, show 2*2 = 4 by rfl, show 3*2 = 6 by rfl] using
    h.odd (2*t) (by omega)

theorem Internal.down_one {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (hl : 6*t+2 ≤ L) : f (3*t+1) = f (4*t+1) := by
  rw [h.raise_one t hl, show 6*t+2=2*(3*t+1) by omega, h.even _ (by omega) (by omega)]

theorem Internal.down_two {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (hl : 4*t+2 ≤ L) : f (3*t+2) = f (4*t+2) := by
  rw [show 4*t+2=2*(2*t+1) by omega, h.even _ (by omega) (by omega), h.odd t (by omega)]

theorem Internal.raise_two {f : ℕ → K} {L : ℕ} (h : Internal f L)
    (t : ℕ) (hl : 6*t+4 ≤ L) : f (4*t+2) = f (6*t+4) := by
  rw [← h.down_two t (by omega), show 6*t+4=2*(3*t+2) by omega,
      h.even _ (by omega) (by omega)]

variable [Field K]

/-- Five pairs of affine identities on the interior force a constant label
on its integers coprime to three, provided there is any column dependence. -/
theorem constant_on_units {f : ℕ → K} {X L : ℕ} (hx : 512 ≤ X) (hl : 3*X ≤ L)
    (h : Internal f L) (hdep : ¬ LinearIndependent K (column f X (X/32))) :
    ∃ c, ∀ n, Inside X n → n % 3 ≠ 0 → f n = c := by
  obtain ⟨W, hfin, hw, hd, g, hg, he⟩ := extension hdep
  let _ : FiniteDimensional K W := hfin
  have hdim : finrank K W ≤ X/32-1 := by omega
  have h1 : ∀ t, g (2*t+1) = g (3*t+2) := by
    apply propagate hw hg hdim 2 1 3 2 ((X+X/32+1)/2)
    intro t ht
    rw [he _ (by omega) (by omega), he _ (by omega) (by omega)]
    exact h.odd _ (by omega)
  have h2 : ∀ t, g (3*t+1) = g (4*t+1) := by
    apply propagate hw hg hdim 3 1 4 1 ((X+X/32+2)/3)
    intro t ht
    rw [he _ (by omega) (by omega), he _ (by omega) (by omega)]
    exact h.down_one _ (by omega)
  have h3 : ∀ t, g (4*t+1) = g (6*t+2) := by
    apply propagate hw hg hdim 4 1 6 2 ((X+X/32+3)/4)
    intro t ht
    rw [he _ (by omega) (by omega), he _ (by omega) (by omega)]
    exact h.raise_one _ (by omega)
  have h4 : ∀ t, g (3*t+2) = g (4*t+2) := by
    apply propagate hw hg hdim 3 2 4 2 ((X+X/32+2)/3)
    intro t ht
    rw [he _ (by omega) (by omega), he _ (by omega) (by omega)]
    exact h.down_two _ (by omega)
  have h5 : ∀ t, g (4*t+2) = g (6*t+4) := by
    apply propagate hw hg hdim 4 2 6 4 ((X+X/32+3)/4)
    intro t ht
    rw [he _ (by omega) (by omega), he _ (by omega) (by omega)]
    exact h.raise_two _ (by omega)
  let B := pick 3 2 g
  have hB : B ∈ W.map (pick 3 2) := ⟨g,hg,rfl⟩
  let _ : FiniteDimensional K (shifts B 1) := (hw.progression 3 2).shift_span_finite hB
  have ha : ∀ t, g (3*t+1) = B (2*t) := by
    intro t
    rw [h2 t, h3 t, show 6*t+2 = 3*(2*t)+2 by omega]
    rfl
  have hb : ∀ t, B t = g (3*(2*t+1)+1) := by
    intro t
    change g (3*t+2) = _
    rw [h4 t, h5 t, show 6*t+4 = 3*(2*t+1)+1 by omega]
  have hf : ∀ t, B (4*t+2) = B t := by
    intro t
    conv => rhs; rw [hb t, ha]
    rw [show 4*t+2 = 2*(2*t+1) by omega]
  have hg' : ∀ t, B (3*t) = B (4*t) := by
    intro t
    change g (3*(3*t)+2) = B (4*t)
    rw [← h1, show 2*(3*t)+1 = 3*(2*t)+1 by omega, ha,
        show 2*(2*t) = 4*t by omega]
  have hc := substitutions B hf hg'
  refine ⟨B 0, ?_⟩
  rintro n ⟨hn, hn'⟩ h3n
  rw [← he n hn hn']
  rcases (show n = 3*(n/3)+1 ∨ n = 3*(n/3)+2 by omega) with e | e
  · rw [e, ha]
    exact hc _
  · rw [e]
    exact hc _

/-- Local full rank over an arbitrary field. -/
theorem local_hankel {f : ℕ → K} {X L : ℕ} (hx : 512 ≤ X) (hl : 3*X ≤ L)
    (h : Internal f L) {m n : ℕ} (hm : Inside X m) (hm' : m % 3 ≠ 0)
    (hn : Inside X n) (hn' : n % 3 ≠ 0) (hne : f m ≠ f n) :
    LinearIndependent K (column f X (X/32)) := by
  by_contra hdep
  obtain ⟨_,hc⟩ := constant_on_units hx hl h hdep
  exact hne ((hc m hm hm').trans (hc n hn hn').symm)

#print axioms constant_on_units
#print axioms local_hankel

end CollatzConjecture.ATG.Hankel
