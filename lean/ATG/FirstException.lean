import Collatz.Reduction
import Collatz.Ledger.MixedResiduesMore

/-!
# A modular diagonal at the first surviving argument

The local comparison is purely arithmetic.  No tensor theorem is assumed here.
The last implication has an explicit and still open hypothesis.
-/
namespace CollatzConjecture.ATG
open Function

/-- A nonconstant triple above the supporting plane incurs positive cost. -/
theorem strictConvex {i j k : ℕ} (hs : 2 * k ≤ i + j)
    (hne : ¬(i = j ∧ j = k)) : 2 * k^2 < i^2 + j^2 := by
  have hsq : (2 * (k : ℤ))^2 ≤ ((i : ℤ) + j)^2 :=
    pow_le_pow_left₀ (by positivity) (by exact_mod_cast hs) 2
  by_cases he : i = j
  · subst i
    have hj : k < j := by omega
    have hpow : k^2 < j^2 := Nat.pow_lt_pow_left hj (by decide)
    omega
  · have hp : 0 < ((i : ℤ) - j)^2 :=
      sq_pos_of_ne_zero (sub_ne_zero.mpr (by exact_mod_cast he))
    have : 2 * (k : ℤ)^2 < (i : ℤ)^2 + (j : ℤ)^2 := by nlinarith
    exact_mod_cast this

/-- Clipping the exponent at zero changes nothing on the permitted support. -/
def weighted (h : ℕ → ℕ) (m q i j k : ℕ) : ℕ :=
  2 ^ (q * (i^2 + j^2 - 2 * k^2)) * h (m + i + j - 2 * k)

/-- The value below the plane vanishes, and the other off-diagonal entries
are multiples of the precision modulus. -/
theorem modularDiagonal (h : ℕ → ℕ) (m q i j k : ℕ)
    (hm : 0 < m) (hlo : ∀ x < m, h x = 0) :
    weighted h m q i j k ≡ (if i = j ∧ j = k then h m else 0) [MOD 2^q] := by
  by_cases e : i = j ∧ j = k
  · obtain ⟨rfl,rfl⟩ := e
    have e₁ : i^2 + i^2 - 2 * i^2 = 0 := by omega
    have e₂ : m + i + i - 2 * i = m := by omega
    simp [weighted, e₁, e₂]
    exact Nat.ModEq.refl _
  rw [ite_eq_right e, Nat.modEq_zero_iff_dvd]
  by_cases hs : 2 * k ≤ i + j
  · have hd : 1 ≤ i^2 + j^2 - 2*k^2 := by
      have := strictConvex hs e
      omega
    exact dvd_mul_of_dvd_left (pow_dvd_pow 2 (Nat.le_mul_of_pos_right q hd)) _
  · have hz := hlo (m + i + j - 2*k) (by omega)
    simp [weighted, hz]

/-- A finite no-descent test, including date zero. -/
def stays (m t x : ℕ) : ℕ :=
  if ∀ r ≤ t, m ≤ shortcutStep^[r] x then 1 else 0

theorem stays_below (m t x : ℕ) (hx : x < m) : stays m t x = 0 := by
  apply ite_eq_right
  intro h
  exact hx.not_ge (h 0 (Nat.zero_le _))

def GivesDiagonal (h : ℕ → ℕ) (m d q : ℕ) : Prop :=
  ∀ i j k : Fin d, weighted h m q i j k ≡
    (if i = j ∧ j = k then 1 else 0) [MOD 2^q]

theorem stays_diagonal {m t d q : ℕ} (hm : 0 < m)
    (h : ∀ r ≤ t, m ≤ shortcutStep^[r] m) :
    GivesDiagonal (stays m t) m d q := by
  intro i j k
  have h1 : stays m t m = 1 := ite_eq_left h
  have hv := modularDiagonal (stays m t) m q i j k hm (stays_below m t)
  simpa only [h1, Fin.val_inj] using hv

theorem diagonal_iff {m t d q : ℕ} (hm : 0 < m) (hd : 0 < d) (hq : 0 < q) :
    GivesDiagonal (stays m t) m d q ↔ ∀ r ≤ t, m ≤ shortcutStep^[r] m := by
  refine ⟨fun h => ?_, stays_diagonal hm⟩
  by_contra bad
  let z : Fin d := ⟨0, hd⟩
  have hh := h z z z
  have hn : 1 < (2:ℕ)^q := Nat.one_lt_pow hq.ne' (by decide)
  have hz : stays m t m = 0 := ite_eq_right bad
  simp [z, weighted, hz, Nat.ModEq, Nat.mod_eq_of_lt hn] at hh

/-- Open certificate condition. No claim of producing these witnesses. -/
def FiniteTest : Prop :=
  ∀ m : ℕ, 1 < m → ¬ Even m →
    ∃ t d q : ℕ, 2 ≤ d ∧ 2 * (d - 1) < m ∧ 0 < q ∧
      ¬ GivesDiagonal (stays m t) m d q

theorem open_steps_of_finiteTest (test : FiniteTest) :
    NoNontrivialCycle ∧ NoDivergentOrbit := by
  apply open_steps_of_collatz
  apply collatz_of_mixed_descent
  intro m hm
  by_cases he : Even m
  · exact meetsSmaller_of_even hm he
  obtain ⟨t,d,q,_,_,_,hno⟩ := test m hm he
  have hfail : ¬ ∀ r ≤ t, m ≤ shortcutStep^[r] m :=
    fun h => hno (stays_diagonal (by omega) h)
  push Not at hfail
  obtain ⟨r,_,hr⟩ := hfail
  obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate r m
  exact ⟨collatzStep^[j] m, j, 0, iterate_collatzStep_pos (by omega) j,
    hj.symm ▸ hr, rfl⟩

#print axioms modularDiagonal
#print axioms stays_diagonal
#print axioms diagonal_iff
#print axioms open_steps_of_finiteTest

end CollatzConjecture.ATG
