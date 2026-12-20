import ATG.FiniteLabels

/-!
# Constructive tasks whose successful resolution would settle each open step
-/
namespace CollatzConjecture.ATG.Hankel
open Function

def entries (K : Type*) [Field K] (b : ℕ → Bool) (n : ℕ) : K := if b n then 1 else 0

/-- The field can change at every window. -/
def Defect (b : ℕ → Bool) (X : ℕ) : Prop :=
  ∃ (K : Type) (_ : Field K), ¬ LinearIndependent K (column (entries K b) X (X/32))

theorem Defect.propagate {b : ℕ → Bool} {X L : ℕ} (hd : Defect b X)
    (hx : 512 ≤ X) (hl : 3*X ≤ L)
    (h : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (h1 : b 1 = true) (n : ℕ) (hn : 0 < n) (hn' : 64*n ≤ X) : b n = true := by
  obtain ⟨K,hK,hd⟩ := hd
  have hI : Internal (entries K b) L := by
    intro y hy hy' _
    simp only [entries, h y hy hy']
  have e := prefix_constant hI hx hl hd n hn hn'
  by_contra bad
  simp [entries,bad,h1] at e

def StayTarget : Prop :=
  ∀ M, ∃ X L, M ≤ X ∧ 3*X ≤ L ∧ Defect (stayBit L) X

def CycleTarget : Prop :=
  ∀ M, ∃ X, M ≤ X ∧ Defect (cycleBit (3*X)) X

theorem noDivergentOrbit_of_stay (ht : StayTarget) : NoDivergentOrbit := by
  intro n hn
  obtain ⟨X,L,hx,hl,hd⟩ := ht (512+64*n)
  have h1 : stayBit L 1 = true := by
    apply (stay_spec _ (by decide : 0 < 1)).mpr
    intro i
    obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i 1
    rcases iterate_one_mem j with h|h|h <;> omega
  have hs := (stay_spec _ hn).mp
    (hd.propagate (by omega) hl (stay_internal L) h1 n hn (by omega))
  refine ⟨2*L, fun m => ?_⟩
  obtain ⟨i,hi|hi⟩ := compare_steps n m <;> have := hs i <;> omega

theorem noNontrivialCycle_of_cycle (ht : CycleTarget) : NoNontrivialCycle := by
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
  obtain ⟨X,hx,hd⟩ := ht (512+64*n+B)
  have h1 : cycleBit (3*X) 1 = true := by
    by_contra! bad
    have ht' := (cycle_spec _ (by decide : 0 < 1)).mp (by simpa using bad)
    exact (ht' 0).2 rfl
  have hs := hd.propagate (by omega) le_rfl (cycle_internal (3*X)) h1 n hn (by omega)
  have hh : ∃ i, shortcutStep^[i] n = 1 := by
    by_contra! bad
    have he' : cycleBit (3*X) n = false := by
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

open scoped Classical in
/-- The original (unbounded-time) reaches-one bit, used for the direct test. -/
noncomputable def reachesBit (n : ℕ) : Bool := decide (∃ m, collatzStep^[m] n = 1)

theorem reaches_one_step (n : ℕ) : reachesBit n = reachesBit (collatzStep n) := by
  apply Bool.eq_iff_iff.mpr
  simp only [reachesBit, decide_eq_true_eq]
  constructor
  · rintro ⟨_|i,hi⟩
    · change n = 1 at hi
      subst n
      exact ⟨2,by decide⟩
    · exact ⟨i,hi⟩
  · rintro ⟨i, hi⟩
    exact ⟨i+1,hi⟩

theorem reaches_shortcut (n : ℕ) : reachesBit n = reachesBit (shortcutStep n) := by
  obtain ⟨k,hk⟩ := exists_collatzIterate_eq_shortcutIterate 1 n
  change collatzStep^[k] n = shortcutStep n at hk
  rw [← hk]
  clear hk
  induction k with
  | zero => rfl
  | succ k ih => rw [iterate_succ_apply', ← reaches_one_step, ih]

def DirectTarget : Prop := ∀ M, ∃ X, M ≤ X ∧ Defect reachesBit X

theorem open_steps_of_hankel (ht : DirectTarget) :
    NoNontrivialCycle ∧ NoDivergentOrbit := by
  apply open_steps_of_collatz
  intro n hn
  obtain ⟨X,hx,hd⟩ := ht (512+64*n)
  have h1 : reachesBit 1 = true := by
    simp only [reachesBit, decide_eq_true_eq]
    exact ⟨0,rfl⟩
  have h := hd.propagate (by omega) le_rfl
    (fun x _ _ => reaches_shortcut x) h1 n hn (by omega)
  simpa only [reachesBit, decide_eq_true_eq] using h

#print axioms noDivergentOrbit_of_stay
#print axioms noNontrivialCycle_of_cycle
#print axioms open_steps_of_hankel

end CollatzConjecture.ATG.Hankel
