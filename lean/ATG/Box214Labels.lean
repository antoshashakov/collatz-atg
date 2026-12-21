import ATG.Box214Cert
import ATG.RecordPrice

/-!
# Simultaneous finite labels on the profile (2,1,4)

Every test uses one cap. At the first disagreement the bad endpoint
cannot reach the guaranteed small interval along any route consisting
of ordinary moves and earlier comparisons. Even a single chosen observation
time on each arm can therefore be used to reduce the test.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

def buyer214 (k : ℕ) := 144*k+10
def upper214 (k : ℕ) := 1296*k+89

structure Budget214 (L H : ℕ) : Prop where
  size : 2985985*H ≤ L
  base : 4 ≤ L

def Agrees214 (b : ℕ → Bool) (k : ℕ) := b (buyer214 k) = b (upper214 k)

structure First214 (b : ℕ → Bool) (k : ℕ) : Prop where
  bad : ¬ Agrees214 b k
  cheaper : ∀ j < k, Agrees214 b j

theorem constant214 {b : ℕ → Bool} {L H : ℕ} (budget : Budget214 L H)
    (inside : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (paid : ∀ k, buyer214 k < 196609*H → Agrees214 b k)
    {n : ℕ} (np : 0 < n) (small : n ≤ H) : b n = b 1 := by
  apply Bool.eq_iff_iff.mpr
  apply Box214.finite_cover (P := fun i => b i = true) H _ _ n np small
  · intro x hx cap
    exact Bool.eq_iff_iff.mp (inside _ hx (cap.le.trans budget.size))
  · intro k hk
    exact Bool.eq_iff_iff.mp (paid k hk)

theorem first214 {b : ℕ → Bool} {L H n : ℕ} (budget : Budget214 L H)
    (inside : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (np : 0 < n) (small : n ≤ H) (bad : b n ≠ b 1) :
    ∃ k, buyer214 k < 196609*n ∧ First214 b k := by
  classical
  have b' : Budget214 L n :=
    ⟨(Nat.mul_le_mul_left _ small).trans budget.size, budget.base⟩
  have ex : ∃ k, buyer214 k < 196609*n ∧ ¬Agrees214 b k := by
    by_contra! none
    exact bad (constant214 b' inside none np le_rfl)
  obtain ⟨cost,fail⟩ := Nat.find_spec ex
  refine ⟨Nat.find ex,cost,fail,fun j hj => ?_⟩
  by_contra no
  exact Nat.find_min ex hj ⟨by unfold buyer214 at *; omega,no⟩

/-- Finite paths using only edges tested at the original cap and buyer. -/
inductive Paid214 (L k : ℕ) : ℕ → ℕ → Prop
  | refl (x) : Paid214 L k x x
  | step {x} (p : 0 < x) (c : x ≤ L) : Paid214 L k x (shortcutStep x)
  | cheaper {j} (h : j < k) : Paid214 L k (buyer214 j) (upper214 j)
  | symm {x y} : Paid214 L k x y → Paid214 L k y x
  | trans {x y z} : Paid214 L k x y → Paid214 L k y z → Paid214 L k x z

theorem Paid214.labels {b : ℕ → Bool} {L k x y : ℕ}
    (route : Paid214 L k x y)
    (inside : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (first : First214 b k) : b x = b y := by
  induction route with
  | refl => rfl
  | step p c => exact inside _ p c
  | cheaper h => exact first.cheaper _ h
  | symm _ ih => exact ih.symm
  | trans _ _ ab bc => exact ab.trans bc

def Outside214 (L k z : ℕ) : Prop :=
  ∀ y, 0 < y → Paid214 L k z y → buyer214 k < 196609*y

/-- Keeping just the indicated finite prefix is a weaker, computable screen. -/
def Watch214 (L k z t : ℕ) : Prop :=
  (∀ i < t, shortcutStep^[i] z ≤ L) →
    buyer214 k < 196609 * shortcutStep^[t] z

theorem Outside214.watch {L k z : ℕ} (h : Outside214 L k z) (p : 0 < z)
    (t : ℕ) : Watch214 L k z t := by
  intro safe
  apply h _ (shortcut_pos p t)
  induction t with
  | zero => exact Paid214.refl _
  | succ t ih =>
    rw [iterate_succ_apply']
    exact .trans (ih (fun i hi => safe i (by omega)))
      (.step (shortcut_pos p _) (safe t (by omega)))

theorem outside214 {b : ℕ → Bool} {L H k z : ℕ} (budget : Budget214 L H)
    (inside : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (first : First214 b k) (cost : buyer214 k < 196609*H) (bad : b z ≠ b 1) :
    Outside214 L k z := by
  intro y p route
  by_contra! close
  have b' : Budget214 L y := by
    have := budget.size
    exact ⟨by omega,budget.base⟩
  have cheap : ∀ i, buyer214 i < 196609*y → Agrees214 b i := by
    intro i hi
    apply first.cheaper
    unfold buyer214 at *
    omega
  exact bad ((route.labels inside first).trans (constant214 b' inside cheap p le_rfl))

/-- The selected times may depend on the cap, index and observed arm. -/
def Screen214 (b : ℕ → Bool) (L H : ℕ) (t : ℕ → ℕ → ℕ) : Prop :=
  ∀ k, buyer214 k < 196609*H →
    ¬Paid214 L k (buyer214 k) (upper214 k) →
    (Watch214 L k (buyer214 k) (t k (buyer214 k)) ∨
     Watch214 L k (upper214 k) (t k (upper214 k))) → Agrees214 b k

theorem screen214_constant {b : ℕ → Bool} {L H : ℕ} {t : ℕ → ℕ → ℕ}
    (budget : Budget214 L H)
    (inside : ∀ n, 0 < n → n ≤ L → b n = b (shortcutStep n))
    (screen : Screen214 b L H t)
    {n : ℕ} (np : 0 < n) (small : n ≤ H) : b n = b 1 := by
  by_contra bad
  obtain ⟨k,hk,first⟩ := first214 budget inside np small bad
  have cost := hk.trans_le (Nat.mul_le_mul_left _ small)
  apply first.bad
  apply screen k cost (fun p => first.bad (p.labels inside first))
  by_cases low : b (buyer214 k) = b 1
  · have high : b (upper214 k) ≠ b 1 := fun he => first.bad (low.trans he.symm)
    exact Or.inr ((outside214 budget inside first cost high).watch
      (by unfold upper214; omega) _)
  exact Or.inl ((outside214 budget inside first cost low).watch
    (by unfold buyer214; omega) _)

theorem stay_one214 {L H : ℕ} (budget : Budget214 L H) : stayBit L 1 = true := by
  apply (stay_spec _ (by decide : 0 < 1)).mpr
  intro i
  obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i 1
  have := budget.base
  rcases iterate_one_mem j with h|h|h <;> omega

theorem screen214_empty {L H : ℕ} {t : ℕ → ℕ → ℕ}
    (budget : Budget214 L H) (screen : Screen214 (stayBit L) L H t) :
    recordSet L H = ∅ := by
  apply eq_empty_of_forall_notMem
  intro a hr
  obtain ⟨h,recA⟩ := mem_filter.mp hr
  obtain ⟨ha,_,d,exit,_⟩ := record_spec.mp recA
  have := mem_range.mp h
  have ok := (screen214_constant budget (stay_internal L) screen ha (by omega)).trans
    (stay_one214 budget)
  exact (not_lt_of_ge ((stay_spec L ha).mp ok d)) ((exit_spec _ _ _ _).mp exit).1

theorem screen214_tail {L H X : ℕ} {t : ℕ → ℕ → ℕ}
    (budget : Budget214 L H) (screen : Screen214 (stayBit L) L H t)
    (hl : 3*X ≤ L) :
    (errors (stayBit L) X).card =
      ∑ a ∈ recordSet L L \ recordSet L H, (visits L X a).card := by
  rw [screen214_empty budget screen, sdiff_empty, errors_as_records hl]

def Profile214Target (f : ℕ → ℕ → Bool) : Prop :=
  ∀ M, ∃ L H t, M ≤ H ∧ Budget214 L H ∧ Screen214 (f L) L H t

theorem stay_of_profile214 (h : Profile214Target stayBit) : NoDivergentOrbit := by
  apply stay_of_record_price
  intro ε e M
  obtain ⟨L,H,t,b,budget,screen⟩ := h M
  have := budget.size
  refine ⟨L,H,b,by omega,?_⟩
  simpa [recordPrice,screen214_empty budget screen] using e.le

theorem cycle_of_profile214 (ht : Profile214Target cycleBit) : NoNontrivialCycle := by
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
  obtain ⟨L,H,t,hx,budget,screen⟩ := ht (n+B)
  have := budget.size
  have h1 : cycleBit L 1 = true := by
    by_contra! bad
    have ht' := (cycle_spec _ (by decide : 0 < 1)).mp (by simpa using bad)
    exact (ht' 0).2 rfl
  have hs := (screen214_constant budget (cycle_internal L) screen hn (by omega)).trans h1
  have hh : ∃ i, shortcutStep^[i] n = 1 := by
    by_contra! bad
    have he' : cycleBit L n = false := by
      apply (cycle_spec _ hn).mpr
      intro i
      obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i n
      exact ⟨by rw [← hj]; have hbj := hB j; omega,bad i⟩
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

#print axioms constant214
#print axioms first214
#print axioms Paid214.labels
#print axioms outside214
#print axioms screen214_constant
#print axioms screen214_empty
#print axioms screen214_tail
#print axioms stay_of_profile214
#print axioms cycle_of_profile214
end CollatzConjecture.ATG.Hankel
