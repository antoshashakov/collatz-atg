import ATG.ShelteredCount
import ATG.TiltCount

/-!
# A common first exit value within a short range of clocks

Each Boolean test can be evaluated on finite data. A first exit from a positive
start below the cap occurs by step L, if it occurs at all.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

def firstExit (L y t x : ℕ) : Bool :=
  decide (L < y ∧ shortcutStep^[t] x = y ∧ ∀ i : Fin t, shortcutStep^[i.val] x ≤ L)

theorem exit_spec (L y t x : ℕ) : firstExit L y t x = true ↔
    L < y ∧ shortcutStep^[t] x = y ∧ ∀ i < t, shortcutStep^[i] x ≤ L := by
  rw [firstExit,decide_eq_true_eq]
  exact ⟨fun ⟨h,g,w⟩ => ⟨h,g,fun i hi => w ⟨i,hi⟩⟩,
    fun ⟨h,g,w⟩ => ⟨h,g,fun i => w i.val i.isLt⟩⟩

def missBlock (L k y j x : ℕ) : Bool :=
  !decide (∃ i : Fin (27*k+1), k < j+i.val ∧ firstExit L y (j+i.val) x = true)

theorem exits_of_unbounded {x : ℕ} (h : HasUnboundedOrbit x) (L : ℕ) :
    ∃ y j, firstExit L y j x = true := by
  have h' : ∃ i, L < shortcutStep^[i] x := by
    obtain ⟨i,hi⟩ := h (2*L)
    obtain ⟨a,ha|ha⟩ := compare_steps x i <;> exact ⟨a,by omega⟩
  let j := Nat.find h'
  refine ⟨_,j,(exit_spec _ _ _ _).mpr ⟨Nat.find_spec h',rfl,?_⟩⟩
  exact fun i hi => le_of_not_gt (Nat.find_min h' hi)

theorem exit_before_cap {L y t x : ℕ} (hx : 0 < x)
    (he : firstExit L y t x = true) : t ≤ L := by
  by_contra! ht
  obtain ⟨hl,hy,_⟩ := (exit_spec _ _ _ _).mp he
  have hp : 0 < shortcutStep^[t] x := shortcut_pos hx _
  have hstay : stayBit L x = true := by
    unfold stayBit
    simp only [decide_eq_true_eq]
    intro i
    exact ((exit_spec _ _ _ _).mp he).2.2 _ (by have := i.isLt; omega)
  have := (stay_spec L hx).mp hstay t
  omega

theorem exit_transfer {x a L y j t : ℕ} (ha : shortcutStep^[t] x = a)
    (hs : safePrefix L t x) (he : firstExit L y j a = true) :
    firstExit L y (j+t) x = true := by
  obtain ⟨hl,hy,h⟩ := (exit_spec _ _ _ _).mp he
  refine (exit_spec _ _ _ _).mpr ⟨hl,by rw [iterate_add_apply,ha,hy],?_⟩
  intro i hi
  rcases le_total i t with hi'|hi'
  · exact hs _ hi'
  · have hf := h (i-t) (by omega)
    rwa [← ha,← iterate_add_apply,Nat.sub_add_cancel hi'] at hf

theorem halve_to (s x : ℕ) : shortcutStep^[s] (2^s*x) = x := by
  induction s with
  | zero => simp
  | succ s ih =>
    rw [pow_succ',mul_assoc,iterate_succ_apply,shortcutStep,
      ite_eq_left (show Even (2*(2^s*x)) from ⟨2^s*x,by omega⟩),
        Nat.mul_div_cancel_left _ (by omega)]
    exact ih

theorem anchor_hit {x a L u D : ℕ} (ha : 0 < a)
    (hs : Sheltered a D (500*u) x) (hd : 2*D+2 ≤ 5*u)
    (hx : x ≤ 2^(40*u)) (hl : 2^(40*u) ≤ L)
    (hp : safePrefix L (40*u) x) (ho : oddCount (40*u) x ≤ 22*u) :
    ∃ t ≤ 26*(40*u), shortcutStep^[t] x = a ∧ safePrefix L t x := by
  obtain ⟨t,he,hc,_,hf⟩ := hs
  have htime : (2:ℕ)^t ≤ 2^(2*(500*u)+40*u) := by
    rw [pow_add]
    exact (Nat.le_mul_of_pos_right _ ha).trans (hc.trans (Nat.mul_le_mul_left _ hx))
  have ht := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp htime
  refine ⟨t,by omega,he,?_⟩
  intro i hi
  rcases le_total i (40*u) with h|h
  · exact hp _ h
  · refine (hf _ _ h hi).trans ((Nat.mul_le_mul_left _ (height_40 hx ho)).trans ?_)
    rw [← pow_add]
    exact (Nat.pow_le_pow_right (by decide) (show 2*D+(35*u+1) ≤ 40*u by omega)).trans hl

theorem mark_lift {x a L u s y j : ℕ} (ha : 0 < a)
    (he : firstExit L y j a = true)
    (hx : 0 < x) (hy : x ≤ 2^(40*u))
    (hl : 3*2^(40*u+s) ≤ L) (hs : safePrefix L (40*u) x)
    (ho : oddCount (40*u) x ≤ 22*u)
    (h : ∃ D, 2*D+2 ≤ 5*u ∧ Sheltered a D (500*u) x) :
    liftBit (2^(40*u+s)) (missBlock L (40*u+s) y j) x = false := by
  obtain ⟨D,hd,h⟩ := h
  have hbase : 2^(40*u) ≤ L := by
    have hle : (2:ℕ)^(40*u) ≤ 2^(40*u+s) := Nat.pow_le_pow_right (by decide) (by omega)
    omega
  obtain ⟨r,hr,har,hpr⟩ := anchor_hit ha h hd hy hbase hs ho
  have hmul : 2^s*x ≤ 2^(40*u+s) := by
    rw [add_comm,pow_add]
    exact Nat.mul_le_mul_left _ hy
  have hp : 0 < 2^s*x := by positivity
  have hk : 2^(40*u+s) < (2^(40*u+s)+1)*(2^s*x) :=
    lt_of_lt_of_le (Nat.lt_succ_self _) (Nat.le_mul_of_pos_right _ hp)
  obtain ⟨_,hlo,hhi,_⟩ := liftTime_spec (fun _ => false) (fun _ _ _ => rfl) hp hmul hk rfl
  let t := liftTime (2^(40*u+s)) (2^s*x)
  have h0 : 2^(40*u+s) ≤ 2^(s+t)*x := by rwa [add_comm s t,pow_add (2:ℕ) t s,mul_assoc]
  have h1 : 2^(s+t)*x < 2*2^(40*u+s) := by rwa [add_comm s t,pow_add,mul_assoc]
  have h2 : 2^(s+t)*x ≤ L := by omega
  have ht : s+t ≤ 40*u+s := by
    have hpow : (2:ℕ)^(s+t) < 2^(40*u+s+1) := by
      rw [pow_succ']
      exact lt_of_le_of_lt (Nat.le_mul_of_pos_right _ hx) h1
    exact Nat.le_of_lt_succ ((Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mp hpow)
  have hsmall : x ≤ L := hy.trans hbase
  have hpre : safePrefix L (s+t) (2^(s+t)*x) := by
    exact fun i hi => safe_shift (s+t) hs h2 i (by omega)
  have hey := exit_transfer (halve_to (s+t) x) hpre (exit_transfer har hpr he)
  rw [Nat.add_assoc] at hey
  have hlate : 40*u+s < j+(r+(s+t)) := by
    by_contra! hlt
    have ht' := safe_shift (s+t) hs h2 (j+(r+(s+t))) (by omega)
    obtain ⟨hLy,hx',_⟩ := (exit_spec _ _ _ _).mp hey
    omega
  apply (liftBit_off _ _ _).mpr
  refine ⟨s+t,h0,h1,?_⟩
  simp only [missBlock,Bool.not_eq_false',decide_eq_true_eq]
  exact ⟨⟨r+(s+t),by omega⟩,hlate,hey⟩

#print axioms exit_before_cap
#print axioms anchor_hit
#print axioms mark_lift
end CollatzConjecture.ATG.Hankel
