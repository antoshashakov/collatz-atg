import ATG.RecordHorizon
import ATG.Box214Labels

/-!
# A fixed number of clocks from the first failed 214 comparison

A first failed comparison exposes a strict exit record on its bad arm
in fewer than 21*81152 shortcuts. Its address is in the interval allowed
by the original buyer. Testing the equality of the exposed record bits
only at unpaid comparisons suffices for boundedness.
-/

namespace CollatzConjecture.ATG.Hankel
open Function

/-- A specific occurrence of a strict record in the permitted range. -/
def LocalRecord214 (L k z : ℕ) : Prop :=
  ∃ i : Fin (81152*21),
    (∀ j : Fin i.val, shortcutStep^[j.val] z ≤ L) ∧
    parityScore i.val z ≤ 0 ∧
    buyer214 k < 196609 * shortcutStep^[i.val] z ∧
    shortcutStep^[i.val] z ≤ z ∧
    fullRecord L (shortcutStep^[i.val] z) = true

theorem localRecord214_exit {L k z : ℕ} (p : 0 < z)
    (r : LocalRecord214 L k z) : stayBit L z = false := by
  obtain ⟨i,_,_,_,_,h⟩ := r
  obtain ⟨_,_,t,he,_⟩ := record_spec.mp h
  by_contra! bad
  have h' := (stay_spec L p).mp (by simpa using bad) (t+i.val)
  rw [iterate_add_apply] at h'
  exact (not_lt_of_ge h') ((exit_spec _ _ _ _).mp he).1

theorem exit_localRecord214 {H L k z : ℕ} (b : Budget214 L H)
    (h : SafeFloor L) (first : First214 (stayBit L) k)
    (cost : buyer214 k < 196609*H)
    (p : 0 < z) (c : z ≤ 9*buyer214 k) (bad : stayBit L z = false) :
    LocalRecord214 L k z := by
  have safe : z ≤ L := by have := b.size; omega
  have out := outside214 b (stay_internal L) first cost
    (z := z) (by rw [bad,stay_one214 b]; decide)
  obtain ⟨y,t,et⟩ := exit_of_false p bad
  obtain ⟨i,hi⟩ := exists_last_low z t
  obtain ⟨it,recA,_⟩ := exit_to_record p safe et hi
  have pre := ((exit_spec _ _ _ _).mp et).2.2
  have low : parityScore i z ≤ 0 := by simpa [parityScore_zero] using hi.2.1 0 (by omega)
  have f : ∀ j < i, 32768 ≤ shortcutStep^[j] z :=
    fun j hj => high_before_exit h p et _ (by omega)
  have paid := out.watch p i (fun j hj => pre j (by omega))
  have small : shortcutStep^[i] z ≤ z := by
    simpa using high_descent f (s := 0) (by omega) low
  have bound : i < 81152*21 := by
    by_contra! late
    have e := high_descent f late low
    norm_num at e
    unfold buyer214 at paid c
    omega
  exact ⟨⟨i,bound⟩,fun j => pre _ (j.isLt.trans it),low,paid,small,recA⟩

/-- There is no requirement at an already connected pair or when
both finite lists are empty. Each list asks only for actual records. -/
def LocalBalance214 (L H : ℕ) : Prop :=
  ∀ k, buyer214 k < 196609*H →
    ¬ Paid214 L k (buyer214 k) (upper214 k) →
    (LocalRecord214 L k (buyer214 k) ↔ LocalRecord214 L k (upper214 k))

theorem balance214_constant {L H n : ℕ} (b : Budget214 L H) (h : SafeFloor L)
    (bal : LocalBalance214 L H) (p : 0 < n) (s : n ≤ H) :
    stayBit L n = true := by
  by_contra! bad
  obtain ⟨k,c,first⟩ := first214 b (stay_internal L) p s
    (by rwa [stay_one214 b])
  have cost := c.trans_le (Nat.mul_le_mul_left _ s)
  have hb := bal k cost (fun path => first.bad (path.labels (stay_internal L) first))
  have same : ∀ z, 0 < z → z ≤ 9*buyer214 k →
      (stayBit L z = false ↔ LocalRecord214 L k z) :=
    fun _ hz g => ⟨exit_localRecord214 b h first cost hz g,localRecord214_exit hz⟩
  apply first.bad
  unfold Agrees214
  have lo := same (buyer214 k) (by unfold buyer214; omega) (by omega)
  have up := same (upper214 k) (by unfold upper214; omega)
    (by unfold buyer214 upper214; omega)
  rw [hb] at lo
  simp only [Bool.eq_false_iff] at lo up
  exact Bool.eq_iff_iff.mpr (not_iff_not.mp (lo.trans up.symm))

theorem stay_of_localBalance214
    (h : ∀ M, ∃ L H, M ≤ H ∧ Budget214 L H ∧ SafeFloor L ∧ LocalBalance214 L H) :
    NoDivergentOrbit := by
  intro n p
  obtain ⟨L,H,s,b,safe,bal⟩ := h n
  have hs := (stay_spec L p).mp (balance214_constant b safe bal p s)
  refine ⟨2*L,fun i => ?_⟩
  obtain ⟨j,hj|hj⟩ := compare_steps n i <;> have := hs j <;> omega

#print axioms localRecord214_exit
#print axioms exit_localRecord214
#print axioms balance214_constant
#print axioms stay_of_localBalance214
end CollatzConjecture.ATG.Hankel
