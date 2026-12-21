import ATG.RecordCut

/-!
# A finite partition for the squared error

At each cell, count the entries through a score minimum with the prefix inside
the cap. Exactly one of the entries has a strict forward record up to first
exit when the stay bit fails. The statement counts every Hankel multiplicity.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

def lowEntry (L x a : ℕ) : Bool :=
  decide (∃ i : Fin (L+1), shortcutStep^[i.val] x = a ∧
    prefixBit L i.val x = true ∧
    ∀ j : Fin (i.val+1), parityScore i.val x ≤ parityScore j.val x)

def recordSet (L H : ℕ) : Finset ℕ :=
  (range (H+1)).filter (fun a => fullRecord L a = true)

def visits (L X a : ℕ) : Finset (ℕ × ℕ) :=
  ((range X) ×ˢ (range (X/32))).filter
    (fun ij => lowEntry L (X+ij.1+ij.2) a = true)

theorem low_entry_spec {L x a : ℕ} :
    lowEntry L x a = true ↔ ∃ i ≤ L, shortcutStep^[i] x = a ∧ safePrefix L i x ∧
      ∀ j ≤ i, parityScore i x ≤ parityScore j x := by
  rw [lowEntry,decide_eq_true_eq]
  constructor
  · rintro ⟨i,ha,he,hp⟩
    exact ⟨i.val,by omega,ha,(prefix_spec _ _ _).mp he,fun j hj => hp ⟨j,by omega⟩⟩
  rintro ⟨i,hi,ha,he,hp⟩
  exact ⟨⟨i,by omega⟩,ha,(prefix_spec _ _ _).mpr he,fun j => hp j.val (Nat.le_of_lt_succ j.isLt)⟩

theorem entry_gives_cut {L x a : ℕ} (hr : fullRecord L a = true)
    (hv : lowEntry L x a = true) :
    ∃ y t i, firstExit L y t x = true ∧ LastLow x t i ∧ shortcutStep^[i] x = a := by
  obtain ⟨i,_,ha,hp,hs⟩ := low_entry_spec.mp hv
  obtain ⟨_,_,d,hd,hw⟩ := record_spec.mp hr
  refine ⟨_,d+i,i,exit_transfer ha hp hd,⟨by omega,hs,?_⟩,ha⟩
  intro j hj hu
  have h := hw (j-i) (by omega) (by omega)
  rw [← ha] at h
  have hadd := parityScore_add i (j-i) x
  rw [Nat.add_sub_of_le hj.le] at hadd
  omega

theorem record_entry_exists {L x : ℕ} (hx : 0 < x) (hl : x ≤ L)
    (hf : stayBit L x = false) :
    ∃ a ∈ recordSet L L, lowEntry L x a = true := by
  have h : ∃ j, L < shortcutStep^[j] x := by
    by_contra! hg
    have := (stay_spec L hx).mpr hg
    simp [hf] at this
  let t := Nat.find h
  have he : firstExit L (shortcutStep^[t] x) t x = true := by
    exact (exit_spec _ _ _ _).mpr
      ⟨Nat.find_spec h,rfl,fun j hj => le_of_not_gt (Nat.find_min h hj)⟩
  obtain ⟨i,hi⟩ := exists_last_low x t
  obtain ⟨hit,hr,_⟩ := exit_to_record hx hl he hi
  have hs := (exit_spec _ _ _ _).mp he
  refine ⟨_,mem_filter.mpr ⟨mem_range.mpr (Nat.lt_succ_of_le (hs.2.2 i hit)),hr⟩,?_⟩
  exact low_entry_spec.mpr ⟨i,hit.le.trans (exit_before_cap hx he),rfl,
    fun j hj => hs.2.2 j (lt_of_le_of_lt hj hit),hi.2.1⟩

theorem unique_record_entry {L x a b : ℕ} (ha : fullRecord L a = true)
    (hb : fullRecord L b = true) (va : lowEntry L x a = true)
    (vb : lowEntry L x b = true) : a = b := by
  obtain ⟨y,t,i,hi,li,ei⟩ := entry_gives_cut ha va
  obtain ⟨z,u,j,hj,lj,ej⟩ := entry_gives_cut hb vb
  obtain ⟨hy,ey,py⟩ := (exit_spec _ _ _ _).mp hi
  obtain ⟨hz,ez,pz⟩ := (exit_spec _ _ _ _).mp hj
  have htu : t = u := by
    rcases lt_trichotomy t u with h|h|h
    · have := pz t h; omega
    · exact h
    have := py u h; omega
  subst u
  rcases lt_trichotomy i j with h|h|h
  · exact False.elim ((not_lt_of_ge (lj.2.1 i h.le)) (li.2.2 j h lj.1))
  · exact ei.symm.trans ((congrArg (fun m => shortcutStep^[m] x) h).trans ej)
  exact False.elim ((not_lt_of_ge (li.2.1 j h.le)) (lj.2.2 i h li.1))

theorem record_cell {L x : ℕ} (hx : 0 < x) (hl : x ≤ L) :
    (∑ a ∈ recordSet L L, if lowEntry L x a = true then (1:ℕ) else 0) =
      if stayBit L x = false then 1 else 0 := by
  cases hs : stayBit L x with
  | true =>
    simp only [Bool.true_eq_false,↓reduceIte]
    refine sum_eq_zero fun a ha => ite_eq_right ?_
    intro he
    obtain ⟨_,_,_,he',_,_⟩ := entry_gives_cut (mem_filter.mp ha).2 he
    obtain ⟨ht,hv,_⟩ := (exit_spec _ _ _ _).mp he'
    exact (not_lt_of_ge (hv ▸ (stay_spec L hx).mp hs _)) ht
  | false =>
    obtain ⟨a,ha,he⟩ := record_entry_exists hx hl hs
    rw [sum_eq_single_of_mem a ha,ite_eq_left he,ite_eq_left rfl]
    intro b hb hne
    exact ite_eq_right (fun hv => hne (unique_record_entry (mem_filter.mp hb).2
      (mem_filter.mp ha).2 hv he))

theorem errors_as_records {L X : ℕ} (hl : 3*X ≤ L) :
    (errors (stayBit L) X).card = ∑ a ∈ recordSet L L, (visits L X a).card := by
  unfold errors visits
  simp only [card_eq_sum_ones, sum_filter]
  conv_rhs => rw [sum_comm]
  refine sum_congr rfl fun ij hij => ?_
  obtain ⟨hi,hj⟩ := mem_product.mp hij
  have := mem_range.mp hi
  have := mem_range.mp hj
  exact (record_cell (x:=X+ij.1+ij.2) (by omega) (by omega)).symm

#print axioms low_entry_spec
#print axioms record_entry_exists
#print axioms entry_gives_cut
#print axioms unique_record_entry
#print axioms record_cell
#print axioms errors_as_records
end CollatzConjecture.ATG.Hankel
