import ATG.RecordEntries

/-!
# The price of a finite list and the official boundedness step

The estimate on incoming cells and the omitted tail are explicit hypotheses
in the quantitative theorem. The implication from small list price itself
is unconditional and uses the final minimum on an unbounded path.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

noncomputable def recordPrice (L H : ℕ) : ℝ :=
  ∑ a ∈ recordSet L H, (1:ℝ) / a

def SmallRecordPrice : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M : ℕ, ∃ L H : ℕ, M ≤ H ∧ H ≤ L ∧ recordPrice L H ≤ ε

theorem record_price_bound {L H X : ℕ} (hl : 3*X ≤ L) {C R : ℝ}
    (hsource : ∀ a ∈ recordSet L H,
      ((visits L X a).card : ℝ) ≤ ((1:ℝ) / a) * C * X * ((X/32 : ℕ) : ℝ))
    (htail : (∑ a ∈ recordSet L L \ recordSet L H, ((visits L X a).card : ℝ)) ≤
      R * X * ((X/32 : ℕ) : ℝ))
    (hh : H ≤ L) : RelativeAt (stayBit L) X (recordPrice L H * C + R) := by
  have hsub : recordSet L H ⊆ recordSet L L := by
    intro a ha
    obtain ⟨h,g⟩ := mem_filter.mp ha
    have := mem_range.mp h
    exact mem_filter.mpr ⟨mem_range.mpr (by omega),g⟩
  have hle : (∑ a ∈ recordSet L H, ((visits L X a).card : ℝ)) ≤
      recordPrice L H * C * X * ((X/32 : ℕ) : ℝ) := by
    rw [recordPrice,sum_mul,sum_mul,sum_mul]
    exact sum_le_sum hsource
  unfold RelativeAt
  rw [errors_as_records hl,Nat.cast_sum,← sum_sdiff hsub]
  linarith only [hle,htail]

set_option exponentiation.threshold 350 in
theorem positive_score_of_growth {x t : ℕ} (h : 2^t < 3^shortcutOddCount t x) :
    0 < parityScore t x := by
  let p := shortcutOddCount t x
  have ht : (2:ℕ)^(200*t) < 2^(317*p) := by
    calc
      (2:ℕ)^(200*t) = (2^t)^200 := by rw [mul_comm,pow_mul]
      _ < (3^p)^200 := Nat.pow_lt_pow_left h (by decide)
      _ = ((3:ℕ)^200)^p := by rw [← pow_mul,← pow_mul,mul_comm]
      _ ≤ ((2:ℕ)^317)^p := Nat.pow_le_pow_left (by decide) _
      _ = 2^(317*p) := by rw [pow_mul]
  have hth := (Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mp ht
  unfold parityScore
  dsimp [p] at hth
  omega

theorem unbounded_has_record {x : ℕ} (hx : 0 < x) (hu : HasUnboundedOrbit x) :
    ∃ a : ℕ, 0 < a ∧ HasUnboundedOrbit a ∧
      ∀ t : ℕ, 0 < t → 0 < parityScore t a := by
  obtain ⟨k,hk⟩ := growing_multiplier (B:=1) hx hu (by decide)
  obtain ⟨i,hi⟩ := exists_last_low x k
  have hle : parityScore i x ≤ 0 := (hi.2.1 0 (Nat.zero_le i)).trans
    (le_of_eq (parityScore_zero x))
  obtain ⟨n,hn⟩ := exists_collatzIterate_eq_shortcutIterate i x
  have he : HasUnboundedOrbit (shortcutStep^[i] x) := by
    rw [← hn]
    exact hasUnboundedOrbit_iterate hu n
  refine ⟨_,shortcut_pos hx i,he,fun t ht => ?_⟩
  by_cases h : i+t ≤ k
  · exact split_prefix_pos hi ht (by omega)
  have hg := hk (i+t) (by omega)
  rw [one_mul] at hg
  have hs := positive_score_of_growth hg
  rw [parityScore_add] at hs
  omega

theorem record_always_charged {a : ℕ} (ha : 0 < a) (hu : HasUnboundedOrbit a)
    (hp : ∀ t : ℕ, 0 < t → 0 < parityScore t a)
    (L : ℕ) {H : ℕ} (hh : a ≤ H) : 1 / (a : ℝ) ≤ recordPrice L H := by
  obtain ⟨y,t,ht⟩ := exits_of_unbounded hu L
  have he := ((exit_spec _ _ _ _).mp ht).2.1
  have hmem : a ∈ recordSet L H := by
    refine mem_filter.mpr ⟨mem_range.mpr (by omega),record_spec.mpr
      ⟨ha,record_start_odd (hp 1 (by omega)),t,?_,fun j hj _ => hp j hj⟩⟩
    rwa [he]
  exact single_le_sum (f:=fun i : ℕ => 1/(i:ℝ)) (fun i _ => by positivity) hmem

theorem stay_of_record_price (h : SmallRecordPrice) : NoDivergentOrbit := by
  intro x hx
  change HasBoundedOrbit x
  by_contra hn
  obtain ⟨a,ha,hu,hp⟩ := unbounded_has_record hx
    ((hasUnboundedOrbit_iff_not_hasBoundedOrbit x).mpr hn)
  have hpos : 0 < 1 / (a : ℝ) := by positivity
  obtain ⟨L,H,hh,_,hr⟩ := h ((1 / (a : ℝ))/2) (by positivity) a
  have hge := record_always_charged ha hu hp L hh
  linarith

#print axioms record_price_bound
#print axioms positive_score_of_growth
#print axioms unbounded_has_record
#print axioms record_always_charged
#print axioms stay_of_record_price
end CollatzConjecture.ATG.Hankel
