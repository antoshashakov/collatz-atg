import ATG.RecordPrice

/-!
# Squared prices of groups of strict origins

Square the price after grouping. Small sums of squares suffice for the
official boundedness step, for any assignment of a tag to each record.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset

abbrev ExitTag := ℕ × ℕ × ℕ × ℕ

def clockTag (band time : ℕ → ℕ) (a : ℕ) : ExitTag :=
  (band a, time a, shortcutOddCount (time a) a, shortcutStep^[time a] a)

noncomputable def groupPrice (L X : ℕ) (tag : ℕ → ExitTag) (g : ExitTag) : ℝ :=
  ∑ a ∈ (recordSet L X).filter (fun a => tag a = g), (1:ℝ)/a

noncomputable def groupEnergy (L X : ℕ) (tag : ℕ → ExitTag) : ℝ :=
  ∑ g ∈ (recordSet L X).image tag, (groupPrice L X tag g)^2

theorem record_price_sq_le_groups {L H X : ℕ} (hh : H ≤ X) (tag : ℕ → ExitTag) :
    (recordPrice L H)^2 ≤ ((recordSet L H).card : ℝ) * groupEnergy L X tag := by
  have hsub : recordSet L H ⊆ recordSet L X := by
    intro a ha
    obtain ⟨h,g⟩ := mem_filter.mp ha
    exact mem_filter.mpr ⟨mem_range.mpr (lt_of_lt_of_le (mem_range.mp h) (by omega)),g⟩
  let G := (recordSet L H).image tag
  have hs : G ⊆ (recordSet L X).image tag := image_mono tag hsub
  have hcard : (G.card : ℝ) ≤ ((recordSet L H).card : ℝ) := by
    exact_mod_cast (card_image_le (s := recordSet L H) (f := tag))
  have he : recordPrice L H ≤ ∑ g ∈ G, groupPrice L X tag g := by
    have hmap : ∀ i ∈ recordSet L H, tag i ∈ G := fun i hi => mem_image_of_mem tag hi
    unfold recordPrice
    rw [← sum_fiberwise_of_maps_to hmap (fun i : ℕ => (1:ℝ)/i)]
    apply sum_le_sum
    intro g _
    exact sum_le_sum_of_subset_of_nonneg
      (filter_subset_filter _ hsub) (fun i _ _ => by positivity)
  have hh' : 0 ≤ recordPrice L H := by unfold recordPrice; positivity
  have hcs := sum_mul_sq_le_sq_mul_sq G (fun _ => (1:ℝ)) (groupPrice L X tag)
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at hcs
  apply le_trans (pow_le_pow_left₀ hh' he 2)
  apply le_trans hcs
  exact mul_le_mul hcard (sum_le_sum_of_subset_of_nonneg hs (fun i _ _ => sq_nonneg _))
    (by positivity) (by positivity)

def SmallGroupEnergy : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M : ℕ, ∃ L X : ℕ, ∃ tag : ℕ → ExitTag,
    M ≤ X ∧ X ≤ L ∧ groupEnergy L X tag ≤ ε

theorem price_of_small_group_energy (h : SmallGroupEnergy) : SmallRecordPrice := by
  intro ε hp M
  have hM : 0 < (M : ℝ)+1 := by positivity
  obtain ⟨L,X,tag,hx,hl,he⟩ := h (ε^2 / (M+1:ℝ)) (by positivity) M
  refine ⟨L,M,le_rfl,hx.trans hl,?_⟩
  have hcard : ((recordSet L M).card : ℝ) ≤ (M:ℝ)+1 := by
    have hc : (recordSet L M).card ≤ M+1 := by
      simpa [recordSet] using card_le_card (filter_subset (fun a => fullRecord L a = true) (range (M+1)))
    exact_mod_cast hc
  have hv : (recordPrice L M)^2 ≤ ε^2 := by
    calc
      _ ≤ _ := record_price_sq_le_groups (L:=L) hx tag
      _ ≤ ((M:ℝ)+1) * (ε^2 / ((M:ℝ)+1)) :=
        mul_le_mul hcard he (by unfold groupEnergy; positivity) hM.le
      _ = ε^2 := by field_simp
  nlinarith

theorem stay_of_small_group_energy (h : SmallGroupEnergy) : NoDivergentOrbit :=
  stay_of_record_price (price_of_small_group_energy h)

#print axioms record_price_sq_le_groups
#print axioms price_of_small_group_energy
#print axioms stay_of_small_group_energy
end CollatzConjecture.ATG.Hankel
