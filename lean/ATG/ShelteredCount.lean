import ATG.MazurPath

/-!
# A positive fraction of starts reaches a single anchor with controlled rises

Portions below adapt Lech Mazur, Positive Lower Density of Collatz Predecessors,
copyright 2026 Lech Mazur, under Apache-2.0, via the Collatz low-clocks authors
(2026), port 2d8cad26.  See lean/attribution.  The shared lemma names in
GeneralTargetPredecessorCount and GeneralTargetPositiveDensity identify the
two source proofs.  This adaptation counts a restricted set *before* enlarging
the terminal sources to the full predecessor set.  The path height and time
conclusions and their use for boundedness are additional.
-/
namespace CollatzConjecture.ATG.Hankel
open Erdos1135
open Erdos1135.ND.PositiveDensity
open NDGeom2ShiftedWideSymmetricRootSideUniformFloorState
open Finset Function

open scoped Classical in
noncomputable def shelteredStarts (a u : ℕ) : Finset ℕ :=
  (range (2^(40*u))).filter fun j =>
    ∃ D, 2*D+2 ≤ 5*u ∧ Sheltered a D (500*u) (j+1)

theorem sheltered_source_count
    (U : NDGeom2ShiftedWideSymmetricRootSideUniformFloorState) (a : ℕ)
    (hroot : ∀ i, U.state.root i = a)
    (hseed : ∀ i k, 0 < k → (Tao.syracuse^[k]) (U.state.root i) ≠ U.state.root i)
    (cap : ℕ → ℕ) {e L : ℕ} (he : U.rootSpan e)
    (hcap : ∀ n, cap n ≤ L * (n + 1))
    {eta : ℝ} (hP : 0 < U.parentSourcePotential)
    (N H : ℕ) (hN : 1000000000 * (e + L + 3) ≤ N)
    (hH : ∀ i : (U.iterate cap N).state.Label,
      ndGeom2ShiftedWideSymmetricPhysicalIntervalMax (U.iterate cap N).floor
        ((U.iterate cap N).state.root i) ≤ H)
    (hmass : ∀ n, N ≤ n →
      let V := U.forwardIterate cap n;
      ∀ (X : ℝ) (hX : 0 < X)
        (hi : ∀ i : V.state.Label,
          ndGeom2ShiftedWideSymmetricPhysicalIntervalMin V.floor (V.state.root i) < X ∧
          X ≤ ndGeom2ShiftedWideSymmetricPhysicalIntervalMax V.floor (V.state.root i)),
        eta ≤ U.fullGoodCoreTerminalMass cap ndRootCoreWidth n (V.fullTerminalShift X hX hi) 1) :
    ∀ u : ℕ, 10*U.floor + 20 ≤ u → 32 * (H + 1) ≤ 2^(40*u) →
      eta / (32 * U.parentSourcePotential) * (↑(2^(40*u) : ℕ) : ℝ) ≤
        ((shelteredStarts a u).card : ℝ) := by
  classical
  intro u hu hY
  let Y : ℕ := 2^(40*u)
  have hYlarge : 32 * ((H : ℝ) + 1) ≤ Y := by exact_mod_cast hY
  let X := (Y : ℝ) / 32
  have hX : 0 < X := by dsimp [X]; have := Nat.cast_nonneg (α := ℝ) H; linarith
  have hHX : (H : ℝ) < X := by dsimp [X]; linarith
  obtain ⟨n, hn, hi⟩ := U.exists_unstopped_generation_all_intervals_contain he cap hcap
    N hN X (fun i => (hH i).trans_lt hHX)
  have hif : ∀ i : (U.forwardIterate cap n).state.Label,
      ndGeom2ShiftedWideSymmetricPhysicalIntervalMin (U.forwardIterate cap n).floor
        ((U.forwardIterate cap n).state.root i) < X ∧
      X ≤ ndGeom2ShiftedWideSymmetricPhysicalIntervalMax (U.forwardIterate cap n).floor
        ((U.forwardIterate cap n).state.root i) := by
    rw [U.forwardIterate_eq_iterate cap n]
    exact hi
  let V := U.forwardIterate cap n
  let shift := V.fullTerminalShift X hX hif
  let _ := V.state.labelFintype
  let sources := U.fullGoodCoreTerminalSources cap ndRootCoreWidth n shift 1
  have hm : eta ≤ U.fullGoodCoreTerminalMass cap ndRootCoreWidth n shift 1 :=
    hmass n hn X hX hif
  have hwindow : ∀ z : U.FullTerminalAt cap n shift 1,
      X ≤ (ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z : ℝ) ∧
      (ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z : ℝ) < 32 * X :=
    fun z => V.fullTerminal_source_window X hX hif z
  have hrange : sources ⊆ Finset.range Y := by
    intro source hs
    obtain ⟨z, _, rfl⟩ := Finset.mem_image.mp hs
    have h := (hwindow z).2
    have hlt : (ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z : ℝ) < Y := by
      dsimp [X] at h
      linarith
    exact Finset.mem_range.mpr (by exact_mod_cast hlt)
  have hcard : sources.card ≤ (shelteredStarts a u).card := by
    have hpos : ∀ x ∈ sources, 0 < x := by
      intro x hx
      obtain ⟨z, _, rfl⟩ := Finset.mem_image.mp hx
      exact (U.fullTerminalPath cap n shift 1 z).sourceOdd.pos
    apply card_le_card_of_injOn (fun x => x-1)
    · intro x hx
      have hp := hpos x hx
      have ht := mem_range.mp (hrange hx)
      change x-1 ∈ shelteredStarts a u
      rw [shelteredStarts,mem_filter,Nat.sub_add_cancel hp]
      refine ⟨mem_range.mpr (by change x-1 < Y; omega),?_⟩
      obtain ⟨z,_,rfl⟩ := Finset.mem_image.mp hx
      exact terminal_shelter U cap n a u hu hroot z ht
    · intro x hx y hy e
      have hx' := hpos x hx
      have hy' := hpos y hy
      dsimp at e
      omega
  have hcharge := U.fullGoodCoreTerminal_mass_mul_lower_le_frozenPotential_mul_card_of_nonreturningSeed
    cap ndRootCoreWidth n shift 1 hseed X hX (fun z => (hwindow z).1)
  have hcount : X * U.fullGoodCoreTerminalMass cap ndRootCoreWidth n shift 1 ≤
      U.parentSourcePotential * ((shelteredStarts a u).card : ℝ) :=
    hcharge.trans (mul_le_mul_of_nonneg_left (by exact_mod_cast hcard) hP.le)
  have htotal := (mul_le_mul_of_nonneg_left hm hX.le).trans hcount
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (by positivity : (0 : ℝ) < 32 * U.parentSourcePotential)).2
  dsimp [X,Y] at htotal
  nlinarith only [htotal]

theorem sheltered_anchor {a : ℕ} (ha : 0 < a) (hthree : ¬ 3 ∣ a) :
    ∃ r : ℕ, 0 < r ∧ Erdos1135.Reaches r a ∧
      ∃ c : ℝ, 0 < c ∧ ∃ u₀ : ℕ, ∀ u ≥ u₀,
        c * (↑(2^(40*u) : ℕ) : ℝ) ≤ ((shelteredStarts r u).card : ℝ) := by
  let b : ℕ := 2 ^ 80
  let C : ℕ := explicitSyracuseMixingCoefficient
  let N := explicitLogarithmicSeedGeneration b C
  let Nmark := explicitLogarithmicGoodMarkedStart b C N
  have hmix : Tao.syracFineScaleMixingAt 6 (C : ℝ) := explicitSyracuseMixing_six
  obtain ⟨r, hr, hl, ht, hnonreturn, _hunit, hgood⟩ :=
    exists_generalTarget_uniform_twoThirds_seed ha hthree (b := b) le_rfl C hmix
      (N := N) le_rfl
  have hb200 : 200 ≤ b := by dsimp [b]; norm_num
  let U := ndRootCoreSingletonState b r hb200 hr hl
  let cap := fun j : ℕ => 16 + j / 100
  have he : U.rootSpan 0 := by intro i j; change r ≤ 2 ^ 0 * r; simp
  have hcap : ∀ j, cap j ≤ 17 * (j + 1) := by
    intro j
    have hj := Nat.div_le_self j 100
    dsimp [cap]
    omega
  have hseed : ∀ i k, 0 < k → (Tao.syracuse^[k]) (U.state.root i) ≠ U.state.root i :=
    fun _ => hnonreturn
  have hP : U.parentSourcePotential = (r : ℝ) := by
    change ndGeom2PredictableRootSideParentSourcePotential (Finset.univ : Finset Unit)
      (fun _ => (1 : ℝ)) (fun _ => r) = _
    simp [ndGeom2PredictableRootSideParentSourcePotential]
  have hPpos : 0 < U.parentSourcePotential := by rw [hP]; exact_mod_cast hr.pos
  let m : ℕ := 132 * r * C + 1
  have hm : 1 ≤ m := by dsimp [m]; omega
  have hmR : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hmdef : (m : ℝ) = 132 * (r : ℝ) * (C : ℝ) + 1 := by
    dsimp [m]
    push_cast
    ring
  have hsquare : 88 * U.parentSourcePotential * (C : ℝ) ≤ (2 / 3 : ℝ) * (m : ℝ) ^ 2 := by
    rw [hP]
    nlinarith [sq_nonneg ((m : ℝ) - 1)]
  have hquadratic : ndExplicitQuadraticMixingAt (C : ℝ) m :=
    explicitMixing_quadratic (Nat.cast_nonneg C) hmix hm
  let J := Nmark + 2 * m + 20 * 10 ^ 9
  let H := ndExplicitRootIntervalHeight b 17 r J
  let eta : ℝ := 9 * (2 / 3 : ℝ) / (16 * ((3 ^ m : ℕ) : ℝ))
  have heta : 0 < eta := by dsimp [eta]; positivity
  refine ⟨r,hr.pos,ht,eta / (32 * U.parentSourcePotential),by positivity,
    32 * (H + 1) + 10*U.floor + 20,?_⟩
  intro u hu
  have hbig := Nat.lt_two_pow_self (n := 40*u)
  refine sheltered_source_count U r (fun _ => rfl) hseed cap he hcap hPpos J H
    (by dsimp [J]; omega)
    (fun i => U.iterate_physicalIntervalMax_le_explicit cap 17 r hcap (fun _ => le_rfl) J i)
    ?_ u (by omega) (by omega)
  intro n hn V X hX hi
  have hroom := U.explicitConductor_quarter_room cap m n (by dsimp [J] at hn; omega)
  exact U.fullGoodCoreTerminalMass_ge_of_square_budget_and_height_of_nonreturningSeed
    cap ndRootCoreWidth n (cap n) m ((U.forwardIterate cap n).floor / 4)
    hm hroom.1 hroom.2 hseed (Nat.cast_nonneg C) hquadratic (by norm_num)
    hsquare (3 ^ m) (by positivity) (unitReferenceDensity_finite_upper m)
    X hX hi (hgood n (by dsimp [J] at hn; omega) X hX hi)

#print axioms sheltered_source_count
#print axioms sheltered_anchor
end CollatzConjecture.ATG.Hankel
