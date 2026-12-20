import ATG.RelativeError
import Collatz.Ledger.MazurPredecessorDensity
import Collatz.Ledger.BoundedOrbitDensity

/-!
# The rank-one alternative with the formal positive predecessor theorem

For the stay bit one can choose the cap at each scale. For the cycle bit
the unconditional argument here requires arbitrarily high caps at each
chosen scale. It does not assume any claim concerning entrance times.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

def RelativeAt (b : ℕ → Bool) (X : ℕ) (ε : ℝ) : Prop :=
  ((errors b X).card : ℝ) ≤ ε * X * ((X/32 : ℕ) : ℝ)

def RelativeStay : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M, ∃ X L : ℕ, M ≤ X ∧ 3*X ≤ L ∧ RelativeAt (stayBit L) X ε

def RelativeCycle : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ M, ∃ X : ℕ, M ≤ X ∧
    ∀ B : ℕ, ∃ L : ℕ, B ≤ L ∧ RelativeAt (cycleBit L) X ε

/-- A positive prefix mass and doubling contradict the proposed relative error. -/
theorem exclude_prefix {P : ℕ → Prop} {δ : ℝ} {K X : ℕ}
    (hk : 32 ≤ K) (hK : 3 < (K : ℝ)*δ) (hx : K^2 ≤ X)
    (b : ℕ → Bool)
    (hstep : ∀ n, 0 < n → n ≤ 2*X → b n = b (shortcutStep n))
    (hm : δ ≤ positiveStartsFraction P X)
    (hp : ∀ n, 0 < n → n ≤ X → P n → b n = false)
    (he : RelativeAt b X (1 / (4*(K : ℝ)^4))) : False := by
  classical
  let s := (range X).filter fun j => P (j+1)
  have hd : ∀ z, 0 < z → z < X → b (2*z) = b z := by
    intro z hz hz'
    rw [hstep (2*z) (by omega) (by omega), shortcutStep,
      ite_eq_left (show Even (2*z) by exact ⟨z, by omega⟩),Nat.mul_div_cancel_left _ (by omega)]
  apply relative_contradiction hk hK hx b hd s _ hm he
  intro j hj
  obtain ⟨h1,h2⟩ := mem_filter.mp hj
  have h3 := mem_range.mp h1
  exact ⟨h3,hp (j+1) (by omega) h3 h2⟩

theorem stay_of_relative (h : RelativeStay) : NoDivergentOrbit := by
  intro n hn
  change HasBoundedOrbit n
  by_contra hu
  have hd := (hasUnboundedOrbit_iff_not_hasBoundedOrbit n).mpr hu
  obtain ⟨δ,hδ,M,hm⟩ :=
    unboundedOrbitFraction_eventually_lower_bound positiveUnitPredecessorMass_fromMazur hn hd
  obtain ⟨K,hk,hK⟩ := pick_K hδ
  have hk0 : 0 < K := by omega
  obtain ⟨X,L,hx,hl,he⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity) (M+K^2)
  refine exclude_prefix (P := HasUnboundedOrbit) hk hK (by omega) (stayBit L)
    (fun i hi hi' => stay_internal L i hi (by omega)) (hm X (by omega)) ?_ he
  intro i hi _ hfail
  by_contra! htrue
  have hb := (stay_spec L hi).mp (by simpa using htrue)
  obtain ⟨j,hj⟩ := hfail (2*L)
  obtain ⟨a,ha|ha⟩ := compare_steps i j <;> have := hb a <;> omega

theorem direct_of_relative (h : SmallOnesError (fun _ => reachesBit)) :
    NoNontrivialCycle ∧ NoDivergentOrbit := by
  apply open_steps_of_collatz
  intro n hn
  change ReachesOne n
  by_contra hb
  obtain ⟨δ,hδ,M,hm⟩ :=
    badStartFraction_eventually_lower_bound positiveUnitPredecessorMass_fromMazur hn hb
  obtain ⟨K,hk,hK⟩ := pick_K hδ
  have hk0 : 0 < K := by omega
  obtain ⟨X,hx,he⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity) (M+K^2)
  refine exclude_prefix (P := fun i => ¬ ReachesOne i) hk hK (by omega) reachesBit
    (fun i _ _ => reaches_shortcut i) (hm X (by omega)) ?_ he
  intro i _ _ hi
  change ¬ ∃ j, collatzStep^[j] i = 1 at hi
  simpa [reachesBit] using hi


def boundedBad (n : ℕ) : Prop := HasBoundedOrbit n ∧ ¬ReachesOne n

theorem boundedBad_mono {x y : ℕ} (hy : boundedBad y) (h : reachesTarget y x) :
    boundedBad x := by
  obtain ⟨k,hk⟩ := h
  refine ⟨?_,fun hr => hy.2 (hk ▸ (reachesOne_iff_iterate k x).mpr hr)⟩
  obtain ⟨B,hb⟩ := hy.1
  refine ⟨B + ∑ j ∈ range k, collatzStep^[j] x, fun t => ?_⟩
  by_cases ht : t < k
  · exact le_trans (Finset.single_le_sum (f := fun i => collatzStep^[i] x)
      (fun _ _ => Nat.zero_le _) (mem_range.mpr ht)) (by omega)
  · have he : collatzStep^[t] x = collatzStep^[t-k] y := by
      rw [← hk, ← iterate_add_apply,Nat.sub_add_cancel (by omega : k ≤ t)]
    rw [he]
    exact (hb _).trans (by omega)

theorem boundedBad_density {n : ℕ} (hn : 0 < n) (hb : boundedBad n) :
    ∃ δ : ℝ, 0 < δ ∧ ∃ M, ∀ X ≥ M, δ ≤ positiveStartsFraction boundedBad X := by
  obtain ⟨δ,hδ,J,M,hm⟩ :=
    late_predecessorFraction_uniform_lower_bound positiveUnitPredecessorMass_fromMazur hn
  have hj : boundedBad (collatzStep^[J] n) := by
    obtain ⟨B,hB⟩ := hb.1
    exact ⟨⟨B,fun t => by rw [← iterate_add_apply]; exact hB _⟩,
      fun h => hb.2 ((reachesOne_iff_iterate J n).mp h)⟩
  refine ⟨δ,hδ,M,fun X hx => ?_⟩
  exact (hm J le_rfl X hx).trans
    (positiveStartsFraction_mono (fun _ h => boundedBad_mono hj h) X)

theorem capture_prefix (X : ℕ) :
    ∃ B : ℕ, ∀ L ≥ B, ∀ n, 0 < n → n ≤ X → boundedBad n → cycleBit L n = false := by
  induction X with
  | zero => exact ⟨0,by intros; omega⟩
  | succ X ih =>
    obtain ⟨B,hB⟩ := ih
    by_cases h : boundedBad (X+1)
    · obtain ⟨C,hC⟩ := h.1
      refine ⟨B+C,fun L hL n hn hx hb => ?_⟩
      by_cases hi : n ≤ X
      · exact hB L (by omega) n hn hi hb
      have : n = X+1 := by omega
      subst n
      refine (cycle_spec L hn).mpr ?_
      intro i
      obtain ⟨j,hj⟩ := exists_collatzIterate_eq_shortcutIterate i (X+1)
      rw [← hj]
      exact ⟨(hC j).trans (by omega), fun e => h.2 ⟨j,e⟩⟩
    · exact ⟨B,fun L hL n hn hx hb => hB L hL n hn (by
        by_contra! he
        exact h ((show n = X+1 by omega) ▸ hb)) hb⟩

theorem no_bounded_bad_of_relative (h : RelativeCycle) {n : ℕ} (hn : 0 < n) :
    ¬boundedBad n := by
  intro hb
  obtain ⟨δ,hδ,M,hm⟩ := boundedBad_density hn hb
  obtain ⟨K,hk,hK⟩ := pick_K hδ
  have hk0 : 0 < K := by omega
  obtain ⟨X,hx,he⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity) (M+K^2)
  obtain ⟨B,hB⟩ := capture_prefix X
  obtain ⟨L,hL,herr⟩ := he (B + 3*X)
  exact exclude_prefix hk hK (by omega) (cycleBit L)
    (fun i hi hi' => cycle_internal L i hi (by omega)) (hm X (by omega))
    (hB L (by omega)) herr

theorem cycle_of_relative (h : RelativeCycle) : NoNontrivialCycle := by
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
  have hreach : ReachesOne n := by
    by_contra hb
    exact no_bounded_bad_of_relative h hn ⟨⟨B,hB⟩,hb⟩
  obtain ⟨j,hj⟩ := hreach
  have hpt : IsPeriodicPt collatzStep p n := he
  have hjp : collatzStep^[p*j] n = n := (hpt.mul_const j).eq
  have hle : j ≤ p*j := Nat.le_mul_of_pos_left j hp
  have htail : collatzStep^[p*j-j] 1 = n := by
    rw [← hj, ← iterate_add_apply, Nat.sub_add_cancel hle, hjp]
  rw [← htail]
  exact iterate_one_mem _

theorem errors_eq_normSq (b : ℕ → Bool) (X : ℕ) :
    ((errors b X).card : ℝ) =
    ∑ i : Fin X, ∑ j : Fin (X/32), (column (entries ℝ b) X (X/32) j i - 1)^2 := by
  rw [errors, ← Finset.sum_boole, Finset.sum_product]
  simp only [column, entries]
  rw [← Fin.sum_univ_eq_sum_range]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Fin.sum_univ_eq_sum_range]
  refine Finset.sum_congr rfl fun j _ => ?_
  cases b (X + i.val + j.val) <;> simp

#print axioms errors_eq_normSq
#print axioms cycle_of_relative
#print axioms positiveUnitPredecessorMass_fromMazur
#print axioms stay_of_relative
#print axioms direct_of_relative
end CollatzConjecture.ATG.Hankel
