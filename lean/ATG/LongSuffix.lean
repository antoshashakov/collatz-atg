import ATG.ExitMass
import Collatz.Ledger.MinimumShortcutScore
import Collatz.Ledger.LastExit

/-!
# A long final segment at one freely chosen clock

Use the actual overlapping cells, with no cap or repeat test. The only
observation is whether some suffix beginning by 27 k has multiplier
larger than B at the common time t ≥ 28 k. Tightness along freely
chosen large scales and clocks suffices for boundedness.
-/
namespace CollatzConjecture.ATG.Hankel
open Function Finset Filter

def suffixPass (k t B x : ℕ) : Bool :=
  decide (∀ i : Fin (27*k+1), 3^shortcutOddCount (t-i.val) (shortcutStep^[i.val] x)
    ≤ B*2^(t-i.val))

def TightSuffix : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ B : ℕ, 0 < B ∧ ∀ M : ℕ, ∃ k t : ℕ, M ≤ k ∧ 28*k ≤ t ∧
    RelativeAt (suffixPass k t B) (2^k) ε

theorem growing_multiplier {a B : ℕ} (ha : 0 < a) (hd : HasUnboundedOrbit a)
    (_hb : 0 < B) : ∃ K : ℕ, ∀ t ≥ K, B*2^t < 3^shortcutOddCount t a := by
  obtain ⟨C,hC⟩ := bddAbove_shortcutEndpointScore_of_unbounded ha hd
  obtain ⟨R,hR⟩ := exists_nat_gt ((B:ℝ)*C)
  have esc : ∀ L, ∃ j, L < shortcutStep^[j] a := by
    intro L
    obtain ⟨y,j,h⟩ := exits_of_unbounded hd L
    obtain ⟨hl,he,_⟩ := (exit_spec _ _ _ _).mp h
    exact ⟨j,by rwa [he]⟩
  obtain ⟨i,_,hi⟩ := exists_last_visit_of_unbounded (le_max_left a R) esc
  refine ⟨i+1,fun t ht => ?_⟩
  have hlarge : (B:ℝ) * C < (shortcutStep^[t] a : ℝ) :=
    hR.trans (by exact_mod_cast (le_max_right a R).trans_lt (hi t ht))
  have hs : shortcutEndpointScore t a ≤ C := hC (Set.mem_range_self t)
  rw [shortcutEndpointScore,div_le_iff₀ (by positivity)] at hs
  have hp : (0:ℝ) < shortcutStep^[t] a := by exact_mod_cast shortcut_pos ha t
  have hh : (B:ℝ)*2^t < 3^shortcutOddCount t a := by
    apply lt_of_mul_lt_mul_right _ hp.le
    have hs' := mul_le_mul_of_nonneg_left hs (Nat.cast_nonneg B)
    have hg := mul_lt_mul_of_pos_right hlarge
      (show (0:ℝ) < 3^shortcutOddCount t a by positivity)
    nlinarith only [hs',hg]
  exact_mod_cast hh

theorem mark_suffix {x a u k t B K : ℕ} (ha : 0 < a)
    (hx : 0 < x) (hy : x ≤ 2^(40*u)) (hk : 40*u ≤ k) (hk' : K ≤ k) (ht : 28*k ≤ t)
    (h : ∃ D, 2*D+2 ≤ 5*u ∧ Sheltered a D (500*u) x)
    (hg : ∀ n ≥ K, B*2^n < 3^shortcutOddCount n a) :
    liftBit (2^k) (suffixPass k t B) x = false := by
  obtain ⟨_,_,r,hr,hc,_⟩ := h
  have htime : (2:ℕ)^r ≤ 2^(2*(500*u)+40*u) := by
    rw [pow_add]
    exact (Nat.le_mul_of_pos_right _ ha).trans (hc.trans (Nat.mul_le_mul_left _ hy))
  have hr' := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp htime
  have hxy : x ≤ 2^k := hy.trans (Nat.pow_le_pow_right (by decide) hk)
  have hhi : 2^k < (2^k+1)*x :=
    lt_of_lt_of_le (Nat.lt_succ_self _) (Nat.le_mul_of_pos_right _ hx)
  obtain ⟨_,hl,hu,_⟩ := liftTime_spec (fun _ => false) (fun _ _ _ => rfl) hx hxy hhi rfl
  let i := liftTime (2^k) x
  have hi : i ≤ k := by
    have hpow : (2:ℕ)^i < 2^(k+1) := by
      rw [pow_succ']
      exact lt_of_le_of_lt (Nat.le_mul_of_pos_right _ hx) hu
    exact Nat.le_of_lt_succ ((Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mp hpow)
  apply (liftBit_off _ _ _).mpr
  refine ⟨i,hl,hu,?_⟩
  rw [suffixPass,decide_eq_false_iff_not]
  intro hp
  have hh : 3^shortcutOddCount (t-(r+i)) (shortcutStep^[r+i] (2^i*x)) ≤
      B*2^(t-(r+i)) := hp ⟨r+i,by omega⟩
  rw [iterate_add_apply,halve_to,hr] at hh
  exact (not_lt_of_ge hh) (hg _ (by omega))

theorem stay_of_tight_suffix (h : TightSuffix) : NoDivergentOrbit := by
  classical
  intro n hn
  change HasBoundedOrbit n
  by_contra hu
  have hd := (hasUnboundedOrbit_iff_not_hasBoundedOrbit n).mpr hu
  obtain ⟨i,hi,hthree⟩ := unit_step hn
  obtain ⟨a,ha,⟨r,hr⟩,δ,hδ,u₀,hm⟩ := sheltered_anchor hi hthree
  have ha' : HasUnboundedOrbit a := by
    intro R
    obtain ⟨t,ht⟩ := hasUnboundedOrbit_iterate hd i R
    exact ⟨t+r,by rwa [iterate_add_apply,hr]⟩
  obtain ⟨K,hk,hK⟩ := pick_K (by positivity : 0 < δ / (2:ℝ)^40)
  obtain ⟨B,hB,hb⟩ := h (1 / (4*(K : ℝ)^4)) (by positivity)
  obtain ⟨D,hD⟩ := growing_multiplier ha ha' hB
  obtain ⟨k,t,hk',ht,hs⟩ := hb (40*u₀+K^2+D)
  let u := k/40
  have hk0 : 40*u ≤ k := by dsimp [u]; omega
  have hu' : u₀ ≤ u := by dsimp [u]; omega
  have hk1 : k ≤ 40*u+40 := by dsimp [u]; omega
  have hkg : k < 2^k := Nat.lt_two_pow_self
  have hS : ∀ j ∈ shelteredStarts a u, j < 2^k ∧
      liftBit (2^k) (suffixPass k t B) (j+1) = false := by
    intro j hj
    obtain ⟨hl,he⟩ := mem_filter.mp hj
    have hy := mem_range.mp hl
    exact ⟨hy.trans_le (Nat.pow_le_pow_right (by decide) hk0),
      mark_suffix ha (by omega) hy hk0 (by omega) ht he hD⟩
  have he : δ/(2:ℝ)^40 ≤ ((shelteredStarts a u).card : ℝ) / (↑(2^k : ℕ) : ℝ) := by
    have hc := hm u hu'
    push_cast at hc ⊢
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    calc
      _ ≤ δ * (2:ℝ)^(40*u+40) := by gcongr; norm_num
      _ = δ * (2:ℝ)^(40*u) * 2^40 := by rw [pow_add,mul_assoc]
      _ ≤ _ := by gcongr
  refine relative_contradiction hk hK (by omega) _ (liftBit_double _ _) _ hS he ?_
  exact le_trans (by exact_mod_cast liftBit_errors (2^k) (suffixPass k t B)) hs

#print axioms growing_multiplier
#print axioms mark_suffix
#print axioms stay_of_tight_suffix
end CollatzConjecture.ATG.Hankel
