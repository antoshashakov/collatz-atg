import ATG.RecordCut

/-!
# Localizing the last score minimum on actual escaping paths

Above the explicit small interval, a nonpositive score pays for
one full binary digit of descent every 81,152 steps (317 times 256).
The statement needs no probabilistic input and allows a visit at
the exit date. The initial interval is a separate hypothesis.
-/
namespace CollatzConjecture.ATG.Hankel
open Function

noncomputable def highFactor : ℝ := 98305/32768

theorem high_step {x : ℕ} (hx : 32768 ≤ x) :
    (2 : ℝ) * shortcutStep x ≤ highFactor ^ (if Even x then 0 else 1 : ℕ) * x := by
  have hr : (32768:ℝ) ≤ x := by exact_mod_cast hx
  unfold shortcutStep
  by_cases e : Even x
  · rw [ite_eq_left e, ite_eq_left e, pow_zero,one_mul]
    exact_mod_cast Nat.mul_div_le x 2
  rw [ite_eq_right e,ite_eq_right e,pow_one,highFactor]
  have h : (2:ℝ) * ((3*x+1 : ℕ)/2 : ℕ) ≤ 3*(x:ℝ)+1 := by
    exact_mod_cast Nat.mul_div_le (3*x+1) 2
  linarith

theorem high_iter {j x : ℕ} (h : ∀ i < j, 32768 ≤ shortcutStep^[i] x) :
    (2:ℝ)^j * shortcutStep^[j] x ≤ highFactor ^ shortcutOddCount j x * x := by
  induction j generalizing x with
  | zero => simp [shortcutOddCount]
  | succ j ih =>
    have h0 : 32768 ≤ x := h 0 (by omega)
    have h' := ih (x := shortcutStep x) (fun i hi => by
      rw [← iterate_succ_apply]
      exact h (i+1) (by omega))
    rw [pow_succ, iterate_succ_apply, shortcutOddCount, pow_add]
    have ha : 0 < highFactor := by unfold highFactor; norm_num
    calc
      _ = 2 * ((2:ℝ)^j * shortcutStep^[j] (shortcutStep x)) := by ring
      _ ≤ 2 * (highFactor ^ shortcutOddCount j (shortcutStep x) * shortcutStep x) :=
        mul_le_mul_of_nonneg_left h' (by norm_num)
      _ = highFactor ^ shortcutOddCount j (shortcutStep x) * (2 * shortcutStep x) := by ring
      _ ≤ _ := by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left (high_step h0) (by positivity)

set_option exponentiation.threshold 1024 in
theorem high_power {j p s : ℕ} (hs : 256*317*s ≤ j) (low : 317*p ≤ 200*j) :
    (2:ℝ)^s * highFactor^p ≤ 2^j := by
  have a : 1 ≤ highFactor := by unfold highFactor; norm_num
  have b : 1 ≤ (320/319 : ℝ) := by norm_num
  have hp : 2 ≤ (320/319 : ℝ)^256 := by norm_num
  have hq : 320/319 * highFactor^200 ≤ (2:ℝ)^317 := by
    unfold highFactor
    norm_num
  have h : (0:ℝ) ≤ highFactor := by linarith
  apply le_of_pow_le_pow_left₀ (by decide : 317 ≠ 0) (by positivity)
  rw [mul_pow, ← pow_mul, ← pow_mul, ← pow_mul]
  calc
    _ ≤ (320/319:ℝ)^j * highFactor^(200*j) := by
      apply mul_le_mul _ (pow_le_pow_right₀ a (show p*317 ≤ 200*j by omega))
          (by positivity) (by positivity)
      calc
        _ ≤ ((320/319:ℝ)^256)^(s*317) := pow_le_pow_left₀ (by norm_num) hp _
        _ ≤ _ := by rw [← pow_mul]; apply pow_le_pow_right₀ b; omega
    _ = (320/319 * highFactor^200)^j := by rw [mul_pow, ← pow_mul]
    _ ≤ _ := by
      rw [mul_comm j 317, pow_mul]
      exact pow_le_pow_left₀ (by positivity) hq _

theorem high_descent {j x s : ℕ} (h : ∀ i < j, 32768 ≤ shortcutStep^[i] x)
    (hs : 81152*s ≤ j) (low : parityScore j x ≤ 0) :
    2^s * shortcutStep^[j] x ≤ x := by
  have b := high_power hs (p := shortcutOddCount j x) (by unfold parityScore at low; omega)
  have c := high_iter h
  have r : (2:ℝ)^s * shortcutStep^[j] x ≤ x := by
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < 2^j by positivity)
    calc
      _ = 2^s * ((2:ℝ)^j * shortcutStep^[j] x) := by ring
      _ ≤ 2^s * (highFactor^shortcutOddCount j x * x) :=
        mul_le_mul_of_nonneg_left c (by positivity)
      _ ≤ _ := by rw [← mul_assoc]; exact mul_le_mul_of_nonneg_right b (by positivity)
  exact_mod_cast r

/-- Every positive start below the explicit floor stays in this same box. -/
def SafeFloor (L : ℕ) := ∀ n, 0 < n → n < 32768 → stayBit L n = true

theorem high_before_exit {L y x t : ℕ} (h : SafeFloor L)
    (p : 0 < x) (e : firstExit L y t x = true) :
    ∀ i ≤ t, 32768 ≤ shortcutStep^[i] x := by
  intro i hi
  by_contra! low
  have px := shortcut_pos p i
  have he := (stay_spec L px).mp (h _ px low) (t-i)
  rw [← iterate_add_apply, Nat.sub_add_cancel hi] at he
  obtain ⟨a,b,_⟩ := (exit_spec _ _ _ _).mp e
  omega

theorem exit_of_false {L x : ℕ} (p : 0 < x) (e : stayBit L x = false) :
    ∃ y j, firstExit L y j x = true := by
  have h : ∃ i, L < shortcutStep^[i] x := by
    by_contra! he
    exact Bool.false_ne_true (e.symm.trans ((stay_spec L p).mpr he))
  let j := Nat.find h
  refine ⟨_,j,(exit_spec _ _ _ _).mpr ⟨Nat.find_spec h,rfl,?_⟩⟩
  exact fun i hi => le_of_not_gt (Nat.find_min h hi)

/-- The test requires no orbit label and checks at most 81152*s shortcuts. -/
def promptRecord (L s x : ℕ) : Bool := decide (Odd x ∧
  ∀ i : Fin (81152*s), (∀ j : Fin (i.val+1), shortcutStep^[j.val] x ≤ L) →
    0 < parityScore (i.val+1) x)

theorem record_prompt {x L s : ℕ} (hr : fullRecord L x = true) :
    promptRecord L s x = true ∧ stayBit L x = false := by
  obtain ⟨p,od,t,et,strict⟩ := record_spec.mp hr
  obtain ⟨a,_,_⟩ := (exit_spec _ _ _ _).mp et
  constructor
  · rw [promptRecord,decide_eq_true_eq]
    refine ⟨od,fun i hi => strict _ (by omega) ?_⟩
    by_contra! h
    exact (not_lt_of_ge (hi ⟨t,h⟩)) a
  by_contra! h
  exact (not_lt_of_ge ((stay_spec L p).mp (by simpa using h) t)) a

theorem record_factor {x L s : ℕ} (h : SafeFloor L) (p : 0 < x) (hx : x < 2^s) :
    fullRecord L x = true ↔ promptRecord L s x = true ∧ stayBit L x = false := by
  refine ⟨record_prompt,?_⟩
  rintro ⟨hr,he⟩
  rw [promptRecord,decide_eq_true_eq] at hr
  obtain ⟨y,t,et⟩ := exit_of_false p he
  obtain ⟨_,eq,pre⟩ := (exit_spec _ _ _ _).mp et
  refine record_spec.mpr ⟨p,hr.1,t,by rwa [eq],fun i hi hit => ?_⟩
  rcases lt_or_ge (i-1) (81152*s) with small|large
  · have hh := hr.2 ⟨i-1,small⟩ (fun j => pre j.val (by
      have j' : j.val < i-1+1 := j.isLt
      omega))
    simpa [Nat.sub_add_cancel (show 1 ≤ i from hi)] using hh
  by_contra! bad
  have high := high_before_exit h p et
  have e := high_descent (j := i) (x := x) (fun j hj => high j (by omega)) (s := s) (by omega) bad
  exact (not_lt_of_ge ((Nat.le_mul_of_pos_right _ (shortcut_pos p i)).trans e)) hx

#print axioms high_before_exit
#print axioms record_prompt
#print axioms record_factor

#print axioms high_iter
#print axioms high_power
#print axioms high_descent
end CollatzConjecture.ATG.Hankel
