import ATG.SlopeStop

/-!
# A finite tilted count for the actual shortcut words

The tilt 4:3 costs an exponentially small tail above 22u odd departures
in 40u steps. On the retained starts through Y = 2^(40u), the state by
then is at most 2^(35u+1). We will use the other five u bits for growth
inside a block of one of the positive-density predecessor paths.
-/
namespace CollatzConjecture.ATG.Hankel
open Finset Function

def oddCount : ℕ → ℕ → ℕ
  | 0,_ => 0
  | k+1,x => oddCount k x + if Even (shortcutStep^[k] x) then 0 else 1

theorem mult_eq_count (k x : ℕ) : mult k x = 3^oddCount k x := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [mult,ih,oddCount,pow_add,mul_comm]
    simp only [factor]
    split <;> simp

theorem same_count (k x : ℕ) : oddCount k (x+2^k) = oddCount k x := by
  have h := (mult_lift k x 1).1
  rw [mul_one,mult_eq_count,mult_eq_count] at h
  exact Nat.pow_right_injective (by decide : 2 ≤ 3) h

theorem oddCount_le (k x : ℕ) : oddCount k x ≤ k := by
  induction k with
  | zero => rfl
  | succ k ih => rw [oddCount]; split <;> omega

def wordCost (k x : ℕ) := 4^oddCount k x * 3^(k-oddCount k x)

theorem wordCost_step (k x : ℕ) : wordCost (k+1) x =
    (if Even (shortcutStep^[k] x) then 3 else 4)*wordCost k x := by
  have h := oddCount_le k x
  unfold wordCost
  rw [oddCount]
  split
  · rw [add_zero,show k+1-oddCount k x = k-oddCount k x+1 by omega,pow_succ]
    ring
  · rw [show k+1-(oddCount k x+1) = k-oddCount k x by omega,pow_succ]
    ring

theorem wordCost_pair (k x : ℕ) :
    wordCost (k+1) x + wordCost (k+1) (x+2^k) = 7*wordCost k x := by
  have hs : wordCost k (x+2^k) = wordCost k x := by
    simp only [wordCost,same_count]
  have ht := (mult_lift k x 1).2
  simp only [mul_one] at ht
  rw [wordCost_step,wordCost_step,hs,← add_mul,ht]
  have he := mult_odd k x
  simp only [Nat.even_iff]
  split_ifs <;> first | rfl | omega

theorem wordCost_sum (k : ℕ) :
    ∑ j ∈ range (2^k), wordCost k (j+1) = 7^k := by
  induction k with
  | zero => simp [wordCost,oddCount]
  | succ k ih =>
    rw [pow_succ,mul_two,sum_range_add,← sum_add_distrib,pow_succ',← ih,mul_sum]
    apply sum_congr rfl
    intro j _
    simpa only [show 2^k+j+1 = j+1+2^k by omega] using wordCost_pair k (j+1)

def steep (u : ℕ) := (range (2^(40*u))).filter (fun j => 22*u < oddCount (40*u) (j+1))

theorem steep_bound {B u : ℕ} (hu : 6*B ≤ u) :
    B * (steep u).card ≤ 2^(40*u) := by
  let A := 4^22 * 3^18
  have ha : 0 < A := by unfold A; positivity
  have hw : A^u * (steep u).card ≤ 7^(40*u) := by
    calc
      _ = ∑ _j ∈ steep u, A^u := by rw [sum_const,smul_eq_mul,mul_comm]
      _ ≤ ∑ j ∈ steep u, wordCost (40*u) (j+1) := by
        apply sum_le_sum
        intro j hj
        have hj' := (mem_filter.mp hj).2
        let e := oddCount (40*u) (j+1)
        have he : 22*u ≤ e := hj'.le
        have he' : e ≤ 40*u := oddCount_le _ _
        unfold A wordCost
        rw [mul_pow,← pow_mul,← pow_mul]
        change 4^(22*u)*3^(18*u) ≤ 4^e * 3^(40*u-e)
        calc
          _ = 4^(22*u) * 3^(e-22*u) * 3^(40*u-e) := by
            rw [mul_assoc,← pow_add,show e-22*u+(40*u-e) = 18*u by omega]
          _ ≤ 4^(22*u) * 4^(e-22*u) * 3^(40*u-e) := by gcongr; decide
          _ = _ := by rw [← pow_add,Nat.add_sub_of_le he]
      _ ≤ ∑ j ∈ range (2^(40*u)), wordCost (40*u) (j+1) :=
        sum_le_sum_of_subset (filter_subset _ _)
      _ = _ := wordCost_sum _
  have h7 : ∀ n : ℕ, (n+6)*6^n ≤ 6*7^n := by
    intro n
    induction n with
    | zero => norm_num
    | succ n ih =>
      rw [pow_succ,pow_succ]
      nlinarith [Nat.zero_le (n*6^n)]
  have hB : B*6^u ≤ 7^u := by
    have hi := (Nat.mul_le_mul_right (6^u) (show 6*B ≤ u+6 by omega)).trans (h7 u)
    rw [mul_assoc] at hi
    exact Nat.le_of_mul_le_mul_left hi (by decide)
  have hbase : 7*7^40 ≤ 6*A*2^40 := by unfold A; decide
  have hp := Nat.pow_le_pow_left hbase u
  rw [mul_pow,mul_pow,mul_pow,← pow_mul,← pow_mul] at hp
  apply Nat.le_of_mul_le_mul_left _ (by positivity : 0 < 6^u*A^u)
  calc
    _ = B*6^u * (A^u*(steep u).card) := by ring
    _ ≤ 7^u * 7^(40*u) := Nat.mul_le_mul hB hw
    _ ≤ _ := hp

theorem height_bound (k x : ℕ) :
    2^k * (shortcutStep^[k] x + 1) ≤ mult k x * x + 3^k := by
  induction k with
  | zero => simp [mult]
  | succ k ih =>
    have h : 2 * (shortcutStep (shortcutStep^[k] x) + 1) ≤
        factor (shortcutStep^[k] x) * shortcutStep^[k] x + 3 := by
      simp only [factor,shortcutStep]
      split <;> omega
    have hp : (2:ℕ)^k ≤ 3^k := Nat.pow_le_pow_left (by decide) _
    rw [pow_succ,pow_succ,iterate_succ_apply',mult]
    have hu := Nat.mul_le_mul_left (2^k) h
    have hf := Nat.mul_le_mul_left (factor (shortcutStep^[k] x)) ih
    by_cases hh : Even (shortcutStep^[k] x)
    · simp only [factor,ite_eq_left hh] at hu hf ⊢
      nlinarith
    · simp only [factor,ite_eq_right hh] at hu hf ⊢
      nlinarith

theorem height_40 {x u : ℕ} (hx : x ≤ 2^(40*u)) (h : oddCount (40*u) x ≤ 22*u) :
    shortcutStep^[40*u] x ≤ 2^(35*u+1) := by
  have hm : mult (40*u) x ≤ 2^(35*u) := by
    rw [mult_eq_count]
    calc
      _ ≤ 3^(22*u) := Nat.pow_le_pow_right (by decide) h
      _ ≤ _ := by rw [pow_mul,pow_mul]; exact Nat.pow_le_pow_left (by decide) _
  have hh : (3:ℕ)^(40*u) ≤ 2^(35*u) * 2^(40*u) := by
    rw [pow_mul,pow_mul,pow_mul,← mul_pow]
    exact Nat.pow_le_pow_left (by decide) _
  apply Nat.le_of_mul_le_mul_left _ (by positivity : 0 < 2^(40*u))
  rw [pow_succ (2:ℕ) (35*u)]
  nlinarith [Nat.mul_le_mul hm hx,height_bound (40*u) x]

#print axioms steep_bound
#print axioms height_40
end CollatzConjecture.ATG.Hankel
