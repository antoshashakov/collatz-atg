import Collatz.Community.Ledger.OneFamilyReduction

/-!
# A cap on every ordinary step in the one-profile cover

Adapted from OneFamilyReductionCore and OneFamilyReduction in Collatz from
the low clocks, copyright 2026 The Collatz low-clocks authors. Apache-2.0.
Revision ba6e2764bd8f1eab4661ebb5e4b22d3dc9d263e1. The grammar, tree,
word stream, affine substitution and packed entries are imported unchanged.

Changes. The law now has one budget for both inside-box identities and the
comparison at 144 k + 10. Each occurrence is charged at height 2187 k + 152.
The two forms are related by T^4 (9 (144 k + 10) - 1) = 2187 k + 152.
The other letters pay the full cost of their ordinary moves. The verifier,
local induction and checks use the new costs throughout.
-/

namespace CollatzConjecture.ATG.Box214

open OneFamilyReduction (Lw ent mx le_mx_left le_mx_right
  ruleL ruleR ruleD ruleM nth Smaller aff_sound)

structure Gate (P : ℕ → Prop) (X : ℕ) : Prop where
  even : ∀ k, 2 * k ≤ X → (P (2 * k) ↔ P k)
  odd : ∀ k, 2 * k + 1 ≤ X → (P (2 * k + 1) ↔ P (3 * k + 2))
  buyer : ∀ k, 2187 * k + 152 ≤ X → (P (144 * k + 10) ↔ P (1296 * k + 89))

theorem Gate.mono {P : ℕ → Prop} {X Y : ℕ} (g : Gate P X) (h : Y ≤ X) : Gate P Y :=
  ⟨fun k b => g.even k (b.trans h), fun k b => g.odd k (b.trans h),
   fun k b => g.buyer k (b.trans h)⟩

theorem Gate.four {P : ℕ → Prop} (k : ℕ) (g : Gate P (8 + 12 * k)) :
    P (2*k+1) ↔ P (8*k+5) := by
  have a := g.odd (4*k+2) (by omega)
  rw [show 2*(4*k+2)+1=8*k+5 by omega, show 3*(4*k+2)+2=2*(2*(3*k+2)) by omega] at a
  exact (g.odd k (by omega)).trans
    ((a.trans ((g.even (2*(3*k+2)) (by omega)).trans (g.even (3*k+2) (by omega)))).symm)

def Good (x : Lw) (P : ℕ → Prop) : Prop :=
  ∀ k, Gate P (x.q + x.p * k) → (P (x.m*k + x.d) ↔ P (x.M*k + x.D))

def letter (i : ℕ) : Lw :=
  match i with
  | 1 => ⟨2, 0, 1, 0, 2, 0⟩
  | 2 => ⟨1, 0, 2, 0, 2, 0⟩
  | 3 => ⟨2, 1, 3, 2, 2, 1⟩
  | 4 => ⟨3, 2, 2, 1, 2, 1⟩
  | 5 => ⟨144, 10, 1296, 89, 2187, 152⟩
  | 6 => ⟨1296, 89, 144, 10, 2187, 152⟩
  | 7 => ⟨2, 1, 8, 5, 12, 8⟩
  | 8 => ⟨8, 5, 2, 1, 12, 8⟩
  | _ => ⟨0, 0, 0, 0, 0, 0⟩

theorem zero_ok {P : ℕ → Prop} : Good ⟨0,0,0,0,0,0⟩ P := fun _ _ => Iff.rfl

theorem letter_ok {P : ℕ → Prop} (i : ℕ) : Good (letter i) P := by
  unfold letter
  split
  · exact fun k g => by simpa using g.even k (show 2*k ≤ 0+2*k by omega)
  · exact fun k g => by simpa using (g.even k (show 2*k ≤ 0+2*k by omega)).symm
  · exact fun k g => g.odd k (show 2*k+1 ≤ 1+2*k by omega)
  · exact fun k g => (g.odd k (show 2*k+1 ≤ 1+2*k by omega)).symm
  · exact fun k g => g.buyer k (show 2187*k+152 ≤ 152+2187*k by omega)
  · exact fun k g => (g.buyer k (show 2187*k+152 ≤ 152+2187*k by omega)).symm
  · exact fun k g => Gate.four k g
  · exact fun k g => (Gate.four k g).symm
  · exact zero_ok

theorem app_sound {P : ℕ → Prop} {x : Lw} {a s : ℕ} {w : ℕ × ℕ × ℕ × ℕ} (ok : Good x P)
    (h : x.app a s = some w) (t : ℕ) (g : Gate P (w.2.2.1 + w.2.2.2 * t)) :
    P (a + s * t) ↔ P (w.1 + w.2.1 * t) := by
  unfold Lw.app at h
  split at h
  · exact absurd h (by simp)
  · rename_i y hy
    have hw := Option.some.inj h
    subst hw
    have g' : Gate P (x.q + x.p * (a / x.m) + x.p * (s / x.m) * t) := g
    have e : x.q + x.p * (a / x.m + s / x.m * t) = x.q + x.p * (a / x.m) + x.p * (s / x.m) * t := by ring
    have g'' : Gate P (x.q + x.p * (a / x.m + s / x.m * t)) := by
      rw [e]
      exact g'
    show P (a + s * t) ↔ P (y.1 + y.2 * t)
    exact aff_sound hy t (ok _ g'')

/-- The law of symbol `i` in a table with entries `9 ≤ i < n`. -/
def look (T n i : ℕ) : Lw :=
  match Nat.ble 9 i with
  | false => letter i
  | true =>
    match Nat.ble (Nat.succ i) n with
    | true => ent T i
    | false => ⟨0, 0, 0, 0, 0, 0⟩

theorem look_ok {P : ℕ → Prop} {T n : ℕ} (v : ∀ j, 9 ≤ j → j < n → Good (ent T j) P) (i : ℕ) :
    Good (look T n i) P := by
  unfold look
  split
  · exact letter_ok i
  · rename_i c9
    split
    · rename_i cn
      exact v i (Nat.le_of_ble_eq_true c9) (Nat.le_of_ble_eq_true cn)
    · exact zero_ok

/-- Entry `i` is the composite of its two children on the source class of rule `i - 9`, with a parent bound
at least theirs. -/
def goodAt (g T i : ℕ) : Bool :=
  match (look T i (ruleL g i)).app (ruleD g i) (ruleM g i) with
  | none => false
  | some y =>
    match (look T i (ruleR g i)).app y.1 y.2.1 with
    | none => false
    | some z =>
      Nat.beq (ent T i).m (ruleM g i) && Nat.beq (ent T i).d (ruleD g i) && Nat.beq (ent T i).M z.2.1 &&
        Nat.beq (ent T i).D z.1 && Nat.ble y.2.2.1 (ent T i).q && Nat.ble z.2.2.1 (ent T i).q &&
        Nat.ble y.2.2.2 (ent T i).p && Nat.ble z.2.2.2 (ent T i).p

theorem goodAt_sound {P : ℕ → Prop} {g T i : ℕ} (hl : ∀ l, Good (look T i l) P) (h : goodAt g T i = true) :
    Good (ent T i) P := by
  unfold goodAt at h
  split at h
  · exact absurd h (by simp)
  · rename_i y hy
    split at h
    · exact absurd h (by simp)
    · rename_i z hz
      simp only [Bool.and_eq_true] at h
      obtain ⟨⟨⟨⟨⟨⟨⟨e1, e2⟩, e3⟩, e4⟩, b1⟩, b2⟩, b3⟩, b4⟩ := h
      have e1' : (ent T i).m = ruleM g i := Nat.eq_of_beq_eq_true e1
      have e2' : (ent T i).d = ruleD g i := Nat.eq_of_beq_eq_true e2
      have e3' : (ent T i).M = z.2.1 := Nat.eq_of_beq_eq_true e3
      have e4' : (ent T i).D = z.1 := Nat.eq_of_beq_eq_true e4
      have b1' : y.2.2.1 ≤ (ent T i).q := Nat.le_of_ble_eq_true b1
      have b2' : z.2.2.1 ≤ (ent T i).q := Nat.le_of_ble_eq_true b2
      have b3' : y.2.2.2 ≤ (ent T i).p := Nat.le_of_ble_eq_true b3
      have b4' : z.2.2.2 ≤ (ent T i).p := Nat.le_of_ble_eq_true b4
      show ∀ k, Gate P ((ent T i).q + (ent T i).p * k) →
        (P ((ent T i).m * k + (ent T i).d) ↔ P ((ent T i).M * k + (ent T i).D))
      intro k gk
      have a := app_sound (hl _) hy k (gk.mono (Nat.add_le_add b1' (Nat.mul_le_mul_right k b3')))
      have b := app_sound (hl _) hz k (gk.mono (Nat.add_le_add b2' (Nat.mul_le_mul_right k b4')))
      rw [e1', e2', e3', e4', show ruleM g i * k + ruleD g i = ruleD g i + ruleM g i * k by ring,
        show z.2.1 * k + z.1 = z.1 + z.2.1 * k by ring]
      exact a.trans b

/-- Test the entries `i, i + 1, ...`, `f` of them. -/
def ver (g T : ℕ) : ℕ → ℕ → Bool
  | 0, _ => true
  | f + 1, i => goodAt g T i && ver g T f (i + 1)

theorem ver_spec {g T : ℕ} : ∀ (f i : ℕ), ver g T f i = true → ∀ j, i ≤ j → j < i + f → goodAt g T j = true
  | 0, i, _, j, h1, h2 => absurd h2 (by omega)
  | f + 1, i, h, j, h1, h2 => by
    simp only [ver, Bool.and_eq_true] at h
    rcases Nat.eq_or_lt_of_le h1 with e | lt
    · rw [← e]
      exact h.1
    · exact ver_spec f (i + 1) h.2 j lt (by omega)

theorem valid_of_ver {P : ℕ → Prop} {g T nr : ℕ} (h : ver g T nr 9 = true) :
    ∀ j, 9 ≤ j → j < 9 + nr → Good (ent T j) P := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro h9 hn
    exact goodAt_sound (look_ok (fun l l9 lj => ih l lj l9 (lj.trans hn))) (ver_spec nr 9 h j h9 hn)

/-- Candidate entry `i`: the composite of its two children. Not trusted; `ver` tests the result. -/
def mkE (g T i : ℕ) : ℕ :=
  ruleM g i + ruleD g i * 0x100000000 +
    (look T i (ruleR g i)).M * ((look T i (ruleL g i)).M * (ruleM g i / (look T i (ruleL g i)).m) /
      (look T i (ruleR g i)).m) * 0x10000000000000000 +
    ((look T i (ruleR g i)).M * (((look T i (ruleL g i)).M * (ruleD g i / (look T i (ruleL g i)).m) +
      (look T i (ruleL g i)).D) / (look T i (ruleR g i)).m) + (look T i (ruleR g i)).D) *
      0x1000000000000000000000000 +
    mx ((look T i (ruleL g i)).p * (ruleM g i / (look T i (ruleL g i)).m))
      ((look T i (ruleR g i)).p * ((look T i (ruleL g i)).M * (ruleM g i / (look T i (ruleL g i)).m) /
        (look T i (ruleR g i)).m)) * 0x100000000000000000000000000000000 +
    mx ((look T i (ruleL g i)).q + (look T i (ruleL g i)).p * (ruleD g i / (look T i (ruleL g i)).m))
      ((look T i (ruleR g i)).q + (look T i (ruleR g i)).p * (((look T i (ruleL g i)).M *
        (ruleD g i / (look T i (ruleL g i)).m) + (look T i (ruleL g i)).D) / (look T i (ruleR g i)).m)) *
      0x10000000000000000000000000000000000000000

/-- Candidate table: entries `i, i + 1, ...`, `f` of them, appended to `T`. Not trusted. -/
def mkTable (g : ℕ) : ℕ → ℕ → ℕ → ℕ
  | 0, _, T => T
  | f + 1, i, T => mkTable g f (i + 1) (T + mkE g T i * 2 ^ (192 * i))

/-! ## Words -/
/-- Run a packed word on the form `a + s t`: symbols of 10 bits, least significant first, ended by 0.
`A + B t` bounds the comparison parents so far. -/
def word (T n : ℕ) : ℕ → ℕ → ℕ → ℕ → ℕ → ℕ → Option (ℕ × ℕ × ℕ × ℕ)
  | 0, _, _, _, _, _ => none
  | f + 1, w, a, s, A, B =>
    match Nat.mod w 1024 with
    | 0 => some (a, s, A, B)
    | _ + 1 =>
      match (look T n (Nat.mod w 1024)).app a s with
      | none => none
      | some y => word T n f (Nat.div w 1024) y.1 y.2.1 (mx A y.2.2.1) (mx B y.2.2.2)

theorem word_sound {P : ℕ → Prop} {T n : ℕ} (ok : ∀ i, Good (look T n i) P) :
    ∀ (f w a s A B : ℕ) (y : ℕ × ℕ × ℕ × ℕ), word T n f w a s A B = some y →
      A ≤ y.2.2.1 ∧ B ≤ y.2.2.2 ∧ ∀ t, Gate P (y.2.2.1 + y.2.2.2 * t) → (P (a + s * t) ↔ P (y.1 + y.2.1 * t))
  | 0, _, _, _, _, _, _, h => by simp [word] at h
  | f + 1, w, a, s, A, B, y, h => by
    simp only [word] at h
    split at h
    · have e := Option.some.inj h
      subst e
      exact ⟨le_refl _, le_refl _, fun _ _ => Iff.rfl⟩
    · split at h
      · exact absurd h (by simp)
      · rename_i z hz
        obtain ⟨hA, hB, hP⟩ := word_sound ok f _ _ _ _ _ y h
        refine ⟨(le_mx_left _ _).trans hA, (le_mx_left _ _).trans hB, fun t g => ?_⟩
        have gz : Gate P (z.2.2.1 + z.2.2.2 * t) :=
          g.mono (Nat.add_le_add ((le_mx_right _ _).trans hA) (Nat.mul_le_mul_right t ((le_mx_right _ _).trans hB)))
        exact (app_sound (ok _) hz t gz).trans (hP t g)

/-! ## Rows -/
def GateBelow (P : ℕ → Prop) (n : ℕ) :=
  ∀ X, X < 2985985 * n → Gate P X

def AtRow (P : ℕ → Prop) (r h : ℕ) : Prop :=
  ∀ j, GateBelow P (4 * (r + h * j) + 3) → Smaller P (4 * (r + h * j) + 3)

/-- A leaf: the word at symbol address `off` of the word stream `ws` (chunks of 2048 symbols) certifies the
row `(r, h)`. -/
def leafOK (T n : ℕ) (ws : List ℕ) (off r h : ℕ) : Bool :=
  match word T n 64 ((nth ws (off / 2048) >>> (10 * (off % 2048))) % 2 ^ 280) (4 * r + 3) (4 * h) 0 0 with
  | none => false
  | some y =>
    decide (0 < y.1) && decide (y.1 < 4 * r + 3) && decide (y.2.1 ≤ 4 * h) &&
      decide (y.2.2.1 < 2985985 * (4 * r + 3)) && decide (y.2.2.2 ≤ 2985985 * (4 * h))

theorem leaf_sound {P : ℕ → Prop} {T n : ℕ} {ws : List ℕ} {off r h : ℕ} (ok : ∀ i, Good (look T n i) P)
    (c : leafOK T n ws off r h = true) : AtRow P r h := by
  unfold leafOK at c
  intro j gb
  split at c
  · exact absurd c (by simp)
  · rename_i y hy
    simp only [Bool.and_eq_true, decide_eq_true_eq] at c
    obtain ⟨⟨⟨⟨p0, p1⟩, p2⟩, p3⟩, p4⟩ := c
    obtain ⟨_, _, hP⟩ := word_sound ok 64 _ _ _ _ _ y hy
    have he : 4 * (r + h * j) + 3 = 4 * r + 3 + 4 * h * j := by ring
    have hk : 2985985 * (4 * (r + h * j) + 3) = 2985985 * (4 * r + 3) + 2985985 * (4 * h) * j := by ring
    have hs : y.2.1 * j ≤ 4 * h * j := Nat.mul_le_mul_right j p2
    have hB : y.2.2.2 * j ≤ 2985985 * (4 * h) * j := Nat.mul_le_mul_right j p4
    have gy : Gate P (y.2.2.1 + y.2.2.2 * j) := by
      apply gb
      rw [hk]
      omega
    have e := hP j gy
    rw [he]
    exact ⟨y.1 + y.2.1 * j, by omega, by omega, e⟩

/-! ## The residue tree -/

theorem splitTwo {P : ℕ → Prop} {r h : ℕ} (a : AtRow P r (2 * h)) (b : AtRow P (r + h) (2 * h)) :
    AtRow P r h := by
  intro j
  obtain ⟨i, hi | hi⟩ : ∃ i, j = 2 * i ∨ j = 2 * i + 1 := ⟨j / 2, by omega⟩
  · have := a i
    rwa [show r + 2 * h * i = r + h * j by rw [hi]; ring] at this
  · have := b i
    rwa [show r + h + 2 * h * i = r + h * j by rw [hi]; ring] at this

theorem splitThree {P : ℕ → Prop} {r h : ℕ} (a : AtRow P r (3 * h)) (b : AtRow P (r + h) (3 * h))
    (c : AtRow P (r + 2 * h) (3 * h)) : AtRow P r h := by
  intro j
  obtain ⟨i, hi | hi | hi⟩ : ∃ i, j = 3 * i ∨ j = 3 * i + 1 ∨ j = 3 * i + 2 := ⟨j / 3, by omega⟩
  · have := a i
    rwa [show r + 3 * h * i = r + h * j by rw [hi]; ring] at this
  · have := b i
    rwa [show r + h + 3 * h * i = r + h * j by rw [hi]; ring] at this
  · have := c i
    rwa [show r + 2 * h + 3 * h * i = r + h * j by rw [hi]; ring] at this

/-- Check a preorder tree stream at the class `r mod h`; returns the rest of the stream. Two bits give the
node: 2 and 3 split the stride, 1 is a subtree stored at a bit address (18 bits; chunks of 8192 bits) of the
tree stream `ts`, 0 is a leaf with a word address (15 bits). -/
def tree (T n : ℕ) (ws ts : List ℕ) : ℕ → ℕ → ℕ → ℕ → Option ℕ
  | 0, _, _, _ => none
  | f + 1, st, r, h =>
    if st % 4 = 2 then
      match tree T n ws ts f (st / 4) r (2 * h) with
      | none => none
      | some s1 => tree T n ws ts f s1 (r + h) (2 * h)
    else if st % 4 = 3 then
      match tree T n ws ts f (st / 4) r (3 * h) with
      | none => none
      | some s1 =>
        match tree T n ws ts f s1 (r + h) (3 * h) with
        | none => none
        | some s2 => tree T n ws ts f s2 (r + 2 * h) (3 * h)
    else if st % 4 = 1 then
      match tree T n ws ts f (nth ts (st / 4 % 262144 / 8192) >>> (st / 4 % 262144 % 8192)) r h with
      | none => none
      | some _ => some (st / 1048576)
    else if leafOK T n ws (st / 4 % 32768) r h = true then some (st / 131072) else none

theorem tree_sound {P : ℕ → Prop} {T n : ℕ} (ok : ∀ i, Good (look T n i) P) (ws ts : List ℕ) :
    ∀ (f st r h s' : ℕ), tree T n ws ts f st r h = some s' → AtRow P r h
  | 0, _, _, _, _, c => by simp [tree] at c
  | f + 1, st, r, h, s', c => by
    simp only [tree] at c
    split_ifs at c with c2 c3 c1 cl
    · split at c
      · exact absurd c (by simp)
      · rename_i s1 h1
        exact splitTwo (tree_sound ok ws ts f _ r _ s1 h1) (tree_sound ok ws ts f s1 _ _ s' c)
    · split at c
      · exact absurd c (by simp)
      · rename_i s1 h1
        split at c
        · exact absurd c (by simp)
        · rename_i s2 h2
          exact splitThree (tree_sound ok ws ts f _ r _ s1 h1)
            (tree_sound ok ws ts f s1 _ _ s2 h2) (tree_sound ok ws ts f s2 _ _ s' c)
    · split at c
      · exact absurd c (by simp)
      · rename_i s1 h1
        exact tree_sound ok ws ts f _ r h s1 h1
    · exact leaf_sound ok cl

/-- Compute the law table of the grammar `g` (`nr` rules), test it, then check the subtrees at the listed
`(address, r, h)` of the tree stream. -/
def acceptL (g nr : ℕ) (ws ts : List ℕ) (l : List (ℕ × ℕ × ℕ)) : Bool :=
  ver g (mkTable g nr 9 0) nr 9 &&
    l.all (fun x => (tree (mkTable g nr 9 0) (9 + nr) ws ts 64 (1 + 4 * x.1) x.2.1 x.2.2).isSome)

theorem acceptL_sound {P : ℕ → Prop} {g nr : ℕ} {ws ts : List ℕ} {l : List (ℕ × ℕ × ℕ)}
    (c : acceptL g nr ws ts l = true) (a r h : ℕ) (hx : (a, r, h) ∈ l) : AtRow P r h := by
  unfold acceptL at c
  rw [Bool.and_eq_true] at c
  have hall : (tree (mkTable g nr 9 0) (9 + nr) ws ts 64 (1 + 4 * a) r h).isSome = true :=
    List.all_eq_true.mp c.2 (a, r, h) hx
  obtain ⟨s', hs⟩ := Option.isSome_iff_exists.mp hall
  exact tree_sound (look_ok (valid_of_ver c.1)) ws ts 64 _ r h s' hs

theorem smaller_of_root {P : ℕ → Prop} (root : AtRow P 0 1) (n : ℕ) (hn : n % 4 = 3)
    (g : GateBelow P n) : Smaller P n := by
  have ha := root (n / 4)
  rw [show 4 * (0 + 1 * (n / 4)) + 3 = n by omega] at ha
  exact ha g

#print axioms acceptL_sound
#print axioms smaller_of_root
end CollatzConjecture.ATG.Box214
