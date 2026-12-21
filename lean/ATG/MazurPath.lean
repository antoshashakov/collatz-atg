import ATG.CappedRise

/-!
# A bound for every block on Mazur's selected paths

The unit-child growth inequality gives 36 bits of root growth per
one-unit increase in the floor.  The last edge need only be nondecreasing
when read backwards.  Thus a path from a source below 2^(40u) to a fixed
seed is a concatenation of blocks of uniformly controlled odd depth.
-/
namespace CollatzConjecture.ATG.Hankel
open Erdos1135.ND.PositiveDensity
open NDGeom2ShiftedWideSymmetricRootSideUniformFloorState
open Function

local notation "Packet" => NDGeom2ShiftedWideSymmetricRootSideUniformFloorState

theorem packet_low (U : Packet) :
    ∀ i, 16^U.floor ≤ U.state.root i := fun i =>
  (Nat.pow_le_pow_right (by decide) (U.floor_le_base i)).trans (U.state.rootLower i)

theorem unit_factor {b : ℕ} (hb : 200 ≤ b) :
    4 * 3^b * 2^(36*(b/100)) ≤ 4^b := by
  let j := b/100
  let a := b%100
  have he : b = 100*j+a := by dsimp [j,a]; omega
  have h4 : 4 ≤ 4^j := by
    have h1 : 1 ≤ j := by dsimp [j]; omega
    exact (show 4 = 4^1 by decide).le.trans (Nat.pow_le_pow_right (by decide) h1)
  have hbase : (4:ℕ)*3^100*2^36 ≤ 4^100 := by decide
  have hp := Nat.pow_le_pow_left hbase j
  change 4*3^b*2^(36*j) ≤ 4^b
  rw [he,pow_add,pow_add,pow_mul,pow_mul,pow_mul]
  calc
    _ ≤ 4^j * ((3^100)^j*4^a) * (2^36)^j :=
      Nat.mul_le_mul_right _ (Nat.mul_le_mul h4
        (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by decide) _)))
    _ = (4*3^100*2^36)^j*4^a := by rw [mul_pow,mul_pow]; ring
    _ ≤ _ := Nat.mul_le_mul_right _ hp

theorem packet_grow (U : Packet) (K : ℕ) (z : (U.next K).state.Label) :
    2^(36*(U.floor/100)) *
      U.state.root (ndGeom2PredictableRootSideUnitChildIncidenceLabel z) ≤
    (U.next K).state.root z := by
  let x := U.state.root (ndGeom2PredictableRootSideUnitChildIncidenceLabel z)
  have h : 4^U.floor * x ≤ 4*3^U.floor*(U.next K).state.root z :=
    ndGeom2PredictableRootSideUnitChildIncidence_fourPow_mul_parent_le_four_mul_threePow_mul_source
      U.state.root_odd (by have := U.floor_twoHundred; omega) (packet_low U) z
  apply Nat.le_of_mul_le_mul_left _ (by positivity : 0 < 4*3^U.floor)
  rw [← mul_assoc]
  exact (Nat.mul_le_mul_right x (unit_factor U.floor_twoHundred)).trans h

def FloorPaid (m : ℕ) (U : Packet) : Prop :=
  ∀ i, 2^(36*U.floor) ≤ 2^(36*m) * U.state.root i

theorem floor_step {m : ℕ} {U : Packet} (h : FloorPaid m U) (K : ℕ) :
    FloorPaid m (U.next K) := by
  intro z
  let x := U.state.root (ndGeom2PredictableRootSideUnitChildIncidenceLabel z)
  rw [show (U.next K).floor = U.floor + U.floor / 100 by rfl, mul_add,pow_add]
  calc
    _ ≤ 2^(36*m)*x * 2^(36*(U.floor/100)) := Nat.mul_le_mul_right _ (h _)
    _ = 2^(36*m)*(2^(36*(U.floor/100))*x) := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (packet_grow U K z)

theorem floor_chain {U : Packet} (cap : ℕ → ℕ) (n : ℕ) :
    FloorPaid U.floor (U.forwardIterate cap n) := by
  rw [forwardIterate_eq_iterate]
  induction n with
  | zero => exact fun i => Nat.le_mul_of_pos_right _ (U.state.root_odd i).pos
  | succ n ih => exact floor_step ih (cap n)

theorem edge_mono (U : Packet) {shift : U.state.Label → ℕ} {K : ℕ}
    (z : NDGeom2PredictableRootSideBoundedOvershootIncidence
      U.state.Label U.state.root (fun _ => U.floor) shift K) :
    U.state.root (ndGeom2PredictableRootSideBoundedOvershootIncidenceLabel z) ≤
    ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z := by
  have hb := U.floor_twoHundred
  exact (U.state.rootSideRootUpper _).le.trans
    ((Nat.pow_le_pow_right (by decide) (show U.state.base (ndGeom2PredictableRootSideBoundedOvershootIncidenceLabel z) + 1 ≤
      U.state.base (ndGeom2PredictableRootSideBoundedOvershootIncidenceLabel z) +
        U.floor/100 by omega)).trans
      (ndGeom2RootSideCommonFloorShifted_sourceLower U.state.root_odd hb
        U.floor_le_base U.state.rootLower z))

theorem edge_shelter {U : Packet} {shift : U.state.Label → ℕ} {a D k b b' : ℕ}
    (h : ∀ i, Sheltered a D b (U.state.root i)) (hd : 2*U.floor+1 ≤ D)
    (hb : 2*U.floor+1+b ≤ b')
    (z : NDGeom2PredictableRootSideBoundedOvershootIncidence
      U.state.Label U.state.root (fun _ => U.floor) shift k) :
    Sheltered a D b' (ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z) := by
  have h9 : ∀ _i : U.state.Label, 9 ≤ U.floor := fun _ => by
    have := U.floor_twoHundred
    omega
  have hx := ndGeom2PredictableRootSideBoundedOvershootIncidenceSource_odd
    U.state.root_odd h9 (packet_low U) z
  have ht := ndGeom2PredictableRootSideBoundedOvershootIncidenceSource_iterate
    U.state.root_odd h9 (packet_low U) z
  have hp := band_iterate hx (ndGeom2PredictableRootSideBoundedOvershootIncidenceDepth z)
  rw [ht] at hp
  have hdepth := ndGeom2ShiftedWideSymmetricSelectedDepth_le_two_mul_add_one
    (ndGeom2PredictableRootSideBoundedOvershootIncidence_depth_mem z)
  exact sheltered_prepend (h _) (edge_mono U z) (hdepth.trans hd) (by omega) hp

theorem sheltered_chain (U : Packet) (cap : ℕ → ℕ) (n a D : ℕ)
    (h : ∀ i, U.state.root i = a) (hd : 2*(U.forwardIterate cap n).floor+1 ≤ D) :
    ∀ i, Sheltered a D (401*(U.forwardIterate cap n).floor) ((U.forwardIterate cap n).state.root i) := by
  rw [forwardIterate_eq_iterate] at hd ⊢
  induction n with
  | zero =>
    intro i
    change Sheltered a D _ (U.state.root i)
    rw [h i]
    exact sheltered_base _ _ _
  | succ n ih =>
    let V := U.iterate cap n
    have he : 2*V.floor+1 ≤ D := by
      change 2*(V.floor + V.floor/100)+1 ≤ D at hd
      omega
    intro z
    have hb : 2*V.floor+1+401*V.floor ≤ 401*(V.next (cap n)).floor := by
      change _ ≤ 401*(V.floor+V.floor/100)
      have := V.floor_twoHundred
      omega
    exact edge_shelter (U := V) (ih he) he hb
      (ndGeom2PredictableRootSideUnitChildIncidence.toPhysical z)

theorem terminal_shelter (U : Packet) (cap : ℕ → ℕ) (n a u : ℕ)
    (hu : 10*U.floor + 20 ≤ u)
    (h : ∀ i, U.state.root i = a)
    {shift : (U.forwardIterate cap n).state.Label → ℕ} {k : ℕ}
    (z : U.FullTerminalAt cap n shift k)
    (hy : ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z < 2^(40*u)) :
    ∃ D, 2*D+2 ≤ 5*u ∧ Sheltered a D (500*u)
      (ndGeom2PredictableRootSideBoundedOvershootIncidenceSource z) := by
  let V := U.forwardIterate cap n
  let i := ndGeom2PredictableRootSideBoundedOvershootIncidenceLabel z
  have hx : V.state.root i ≤ 2^(40*u) := (edge_mono V z).trans hy.le
  have hf : 2^(36*V.floor) ≤ 2^(36*U.floor + 40*u) := by
    rw [pow_add]
    exact (floor_chain (U := U) cap n i).trans (Nat.mul_le_mul_left _ hx)
  have hb := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp hf
  refine ⟨2*V.floor+1,by omega,?_⟩
  have h' : 2*V.floor+1+401*V.floor ≤ 500*u := by omega
  exact edge_shelter (U := V) (sheltered_chain U cap n a _ h le_rfl) le_rfl h' z

#print axioms packet_grow
#print axioms terminal_shelter
end CollatzConjecture.ATG.Hankel
