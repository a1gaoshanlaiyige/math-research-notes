import Polar105

/-!
An explicit polar vertex of exact denominator two.

Read the first table in three consecutive blocks of five rows, with seven
columns per row. Each entry is twice the slack from the polar inequality
for the corresponding root. The other tables certify uniqueness under
the active constraints. No external solver is used to check this file.
-/
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 1200000
namespace HalfVertex
open Cyclo105 Polar105 ParityFace

abbrev Cell := Fin 3 × Fin 5 × Fin 7

def indexOfCell (p : Cell) : Fin 105 :=
  ⟨35*p.1.val + 7*p.2.1.val + p.2.2.val, by omega⟩

def numerator : Vector ℕ 105 :=
  #v[0, 3, 2, 2, 1, 6, 0,
    4, 0, 0, 0, 6, 0, 4,
    1, 0, 0, 0, 3, 4, 6,
    0, 6, 2, 6, 0, 0, 0,
    5, 1, 6, 2, 0, 0, 0,
    3, 0, 0, 0, 5, 0, 6,
    0, 0, 0, 6, 0, 6, 2,
    0, 5, 6, 0, 3, 0, 0,
    6, 0, 4, 0, 2, 0, 2,
    1, 5, 0, 4, 0, 4, 0,
    3, 3, 4, 4, 0, 0, 0,
    2, 6, 6, 0, 0, 0, 0,
    5, 1, 0, 6, 0, 2, 0,
    0, 0, 0, 0, 4, 6, 4,
    0, 0, 0, 0, 6, 2, 6]

def levels : Vector ℕ 105 :=
  #v[0, 0, 3, 3, 4, 1, 0,
    3, 0, 0, 0, 1, 0, 2,
    5, 0, 0, 0, 5, 2, 1,
    0, 1, 2, 1, 0, 0, 0,
    4, 2, 1, 3, 0, 0, 0,
    4, 0, 0, 0, 5, 0, 1,
    0, 0, 0, 1, 0, 1, 2,
    0, 3, 1, 0, 4, 0, 0,
    1, 0, 2, 0, 3, 0, 3,
    5, 3, 0, 2, 0, 2, 0,
    3, 1, 2, 2, 0, 0, 0,
    2, 1, 1, 0, 0, 0, 0,
    4, 2, 0, 1, 0, 3, 0,
    0, 0, 0, 0, 2, 1, 2,
    0, 0, 0, 0, 1, 2, 1]

def direction : Vector (Fin 3) 105 :=
  #v[0, 0, 0, 0, 2, 0, 0,
    2, 0, 0, 0, 0, 0, 1,
    0, 0, 0, 0, 0, 1, 0,
    0, 0, 2, 0, 0, 0, 0,
    2, 1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 2, 0, 0,
    0, 0, 0, 0, 0, 0, 2,
    0, 0, 0, 0, 2, 0, 0,
    0, 0, 1, 0, 0, 0, 0,
    1, 0, 0, 1, 0, 1, 0,
    2, 0, 1, 1, 0, 0, 0,
    2, 0, 0, 0, 0, 0, 0,
    1, 1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 1, 0, 1,
    0, 0, 0, 0, 0, 2, 0]

def orientation : Vector ℤ 105 :=
  #v[0, 1, 0, 0, -1, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    1, 0, 0, 0, -1, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    1, -1, 0, 0, 0, 0, 0,
    -1, 0, 0, 0, 1, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    0, -1, 0, 0, 1, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    1, 1, 0, 0, 0, 0, 0,
    1, -1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    -1, 1, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0]

def num (p : Cell) := numerator[indexOfCell p]
def level (p : Cell) := levels[indexOfCell p]
def dir (p : Cell) := direction[indexOfCell p]
def sign (p : Cell) := orientation[indexOfCell p]

def line (p : Cell) (d : Fin 3) : List Cell :=
  if d = 0 then List.ofFn (fun i : Fin 3 => (i, p.2.1, p.2.2))
  else if d = 1 then List.ofFn (fun j : Fin 5 => (p.1, j, p.2.2))
  else List.ofFn (fun k : Fin 7 => (p.1, p.2.1, k))

def anchor : Cell := (0,0,1)

theorem sumX : ∀ j : Fin 5, ∀ k : Fin 7,
    (List.ofFn (fun i : Fin 3 => num (i,j,k))).sum = 6 := by decide +kernel

theorem sumY : ∀ i : Fin 3, ∀ k : Fin 7,
    (List.ofFn (fun j : Fin 5 => num (i,j,k))).sum = 10 := by decide +kernel

theorem sumZ : ∀ i : Fin 3, ∀ j : Fin 5,
    (List.ofFn (fun k : Fin 7 => num (i,j,k))).sum = 14 := by decide +kernel

def Rule (p : Cell) : Prop :=
  (num p = 0 ∧ sign p = 0) ∨ (p = anchor ∧ sign p = 1) ∨
    ((line p (dir p)).Nodup ∧ p ∈ line p (dir p) ∧
     (∀ q ∈ line p (dir p), q ≠ p → level q < level p) ∧
     ((line p (dir p)).map sign).sum = 0)

instance (p : Cell) : Decidable (Rule p) := by unfold Rule; infer_instance

/-- Each entry is an initial zero, the anchor, or forced from an earlier level. -/
theorem rules : ∀ p : Cell, Rule p := by decide +kernel

/-- An extra line creates a sign contradiction unless the anchor vanishes. -/
theorem closing : ((line (0,4,0) 0).map sign).sum = 2 := by decide +kernel

def balanced (v : Cell → ℝ) : Prop := ∀ p d, ((line p d).map v).sum = 0

private theorem difference (l : List Cell) (v u : Cell → ℝ) :
    (l.map (fun x => v x - u x)).sum = (l.map v).sum - (l.map u).sum := by
  induction l with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    ring

private theorem sign_total (l : List Cell) (t : ℝ) :
    (l.map (fun x => (sign x : ℝ) * t)).sum = ((l.map sign).sum : ℤ) * t := by
  rw [List.sum_map_mul_right, Int.cast_list_sum, List.map_map]
  rfl

theorem unique_difference (v : Cell → ℝ) (h : balanced v) (hz : ∀ p, num p = 0 → v p = 0) :
    ∀ p, v p = 0 := by
  let t := v anchor
  let u := fun x => (sign x : ℝ) * t
  have reconstruct (p : Cell) : v p = u p := by
    induction p using WellFounded.induction (measure level).wf with
    | h p ih =>
      rcases rules p with ⟨a,b⟩ | ⟨rfl,b⟩ | ⟨hc,hm,hl,hs⟩
      · simp [u,b,hz p a]
      · simp [u,b,t]
      · have ht : ((line p (dir p)).map (fun q => v q - u q)).sum = 0 := by
          rw [difference, h, sign_total, hs]
          simp
        rw [← List.sum_toFinset _ hc, Finset.sum_eq_single_of_mem p
          (List.mem_toFinset.mpr hm) (fun q hmem hq =>
            sub_eq_zero.mpr (ih q (hl q (List.mem_toFinset.mp hmem) hq)))] at ht
        exact sub_eq_zero.mp ht
  have he := h (0,4,0) 0
  rw [show v = u from funext reconstruct, sign_total, closing] at he
  have ht : t = 0 := by norm_num at he; exact he
  intro p
  rw [reconstruct]
  simp [u,ht]

def weights : Grid 1 2 3 := fun x y z => (num (ex x, ey y, ez z) : ℝ) / 2

theorem feasible : weights ∈ poly 1 2 3 := by
  refine ⟨fun x y z => div_nonneg (Nat.cast_nonneg _) (by norm_num), ?_, ?_, ?_⟩
  · intro y z
    have h := sumX (ey y) (ez z)
    rw [List.sum_ofFn] at h
    unfold weights
    rw [ex.sum_comp (fun i => (num (i, ey y, ez z) : ℝ) / 2)]
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul, ← Nat.cast_sum, h]
    norm_num
  · intro x z
    have h := sumY (ex x) (ez z)
    rw [List.sum_ofFn] at h
    unfold weights
    rw [ey.sum_comp (fun j => (num (ex x, j, ez z) : ℝ) / 2)]
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul, ← Nat.cast_sum, h]
    norm_num
  · intro x y
    have h := sumZ (ex x) (ey y)
    rw [List.sum_ofFn] at h
    unfold weights
    rw [ez.sum_comp (fun k => (num (ex x, ey y, k) : ℝ) / 2)]
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul, ← Nat.cast_sum, h]
    norm_num

def readGrid (p : Grid 1 2 3) (q : Cell) : ℝ :=
  p (ex.symm q.1) (ey.symm q.2.1) (ez.symm q.2.2)

theorem diff_balanced {p r : Grid 1 2 3} (hp : p ∈ poly 1 2 3) (hr : r ∈ poly 1 2 3) :
    balanced (fun q => readGrid p q - readGrid r q) := by
  rintro ⟨i,j,k⟩ d
  rw [difference, sub_eq_zero]
  have hd : d = 0 ∨ d = 1 ∨ d = 2 := by omega
  rcases hd with rfl | rfl | rfl
  · simp only [line, if_true, List.map_ofFn, List.sum_ofFn, Function.comp_apply, readGrid]
    rw [ex.symm.sum_comp (fun x => p x (ey.symm j) (ez.symm k)),
        ex.symm.sum_comp (fun x => r x (ey.symm j) (ez.symm k)), hp.2.1, hr.2.1]
  · simp only [line, show (1 : Fin 3) ≠ 0 by decide, if_false, if_true, List.map_ofFn,
      List.sum_ofFn, Function.comp_apply, readGrid]
    rw [ey.symm.sum_comp (fun y => p (ex.symm i) y (ez.symm k)),
        ey.symm.sum_comp (fun y => r (ex.symm i) y (ez.symm k)), hp.2.2.1, hr.2.2.1]
  · simp only [line, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide,
      if_false, List.map_ofFn, List.sum_ofFn, Function.comp_apply, readGrid]
    rw [ez.symm.sum_comp (fun z => p (ex.symm i) (ey.symm j) z),
        ez.symm.sum_comp (fun z => r (ex.symm i) (ey.symm j) z), hp.2.2.2, hr.2.2.2]

theorem extreme : weights ∈ (poly 1 2 3).extremePoints ℝ := by
  refine ⟨feasible, ?_⟩
  rintro p hp r hr ⟨s,t,hs,ht,_,he⟩
  have hz (q : Cell) (hq : num q = 0) : readGrid p q - readGrid weights q = 0 := by
    have hn : readGrid weights q = 0 := by simp [readGrid, weights, hq]
    have hpr : s * readGrid p q + t * readGrid r q = 0 := by
      rw [← hn, ← he]
      rfl
    have h0 : 0 ≤ readGrid p q := hp.1 _ _ _
    have h1 : 0 ≤ t * readGrid r q := mul_nonneg ht.le (hr.1 _ _ _)
    have h2 : readGrid p q ≤ 0 := by
      apply le_of_mul_le_mul_left _ hs
      rw [mul_zero]
      linarith only [hpr,h1]
    rw [le_antisymm h2 h0, hn, sub_zero]
  funext x y z
  have eq := unique_difference _ (diff_balanced hp feasible) hz (ex x,ey y,ez z)
  simpa only [readGrid, Equiv.symm_apply_apply, sub_eq_zero] using eq

def functional : Dual := liftGrid weights

theorem vertex : functional ∈ polar.extremePoints ℝ :=
  vertex_of_grid (by rw [functional, grid_lift feasible]; exact extreme)

theorem exact_two (d : ℤ) : clears d functional ↔ 2 ∣ d := by
  rw [clears_iff, functional, grid_lift feasible]
  constructor
  · intro hd
    obtain ⟨n,hn⟩ := hd (ex.symm 0) (ey.symm 0) (ez.symm 4)
    have hn1 : num (0,0,4) = 1 := by decide +kernel
    simp only [weights, Equiv.apply_symm_apply, hn1, Nat.cast_one] at hn
    refine ⟨n, Int.cast_injective (α := ℝ) ?_⟩
    push_cast
    linarith only [hn]
  · rintro ⟨k,rfl⟩ x y z
    refine ⟨k * (num (ex x,ey y,ez z) : ℤ), ?_⟩
    unfold weights
    push_cast
    ring

theorem certificate :
    functional ∈ polar.extremePoints ℝ ∧
    (∀ i j k, functional (realify O105 (step i j k)) = 1 - (num (i,j,k) : ℝ) / 2) ∧
    (∀ d : ℤ, clears d functional ↔ 2 ∣ d) := by
  refine ⟨vertex, ?_, exact_two⟩
  intro i j k
  have h := congrFun (congrFun (congrFun (grid_lift feasible)
    (ex.symm i)) (ey.symm j)) (ez.symm k)
  simp only [grid, weights, Equiv.apply_symm_apply] at h
  change coord functional (step i j k) = _
  unfold functional
  linarith only [h]

end HalfVertex
#print axioms HalfVertex.rules
#print axioms HalfVertex.unique_difference
#print axioms HalfVertex.extreme
#print axioms HalfVertex.certificate
