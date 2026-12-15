import HalfVertex
import Mathlib.Data.Fintype.Perm

/-!
An orbit of 3! · 5! · 7! distinct vertices of exact denominator two.
The argument only permutes the three sets of indices independently.
It makes no assumption about the full automorphism group.
-/
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 1200000
namespace Orbit105
open Cyclo105 ParityFace Polar105 HalfVertex

abbrev Label := Equiv.Perm (Fin 3) × Equiv.Perm (Fin 5) × Equiv.Perm (Fin 7)

theorem label_count : Fintype.card Label = 3628800 := by
  simp only [Label, Fintype.card_prod, Fintype.card_perm, Fintype.card_fin]
  decide

def sx (s : Label) : Equiv.Perm (Axis 1) := (ex.trans s.1).trans ex.symm
def sy (s : Label) : Equiv.Perm (Axis 2) := (ey.trans s.2.1).trans ey.symm
def sz (s : Label) : Equiv.Perm (Axis 3) := (ez.trans s.2.2).trans ez.symm
def inv (s : Label) : Label := (s.1.symm, s.2.1.symm, s.2.2.symm)

def move (s : Label) (p : Grid 1 2 3) : Grid 1 2 3 :=
  fun x y z => p (sx s x) (sy s y) (sz s z)

theorem undo (s : Label) (p : Grid 1 2 3) : move (inv s) (move s p) = p := by
  funext x y z
  simp [move, sx, sy, sz, inv]

theorem redo (s : Label) (p : Grid 1 2 3) : move s (move (inv s) p) = p := by
  funext x y z
  simp [move, sx, sy, sz, inv]

theorem feasible_move (s : Label) {p : Grid 1 2 3} (h : p ∈ poly 1 2 3) :
    move s p ∈ poly 1 2 3 := by
  refine ⟨fun _ _ _ => h.1 _ _ _, ?_, ?_, ?_⟩
  · intro y z
    exact (Equiv.sum_comp (sx s) (fun x => p x (sy s y) (sz s z))).trans (h.2.1 _ _)
  · intro x z
    exact (Equiv.sum_comp (sy s) (fun y => p (sx s x) y (sz s z))).trans (h.2.2.1 _ _)
  · intro x y
    exact (Equiv.sum_comp (sz s) (fun z => p (sx s x) (sy s y) z)).trans (h.2.2.2 _ _)

theorem extreme_move (s : Label) : move s weights ∈ (poly 1 2 3).extremePoints ℝ := by
  refine ⟨feasible_move s feasible, ?_⟩
  rintro p hp r hr ⟨a,b,ha,hb,hab,he⟩
  have h : move (inv s) p = weights := by
    apply HalfVertex.extreme.2 (feasible_move (inv s) hp) (feasible_move (inv s) hr)
    refine ⟨a,b,ha,hb,hab,?_⟩
    exact (congrArg (move (inv s)) he).trans (undo s weights)
  rw [← h, redo]

def member (s : Label) : Dual := liftGrid (move s weights)

theorem member_grid (s : Label) : grid (member s) = move s weights :=
  grid_lift (feasible_move s feasible)

theorem member_vertex (s : Label) : member s ∈ polar.extremePoints ℝ :=
  vertex_of_grid (by rw [member_grid]; exact extreme_move s)

theorem member_two (s : Label) (d : ℤ) : clears d (member s) ↔ 2 ∣ d := by
  rw [clears_iff, member_grid, ← exact_two d, clears_iff, functional, grid_lift feasible]
  constructor
  · intro h x y z
    obtain ⟨i,rfl⟩ := (sx s).surjective x
    obtain ⟨j,rfl⟩ := (sy s).surjective y
    obtain ⟨k,rfl⟩ := (sz s).surjective z
    exact h i j k
  · exact fun h x y z => h (sx s x) (sy s y) (sz s z)

/-- Two low-dimensional statistics recover the first two permutations. -/
def squareX (i : Fin 3) : ℕ := ∑ j : Fin 5, ∑ k : Fin 7, num (i,j,k) ^ 2
def squareY (j : Fin 5) : ℕ := ∑ i : Fin 3, ∑ k : Fin 7, num (i,j,k) ^ 2

theorem separateX : Function.Injective squareX := by
  have hx : ∀ i : Fin 3, squareX i = (#v[326,334,336] : Vector ℕ 3)[i] := by
    simp only [squareX, ← List.sum_ofFn]
    decide +kernel
  have hi : ∀ i j : Fin 3, (#v[326,334,336] : Vector ℕ 3)[i] =
      (#v[326,334,336] : Vector ℕ 3)[j] → i = j := by decide +kernel
  intro i j he
  rw [hx, hx] at he
  exact hi i j he

theorem separateY : Function.Injective squareY := by
  have hy : ∀ j : Fin 5, squareY j = (#v[174,220,198,204,200] : Vector ℕ 5)[j] := by
    simp only [squareY, ← List.sum_ofFn]
    decide +kernel
  have hi : ∀ i j : Fin 5, (#v[174,220,198,204,200] : Vector ℕ 5)[i] =
      (#v[174,220,198,204,200] : Vector ℕ 5)[j] → i = j := by decide +kernel
  intro i j he
  rw [hy, hy] at he
  exact hi i j he

theorem separateZ : ∀ k l : Fin 7,
    num (0,0,k) = num (0,0,l) → num (0,4,k) = num (0,4,l) → k = l := by decide +kernel

def permNum (s : Label) (i : Fin 3) (j : Fin 5) (k : Fin 7) :=
  num (s.1 i, s.2.1 j, s.2.2 k)

private theorem x_count (s : Label) (i : Fin 3) :
    (∑ j, ∑ k, permNum s i j k ^ 2) = squareX (s.1 i) := by
  unfold permNum squareX
  trans ∑ j, ∑ k, num (s.1 i, s.2.1 j, k) ^ 2
  · exact Finset.sum_congr rfl (fun j _ =>
      Equiv.sum_comp s.2.2 (fun k => num (s.1 i, s.2.1 j, k) ^ 2))
  exact Equiv.sum_comp s.2.1 (fun j => ∑ k, num (s.1 i, j, k) ^ 2)

private theorem y_count (s : Label) (j : Fin 5) :
    (∑ i, ∑ k, permNum s i j k ^ 2) = squareY (s.2.1 j) := by
  unfold permNum squareY
  trans ∑ i, ∑ k, num (s.1 i, s.2.1 j, k) ^ 2
  · exact Finset.sum_congr rfl (fun i _ =>
      Equiv.sum_comp s.2.2 (fun k => num (s.1 i, s.2.1 j, k) ^ 2))
  exact Equiv.sum_comp s.1 (fun i => ∑ k, num (i, s.2.1 j, k) ^ 2)

theorem perm_injective : Function.Injective permNum := by
  intro s t he
  have hx : s.1 = t.1 := by
    apply Equiv.ext
    intro i
    apply separateX
    rw [← x_count, ← x_count, he]
  have hy : s.2.1 = t.2.1 := by
    apply Equiv.ext
    intro j
    apply separateY
    rw [← y_count, ← y_count, he]
  have hz : s.2.2 = t.2.2 := by
    apply Equiv.ext
    intro k
    have hv (i : Fin 3) (j : Fin 5) :
        num (i,j,s.2.2 k) = num (i,j,t.2.2 k) := by
      have h := congrFun (congrFun (congrFun he (t.1.symm i)) (t.2.1.symm j)) k
      simpa only [permNum, hx, hy, Equiv.apply_symm_apply] using h
    exact separateZ _ _ (hv 0 0) (hv 0 4)
  exact Prod.ext hx (Prod.ext hy hz)

theorem distinct : Function.Injective member := by
  intro s t he
  have h := congrArg grid he
  rw [member_grid, member_grid] at h
  apply perm_injective
  funext i j k
  have hu := congrFun (congrFun (congrFun h (ex.symm i)) (ey.symm j)) (ez.symm k)
  simp only [move, weights, sx, sy, sz, Equiv.trans_apply, Equiv.apply_symm_apply] at hu
  unfold permNum
  exact_mod_cast (div_left_inj' (by norm_num : (2 : ℝ) ≠ 0)).mp hu

/-- Lower bound only. There may be other orbits and other denominators. -/
theorem many_vertices :
    ∃ f : Fin 3628800 → Dual, Function.Injective f ∧
      ∀ i, f i ∈ polar.extremePoints ℝ ∧ (∀ d : ℤ, clears d (f i) ↔ 2 ∣ d) := by
  let e := Fintype.equivFinOfCardEq label_count
  exact ⟨member ∘ e.symm, distinct.comp e.symm.injective,
    fun i => ⟨member_vertex (e.symm i), member_two (e.symm i)⟩⟩

end Orbit105
#print axioms Orbit105.label_count
#print axioms Orbit105.distinct
#print axioms Orbit105.many_vertices
