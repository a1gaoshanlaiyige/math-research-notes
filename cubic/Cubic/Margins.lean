/-
The squared row masses form a convex combination of the squared normalised
columns. Complete the square after clearing each column mass, including zero.
-/
import Cubic.Quartic
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

def row (A : Fin k → Fin m → K) (i : Fin k) : K := ∑ j, A i j ^ 2
def col (A : Fin k → Fin m → K) (j : Fin m) : K := ∑ i, A i j ^ 2
def cube (A : Fin k → Fin m → K) : K := ∑ i, ∑ j, A i j ^ 3
def fourth (A : Fin k → Fin m → K) : K := ∑ i, ∑ j, A i j ^ 4

theorem row_margins (A : Fin k → Fin m → K) (hk : 2 ≤ k)
    (hz : ∀ j, ∑ i, A i j = 0) (h1 : ∑ i, row A i = 1) :
    ∑ i, row A i ^ 2 ≤ H (k:K) := by
  let R := ∑ i, row A i ^ 2
  have per (j : Fin m) :
      2 * (∑ i, row A i * A i j ^ 2) ≤ col A j * (R + H (k:K)) := by
    have hc : 0 ≤ col A j := sum_nonneg fun i _ => sq_nonneg _
    rcases hc.eq_or_lt with he | hp
    · have hz0 : ∀ i, A i j ^ 2 = 0 := fun i =>
        (sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (A i j))).mp he.symm i (mem_univ i)
      simp [hz0, ← he]
    have hq : ∑ i, A i j ^ 4 ≤ H (k:K) * col A j ^ 2 :=
      quartic (fun i => A i j) hk (hz j)
    have hs : 0 ≤ ∑ i, (col A j ^ 2 * row A i ^ 2 -
        2 * col A j * (row A i * A i j ^ 2) + A i j ^ 4) := by
      apply sum_nonneg
      intro i _
      convert sq_nonneg (col A j * row A i - A i j ^ 2) using 1
      ring
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum] at hs
    apply le_of_mul_le_mul_left _ hp
    dsimp [R]
    linarith only [hs,hq]
  have hc1 : ∑ j, col A j = 1 := by unfold col; rw [sum_comm]; exact h1
  have hR : ∑ j, ∑ i, row A i * A i j ^ 2 = R := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ => by rw [← mul_sum]; exact (sq (row A i)).symm
  have h := sum_le_sum (s:=univ) fun j _ => per j
  rw [← mul_sum, hR, ← sum_mul, hc1, one_mul] at h
  change R ≤ _
  linarith only [h]

theorem fourth_bounds (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0) :
    fourth A ≤ H (m:K) * ∑ i, row A i ^ 2 ∧
    fourth A ≤ H (k:K) * ∑ j, col A j ^ 2 := by
  constructor
  · rw [mul_sum]
    exact sum_le_sum fun i _ => quartic (A i) hm (hr i)
  · unfold fourth
    rw [sum_comm,mul_sum]
    exact sum_le_sum fun j _ => quartic (fun i => A i j) hk (hc j)
end Cubic
