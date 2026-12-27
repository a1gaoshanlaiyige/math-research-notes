/-
The error in replacing squared entries by the product of their two margins.
-/
import Cubic.Center
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

theorem variance (A : Fin k → Fin m → K) (hk : 2 ≤ k)
    (hz : ∀ j, ∑ i, A i j = 0) (h1 : ∑ i, row A i = 1) :
    (∑ i, ∑ j, (A i j^2 - row A i * col A j)^2) ≤
    H (k:K) - (∑ i, row A i ^ 2) := by
  let R := ∑ i, row A i ^ 2
  have hcol (j : Fin m) : 0 ≤ col A j := sum_nonneg fun i _ => sq_nonneg _
  have per (j : Fin m) :
      (∑ i, (A i j ^ 2 - row A i * col A j)^2) ≤
      col A j * (R + H (k:K)) - 2 * ∑ i, row A i * A i j ^ 2 := by
    have hc1 : col A j ≤ 1 := by
      rw [← col_sum A h1]
      exact single_le_sum (fun t _ => hcol t) (mem_univ j)
    rcases (hcol j).eq_or_lt with he | hp
    · have hz0 : ∀ i, A i j ^ 2 = 0 := fun i =>
        (sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (A i j))).mp he.symm i (mem_univ i)
      simp [hz0, ← he]
    have hq : ∑ i, A i j ^ 4 ≤ H (k:K) * col A j ^ 2 :=
      quartic (fun i => A i j) hk (hz j)
    have e : (∑ i, (A i j ^ 2 - row A i * col A j)^2) =
        (∑ i, A i j ^ 4) - 2 * col A j * (∑ i, row A i * A i j ^ 2) +
        col A j ^ 2 * R := by
      dsimp [R]
      rw [mul_sum,mul_sum,← sum_sub_distrib,← sum_add_distrib]
      exact sum_congr rfl fun i _ => by ring
    apply le_of_mul_le_mul_left _ hp
    exact le_trans (mul_le_of_le_one_left
      (sum_nonneg (s:=univ) fun i _ => sq_nonneg (A i j ^ 2 - row A i * col A j)) hc1)
      (by linarith only [e,hq])
  have hR : ∑ j, ∑ i, row A i * A i j ^ 2 = R := by
    rw [sum_comm]
    exact sum_congr rfl fun i _ => by rw [← mul_sum]; exact (sq (row A i)).symm
  have h := sum_le_sum (s:=univ) fun j _ => per j
  rw [sum_sub_distrib, ← mul_sum, hR, ← sum_mul, col_sum A h1, one_mul] at h
  rw [sum_comm]
  change _ ≤ H (k:K) - R
  linarith only [h]

end Cubic
