/-
Subtract the row and column means of the entrywise squares. Keeping the
two correction terms separate avoids an expansion with four summation indices.
-/
import Cubic.Margins
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

def center (A : Fin k → Fin m → K) (i : Fin k) (j : Fin m) : K :=
  A i j ^ 2 - row A i / (m:K) - col A j / (k:K) + 1 / ((k:K)*m)

omit [LinearOrder K] [IsStrictOrderedRing K] in
private theorem total_div {n : ℕ} (f : Fin n → K) (x : K) :
    (∑ i, f i / x) = (∑ i, f i) / x := by
  simp only [div_eq_mul_inv, sum_mul]

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem col_sum (A : Fin k → Fin m → K) (h1 : ∑ i, row A i = 1) :
    ∑ j, col A j = 1 := by
  unfold col
  rw [sum_comm]
  exact h1

theorem center_rows (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (h1 : ∑ i, row A i = 1) (i : Fin k) :
    ∑ j, center A i j = 0 := by
  have hk' : (k:K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hm' : (m:K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  simp only [center, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    card_univ, Fintype.card_fin, total_div, col_sum A h1]
  change row A i - _ - _ + _ = 0
  field_simp
  ring

theorem center_cols (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (h1 : ∑ i, row A i = 1) (j : Fin m) :
    ∑ i, center A i j = 0 := by
  have hk' : (k:K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hm' : (m:K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  simp only [center, sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul,
    card_univ, Fintype.card_fin, total_div, h1]
  change col A j - _ - _ + _ = 0
  field_simp
  ring

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem dot_center (A X : Fin k → Fin m → K) :
    (∑ i, ∑ j, center A i j * X i j) =
    (∑ i, ∑ j, A i j ^ 2 * X i j) -
      (∑ i, row A i / (m:K) * ∑ j, X i j) -
      (∑ j, col A j / (k:K) * ∑ i, X i j) +
      1 / ((k:K)*m) * ∑ i, ∑ j, X i j := by
  simp only [center, add_mul, sub_mul, sum_add_distrib, sum_sub_distrib,
    ← mul_sum]
  rw [sum_comm (f := fun i j => col A j / (k:K) * X i j)]
  simp only [← mul_sum]

theorem projection (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (h1 : ∑ i, row A i = 1) :
    ∑ i, ∑ j, center A i j ^ 2 = fourth A -
    (∑ i, row A i ^ 2) / (m:K) - (∑ j, col A j ^ 2) / (k:K) +
      1 / ((k:K)*m) := by
  have hu := dot_center A (fun i j => A i j ^ 2)
  change (∑ i, ∑ j, center A i j * A i j ^ 2) =
    (∑ i, ∑ j, A i j ^ 2 * A i j ^ 2) -
      (∑ i, row A i / (m:K) * row A i) -
      (∑ j, col A j / (k:K) * col A j) +
      1 / ((k:K)*m) * ∑ i, row A i at hu
  have hsq (x : K) : x^2 * x^2 = x^4 := by ring
  have hdiv (x d : K) : x / d * x = x^2 / d := by ring
  simp only [hsq, hdiv, total_div, h1, one_pow] at hu
  have hz := dot_center A (center A)
  simp only [center_rows A hk hm h1, center_cols A hk hm h1, mul_zero, sum_const_zero,
    sub_zero, add_zero] at hz
  simp_rw [sq (center A _ _), hz, mul_comm (A _ _ ^ 2) (center A _ _)]
  exact hu

theorem center_bound (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    cube A ^ 2 ≤ fourth A - (∑ i, row A i ^ 2) / (m:K) -
      (∑ j, col A j ^ 2) / (k:K) + 1 / ((k:K)*m) := by
  have hd := dot_center A A
  have h3 (x : K) : x^2 * x = x^3 := by ring
  simp only [h3, hr, hc, mul_zero, sum_const_zero, sub_zero, add_zero] at hd
  have hp : 0 ≤ ∑ i, ∑ j, (center A i j ^ 2 -
      2 * cube A * (center A i j * A i j) + cube A ^ 2 * A i j ^ 2) := by
    apply sum_nonneg
    intro i _
    apply sum_nonneg
    intro j _
    convert sq_nonneg (center A i j - cube A * A i j) using 1
    ring
  simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum, hd,
    projection A hk hm h1] at hp
  unfold row at h1
  rw [h1] at hp
  unfold cube at *
  linarith only [hp]
end Cubic
