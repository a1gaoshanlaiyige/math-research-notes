/-
Real coordinates for the three-row exceptional cases.  The pair (x,y)
represents (sqrt(3)*x + I*y) before normalization. No square roots or
complex arithmetic are needed for the inequalities.
-/
import Cubic.Regular
import Mathlib.Algebra.BigOperators.Fin
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {m : ℕ}

def energy (x y : K) : K := 3*x^2 + y^2
def form (x y u v a b : K) : K := 3*x*u*a - x*v*b - y*u*b - y*v*a
def third (x y : K) : K := 3*x^3 - 3*x*y^2

theorem amgm_three {a b c : K} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    27 * a * b * c ≤ (a+b+c)^3 := by
  have h : 0 ≤ (a+b-2*c)^2 * (4*(a+b)+c) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  linarith only [h, mul_nonneg (sq_nonneg (a-b)) hc]

theorem product_bound (x y u v a b : K)
    (h : energy x y + energy u v + energy a b = 2) :
    (3 * form x y u v a b / 4)^2 ≤ 1 / 18 := by
  have pos (r s : K) : 0 ≤ energy r s := by unfold energy; positivity
  have hm := amgm_three (pos x y) (pos u v) (pos a b)
  rw [h] at hm
  have eq : 3 * form x y u v a b ^ 2 + (3*x*u*b+3*x*v*a+3*y*u*a-y*v*b)^2 =
      energy x y * energy u v * energy a b := by
    unfold energy form
    ring
  linarith only [eq,hm,sq_nonneg (3*x*u*b+3*x*v*a+3*y*u*a-y*v*b)]

theorem plane_coordinates (A : Fin 3 → Fin m → K) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    (∑ j, energy (A 0 j) (A 1 j - A 2 j)) = 2 ∧
    cube A = (∑ j, third (A 0 j) (A 1 j - A 2 j)) / 4 := by
  have hz (j : Fin m) : A 0 j = -(A 1 j + A 2 j) := by
    have h := hc j
    simp only [Fin.sum_univ_three, add_assoc] at h
    exact eq_neg_of_add_eq_zero_left h
  constructor
  · calc
      _ = ∑ j, 2 * col A j := by
        apply sum_congr rfl
        intro j _
        simp only [col, energy, Fin.sum_univ_three, hz]
        ring
      _ = 2 := by rw [← mul_sum,col_sum A h1,mul_one]
  · unfold cube
    rw [sum_comm, eq_div_iff (by norm_num : (4:K) ≠ 0), sum_mul]
    apply sum_congr rfl
    intro j _
    simp only [third, Fin.sum_univ_three, hz]
    ring

theorem plane_three (x y : Fin 3 → K) (hx : ∑ i, x i = 0) (hy : ∑ i, y i = 0)
    (hs : ∑ i, energy (x i) (y i) = 2) :
    ((∑ i, third (x i) (y i))/4)^2 ≤ 1 / 18 := by
  simp only [Fin.sum_univ_three, add_assoc] at hx hy hs ⊢
  have h := product_bound (x 0) (y 0) (x 1) (y 1) (x 2) (y 2) (by rw [add_assoc]; exact hs)
  have eq : third (x 0) (y 0) + (third (x 1) (y 1) + third (x 2) (y 2)) =
      3 * form (x 0) (y 0) (x 1) (y 1) (x 2) (y 2) := by
    rw [eq_neg_of_add_eq_zero_left hx, eq_neg_of_add_eq_zero_left hy]
    unfold third form
    ring
  rw [eq]
  exact h

theorem plane_four (x y : Fin 4 → K) (hx : ∑ i, x i = 0) (hy : ∑ i, y i = 0)
    (hs : ∑ i, energy (x i) (y i) = 2) :
    ((∑ i, third (x i) (y i))/4)^2 ≤ 1 / 18 := by
  simp only [Fin.sum_univ_four, add_assoc] at hx hy hs ⊢
  have h : energy (x 0+x 1) (y 0+y 1) + energy (x 0+x 2) (y 0+y 2) +
      energy (x 0+x 3) (y 0+y 3) = 2 := by
    rw [← hs, eq_neg_of_add_eq_zero_left hx, eq_neg_of_add_eq_zero_left hy]
    unfold energy
    ring
  have eq : third (x 0) (y 0) + (third (x 1) (y 1) +
      (third (x 2) (y 2) + third (x 3) (y 3))) =
      3 * form (x 0+x 1) (y 0+y 1) (x 0+x 2) (y 0+y 2) (x 0+x 3) (y 0+y 3) := by
    rw [eq_neg_of_add_eq_zero_left hx, eq_neg_of_add_eq_zero_left hy]
    unfold third form
    ring
  rw [eq]
  exact product_bound _ _ _ _ _ _ h

theorem small (A : Fin 3 → Fin m → K) (hm : m = 3 ∨ m = 4)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    cube A ^ 2 ≤ 1 / 18 := by
  obtain ⟨hs,he⟩ := plane_coordinates A hc h1
  have hy : ∑ j, (A 1 j - A 2 j) = 0 := by rw [sum_sub_distrib,hr,hr,sub_self]
  rw [he]
  rcases hm with rfl | rfl
  · exact plane_three (A 0) (fun j => A 1 j - A 2 j) (hr _) hy hs
  · exact plane_four (A 0) (fun j => A 1 j - A 2 j) (hr _) hy hs
end Cubic
