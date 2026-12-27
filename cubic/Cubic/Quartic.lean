/-
A fourth-moment bound obtained by applying Cauchy to all but two entries.
The arguments work over every linearly ordered field.
-/
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {n : ℕ}

def H (d : K) : K := (d^2 - 3*d + 3) / (d*(d-1))

theorem pair_gap (x : Fin n → K) (hz : ∑ i, x i = 0)
    (i j : Fin n) :
    0 ≤ (x i - x j)^2 * (((n:K)-2)*((∑ l, x l ^ 2)-x i^2-x j^2) - (x i + x j)^2) := by
  by_cases h : j = i
  · simp [h]
  have hi : i ∈ (univ : Finset (Fin n)) := mem_univ _
  have hj : j ∈ univ.erase i := mem_erase.mpr ⟨h, mem_univ _⟩
  have c := sum_mul_sq_le_sq_mul_sq ((univ.erase i).erase j) (fun _ => (1:K)) x
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one,
    card_univ, Fintype.card_fin,
    sum_erase_eq_sub hj, sum_erase_eq_sub hi, hz] at c
  exact mul_nonneg (sq_nonneg _) (by linarith)

set_option maxHeartbeats 600000 in
theorem quartic (x : Fin n → K) (hn : 2 ≤ n) (hz : ∑ i, x i = 0) :
    ∑ i, x i ^ 4 ≤ H (n:K) * (∑ i, x i ^ 2)^2 := by
  have hh : (2:K) ≤ (n:K) := by exact_mod_cast hn
  have pos : 0 < (n:K)*((n:K)-1) := mul_pos (by linarith) (by linarith)
  let S := ∑ i, x i ^ 2
  let d : K := n
  have gap (i j : Fin n) : 0 ≤
      (d-2)*S*(x i^2+x j^2-2*(x i*x j)) -
      (d-1)*(x i^4+x j^4) + 2*(d-2)*(x i^3*x j+x i*x j^3) -
      2*(d-3)*(x i^2*x j^2) := by
    convert pair_gap x hz i j using 1
    dsimp [d,S]
    ring
  have total := sum_nonneg (s := univ) (fun i _ =>
    sum_nonneg (s := univ) (fun j _ => gap i j))
  simp only [sum_add_distrib, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul, ← mul_sum, ← sum_mul, hz, zero_mul, mul_zero] at total
  unfold H
  rw [div_mul_eq_mul_div, le_div_iff₀ pos]
  dsimp [d,S] at total
  linarith
end Cubic
