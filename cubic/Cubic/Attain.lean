/-
Attainment for real matrices.  All dimensions use a pair of centered
one-coordinate vectors except 3 by 3, which uses the centered identity.
-/
import Cubic.Bound
import Mathlib.Data.Real.Sqrt
open Finset
namespace Cubic
variable {n k m : ℕ}
noncomputable section

def spike (p : Fin n) (i : Fin n) : ℝ :=
  ((if i = p then (n:ℝ) else 0) - 1) / Real.sqrt ((n:ℝ)*(n-1:ℝ))

theorem one_special (p : Fin n) (a b : ℝ) :
    (∑ i : Fin n, if i = p then a else b) = a + (n-1:ℝ)*b := by
  have he (i : Fin n) :
      (if i = p then a else b) = (if i = p then a-b else 0) + b := by
    by_cases h : i = p <;> simp [h]
  simp_rw [he]
  simp only [sum_add_distrib,sum_ite_eq',mem_univ,ite_true,sum_const,
    card_univ,Fintype.card_fin,nsmul_eq_mul]
  ring

theorem spike_moment (p : Fin n) (r : ℕ) :
    (∑ i, spike p i ^ r) =
      (((n:ℝ)-1) / Real.sqrt ((n:ℝ)*(n-1:ℝ)))^r +
      (n-1:ℝ)*((-1) / Real.sqrt ((n:ℝ)*(n-1:ℝ)))^r := by
  rw [← one_special p]
  exact sum_congr rfl fun i _ => by by_cases h : i = p <;> simp [h,spike]

theorem spike_sum (p : Fin n) : ∑ i, spike p i = 0 := by
  simpa only [pow_one] using (spike_moment p 1).trans (by ring)

theorem spike_norm (hn : 2 ≤ n) (p : Fin n) : ∑ i, spike p i ^ 2 = 1 := by
  have h : (2:ℝ) ≤ n := by exact_mod_cast hn
  have h0 : 0 < (n:ℝ) := by linarith
  have h1 : 0 < (n-1:ℝ) := by linarith
  rw [spike_moment, div_pow, div_pow, Real.sq_sqrt (mul_pos h0 h1).le]
  field_simp
  ring

theorem spike_cube (hn : 2 ≤ n) (p : Fin n) :
    ∑ i, spike p i ^ 3 = ((n:ℝ)-2) / Real.sqrt ((n:ℝ)*(n-1:ℝ)) := by
  have h : (2:ℝ) ≤ n := by exact_mod_cast hn
  have h0 : 0 < (n:ℝ) := by linarith
  have h1 : 0 < (n-1:ℝ) := by linarith
  have hs := Real.sqrt_pos_of_pos (mul_pos h0 h1)
  rw [spike_moment, div_pow, div_pow, pow_succ (Real.sqrt _) 2,
    Real.sq_sqrt (mul_pos h0 h1).le]
  field_simp
  ring

theorem spike_skew (hn : 2 ≤ n) (p : Fin n) :
    0 ≤ (∑ i, spike p i ^ 3) ∧ (∑ i, spike p i ^ 3)^2 = skew2 (n:ℝ) := by
  have h : (2:ℝ) ≤ n := by exact_mod_cast hn
  rw [spike_cube hn]
  constructor
  · exact div_nonneg (by linarith) (Real.sqrt_nonneg _)
  · rw [div_pow,Real.sq_sqrt (mul_nonneg (by linarith) (by linarith))]
    rfl

def fitted (A : Fin k → Fin m → ℝ) : Prop :=
  (∀ i, ∑ j, A i j = 0) ∧ (∀ j, ∑ i, A i j = 0) ∧ ∑ i, row A i = 1

theorem outer (hk : 2 ≤ k) (hm : 2 ≤ m) (p : Fin k) (q : Fin m) :
    let A := fun i j => spike p i * spike q j
    fitted A ∧ 0 ≤ cube A ∧ cube A ^ 2 = skew2 (k:ℝ) * skew2 (m:ℝ) := by
  dsimp only [fitted]
  have hc : cube (fun i j => spike p i * spike q j) =
      (∑ i, spike p i^3) * ∑ j, spike q j^3 := by
    simp only [cube, mul_pow, ← mul_sum, ← sum_mul]
  rw [hc]
  have h := spike_skew hk p
  have g := spike_skew hm q
  refine ⟨⟨?_,?_,?_⟩,mul_nonneg h.1 g.1,?_⟩
  · intro i
    rw [← mul_sum,spike_sum,mul_zero]
  · intro j
    rw [← sum_mul,spike_sum,zero_mul]
  · simp only [row, mul_pow, ← mul_sum, spike_norm hm, mul_one, spike_norm hk]
  · rw [mul_pow,h.2,g.2]

def equilateral (i j : Fin 3) : ℝ :=
  if i = j then 2 / Real.sqrt 18 else -1 / Real.sqrt 18

theorem three_square : fitted equilateral ∧ 0 ≤ cube equilateral ∧
    cube equilateral ^ 2 = 1/18 := by
  have hm (i : Fin 3) (r : ℕ) : (∑ j, equilateral i j ^ r) =
      (2 / Real.sqrt 18)^r + ((3:ℕ)-1:ℝ)*(-1 / Real.sqrt 18)^r := by
    rw [← one_special i]
    exact sum_congr rfl fun j _ => by by_cases h : j = i <;> simp [equilateral,h,Ne.symm]
  have hs : 0 < Real.sqrt 18 := Real.sqrt_pos_of_pos (by norm_num)
  have he : Real.sqrt 18 ^ 2 = 18 := Real.sq_sqrt (by norm_num)
  have hr (i : Fin 3) : ∑ j, equilateral i j = 0 := by
    have h := hm i 1
    norm_num at h
    rw [h]
    ring
  have ht : cube equilateral = 1 / Real.sqrt 18 := by
    simp only [cube,hm, sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul]
    rw [div_pow,div_pow,pow_succ (Real.sqrt _) 2,he]
    norm_num
    field_simp
    ring
  rw [ht]
  refine ⟨⟨hr,?_,?_⟩,by positivity,by rw [div_pow,he,one_pow]⟩
  · intro j
    convert hr j using 1
    simp only [equilateral,eq_comm]
  · simp only [row,hm,sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,div_pow,he]
    norm_num

theorem sharp (hk : 2 ≤ k) (hm : 2 ≤ m) :
    ∃ A : Fin k → Fin m → ℝ, fitted A ∧ 0 ≤ cube A ∧ cube A ^ 2 = limitSq ℝ k m ∧
    ∀ B : Fin k → Fin m → ℝ, fitted B → |cube B| ≤ cube A := by
  have witness : ∃ A : Fin k → Fin m → ℝ, fitted A ∧ 0 ≤ cube A ∧
      cube A ^ 2 = limitSq ℝ k m := by
    by_cases h : k = 3 ∧ m = 3
    · obtain ⟨rfl,rfl⟩ := h
      exact ⟨equilateral,three_square⟩
    · simp only [limitSq,if_neg h]
      exact ⟨_,outer hk hm ⟨0,by omega⟩ ⟨0,by omega⟩⟩
  obtain ⟨A,hA,hpos,he⟩ := witness
  refine ⟨A,hA,hpos,he,?_⟩
  rintro B ⟨hr,hc,h1⟩
  have hu := upper B hk hm hr hc h1
  rw [← he] at hu
  exact (sq_le_sq.mp hu).trans_eq (abs_of_nonneg hpos)
end
end Cubic
