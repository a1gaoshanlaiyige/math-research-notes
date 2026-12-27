/-
A bound on the mixed cubic form and a comparison at a nearly maximizing point.
-/
import Cubic.Rounding
open Finset
namespace Cubic
variable {k m : ℕ}
noncomputable section

def mixed (Y X : Fin k → Fin m → ℝ) := ∑ i, ∑ j, Y i j ^ 2 * X i j
def centered (Y : Fin k → Fin m → ℝ) : Prop :=
  (∀ i, ∑ j, Y i j = 0) ∧ (∀ j, ∑ i, Y i j = 0)

theorem project_dot (Y X : Fin k → Fin m → ℝ) (hx : centered X) :
    (∑ i, ∑ j, center Y i j * X i j) = mixed Y X := by
  have h := dot_center Y X
  simp only [hx.1,hx.2,mul_zero,sum_const_zero,sub_zero,add_zero] at h
  exact h

theorem project_bound (Y : Fin k → Fin m → ℝ) (h : regular k m)
    (hy : fitted Y) :
    mass (center Y) ≤ skew2 (k:ℝ) * skew2 (m:ℝ) := by
  have hk : 2 ≤ k := le_trans (by decide) (dimensions h).1
  have hm : 2 ≤ m := le_trans (by decide) (dimensions h).2.1
  have hf := fourth_bounds Y hk hm hy.1 hy.2.1
  have hu := eliminate (k:ℝ) (m:ℝ) _ _ _ _ (by exact_mod_cast hk) (by exact_mod_cast hm)
    (projection Y hk hm hy.2.2).le hf.1 hf.2
  have hq : 0 ≤ 1 - (∑ i, row Y i ^ 2) / H (k:ℝ) := by
    rw [sub_nonneg, div_le_iff₀ (H_pos (k:ℝ) (by exact_mod_cast hk)), one_mul]
    exact row_margins Y hk hy.2.1 hy.2.2
  exact le_trans (le_add_of_nonneg_right (mul_nonneg (gap_pos h).le hq)) hu

theorem mixed_unit (Y X : Fin k → Fin m → ℝ) (h : regular k m)
    (hy : fitted Y) (hx : centered X) (hx1 : mass X ≤ 1)
    (a : ℝ) (ha : 0 < a) (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    -a ≤ mixed Y X := by
  have hl (i : Fin k) (j : Fin m) :
      0 ≤ center Y i j ^ 2 + (2*a)*(center Y i j * X i j) + a^2*X i j ^ 2 := by
    linarith only [sq_nonneg (center Y i j + a * X i j)]
  have ht := sum_nonneg (s:=univ) fun i _ => sum_nonneg (s:=univ) fun j _ => hl i j
  simp only [sum_add_distrib, ← mul_sum,project_dot Y X hx] at ht
  have hp := project_bound Y h hy
  rw [← he] at hp
  change 0 ≤ mass (center Y) + 2*a*mixed Y X + a^2*mass X at ht
  apply le_of_mul_le_mul_left _ ha
  linarith only [hp,ht,mul_le_mul_of_nonneg_left hx1 (sq_nonneg a)]

theorem mixed_lower (Y X : Fin k → Fin m → ℝ) (h : regular k m)
    (hy : centered Y) (hx : centered X) (hx1 : mass X ≤ 1)
    (a : ℝ) (ha : 0 < a) (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    -a * mass Y ≤ mixed Y X := by
  have hy0 : 0 ≤ mass Y := sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  rcases hy0.eq_or_lt with hz|hp
  · have heq (i : Fin k) (j : Fin m) : Y i j ^ 2 = 0 := by
      have hi := (sum_eq_zero_iff_of_nonneg (s:=univ) fun l _ =>
        sum_nonneg (s:=univ) fun t _ => sq_nonneg (Y l t)).mp hz.symm i (mem_univ i)
      exact (sum_eq_zero_iff_of_nonneg (fun t _ => sq_nonneg (Y i t))).mp hi j (mem_univ j)
    simp [← hz,mixed,heq]
  let b := (Real.sqrt (mass Y))⁻¹
  have hb : b ^ 2 * mass Y = 1 := by
    unfold b
    rw [inv_pow,Real.sq_sqrt hp.le,inv_mul_cancel₀ hp.ne']
  let Z := fun i j => b * Y i j
  have hZ : fitted Z := by
    refine ⟨fun i => ?_,fun j => ?_,?_⟩
    · simp only [Z,← mul_sum,hy.1,mul_zero]
    · simp only [Z,← mul_sum,hy.2,mul_zero]
    · simp only [row,Z,mul_pow,← mul_sum]
      exact hb
  have hz := mixed_unit Z X h hZ hx hx1 a ha he
  have ht : mixed Z X = b^2 * mixed Y X := by
    simp only [mixed,Z,mul_pow,mul_assoc,← mul_sum]
  rw [ht] at hz
  have hm := mul_le_mul_of_nonneg_right hz hp.le
  rwa [mul_right_comm (b^2),hb,one_mul] at hm

theorem residual_norm (A : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (a : ℝ) (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    (∑ i, ∑ j, (a * A i j - center A i j)^2) ≤ 2*a*(a-cube A) := by
  have hk : 2 ≤ k := le_trans (by decide) (dimensions h).1
  have hm : 2 ≤ m := le_trans (by decide) (dimensions h).2.1
  have hq : 0 ≤ 1 - (∑ i, row A i ^ 2) / H (k:ℝ) := by
    rw [sub_nonneg,div_le_iff₀ (H_pos (k:ℝ) (by exact_mod_cast hk)),one_mul]
    exact row_margins A hk hA.2.1 hA.2.2
  exact le_trans (le_add_of_nonneg_right (mul_nonneg (gap_pos h).le hq))
    (residual A hk hm hA.1 hA.2.1 hA.2.2 a he)

private theorem comparison_term (x q z a : ℝ) :
    3*a*(x^2*(q-x)-z*(q-x)) + a*(2*((q-x)^2*x) + (q-x)^2*q) ≤
    a*(q^3-x^3) + (3/2*a^2)*(x^2-q^2) + (27/16*a^2)*(q-x)^2 +
      12*(a*x-z)^2 := by
  linarith only [sq_nonneg (8*(z-a*x)+a*(q-x))]

theorem compare_cubes (A Q : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (hQ : centered Q) (hQ1 : mass Q ≤ 1)
    (a : ℝ) (ha : 0 < a) (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    a*(a-cube Q) ≤ 25*a*(a-cube A) + 3/2*a^2*(1-mass Q) + 75/16*a^2*distSq Q A := by
  let E := fun i j => Q i j - A i j
  have hc : centered A := ⟨hA.1,hA.2.1⟩
  have hm : mass A = 1 := hA.2.2
  have hE : centered E := by
    constructor
    · intro i
      simp only [E,sum_sub_distrib,hQ.1,hc.1,sub_self]
    · intro j
      simp only [E,sum_sub_distrib,hQ.2,hc.2,sub_self]
  have hb := mixed_lower E A h hE hc hm.le a ha he
  have hb' := mixed_lower E Q h hE hQ hQ1 a ha he
  have ht := sum_le_sum (s:=univ) fun i _ => sum_le_sum (s:=univ) fun j _ =>
    comparison_term (A i j) (Q i j) (center A i j) a
  simp only [sum_add_distrib,sum_sub_distrib,← mul_sum] at ht
  change 3*a*(mixed A E - (∑ i, ∑ j, center A i j * E i j)) +
    a*(2*mixed E A + mixed E Q) ≤ a*(cube Q - cube A) +
      3/2*a^2*(mass A-mass Q) + 27/16*a^2*mass E +
      12*(∑ i, ∑ j, (a * A i j - center A i j)^2) at ht
  rw [project_dot A E hE,hm] at ht
  change _ ≤ _ + 75/16*a^2*mass E
  linarith only [ht,residual_norm A h hA a he,
    mul_le_mul_of_nonneg_left hb ha.le,mul_le_mul_of_nonneg_left hb' ha.le]

end
end Cubic
