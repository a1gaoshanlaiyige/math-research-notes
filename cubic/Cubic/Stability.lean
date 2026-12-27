/-
An explicit outer product, with an error controlled by the cubic deficit.
-/
import Cubic.Regular
import Cubic.Variance
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

def surrogate (A : Fin k → Fin m → K) (i : Fin k) (j : Fin m) :=
  (row A i - 1 / (k:K)) * (col A j - 1 / (m:K))

theorem residual (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) (a : K)
    (ha : a^2 = skew2 (k:K) * skew2 (m:K)) :
    (∑ i, ∑ j, (a * A i j - center A i j)^2) +
    gap (k:K) m * (1 - (∑ i, row A i ^ 2) / H (k:K)) ≤
    2 * a * (a - cube A) := by
  have hf := fourth_bounds A hk hm hr hc
  have hu := eliminate (k:K) (m:K) _ _ _ _ (by exact_mod_cast hk) (by exact_mod_cast hm)
    (projection A hk hm h1).le hf.1 hf.2
  have hd := dot_center A A
  have h3 (x : K) : x^2 * x = x^3 := by ring
  simp only [h3, hr, hc, mul_zero, sum_const_zero, sub_zero, add_zero] at hd
  have expand (x y : K) :
      (a*x-y)^2 = a^2*x^2 - 2*a*(y*x) + y^2 := by ring
  unfold row at h1
  simp only [expand, sum_add_distrib, sum_sub_distrib, ← mul_sum, hd, h1]
  unfold cube
  linarith only [hu,ha]

theorem weighted (u v g b : K) (hg : 0 < g) (hb : 0 < b) :
    (u+v)^2 ≤ (1 + b / g) * (u^2 + g / b * v^2) := by
  field_simp
  linarith only [sq_nonneg (b*u-g*v)]

theorem stability (A : Fin k → Fin m → K) (h : regular k m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) (a : K)
    (ha : a^2 = skew2 (k:K) * skew2 (m:K)) :
    (∑ i, ∑ j, (a * A i j - surrogate A i j)^2) ≤
    (1 + H (k:K) / gap (k:K) m) * (2 * a * (a - cube A)) := by
  have hk : 2 ≤ k := by unfold regular at h; omega
  have hm : 2 ≤ m := by unfold regular at h; omega
  have hg : 0 < gap (k:K) m := gap_pos h
  have hb := H_pos (k:K) (by exact_mod_cast hk)
  have hterm (i : Fin k) (j : Fin m) :
      (a * A i j - surrogate A i j)^2 ≤
      (1 + H (k:K) / gap (k:K) m) *
        ((a * A i j - center A i j)^2 +
          gap (k:K) m / H (k:K) * (A i j ^ 2 - row A i * col A j)^2) := by
    convert weighted (a * A i j - center A i j) (A i j ^ 2 - row A i * col A j)
      _ _ hg hb using 1
    unfold center surrogate
    rw [div_eq_mul_inv (1:K) ((k:K)*m), mul_inv]
    ring
  have hsum := sum_le_sum (s:=univ) fun i _ => sum_le_sum (s:=univ) fun j _ => hterm i j
  simp only [← mul_sum, sum_add_distrib] at hsum
  refine hsum.trans (mul_le_mul_of_nonneg_left ?_ (add_nonneg zero_le_one (div_nonneg hb.le hg.le)))
  refine le_trans (add_le_add le_rfl (mul_le_mul_of_nonneg_left
    (variance A hk hc h1) (div_nonneg hg.le hb.le))) ?_
  have he : gap (k:K) m / H (k:K) * (H (k:K) - (∑ i, row A i ^ 2)) =
      gap (k:K) m * (1 - (∑ i, row A i ^ 2) / H (k:K)) := by
    field_simp
  rw [he]
  exact residual A hk hm hr hc h1 a ha

theorem factor_at_equality (A : Fin k → Fin m → K) (h : regular k m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1)
    (he : cube A ^ 2 = skew2 (k:K) * skew2 (m:K)) (i : Fin k) (j : Fin m) :
    cube A * A i j = (row A i - 1 / (k:K)) * (col A j - 1 / (m:K)) := by
  have hs := stability A h hr hc h1 (cube A) he
  rw [sub_self, mul_zero, mul_zero] at hs
  have hn (l : Fin k) : 0 ≤ ∑ t, (cube A * A l t - surrogate A l t)^2 :=
    sum_nonneg fun _ _ => sq_nonneg _
  have hi := (sum_eq_zero_iff_of_nonneg fun l _ => hn l).mp
    (hs.antisymm (sum_nonneg fun l _ => hn l)) i (mem_univ _)
  have hj := (sum_eq_zero_iff_of_nonneg fun t _ =>
    sq_nonneg (cube A * A i t - surrogate A i t)).mp hi j (mem_univ _)
  exact sub_eq_zero.mp (sq_eq_zero_iff.mp hj)
end Cubic
