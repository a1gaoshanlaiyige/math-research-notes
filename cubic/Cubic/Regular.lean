/-
The two margin deficits in the usual range of dimensions.
-/
import Cubic.Center
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

def regular (k m : ℕ) : Prop :=
  (4 ≤ k ∧ 4 ≤ m) ∨ (k = 3 ∧ 5 ≤ m) ∨ (5 ≤ k ∧ m = 3)

def gap (x y : K) : K := H x * H y - H x / y - H y / x
def skew2 (x : K) : K := (x-2)^2 / (x * (x-1))

private theorem scale (x : K) (hx : 2 ≤ x) :
    x * H x - 1 = (x-2)^2 / (x-1) := by
  have : x ≠ 0 := by linarith
  have : x - 1 ≠ 0 := by linarith
  unfold H
  field_simp
  ring

theorem skew2_eq (x : K) (hx : 2 ≤ x) : skew2 x = H x - 1 / x := by
  have : x ≠ 0 := by linarith
  have : x - 1 ≠ 0 := by linarith
  unfold H skew2
  field_simp
  ring

theorem H_scale (x : K) (hx : 2 ≤ x) : 1 ≤ x * H x := by
  have h := div_nonneg (sq_nonneg (x-2)) (show 0 ≤ x-1 by linarith)
  linarith [scale x hx]

theorem H_pos (x : K) (hx : 2 ≤ x) : 0 < H x := by
  by_contra! hn
  have := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ x by linarith) hn
  linarith [H_scale x hx]

private theorem four (x : K) (hx : 4 ≤ x) : 4/3 ≤ x * H x - 1 := by
  rw [scale x (by linarith), le_div_iff₀ (by linarith : 0 < x-1)]
  linarith [mul_nonneg (show 0 ≤ x-4 by linarith) (show 0 ≤ 3*x-4 by linarith)]

private theorem five (x : K) (hx : 5 ≤ x) : 9/4 ≤ x * H x - 1 := by
  rw [scale x (by linarith), le_div_iff₀ (by linarith : 0 < x-1)]
  linarith [mul_nonneg (show 0 ≤ x-5 by linarith) (show 0 ≤ 4*x-5 by linarith)]

theorem gap_pos (h : regular k m) : 0 < gap (k:K) (m:K) := by
  unfold regular at h
  have hk : 2 ≤ (k:K) := by exact_mod_cast (show 2 ≤ k by omega)
  have hm : 2 ≤ (m:K) := by exact_mod_cast (show 2 ≤ m by omega)
  have hk0 : 0 < (k:K) := by linarith
  have hm0 : 0 < (m:K) := by linarith
  have he : (k:K) * m * gap (k:K) m =
      ((k:K) * H (k:K) - 1) * ((m:K) * H (m:K) - 1) - 1 := by
    unfold gap
    field_simp
    ring
  apply pos_of_mul_pos_right _ (mul_pos hk0 hm0).le
  rw [he]
  rcases h with ⟨hk4, hm4⟩ | ⟨rfl, hm5⟩ | ⟨hk5, rfl⟩
  · have h4 := four (k:K) (by exact_mod_cast hk4)
    have h4' := four (m:K) (by exact_mod_cast hm4)
    linarith [mul_le_mul h4 h4' (by norm_num) (by linarith)]
  · have h5 := five (m:K) (by exact_mod_cast hm5)
    have ht : (↑(3:ℕ):K) * H 3 - 1 = 1/2 := by norm_num [H]
    norm_num only [Nat.cast_ofNat] at ht ⊢
    rw [ht]
    linarith
  · have h5 := five (k:K) (by exact_mod_cast hk5)
    have ht : (↑(3:ℕ):K) * H 3 - 1 = 1/2 := by norm_num [H]
    norm_num only [Nat.cast_ofNat] at ht ⊢
    rw [ht]
    linarith

theorem eliminate (x y R C U z : K) (hx : 2 ≤ x) (hy : 2 ≤ y)
    (h0 : z ≤ U - R / y - C / x + 1 / (x*y))
    (hR : U ≤ H y * R) (hC : U ≤ H x * C) :
    z + gap x y * (1 - R / H x) ≤ skew2 x * skew2 y := by
  have hx0 : 0 < x := by linarith
  have hy0 : 0 < y := by linarith
  have hp := H_pos x hx
  have hk := H_scale x hx
  have h2 := mul_le_mul_of_nonneg_left hR (show 0 ≤ 1 - 1/(x*H x) by
    apply sub_nonneg.mpr
    rw [div_le_iff₀ (by positivity : 0 < x * H x)]
    simpa only [one_mul] using hk)
  have h3 := div_le_div_of_nonneg_right hC (mul_pos hx0 hp).le
  have eq : U - R / y - C / x + 1 / (x*y) + gap x y * (1 - R / H x)
      + (1 - 1 / (x*H x)) * (H y * R - U)
      + (H x * C - U) / (x * H x) = skew2 x * skew2 y := by
    rw [skew2_eq x hx, skew2_eq y hy]
    unfold gap
    field_simp
    ring
  rw [← eq, sub_div, mul_sub]
  linarith only [h0,h2,h3]

theorem deficit (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    cube A ^ 2 + gap (k:K) m * (1 - (∑ i, row A i ^ 2) / H (k:K)) ≤
      skew2 (k:K) * skew2 (m:K) := by
  have hf := fourth_bounds A hk hm hr hc
  exact eliminate (k:K) (m:K) _ _ _ _ (by exact_mod_cast hk) (by exact_mod_cast hm)
    (center_bound A hk hm hr hc h1) hf.1 hf.2

theorem upper_regular (A : Fin k → Fin m → K) (h : regular k m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    cube A ^ 2 ≤ skew2 (k:K) * skew2 (m:K) := by
  have hk : 2 ≤ k := by unfold regular at h; omega
  have hm : 2 ≤ m := by unfold regular at h; omega
  have hn := row_margins A hk hc h1
  have ht := H_pos (k:K) (by exact_mod_cast hk)
  have hq : 0 ≤ 1 - (∑ i, row A i ^ 2) / H (k:K) := by
    rw [sub_nonneg, div_le_iff₀ ht, one_mul]
    exact hn
  exact le_trans (le_add_of_nonneg_right (mul_nonneg (gap_pos h).le hq))
    (deficit A hk hm hr hc h1)
end Cubic
