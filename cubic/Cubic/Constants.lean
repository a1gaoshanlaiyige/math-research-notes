/-
Dimension-free constants for the range with isolated maximizing matrices.
-/
import Cubic.Rigidity
namespace Cubic
variable {n k m : ℕ}

theorem dimensions (h : regular k m) :
    3 ≤ k ∧ 3 ≤ m ∧ regular m k := by
  unfold regular at *
  omega

private theorem from_four (x : ℝ) (hx : 4 ≤ x) :
    1/3 ≤ skew2 x ∧ H x ≤ 7/4 * skew2 x := by
  have h1 := mul_nonneg (sub_nonneg.mpr hx) (show 0 ≤ 2*x-3 by linarith)
  have h2 := mul_nonneg (sub_nonneg.mpr hx) (show 0 ≤ 3*x-4 by linarith)
  have : 0 < x := by linarith
  have : 0 < x-1 := by linarith
  unfold H skew2
  constructor <;> field_simp <;> linarith

private theorem from_five (x : ℝ) (hx : 5 ≤ x) :
    9/20 ≤ skew2 x ∧ H x ≤ 3/2 * skew2 x := by
  have h1 := mul_nonneg (sub_nonneg.mpr hx) (show 0 ≤ 11*x-16 by linarith)
  have h2 := mul_nonneg (sub_nonneg.mpr hx) (show 0 ≤ x-1 by linarith)
  have : 0 < x := by linarith
  have : 0 < x-1 := by linarith
  unfold H skew2
  constructor <;> field_simp <;> linarith

theorem constants (h : regular k m) (ho : k ≤ m) :
    let x : ℝ := k
    let y : ℝ := m
    skew2 x * skew2 y ≤ 9 * gap x y ∧ H x ≤ 60 * gap x y ∧
    H x * skew2 y + H y * skew2 x ≤ 81/2 * gap x y := by
  dsimp only
  have hk : (3:ℝ) ≤ k := by exact_mod_cast (dimensions h).1
  have hm : (3:ℝ) ≤ m := by exact_mod_cast (dimensions h).2.1
  have hk0 : (0:ℝ) < k := by linarith
  have hm0 : (0:ℝ) < m := by linarith
  have e : gap (k:ℝ) m = skew2 (k:ℝ) * skew2 (m:ℝ) - 1/((k:ℝ)*m) := by
    rw [skew2_eq _ (by linarith),skew2_eq _ (by linarith)]
    unfold gap
    field_simp
    ring
  rw [e]
  unfold regular at h
  by_cases h4 : 4 ≤ k
  · have hx : (4:ℝ) ≤ k := by exact_mod_cast h4
    have hy : (4:ℝ) ≤ m := by exact_mod_cast (h4.trans ho)
    obtain ⟨h1,h2⟩ := from_four k hx
    obtain ⟨h3,h4'⟩ := from_four m hy
    have hu : (1:ℝ) / (k*m:ℝ) ≤ 1/16 := by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      linarith [mul_le_mul hx hy (by norm_num) hk0.le]
    have hx0 : 0 ≤ skew2 (k:ℝ) := by linarith
    have hy0 : 0 ≤ skew2 (m:ℝ) := by linarith
    have ht := mul_le_mul h1 h3 (by norm_num) hx0
    have hr := mul_le_mul_of_nonneg_right h2 hy0
    have hc := mul_le_mul_of_nonneg_right h4' hx0
    have hv := mul_le_mul_of_nonneg_left h3 hx0
    constructor
    · linarith
    constructor <;> linarith
  · have hy : (5:ℝ) ≤ m := by exact_mod_cast (show 5 ≤ m by omega)
    obtain ⟨h1,h2⟩ := from_five m hy
    have hk3 : k = 3 := by omega
    subst k
    have hu : (1:ℝ) / (3*m:ℝ) ≤ 1/15 := by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      linarith
    norm_num only [Nat.cast_ofNat, show H (3:ℝ) = 1/2 by norm_num [H],
      show skew2 (3:ℝ) = 1/6 by norm_num [skew2]]
    constructor
    · linarith
    constructor <;> linarith
end Cubic
