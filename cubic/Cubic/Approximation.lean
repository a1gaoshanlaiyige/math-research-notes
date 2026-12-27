/-
Control the squared length and distance of the product constructed from
the row and column masses. All bounds here concern the positive maximum.
-/
import Cubic.Mixed
open Finset
namespace Cubic
variable {n k m : ℕ}
noncomputable section

def contrast (r : Fin n → ℝ) (i : Fin n) := (r i - 1/(n:ℝ)) / amplitude n
def candidate (A : Fin k → Fin m → ℝ) (i : Fin k) (j : Fin m) :=
  contrast (row A) i * contrast (col A) j

theorem contrast_properties (hn : 3 ≤ n) (r : Fin n → ℝ) (hs : ∑ i, r i = 1)
    (hr : ∑ i, r i ^ 2 ≤ H (n:ℝ)) :
    (∑ i, contrast r i) = 0 ∧ (∑ i, contrast r i ^ 2) ≤ 1 ∧
      skew2 (n:ℝ) * (1 - (∑ i, contrast r i ^ 2)) = H (n:ℝ) - ∑ i, r i ^ 2 := by
  have hn' : (3:ℝ) ≤ n := by exact_mod_cast hn
  have hn0 : (0:ℝ) < n := by linarith
  have hp : 0 < amplitude n := amp_pos hn
  have hd (f : Fin n → ℝ) (d : ℝ) : (∑ i, f i / d) = (∑ i, f i)/d := by
    simp only [div_eq_mul_inv,sum_mul]
  constructor
  · simp only [contrast,hd,sum_sub_distrib,hs,sum_const,card_univ,
      Fintype.card_fin,nsmul_eq_mul]
    field_simp
    ring
  have hv : (∑ i, (r i - 1/(n:ℝ))^2) = (∑ i, r i ^ 2) - 1/(n:ℝ) := by
    have he (x : ℝ) : (x - 1/(n:ℝ))^2 = x^2 - (2/(n:ℝ))*x + (1/(n:ℝ))^2 := by ring
    simp only [he,sum_sub_distrib,sum_add_distrib,← mul_sum,hs,sum_const,card_univ,
      Fintype.card_fin,nsmul_eq_mul]
    field_simp
    ring
  have hg := amp_sq hn
  rw [skew2_eq _ (by linarith)] at hg
  have he : skew2 (n:ℝ) * (1 - (∑ i, contrast r i ^ 2)) = H (n:ℝ) - ∑ i, r i ^ 2 := by
    simp only [contrast,div_pow,hd,hv]
    rw [← amp_sq hn,mul_sub,mul_one,mul_div_cancel₀ _ (pow_ne_zero 2 hp.ne')]
    linarith
  refine ⟨?_,he⟩
  apply sub_nonneg.mp
  apply nonneg_of_mul_nonneg_right _ (show 0 < skew2 (n:ℝ) by
    rw [← amp_sq hn]; positivity)
  rw [he]
  exact sub_nonneg.mpr hr

theorem margin_loss (A : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (a : ℝ) (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    let val := ∑ i, contrast (row A) i ^ 2
    gap (k:ℝ) m * (a^2 * (1 - val)) ≤ H (k:ℝ) * skew2 (m:ℝ) * (2*a*(a-cube A)) := by
  have hk := (dimensions h).1
  have hm := (dimensions h).2.1
  have hk2 : 2 ≤ k := by omega
  have hm2 : 2 ≤ m := by omega
  have hp := H_pos (k:ℝ) (by exact_mod_cast hk2)
  have ht := deficit A hk2 hm2 hA.1 hA.2.1 hA.2.2
  rw [← he] at ht
  obtain ⟨_,_,hv⟩ := contrast_properties hk _ hA.2.2 (row_margins A hk2 hA.2.1 hA.2.2)
  have hu : gap (k:ℝ) m * (H (k:ℝ) - (∑ i, row A i ^ 2)) ≤
      H (k:ℝ)*(2*a*(a-cube A)) := by
    have heq : H (k:ℝ) * (1-(∑ i, row A i ^ 2)/H (k:ℝ)) =
        H (k:ℝ) - (∑ i, row A i ^ 2) := by field_simp
    rw [← heq, mul_left_comm]
    apply mul_le_mul_of_nonneg_left _ hp.le
    linarith only [ht,sq_nonneg (a-cube A)]
  have hs : 0 ≤ skew2 (m:ℝ) := by rw [← amp_sq hm]; exact sq_nonneg _
  dsimp only
  rw [he,mul_comm (skew2 (k:ℝ)),mul_assoc (skew2 (m:ℝ)),hv]
  linarith only [mul_le_mul_of_nonneg_left hu hs]

theorem basic_facts (A : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (a : ℝ) (ha : 0 < a)
    (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    0 ≤ a-cube A ∧ centered (candidate A) ∧ mass (candidate A) ≤ 1 ∧
    ∃ p : Fin k, ∃ q : Fin m, a * distSq (candidate A)
      (fun i j => spike p i * spike q j) ≤ 2*(a-cube (candidate A)) := by
  obtain ⟨hk,hm,_⟩ := dimensions h
  have hk2 : 2 ≤ k := by omega
  have hm2 : 2 ≤ m := by omega
  have hc := col_sum A hA.2.2
  obtain ⟨hu,hu1,_⟩ := contrast_properties hk _ hA.2.2 (row_margins A hk2 hA.2.1 hA.2.2)
  obtain ⟨hv,hv1,_⟩ := contrast_properties hm (col A) hc
    (row_margins (fun j i => A i j) hm2 hA.1 hc)
  have ha' : a = amplitude k * amplitude m := by
    have hp := mul_pos (amp_pos hk) (amp_pos hm)
    have hs : (amplitude k * amplitude m)^2 = a^2 := by
      rw [mul_pow,amp_sq hk,amp_sq hm,he]
    have heq := sq_eq_sq_iff_eq_or_eq_neg.mp hs
    rcases heq with heq|heq <;> linarith
  refine ⟨?_,⟨?_,?_⟩,?_,?_⟩
  · have hs := upper_regular A h hA.1 hA.2.1 hA.2.2
    rw [← he] at hs
    exact sub_nonneg.mpr (le_trans (le_abs_self _) ((sq_le_sq.mp hs).trans_eq (abs_of_pos ha)))
  · intro i
    simp only [candidate,← mul_sum,hv,mul_zero]
  · intro j
    simp only [candidate,← sum_mul,hu,zero_mul]
  · unfold candidate
    rw [prod_mass]
    simpa only [one_mul] using mul_le_mul hu1 hv1 (sum_nonneg fun _ _ => sq_nonneg _) zero_le_one
  · rw [ha']
    exact rounding hk hm _ _ hu hv hu1 hv1

theorem norm_loss (A : Fin k → Fin m → ℝ) (h : regular k m) (ho : k ≤ m)
    (hA : fitted A) (a : ℝ) (ha : 0 < a)
    (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    a^2 * (1 - mass (candidate A)) ≤ 81*a*(a-cube A) := by
  obtain ⟨hk,hm,hflip⟩ := dimensions h
  have hk2 : 2 ≤ k := by omega
  have hm2 : 2 ≤ m := by omega
  have hc := col_sum A hA.2.2
  have hu := (contrast_properties hk _ hA.2.2 (row_margins A hk2 hA.2.1 hA.2.2)).2.1
  have hv := (contrast_properties hm (col A) hc
    (row_margins (fun j i => A i j) hm2 hA.1 hc)).2.1
  have he' := he.trans (mul_comm _ _)
  have hf : fitted (fun j i => A i j) := ⟨hA.2.1,hA.1,hc⟩
  have hR := margin_loss A h hA a he
  have hC := margin_loss _ hflip hf a he'
  have hg : gap (m:ℝ) k = gap (k:ℝ) m := by unfold gap; ring
  have ht : cube (fun j i => A i j) = cube A := sum_comm
  have hcol : row (fun j i => A i j) = col A := rfl
  dsimp only at hR hC
  rw [hg,ht,hcol] at hC
  have hd := (basic_facts A h hA a ha he).1
  have hh : 0 < gap (k:ℝ) m := gap_pos h
  have hcross := mul_nonneg (mul_pos hh (pow_pos ha 2)).le
    (mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv))
  have hi := mul_le_mul_of_nonneg_right (constants h ho).2.2
    (mul_nonneg (show 0 ≤ 2*a by positivity) hd)
  apply le_of_mul_le_mul_left _ hh
  unfold candidate
  rw [prod_mass]
  linarith only [hR,hC,hi,hcross]

theorem distance_bound (A : Fin k → Fin m → ℝ) (h : regular k m) (ho : k ≤ m)
    (hA : fitted A) (a : ℝ) (ha : 0 < a)
    (he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    a^2*distSq (candidate A) A ≤ 122*a*(a-cube A) := by
  obtain ⟨hk,hm,_⟩ := dimensions h
  have ha' : a = amplitude k * amplitude m := by
    have hp := mul_pos (amp_pos hk) (amp_pos hm)
    have hs : (amplitude k * amplitude m)^2 = a^2 := by
      rw [mul_pow,amp_sq hk,amp_sq hm,he]
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp hs with h|h <;> linarith
  have hv (i : Fin k) (j : Fin m) : (a * A i j - surrogate A i j)^2 =
      a^2 * (candidate A i j - A i j)^2 := by
    have h1 : 0 < amplitude k := amp_pos hk
    have h2 : 0 < amplitude m := amp_pos hm
    have e : surrogate A i j = a * candidate A i j := by
      unfold surrogate candidate contrast
      rw [ha']
      field_simp
    rw [e]
    ring
  have ht := stability A h hA.1 hA.2.1 hA.2.2 a he
  simp only [hv,← mul_sum] at ht
  have hg : 0 < gap (k:ℝ) m := gap_pos h
  have hrat := (div_le_iff₀ hg).mpr (constants h ho).2.1
  have hd := (basic_facts A h hA a ha he).1
  refine ht.trans ?_
  linarith only [mul_le_mul_of_nonneg_right hrat (mul_nonneg ha.le hd)]

end
end Cubic
