/-
Rounding a centered outer product to an actual maximizer.
-/
import Cubic.Constants
open Finset
namespace Cubic
variable {n k m : ℕ}
noncomputable section

def moment (u : Fin n → ℝ) := ∑ i, u i ^ 3
def score (u : Fin n → ℝ) (p : Fin n) := ∑ i, u i * spike p i

theorem score_formula (hn : 3 ≤ n) (u : Fin n → ℝ) (hz : ∑ i, u i = 0)
    (p : Fin n) :
    amplitude n * score u p = ((n:ℝ)-2)/((n:ℝ)-1) * u p := by
  have hn3 : (3:ℝ) ≤ n := by exact_mod_cast hn
  have hn0 : (0:ℝ) < n := by linarith
  have hn1 : (0:ℝ) < n-1 := by linarith
  have h (i : Fin n) : u i * spike p i =
      ((if i = p then (n:ℝ) * u i else 0) - u i) / Real.sqrt ((n:ℝ)*(n-1:ℝ)) := by
    unfold spike
    split <;> ring
  unfold amplitude score
  have hd (f : Fin n → ℝ) (a : ℝ) : (∑ i, f i / a) = (∑ i, f i)/a := by
    simp only [div_eq_mul_inv,sum_mul]
  simp only [h, hd, sum_sub_distrib,sum_ite_eq',mem_univ,ite_true,hz,
    sub_zero,div_mul_div_comm,← sq,Real.sq_sqrt (mul_pos hn0 hn1).le]
  field_simp

theorem one_sided (hn : 3 ≤ n) (u : Fin n → ℝ)
    (hz : ∑ i, u i = 0) (hu : ∑ i, u i ^ 2 ≤ 1) :
    ∃ p : Fin n, 0 ≤ score u p ∧ moment u ≤ amplitude n * score u p := by
  obtain ⟨p,_,hp⟩ := exists_max_image univ u
    ⟨(⟨0, by omega⟩ : Fin n),mem_univ _⟩
  let d : ℝ := n
  have hd : 3 ≤ d := by unfold d; exact_mod_cast hn
  have h0 : 0 < d := by linarith
  have h1 : 0 < d-1 := by linarith
  have hm : 0 ≤ u p := by
    have h := sum_le_sum hp
    simp only [hz,sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at h
    exact nonneg_of_mul_nonneg_right h h0
  refine ⟨p,nonneg_of_mul_nonneg_right ?_ (amp_pos hn),?_⟩
  · rw [score_formula hn u hz]
    exact mul_nonneg (div_nonneg (by change 0 ≤ d-2; linarith) h1.le) hm
  rw [score_formula hn u hz]
  let S := ∑ i, u i ^ 2
  have hsq : d * u p ^ 2 ≤ (d-1) * S := by
    have hi : p ∈ (univ : Finset (Fin n)) := mem_univ _
    have h := sum_mul_sq_le_sq_mul_sq (univ.erase p) (fun _ => (1:ℝ)) u
    simp only [one_mul,one_pow,sum_const,nsmul_eq_mul,mul_one,card_univ,Fintype.card_fin,
      sum_erase_eq_sub hi,hz] at h
    dsimp [d,S]
    linarith
  have hterm (i : Fin n) (_ : i ∈ univ) :
      (d-1)^2*u i^3 ≤ (d-1)*(d-3)*u p * u i^2 +
        ((2*d-3)*u p^2)*u i + u p^3 := by
    linarith only [mul_nonneg (sub_nonneg.mpr (hp i (mem_univ _)))
      (sq_nonneg ((d-1)*u i + u p))]
  have ht := sum_le_sum hterm
  simp only [sum_add_distrib,← mul_sum,hz,mul_zero,add_zero,sum_const,
    card_univ,Fintype.card_fin,nsmul_eq_mul] at ht
  change (d-1)^2 * moment u ≤ (d-1)*(d-3)*u p*S + d*u p^3 at ht
  change moment u ≤ (d-2)/(d-1)*u p
  rw [div_mul_eq_mul_div,le_div_iff₀ h1]
  apply le_of_mul_le_mul_left _ h1
  have hs : (d-1)*(d-2)*u p*S ≤ (d-1)*(d-2)*u p*1 :=
    mul_le_mul_of_nonneg_left hu (mul_nonneg (mul_nonneg h1.le (by linarith)) hm)
  linarith only [ht,hs,mul_le_mul_of_nonneg_right hsq hm]

theorem scores (hk : 3 ≤ k) (hm : 3 ≤ m) (u : Fin k → ℝ) (v : Fin m → ℝ)
    (hu : ∑ i, u i = 0) (hv : ∑ j, v j = 0)
    (hu1 : ∑ i, u i ^ 2 ≤ 1) (hv1 : ∑ j, v j ^ 2 ≤ 1) :
    ∃ p : Fin k, ∃ q : Fin m, moment u * moment v ≤
      amplitude k * amplitude m * (score u p * score v q) := by
  obtain ⟨p,hp,ht⟩ := one_sided hk u hu hu1
  obtain ⟨q,hq,hs⟩ := one_sided hm v hv hv1
  by_cases h : moment u < 0 ∧ moment v < 0
  · obtain ⟨a,ha,hr⟩ := one_sided hk (fun i => -u i) (by simp [hu]) (by simpa)
    obtain ⟨b,hb,hc⟩ := one_sided hm (fun j => -v j) (by simp [hv]) (by simpa)
    have hmneg {d : ℕ} (x : Fin d → ℝ) : moment (fun i => -x i) = -moment x := by
      have f (b : ℝ) : (-b)^3 = -(b^3) := by ring
      simp only [moment,f,sum_neg_distrib]
    have hsneg {d : ℕ} (x : Fin d → ℝ) (t : Fin d) :
        score (fun i => -x i) t = -score x t := by simp [score]
    rw [hmneg,hsneg] at hr hc
    rw [hsneg] at ha
    refine ⟨a,b,?_⟩
    linarith only [mul_le_mul hr hc (neg_nonneg.mpr h.2.le)
      (mul_nonneg (amp_pos hk).le ha)]
  refine ⟨p,q,?_⟩
  have h1 := mul_nonneg (amp_pos hk).le hp
  have h2 := mul_nonneg (amp_pos hm).le hq
  rcases le_total 0 (moment u) with h3 | h3
  · linarith only [mul_le_mul hs ht h3 h2]
  rcases le_total 0 (moment v) with h4 | h4
  · linarith only [mul_le_mul ht hs h4 h1]
  push Not at h
  have : moment u = 0 ∨ moment v = 0 := by
    by_cases ht : moment u < 0
    · exact .inr (h4.antisymm (h ht))
    · exact .inl (h3.antisymm (le_of_not_gt ht))
  rcases this with he|he <;> rw [he] <;> linarith only [mul_nonneg h1 h2]

def mass (A : Fin k → Fin m → ℝ) := ∑ i, ∑ j, A i j ^ 2
def distSq (A B : Fin k → Fin m → ℝ) := ∑ i, ∑ j, (A i j - B i j)^2

theorem prod_mass (u : Fin k → ℝ) (v : Fin m → ℝ) :
    mass (fun i j => u i * v j) = (∑ i, u i ^ 2) * (∑ j, v j ^ 2) := by
  simp only [mass,mul_pow,← mul_sum,← sum_mul]

theorem rounding (hk : 3 ≤ k) (hm : 3 ≤ m) (u : Fin k → ℝ) (v : Fin m → ℝ)
    (hu : ∑ i, u i = 0) (hv : ∑ j, v j = 0)
    (hu1 : ∑ i, u i ^ 2 ≤ 1) (hv1 : ∑ j, v j ^ 2 ≤ 1) :
    let Q := fun i j => u i * v j
    let a := amplitude k * amplitude m
    ∃ p : Fin k, ∃ q : Fin m,
      a * distSq Q (fun i j => spike p i * spike q j) ≤ 2 * (a - cube Q) := by
  obtain ⟨p,q,hs⟩ := scores hk hm u v hu hv hu1 hv1
  have he (x y z w : ℝ) :
      (x*y-z*w)^2 = x^2*y^2 + z^2*w^2 - 2*(x*z*(y*w)) := by ring
  have h1 : (∑ i, u i^2)*(∑ j, v j^2) ≤ 1 := by
    simpa only [one_mul] using mul_le_mul hu1 hv1 (sum_nonneg fun _ _ => sq_nonneg _) zero_le_one
  have h2 := mul_le_mul_of_nonneg_left h1 (mul_pos (amp_pos hk) (amp_pos hm)).le
  refine ⟨p,q,?_⟩
  simp only [distSq,he,sum_sub_distrib,sum_add_distrib,← mul_sum,← sum_mul,
    spike_norm (show 2 ≤ k by omega),spike_norm (show 2 ≤ m by omega),cube,mul_pow]
  unfold moment score at hs
  linarith only [hs,h2]

end
end Cubic
