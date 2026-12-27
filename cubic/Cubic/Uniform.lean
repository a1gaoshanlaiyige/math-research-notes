/-
Stability relative to the actual finite set of maximizers.
The bound on the squared distance is independent of both dimensions.
-/
import Cubic.Approximation
open Finset
namespace Cubic
variable {k m : ℕ}

private theorem distance_split (A B C : Fin k → Fin m → ℝ) :
    distSq A C ≤ 9/2 * distSq B A + 9/7 * distSq B C := by
  have he (x y z : ℝ) : (x-z)^2 ≤ 9/2*(y-x)^2 + 9/7*(y-z)^2 := by
    linarith only [sq_nonneg (7*(y-x)+2*(y-z))]
  have ht := sum_le_sum (s:=univ) fun i _ => sum_le_sum (s:=univ) fun j _ =>
    he (A i j) (B i j) (C i j)
  simp only [sum_add_distrib, ← mul_sum] at ht
  exact ht

theorem stability_ordered (A : Fin k → Fin m → ℝ)
    (h : regular k m) (ho : k ≤ m) (hA : fitted A) :
    let a := amplitude k * amplitude m
    ∃ p : Fin k, ∃ q : Fin m, distSq A (fun i j => spike p i * spike q j) ≤
      2400 * (1 - cube A / a) := by
  intro a
  obtain ⟨hk,hm,_⟩ := dimensions h
  have ha : 0 < a := mul_pos (amp_pos hk) (amp_pos hm)
  have he : a^2 = skew2 (k:ℝ) * skew2 (m:ℝ) := by
    unfold a
    rw [mul_pow,amp_sq hk,amp_sq hm]
  obtain ⟨hd,hQ,hQ1,p,q,hpq⟩ := basic_facts A h hA a ha he
  have hu := compare_cubes A (candidate A) h hA hQ hQ1 a ha he
  have hv := norm_loss A h ho hA a ha he
  have hw := distance_bound A h ho hA a ha he
  have hs := distance_split A (candidate A) (fun i j => spike p i * spike q j)
  refine ⟨p,q,?_⟩
  apply le_of_mul_le_mul_left _ (pow_pos ha 2)
  rw [show a^2 * (2400*(1-cube A/a)) = 2400*a*(a-cube A) by field_simp]
  linarith only [hu,hv,hw,mul_nonneg ha.le hd,mul_le_mul_of_nonneg_left hpq ha.le,
    mul_le_mul_of_nonneg_left hs (sq_nonneg a)]

theorem uniform_stability (A : Fin k → Fin m → ℝ) (h : regular k m) (hA : fitted A) :
    ∃ p : Fin k, ∃ q : Fin m,
      (∑ i, ∑ j, (A i j - spike p i * spike q j)^2) ≤
        2400 * (1 - cube A / (amplitude k * amplitude m)) := by
  rcases le_total k m with ho|ho
  · exact stability_ordered A h ho hA
  have hf : fitted (fun j i => A i j) := ⟨hA.2.1,hA.1,col_sum A hA.2.2⟩
  obtain ⟨q,p,he⟩ := stability_ordered _ (dimensions h).2.2 ho hf
  have ht : cube (fun j i => A i j) = cube A := sum_comm
  unfold distSq at he
  rw [sum_comm,ht,mul_comm (amplitude m)] at he
  refine ⟨p,q,?_⟩
  simpa only [mul_comm (spike q _) (spike p _)] using he

end Cubic
