/-
Recover both one-coordinate directions in the positive equality case.
-/
import Cubic.Attain
import Cubic.Stability
open Finset
namespace Cubic
variable {n k m : ℕ}
noncomputable section

def amplitude (n : ℕ) : ℝ := ((n:ℝ)-2) / Real.sqrt ((n:ℝ)*(n-1:ℝ))

theorem amp_pos (hn : 3 ≤ n) : 0 < amplitude n := by
  have h : (3:ℝ) ≤ n := by exact_mod_cast hn
  exact div_pos (by linarith) (Real.sqrt_pos_of_pos (mul_pos (by linarith) (by linarith)))

theorem amp_sq (hn : 3 ≤ n) : amplitude n ^ 2 = skew2 (n:ℝ) := by
  have eq := spike_skew (show 2 ≤ n by omega) (⟨0,by omega⟩ : Fin n)
  rw [spike_cube (by omega)] at eq
  exact eq.2

theorem margin_eq (A : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (he : cube A ^ 2 = skew2 (k:ℝ) * skew2 (m:ℝ)) :
    ∑ i, row A i ^ 2 = H (k:ℝ) := by
  obtain ⟨hr,hc,h1⟩ := hA
  have hk : 2 ≤ k := by unfold regular at h; omega
  have hm : 2 ≤ m := by unfold regular at h; omega
  have hg : 0 < gap (k:ℝ) m := gap_pos h
  have hp := H_pos (k:ℝ) (by exact_mod_cast hk)
  have ht := deficit A hk hm hr hc h1
  rw [he,add_le_iff_nonpos_right] at ht
  apply (row_margins A hk hc h1).antisymm
  by_contra! neg
  have hv := (div_lt_iff₀ hp).mpr (by simpa using neg :
    (∑ i, row A i ^ 2) < 1 * H (k:ℝ))
  exact (not_lt_of_ge ht) (mul_pos hg (sub_pos.mpr hv))

theorem two_masses (A : Fin k → Fin m → ℝ) (h : regular k m)
    (hA : fitted A) (he : cube A ^ 2 = skew2 (k:ℝ) * skew2 (m:ℝ)) (i : Fin k) :
    row A i = ((k:ℝ)-1) / k ∨ row A i = 1 / ((k:ℝ)*(k-1:ℝ)) := by
  have hk : 3 ≤ k := by unfold regular at h; omega
  have hm : 3 ≤ m := by unfold regular at h; omega
  have hk' : (3:ℝ) ≤ k := by exact_mod_cast hk
  have hm' : (3:ℝ) ≤ m := by exact_mod_cast hm
  have hflip : regular m k := by unfold regular at *; omega
  have hf : fitted (fun j i => A i j) :=
    ⟨hA.2.1,hA.1,col_sum A hA.2.2⟩
  have ht : cube A = cube (fun j i => A i j) := sum_comm
  have ht' : ∑ j, col A j ^ 2 = H (m:ℝ) := by
    exact margin_eq _ hflip hf (by rw [← ht,he,mul_comm])
  have hsum : ∑ j, (col A j - 1/(m:ℝ))^2 = skew2 (m:ℝ) := by
    have hv (x : ℝ) :
        (x-1/(m:ℝ))^2 = x^2 - 2*(1/(m:ℝ))*x + (1/(m:ℝ))^2 := by ring
    simp only [hv,sum_add_distrib,sum_sub_distrib, ← mul_sum, col_sum A hA.2.2,ht',
      sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul]
    rw [skew2_eq _ (by linarith)]
    have : (m:ℝ) ≠ 0 := by linarith
    field_simp
    ring
  have hx (j : Fin m) := congrArg (fun x : ℝ => x^2)
    (factor_at_equality A h hA.1 hA.2.1 hA.2.2 he i j)
  have ht2 := sum_congr (rfl : (univ : Finset (Fin m)) = univ) fun j _ => hx j
  simp only [mul_pow, ← mul_sum, he, hsum] at ht2
  have hpos : 0 < skew2 (m:ℝ) := by
    rw [← amp_sq hm]
    exact pow_pos (amp_pos hm) _
  have ha : skew2 (k:ℝ) * row A i = (row A i - 1 / (k:ℝ))^2 := by
    apply mul_right_cancel₀ hpos.ne'
    unfold row at *
    linarith only [ht2]
  have ha0 : (k:ℝ) ≠ 0 := by linarith
  have ha1 : (k-1:ℝ) ≠ 0 := by linarith
  have hp : (row A i - ((k:ℝ)-1) / k) * (row A i - 1 / ((k:ℝ)*(k-1:ℝ))) = 0 := by
    unfold skew2 at ha
    field_simp at ha ⊢
    linarith only [ha]
  simpa only [sub_eq_zero] using mul_eq_zero.mp hp
theorem recover (hn : 3 ≤ n) (r : Fin n → ℝ) (hs : ∑ i, r i = 1)
    (ht : ∀ i, r i = ((n:ℝ)-1) / n ∨ r i = 1 / ((n:ℝ)*(n-1:ℝ))) :
    ∃ p : Fin n, ∀ i, r i - 1/(n:ℝ) = amplitude n * spike p i := by
  let d : ℝ := n
  have hd : 3 ≤ d := by dsimp [d]; exact_mod_cast hn
  have h0 : 0 < d := by linarith
  have h1 : 0 < d-1 := by linarith
  let hi := (d-1) / d
  let lo := 1 / (d*(d-1))
  change ∀ i, r i = hi ∨ r i = lo at ht
  have hp : ∃ p, r p = hi := by
    by_contra! h
    have hl (i : Fin n) : r i = lo := (ht i).resolve_left (h i)
    simp only [hl, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at hs
    change d * (1 / (d * (d-1))) = 1 at hs
    field_simp at hs
    linarith
  obtain ⟨p,hp⟩ := hp
  have hle : lo ≤ hi := by
    dsimp [lo,hi]
    field_simp
    nlinarith
  have hw : (∑ i, if i = p then hi else lo) = 1 := by
    rw [one_special]
    change (d-1)/d + (d-1)*(1/(d*(d-1))) = 1
    field_simp
    ring
  have hw' (i : Fin n) (_ : i ∈ univ) : (if i = p then hi else lo) ≤ r i := by
    by_cases e : i = p
    · simp [e,hp]
    rw [if_neg e]
    exact (ht i).elim (fun a => hle.trans_eq a.symm) (fun a => a.ge)
  have matchAll := (sum_eq_sum_iff_of_le hw').mp (hw.trans hs.symm)
  refine ⟨p,?_⟩
  intro i
  rw [← matchAll i (mem_univ i)]
  change (if i = p then hi else lo) - 1/d =
    (d-2)/Real.sqrt (d*(d-1)) * (((if i = p then d else 0) - 1) / Real.sqrt (d*(d-1)))
  rw [div_mul_div_comm, ← sq, Real.sq_sqrt (mul_pos h0 h1).le]
  dsimp [hi,lo]
  split <;> field_simp <;> ring

theorem positive_equality (A : Fin k → Fin m → ℝ) (h : regular k m) (hA : fitted A) :
    cube A = amplitude k * amplitude m ↔
    ∃ p : Fin k, ∃ q : Fin m, ∀ i j, A i j = spike p i * spike q j := by
  have hk : 3 ≤ k := by unfold regular at h; omega
  have hm : 3 ≤ m := by unfold regular at h; omega
  constructor
  · intro he
    have he2 : cube A ^ 2 = skew2 (k:ℝ) * skew2 (m:ℝ) := by
      rw [he, mul_pow, amp_sq hk, amp_sq hm]
    have hflip : regular m k := by unfold regular at *; omega
    have hf : fitted (fun j i => A i j) :=
      ⟨hA.2.1,hA.1,col_sum A hA.2.2⟩
    have ht : cube A = cube (fun j i => A i j) := sum_comm
    have hf2 : cube (fun j i => A i j)^2 = skew2 (m:ℝ) * skew2 (k:ℝ) := by
      rw [← ht,he2,mul_comm]
    obtain ⟨p,hp⟩ := recover hk (row A) hA.2.2 (two_masses A h hA he2)
    obtain ⟨q,hq⟩ := recover hm (col A) (col_sum A hA.2.2) (two_masses _ hflip hf hf2)
    refine ⟨p,q,?_⟩
    intro i j
    apply mul_left_cancel₀ (mul_pos (amp_pos hk) (amp_pos hm)).ne'
    rw [← he, factor_at_equality A h hA.1 hA.2.1 hA.2.2 he2, he, hp, hq]
    ring
  · rintro ⟨p,q,eq⟩
    simp only [cube,eq,mul_pow, ← mul_sum, ← sum_mul,
      spike_cube (show 2 ≤ k by omega), spike_cube (show 2 ≤ m by omega)]
    rfl

end
end Cubic
