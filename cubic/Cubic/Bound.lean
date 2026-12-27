/-
The sharp squared upper bound in all dimensions at least two.
-/
import Cubic.Small
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K] {k m : ℕ}

def limitSq (K : Type*) [Field K] (k m : ℕ) : K :=
  if k = 3 ∧ m = 3 then 1/18 else skew2 (k:K) * skew2 (m:K)

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem two (A : Fin 2 → Fin m → K) (hc : ∀ j, ∑ i, A i j = 0) : cube A = 0 := by
  unfold cube
  rw [sum_comm]
  apply sum_eq_zero
  intro j _
  have h := hc j
  rw [Fin.sum_univ_two] at h ⊢
  rw [eq_neg_of_add_eq_zero_left h]
  ring

theorem upper (A : Fin k → Fin m → K) (hk : 2 ≤ k) (hm : 2 ≤ m)
    (hr : ∀ i, ∑ j, A i j = 0) (hc : ∀ j, ∑ i, A i j = 0)
    (h1 : ∑ i, row A i = 1) :
    cube A ^ 2 ≤ limitSq K k m := by
  have htrans : cube A = cube (fun j i => A i j) := sum_comm
  have hcol : ∑ j, row (fun j i => A i j) j = 1 := col_sum A h1
  by_cases h : regular k m
  · have hn : ¬(k = 3 ∧ m = 3) := by unfold regular at h; omega
    rw [limitSq, if_neg hn]
    exact upper_regular A h hr hc h1
  unfold regular at h
  rcases (show k = 2 ∨ m = 2 ∨ k = 3 ∧ m = 3 ∨ k = 3 ∧ m = 4 ∨
      k = 4 ∧ m = 3 by omega) with h2|h2|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩
  · subst k
    rw [two A hc]
    norm_num [limitSq,skew2]
  · subst m
    rw [htrans,two _ hr]
    norm_num [limitSq,skew2]
  · simpa only [limitSq, if_pos (and_self_iff.mpr rfl)] using
      small A (.inl rfl) hr hc h1
  · rw [show limitSq K 3 4 = 1 / 18 by norm_num [limitSq,skew2]]
    exact small A (.inr rfl) hr hc h1
  · rw [show limitSq K 4 3 = 1 / 18 by norm_num [limitSq,skew2],htrans]
    exact small _ (.inr rfl) hc hr hcol
end Cubic
