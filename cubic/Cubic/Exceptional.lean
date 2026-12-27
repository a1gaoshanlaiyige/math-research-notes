/-
In the small cases, alignment of three planar factors is necessary and
sufficient. The imaginary part is written as a polynomial in real coordinates.
-/
import Cubic.Attain
open Finset
namespace Cubic
variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

def imaginary (x y u v a b : K) : K := 3*x*u*b+3*x*v*a+3*y*u*a-y*v*b

def aligned (x y u v a b : K) : Prop :=
  energy x y = 2/3 ∧ energy u v = 2/3 ∧ energy a b = 2/3 ∧
    imaginary x y u v a b = 0 ∧ 0 ≤ form x y u v a b

private theorem equal_last (a b c : K) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hs : a+b+c = 2) (hp : 27*a*b*c = 8) : c = 2/3 := by
  have hpos : 0 < 4*(a+b)+c := by linarith
  have he : (a+b-2*c)^2 * (4*(a+b)+c) + 27*c*(a-b)^2 =
      4*((a+b+c)^3 - 27*a*b*c) := by ring
  rw [hs,hp] at he
  have hn := mul_nonneg (show 0 ≤ 27*c by linarith) (sq_nonneg (a-b))
  have hy : (a+b-2*c)^2 ≤ 0 := by
    apply le_of_mul_le_mul_right _ hpos
    linarith only [he,hn]
  have hz := sq_eq_zero_iff.mp (hy.antisymm (sq_nonneg _))
  linarith

theorem alignment (x y u v a b : K)
    (hs : energy x y + energy u v + energy a b = 2) :
    ((3*form x y u v a b/4)^2 = 1/18 ∧ 0 ≤ 3*form x y u v a b/4) ↔
      aligned x y u v a b := by
  have pos (r s : K) : 0 ≤ energy r s := by unfold energy; positivity
  have hm := amgm_three (pos x y) (pos u v) (pos a b)
  rw [hs] at hm
  have eq : 3 * form x y u v a b ^ 2 + imaginary x y u v a b ^ 2 =
      energy x y * energy u v * energy a b := by
    unfold energy form imaginary
    ring
  constructor
  · rintro ⟨h1,h2⟩
    have hsq := sq_nonneg (imaginary x y u v a b)
    have hp : 27 * energy x y * energy u v * energy a b = 8 := by
      linarith only [eq,hsq,hm,h1]
    exact ⟨equal_last _ _ _ (pos u v) (pos a b) (pos x y)
        (by linarith only [hs]) (by linarith only [hp]),
      equal_last _ _ _ (pos x y) (pos a b) (pos u v)
        (by linarith only [hs]) (by linarith only [hp]),
      equal_last _ _ _ (pos x y) (pos u v) (pos a b) hs hp,
      sq_eq_zero_iff.mp (by linarith only [eq,h1,hp]), by linarith only [h2]⟩
  · rintro ⟨h1,h2,h3,h4,h5⟩
    rw [h1,h2,h3,h4] at eq
    exact ⟨by linarith only [eq],by linarith only [h5]⟩

theorem equality_three (A : Fin 3 → Fin 3 → ℝ) (hA : fitted A) :
    (cube A ^ 2 = 1/18 ∧ 0 ≤ cube A) ↔
    aligned (A 0 0) (A 1 0 - A 2 0) (A 0 1) (A 1 1 - A 2 1)
      (A 0 2) (A 1 2 - A 2 2) := by
  let x := A 0
  let y := fun j => A 1 j - A 2 j
  have hx : ∑ j, x j = 0 := hA.1 _
  have hy : ∑ j, y j = 0 := by unfold y; rw [sum_sub_distrib,hA.1,hA.1,sub_self]
  obtain ⟨hs,ht⟩ := plane_coordinates A hA.2.1 hA.2.2
  change ∑ j, energy (x j) (y j) = 2 at hs
  change cube A = (∑ j, third (x j) (y j)) / 4 at ht
  rw [Fin.sum_univ_three] at hs ht
  rw [Fin.sum_univ_three,add_assoc] at hx hy
  have eq : cube A = 3*form (x 0) (y 0) (x 1) (y 1) (x 2) (y 2)/4 := by
    rw [ht,eq_neg_of_add_eq_zero_left hx,eq_neg_of_add_eq_zero_left hy]
    unfold third form
    ring
  rw [eq]
  exact alignment _ _ _ _ _ _ hs

theorem equality_four (A : Fin 3 → Fin 4 → ℝ) (hA : fitted A) :
    let x := fun j => A 0 0 + A 0 j
    let y := fun j => (A 1 0 - A 2 0) + (A 1 j - A 2 j)
    (cube A ^ 2 = 1/18 ∧ 0 ≤ cube A) ↔
      aligned (x 1) (y 1) (x 2) (y 2) (x 3) (y 3) := by
  let x := A 0
  let y := fun j => A 1 j - A 2 j
  have hx : ∑ j, x j = 0 := hA.1 _
  have hy : ∑ j, y j = 0 := by unfold y; rw [sum_sub_distrib,hA.1,hA.1,sub_self]
  obtain ⟨hs,ht⟩ := plane_coordinates A hA.2.1 hA.2.2
  change ∑ j, energy (x j) (y j) = 2 at hs
  change cube A = (∑ j, third (x j) (y j)) / 4 at ht
  rw [Fin.sum_univ_four] at hs ht
  simp only [Fin.sum_univ_four,add_assoc] at hx hy
  have he : energy (x 0+x 1) (y 0+y 1) + energy (x 0+x 2) (y 0+y 2) +
      energy (x 0+x 3) (y 0+y 3) = 2 := by
    rw [← hs, eq_neg_of_add_eq_zero_left hx, eq_neg_of_add_eq_zero_left hy]
    unfold energy
    ring
  have eq : cube A = 3*form (x 0+x 1) (y 0+y 1) (x 0+x 2) (y 0+y 2)
      (x 0+x 3) (y 0+y 3)/4 := by
    rw [ht,eq_neg_of_add_eq_zero_left hx,eq_neg_of_add_eq_zero_left hy]
    unfold third form
    ring
  dsimp only
  rw [eq]
  exact alignment _ _ _ _ _ _ he
end Cubic
