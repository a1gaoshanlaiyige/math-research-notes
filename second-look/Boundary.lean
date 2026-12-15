import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Ring

/-!
# A boundary obstruction for orthogonal arrays

In five columns of strength three and index one, an order-`s` subarray
inside an order-`3s` array forces `s` to be even. Old symbols may be
chosen independently in each column. No linearity is assumed.
-/

namespace ArrayBoundary

open Finset

abbrev Col := Fin 5
abbrev Row (α : Type) := Col → α

variable {α : Type}

def project (i j k : Col) (w : Row α) : α × α × α := (w i, w j, w k)

/-- The projection to any three distinct columns is a bijection onto
the product of their alphabets. Rows are labelled by their five entries. -/
def IsOA (A : Finset (Row α)) (X : Col → Finset α) : Prop :=
  ∀ i j k : Col, i ≠ j ∧ i ≠ k ∧ j ≠ k →
    Set.BijOn (project (α := α) i j k) ↑A ↑(X i ×ˢ X j ×ˢ X k)

/-- Factor a weighted count by the three-column projection. -/
theorem factor {A : Finset (Row α)} {X : Col → Finset α} (h : IsOA A X)
    (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k) (f g l : α → ℕ) :
    (∑ w ∈ A, f (w i) * g (w j) * l (w k)) =
      (∑ a ∈ X i, f a) * (∑ b ∈ X j, g b) * (∑ c ∈ X k, l c) := by
  obtain ⟨hm, hi, hs⟩ := h i j k hne
  trans ∑ t ∈ X i ×ˢ X j ×ˢ X k, f t.1 * g t.2.1 * l t.2.2
  · exact sum_nbij (project i j k) (fun _ hw => hm hw) hi hs (fun _ _ => rfl)
  · simp only [sum_product, ← mul_sum, ← sum_mul]

variable [Fintype α] [DecidableEq α]

/-- The two arrays share symbols and rows after relabelling each column. -/
structure Inclusion (α : Type) [Fintype α] (s : ℕ) where
  full : Finset (Row α)
  sub : Finset (Row α)
  old : Col → Finset α
  size : Fintype.card α = 3 * s
  old_size : ∀ i, (old i).card = s
  outer_oa : IsOA full (fun _ => univ)
  inner_oa : IsOA sub old
  incl : sub ⊆ full

variable {s : ℕ}

namespace Inclusion

variable (D : Inclusion α s)

def rest := D.full \ D.sub

def mark (i : Col) (x : α) : ℕ := if x ∈ D.old i then 1 else 0

lemma mark_all (i : Col) : ∑ x, D.mark i x = s := by
  simp [mark, sum_ite_mem, D.old_size]

lemma mark_old (i : Col) : ∑ x ∈ D.old i, D.mark i x = s := by
  simp [mark, sum_ite_mem, D.old_size]

/-- Subtract the old array only after factoring the two weighted counts. -/
lemma split_count (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k) (f g l : α → ℕ) :
    (∑ w ∈ D.rest, f (w i) * g (w j) * l (w k)) +
      (∑ a ∈ D.old i, f a) * (∑ b ∈ D.old j, g b) * (∑ c ∈ D.old k, l c) =
      (∑ a, f a) * (∑ b, g b) * (∑ c, l c) := by
  rw [← factor D.inner_oa i j k hne f g l, ← factor D.outer_oa i j k hne f g l]
  exact sum_sdiff D.incl

lemma one_count (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k) :
    (∑ w ∈ D.rest, D.mark i (w i)) = 8 * s ^ 3 := by
  have h := D.split_count i j k hne (D.mark i) (fun _ => 1) (fun _ => 1)
  simp [D.mark_all, D.mark_old, D.old_size, D.size] at h
  exact Nat.add_right_cancel (h.trans (by ring))

lemma two_count (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k) :
    (∑ w ∈ D.rest, D.mark i (w i) * D.mark j (w j)) = 2 * s ^ 3 := by
  have h := D.split_count i j k hne (D.mark i) (D.mark j) (fun _ => 1)
  simp [D.mark_all, D.mark_old, D.old_size, D.size] at h
  exact Nat.add_right_cancel (h.trans (by ring))

lemma no_three (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k)
    (w : Row α) (hw : w ∈ D.rest) :
    D.mark i (w i) * D.mark j (w j) * D.mark k (w k) = 0 := by
  have h := D.split_count i j k hne (D.mark i) (D.mark j) (D.mark k)
  rw [D.mark_all, D.mark_all, D.mark_all, D.mark_old, D.mark_old, D.mark_old] at h
  have hz := Nat.add_right_cancel (h.trans (Nat.zero_add _).symm)
  exact (sum_eq_zero_iff_of_nonneg (fun _ _ => Nat.zero_le _)).mp hz w hw

lemma bit (i : Col) (x : α) : D.mark i x = 0 ∨ D.mark i x = 1 := by
  unfold mark
  split <;> simp

lemma pair_bound (i j k : Col) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k)
    (w : Row α) (hw : w ∈ D.rest) (hi : D.mark i (w i) = 1) :
    D.mark j (w j) + D.mark k (w k) ≤ 1 := by
  have h := D.no_three i j k hne w hw
  rw [hi, one_mul] at h
  rcases D.bit j (w j) with hj | hj <;>
    rcases D.bit k (w k) with hk | hk <;> simp_all only [zero_add, add_zero,
      Nat.zero_le, le_refl, one_mul, Nat.one_ne_zero]

/-- Four disjoint pair counts exhaust the count in the first column. -/
lemma no_single (i j k l m : Col) (hne : [i,j,k,l,m].Nodup)
    (w : Row α) (hw : w ∈ D.rest) (hi : D.mark i (w i) = 1) :
    D.mark j (w j) + D.mark k (w k) + D.mark l (w l) + D.mark m (w m) = 1 := by
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, not_false_eq_true,
    not_or, List.nodup_nil, and_true] at hne
  obtain ⟨⟨ij,ik,il,im⟩,⟨jk,jl,jm⟩,⟨kl,km⟩,lm⟩ := hne
  let f := fun u : Row α => D.mark i (u i) *
    (D.mark j (u j) + D.mark k (u k) + D.mark l (u l) + D.mark m (u m))
  let g := fun u : Row α => D.mark i (u i)
  have bound : ∀ u ∈ D.rest, f u ≤ g u := by
    intro u hu
    unfold f g
    rcases D.bit i (u i) with h | h
    · rw [h, zero_mul]
    rw [h, one_mul]
    have h₁ := D.pair_bound i j k ⟨ij, ik, jk⟩ u hu h
    have h₂ := D.pair_bound i j l ⟨ij, il, jl⟩ u hu h
    have h₃ := D.pair_bound i j m ⟨ij, im, jm⟩ u hu h
    have h₄ := D.pair_bound i k l ⟨ik, il, kl⟩ u hu h
    have h₅ := D.pair_bound i k m ⟨ik, im, km⟩ u hu h
    have h₆ := D.pair_bound i l m ⟨il, im, lm⟩ u hu h
    omega
  have sums : (∑ u ∈ D.rest, f u) = ∑ u ∈ D.rest, g u := by
    simp only [f, g, mul_add, sum_add_distrib, D.one_count i j k ⟨ij, ik, jk⟩,
      D.two_count i j k ⟨ij, ik, jk⟩, D.two_count i k l ⟨ik, il, kl⟩,
      D.two_count i l m ⟨il, im, lm⟩, D.two_count i m j ⟨im, ij, Ne.symm jm⟩]
    ring
  have he := (sum_eq_sum_iff_of_le bound).mp sums w hw
  simpa only [f, g, hi, one_mul] using he

def hit (a x : α) : ℕ := if x = a then 1 else 0

/-- Fix a new symbol in column zero and any symbol in column one. Each
other column contributes exactly `s` old entries to this slice. -/
lemma slice_count {a b : α} (ha : a ∉ D.old 0)
    (k : Col) (hne : 0 ≠ k ∧ 1 ≠ k) :
    (∑ w ∈ D.rest, hit a (w 0) * hit b (w 1) * D.mark k (w k)) = s := by
  have h := D.split_count 0 1 k ⟨by decide, hne⟩ (hit a) (hit b) (D.mark k)
  simpa [hit, ha, D.mark_old, D.mark_all] using h

/-- When both fixed symbols are new, every row of the slice contributes
either zero or two old entries. Rows outside the slice are given weight zero. -/
lemma even_in_slice {a b : α} (ha : a ∉ D.old 0) (hb : b ∉ D.old 1)
    (w : Row α) (hw : w ∈ D.rest) :
    2 ∣ hit a (w 0) * hit b (w 1) *
      (D.mark 2 (w 2) + D.mark 3 (w 3) + D.mark 4 (w 4)) := by
  by_cases h₀ : w 0 = a
  · by_cases h₁ : w 1 = b
    · have v₀ : D.mark 0 (w 0) = 0 := by simp [mark, h₀, ha]
      have v₁ : D.mark 1 (w 1) = 0 := by simp [mark, h₁, hb]
      have u₂ := D.no_single 2 0 1 3 4 (by decide) w hw
      have u₃ := D.no_single 3 0 1 2 4 (by decide) w hw
      have u₄ := D.no_single 4 0 1 2 3 (by decide) w hw
      simp only [hit, h₀, h₁, if_true, one_mul]
      rcases D.bit 2 (w 2) with h | h
      · have b₃ := D.bit 3 (w 3)
        have b₄ := D.bit 4 (w 4)
        omega
      · have hsum := u₂ h
        omega
    · simp [hit, h₁]
  · simp [hit, h₀]

include D in
/-- The three remaining columns give a total of `3 * s` old entries,
an even number by row counting. Thus the old alphabet size is even. -/
theorem forced_even : 2 ∣ s := by
  by_cases hz : s = 0
  · simp [hz]
  have fresh (i : Col) : ∃ a, a ∉ D.old i := by
    have hp : 0 < (univ \ D.old i).card := by
      rw [card_sdiff_of_subset (subset_univ _), card_univ, D.size, D.old_size]
      omega
    obtain ⟨a, ha⟩ := card_pos.mp hp
    exact ⟨a, (mem_sdiff.mp ha).2⟩
  obtain ⟨a, ha⟩ := fresh 0
  obtain ⟨b, hb⟩ := fresh 1
  have h := dvd_sum (D.even_in_slice ha hb)
  simp only [mul_add, sum_add_distrib, D.slice_count (b := b) ha 2 (by decide),
    D.slice_count (b := b) ha 3 (by decide), D.slice_count (b := b) ha 4 (by decide)] at h
  omega

end Inclusion

/-- No embedding after any choice of five old symbols in each column. -/
theorem five_not_in_fifteen
    (A B : Finset (Row (Fin 15))) (X : Col → Finset (Fin 15))
    (hX : ∀ i, (X i).card = 5)
    (hA : IsOA A (fun _ => univ)) (hB : IsOA B X) :
    ¬ B ⊆ A := by
  intro h
  let D : Inclusion (Fin 15) 5 := ⟨A, B, X, by simp, hX, hA, hB, h⟩
  have := D.forced_even
  omega

/-! ## An actual order-five array

Evaluate all quadratics (including lower degrees) on the five field elements.
Each column may then be relabelled by its own injection into the larger alphabet.
-/

abbrev F := ZMod 5
abbrev Coeff := F × F × F

def eval (p : Coeff) (x : F) : F := p.1 + p.2.1 * x + p.2.2 * x ^ 2

private lemma cancel_difference {x y a b : F} (h : x ≠ y)
    (he : (x - y) * (a - b) = 0) : a = b := by
  have nz : ∀ u v : F, u * v = 0 → u = 0 ∨ v = 0 := by decide
  exact sub_eq_zero.mp ((nz _ _ he).resolve_left (sub_ne_zero.mpr h))

private lemma slope {p q : Coeff} {x y : F} (h : x ≠ y)
    (hx : eval p x = eval q x) (hy : eval p y = eval q y) :
    p.2.1 + p.2.2 * (x + y) = q.2.1 + q.2.2 * (x + y) := by
  apply cancel_difference h
  calc
    _ = (eval p x - eval q x) - (eval p y - eval q y) := by unfold eval; ring
    _ = 0 := by rw [hx, hy, sub_self, sub_self, sub_self]

/-- The three evaluations determine all three coefficients. -/
private lemma interpolate (i j k : F) (hne : i ≠ j ∧ i ≠ k ∧ j ≠ k) :
    Function.Injective (fun p : Coeff => (eval p i, eval p j, eval p k)) := by
  intro p q hp
  simp only [Prod.mk.injEq] at hp
  obtain ⟨hi,hj,hk⟩ := hp
  have h₁ := slope hne.1 hi hj
  have h₂ := slope hne.2.1 hi hk
  have hc : p.2.2 = q.2.2 := by
    apply cancel_difference hne.2.2
    calc
      _ = ((p.2.1 + p.2.2 * (i + j)) - (q.2.1 + q.2.2 * (i + j))) -
          ((p.2.1 + p.2.2 * (i + k)) - (q.2.1 + q.2.2 * (i + k))) := by ring
      _ = 0 := by rw [h₁, h₂, sub_self, sub_self, sub_self]
  rw [hc] at h₁
  have hb := add_right_cancel h₁
  unfold eval at hi
  rw [hc, hb] at hi
  exact Prod.ext (add_right_cancel (add_right_cancel hi)) (Prod.ext hb hc)

def quadraticRows {β : Type} [DecidableEq β] (e : Col → F → β) : Finset (Row β) :=
  univ.image (fun p : Coeff => fun i : Col => e i (eval p i))

theorem quadratic_isOA {β : Type} [DecidableEq β] (e : Col → F → β)
    (he : ∀ i, Function.Injective (e i)) :
    IsOA (quadraticRows e) (fun i => univ.image (e i)) := by
  intro i j k hne
  have hinj := interpolate i j k hne
  have hsur := Finite.surjective_of_injective hinj
  refine ⟨?_, ?_, ?_⟩
  · intro w hw
    simp only [mem_coe, quadraticRows, mem_image] at hw
    obtain ⟨p, _, rfl⟩ := hw
    simp only [mem_coe, mem_product, project]
    exact ⟨mem_image_of_mem _ (mem_univ _),
      mem_image_of_mem _ (mem_univ _), mem_image_of_mem _ (mem_univ _)⟩
  · intro w hw v hv h
    simp only [mem_coe, quadraticRows, mem_image] at hw
    obtain ⟨p, _, rfl⟩ := hw
    simp only [mem_coe, quadraticRows, mem_image] at hv
    obtain ⟨q, _, rfl⟩ := hv
    simp only [project, Prod.mk.injEq] at h
    have hp : p = q := hinj (Prod.ext (he i h.1)
      (Prod.ext (he j h.2.1) (he k h.2.2)))
    rw [hp]
  · rintro ⟨x,y,z⟩ ht
    simp only [mem_coe, mem_product, mem_image] at ht
    obtain ⟨⟨u,_,rfl⟩,⟨v,_,rfl⟩,⟨t,_,rfl⟩⟩ := ht
    obtain ⟨p, hp⟩ := hsur (u,v,t)
    simp only [Prod.mk.injEq] at hp
    refine ⟨(fun i : Col => e i (eval p i)), ?_, ?_⟩
    · simp only [mem_coe, quadraticRows, mem_image]
      exact ⟨p, mem_univ _, rfl⟩
    simp only [project, hp.1, hp.2.1, hp.2.2]

theorem quadratic_card {β : Type} [DecidableEq β] (e : Col → F → β)
    (he : ∀ i, Function.Injective (e i)) : (quadraticRows e).card = 125 := by
  have hi : Function.Injective (fun p : Coeff => fun i : Col => e i (eval p i)) := by
    intro p q hp
    apply interpolate 0 1 2 (by decide)
    exact Prod.ext (he 0 (congrFun hp 0))
      (Prod.ext (he 1 (congrFun hp 1)) (he 2 (congrFun hp 2)))
  rw [quadraticRows, card_image_of_injective _ hi, card_univ]
  simp [Coeff, F, Fintype.card_prod, ZMod.card]

/-- The 125 quadratic rows constitute a genuine array of order five. -/
theorem order_five_exists :
    ∃ B : Finset (Row F), B.card = 125 ∧ IsOA B (fun _ => univ) := by
  let e : Col → F → F := fun _ => id
  have he : ∀ i, Function.Injective (e i) := fun _ => Function.injective_id
  exact ⟨quadraticRows e, quadratic_card e he,
    by simpa [e] using quadratic_isOA e he⟩

/-- This explicit array cannot be embedded, even with separate relabellings. -/
theorem quadratic_not_in_fifteen (e : Col → F → Fin 15)
    (he : ∀ i, Function.Injective (e i)) (A : Finset (Row (Fin 15)))
    (hA : IsOA A (fun _ => univ)) : ¬ quadraticRows e ⊆ A := by
  apply five_not_in_fifteen A _ _ _ hA (quadratic_isOA e he)
  intro i
  rw [card_image_of_injective _ (he i), card_univ]
  exact ZMod.card 5

#print axioms Inclusion.forced_even
#print axioms five_not_in_fifteen
#print axioms order_five_exists
#print axioms quadratic_not_in_fifteen

end ArrayBoundary
