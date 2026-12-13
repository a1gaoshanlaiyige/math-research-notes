import StarRecord

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}
def Pulse (T : Table n t m) (s : List (Fin t)) (D : List (Fin n))
    (x p : Fin n) : Prop := ∃ f, Space T s f ∧ f x ≠ 0 ∧ ∀ y ∈ D, y ≠ p → f y = 0

structure Cube (T : Table n t m) (s : List (Fin t)) (U D : List (Fin n)) : Prop where
  rep : Reps T U
  nd : s.Nodup
  chart : ChartOn T s U D
  full : Anchor.bin (D.length+1) < s.length
namespace Cube
variable (R : Cube T s U D)
include R

theorem free (hp : p ∈ D) : Pulse T s D p p := by
  apply Classical.byContradiction
  intro bad
  have small : ChartOn T s U (D.erase p) := by
    intro f hf hz
    have offs (x) (hx : x ∈ D) (h : x ≠ p) : f x=0 :=
      hz _ ((List.mem_erase_of_ne h).mpr hx)
    apply R.chart f hf
    intro x hx
    by_cases e : x=p
    · subst x
      exact Classical.byContradiction fun a => bad ⟨_,hf,a,offs⟩
    exact offs x hx e
  have pay := Cost.bound R.rep (charge U small) R.nd
  rw [List.length_erase_of_mem hp,Nat.sub_add_cancel (List.length_pos_of_mem hp)] at pay
  have h := Anchor.bin_add D.length 1
  rw [show Anchor.bin 1=0 by decide,Nat.mul_one] at h
  have := R.full
  have := List.length_pos_of_mem hp
  omega

theorem locate (hx : x ∈ U) {B : List (Fin n)}
    (sb : B ⊆ D) (ho : ∃ f, Space T s f ∧ Zero B f ∧ f x ≠ 0) (L : List (Fin n))
    (sub : L ⊆ D) (cover : D ⊆ B++L) : ∃ p ∈ L, Pulse T s D x p := by
  apply Classical.byContradiction
  intro no
  have vanish (l : List (Fin n)) (inside : l ⊆ L) :
      ∃ f, Space T s f ∧ Zero (B++l) f ∧ f x ≠ 0 := by
    induction l with
    | nil => simpa using ho
    | cons p l ih =>
      obtain ⟨f,hf,z,nz⟩ := ih (fun _ h => inside (List.mem_cons_of_mem _ h))
      have hp := inside List.mem_cons_self
      obtain ⟨g,hg,ne,hg'⟩ := R.free (sub hp)
      have gx : g x=0 := Classical.byContradiction fun n => no ⟨p,hp,_,hg,n,hg'⟩
      refine ⟨axpy f g (-(f p/g p)),(space_closed T s).2 _ _ _ hf hg,?_,
        by simp only [axpy,gx,Rat.mul_zero,Rat.add_zero];exact nz⟩
      intro y hy
      by_cases h : y=p
      · subst y
        unfold axpy
        rw [Rat.neg_mul,Rat.div_mul_cancel ne,Rat.add_neg_cancel]
      have hv : y ∈ B++l := by simp only [List.mem_append,List.mem_cons] at hy ⊢;grind
      have hyD : y ∈ D := by
        rcases List.mem_append.mp hv with hB|hl
        · exact sb hB
        exact sub (inside (List.mem_cons_of_mem _ hl))
      simp only [axpy,hg' y hyD h,Rat.mul_zero,Rat.add_zero]
      exact z _ hv
  obtain ⟨f,hf,hz,q⟩ := vanish L (List.Subset.refl _)
  exact q (R.chart f hf (fun _ h => hz _ (cover h)) _ hx)

theorem cross (hp : p ∈ D) (hq : q ∈ D) (_ne : p ≠ q) :
    ∃ M, Valid T s M ∧ M none=0 ∧ matrix M p q ≠ 0 ∧
      ∀ a ∈ D, ∀ b ∈ D, ¬ (a=p ∧ b=q) → ¬ (a=q ∧ b=p) → matrix M a b = 0 := by
  apply Classical.byContradiction
  intro bad
  have both (M) (hf : Valid T s M) (hz : M none=0)
      (kill : ∀ a ∈ D, ∀ b ∈ D, ¬ (a=p ∧ b=q) → ¬ (a=q ∧ b=p) → matrix M a b = 0) :
      ∀ a ∈ D, ∀ b ∈ D, matrix M a b = 0 := by
    have eq : matrix M p q = 0 := Classical.byContradiction fun h => bad ⟨_,hf,hz,h,kill⟩
    intro a ha b hb
    by_cases one : a=p ∧ b=q
    · rw [one.1,one.2];exact eq
    by_cases two : a=q ∧ b=p
    · rw [two.1,two.2,hf.sym];exact eq
    exact kill _ ha _ hb one two
  have ticket : ∃ u ∈ slots D, u=some (p,q) ∨ u=some (q,p) := by
    rcases slots_mem D hp hq with m|m
    · exact ⟨_,m,.inl rfl⟩
    exact ⟨_,m,.inr rfl⟩
  obtain ⟨u,hu,choice⟩ := ticket
  let L := (slots D).erase u
  have bill : Cost T s U U L.length := by
    refine ⟨L,Nat.le_refl _,?_⟩
    intro M hf hz z
    have w := both M hf hz (by
      intro a ha b hb h1 h2
      rcases slots_mem D ha hb with g|g
      · exact z _ ((List.mem_erase_of_ne (show some (a,b) ≠ u by grind)).mpr g)
      rw [hf.sym a b]
      exact z _ ((List.mem_erase_of_ne (show some (b,a) ≠ u by grind)).mpr g))
    have hd : Zero U (diag M) := R.chart _ (hf.lin_tangent hz) (fun x hx => w x hx x hx)
    have rows (x) (hx : x ∈ D) : Zero U (matrix M x) :=
      R.chart _ (hf.col_tangent (w x hx x hx)) (w x hx)
    intro x hx y hy _
    exact R.chart _ (hf.col_tangent (hd x hx)) (fun a ha => (hf.sym x a).trans (rows a ha x hx)) y hy
  have pay := Cost.bound R.rep bill R.nd
  change s.length ≤ ((slots D).erase u).length+1 at pay
  rw [List.length_erase_of_mem hu,Nat.sub_add_cancel (List.length_pos_of_mem hu),Form.slots_length] at pay
  exact Nat.not_le.mpr R.full pay
end Cube
end Erasure.Star

#print axioms Erasure.Star.Cube.cross
