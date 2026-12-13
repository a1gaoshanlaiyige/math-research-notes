import StarPulse

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}

namespace Cube
variable (R : Cube T s U D)
include R

private theorem strong (hx : x ∈ U) (_hp : p ∈ D) (act : Pulse T s D x p)
    (f) (hf : Space T s f) (on : f p ≠ 0) (off : ∀ a ∈ D, a ≠ p → f a = 0) : f x ≠ 0 := by
  intro bad
  obtain ⟨g,hg,gx,rest⟩ := act
  have v := (space_closed T s).2 g f (-(g p/f p)) hg hf
  apply gx
  have z := R.chart _ v (by
    intro u hu
    by_cases e : u=p
    · subst u
      unfold axpy
      rw [Rat.neg_mul,Rat.div_mul_cancel on,Rat.add_neg_cancel]
    simp [axpy,off u hu e,rest u hu e,Rat.add_zero]) _ hx
  simpa [axpy,bad,Rat.add_zero] using z

theorem isolated (hx : x ∈ U) (hp : p ∈ D) (hq : q ∈ D)
    (px : Pulse T s D x p) (qx : Pulse T s D x q) : p=q := by
  apply Classical.byContradiction
  intro ne
  obtain ⟨M,V,hz,m,w⟩ := R.cross hp hq ne
  have d (a) (ha : a ∈ D) : matrix M a a=0 := w a ha a ha (by grind) (by grind)
  have u := R.chart _ (V.lin_tangent hz) d x hx
  have n : matrix M q p ≠ 0 := by rwa [V.sym]
  have h1 := V.col_tangent (x := p) (d p hp)
  have h2 := V.col_tangent (x := q) (d q hq)
  have h3 := V.col_tangent u
  have op (a) (ha : a ∈ D) (e : a ≠ q) : matrix M p a=0 :=
    w p hp a ha (by grind) (by grind)
  have oq (a) (ha : a ∈ D) (e : a ≠ p) : matrix M q a=0 :=
    w q hq a ha (by grind) (by grind)
  have qp := R.strong hx hp px _ h2 n oq
  have pq := R.strong hx hq qx _ h1 m op
  have one := (space_closed T s).2 _ _ (matrix M p q) (space_closed T s).1 h3
  have two := (space_closed T s).2 _ _ (-(matrix M x p)) one h2
  have three := (space_closed T s).2 _ _ (-(matrix M x q)) two h1
  have zero := R.chart _ three (by
    intro a ha
    unfold axpy
    by_cases e : a = p
    · subst a
      rw [V.sym q p,d p hp]
      grind
    by_cases e' : a = q
    · subst a
      rw [d q hq]
      grind
    have l : matrix M a x = 0 := R.chart _ (V.col_tangent (x := a) (d a ha))
      (fun b hb => w a ha b hb (fun y => e y.1) (fun y => e' y.1)) _ hx
    rw [op a ha e',oq a ha e,V.sym x a,l]
    grind) _ hx
  change matrix M x x = 0 at u
  unfold axpy at zero
  rw [u,V.sym x p,V.sym x q] at zero
  have prod : matrix M p x * matrix M q x ≠ 0 := by grind
  grind

theorem select (hx : x ∈ U) (on : ∃ f, Space T s f ∧ f x ≠ 0) :
    ∃ p ∈ D, ∀ f, Space T s f → f p=0 → f x=0 := by
  obtain ⟨f,hf,ne⟩ := on
  obtain ⟨p,hp,a⟩ := R.locate hx (B:=[]) (by simp)
    ⟨_,hf,by simp [Forest.Zero],ne⟩ D (List.Subset.refl _) (by simp)
  refine ⟨p,hp,?_⟩
  intro g hg gp
  apply Classical.byContradiction
  intro n
  have cover : D ⊆ [p]++without D [p] := by
    intro u hu
    by_cases e : u=p
    · simp [e]
    exact List.mem_append.mpr (.inr (omitted.mpr ⟨hu,by simpa using e⟩))
  obtain ⟨q,hq,b⟩ := R.locate hx (B:=[p]) (by simpa using hp)
    ⟨_,hg,by simpa [Forest.Zero] using gp,n⟩ (without D [p]) (fun _ h => (omitted.mp h).1) cover
  have e := R.isolated hx hp (omitted.mp hq).1 a b
  subst q
  exact (omitted.mp hq).2 (by simp)

end Cube
end Erasure.Star
#print axioms Erasure.Star.Cube.isolated
