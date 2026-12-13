import StarPatterns

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Contrast
variable {A B : List (Edge n)} {X₀ : Fin n → Prop}
def agree (T : Table n t m) (X₀ : Fin n → Prop) (i j : Fin t) :=
  ∀ x, X₀ x → T.w i x = T.w j x

theorem reps (T : Table n t m) (X₀ : Fin n → Prop) (u : List (Fin t)) :
    ∃ l : List (Fin t), l.Nodup ∧ l ⊆ u ∧
      (∀ i ∈ u, ∃ j ∈ l, agree T X₀ i j) ∧
      (∀ i ∈ l, ∀ j ∈ l, i ≠ j → ∃ x, X₀ x ∧ T.w i x ≠ T.w j x) := by
  induction u with
  | nil => exact ⟨[],by simp⟩
  | cons i u ih =>
    obtain ⟨l,nd,sub,cover,sep⟩ := ih
    by_cases seen : ∃ j ∈ l, agree T X₀ i j
    · exact ⟨l,nd,List.subset_cons_of_subset _ sub,by simpa using And.intro seen cover,sep⟩
    have ne (j) (hj : j ∈ l) : ∃ x, X₀ x ∧ T.w i x ≠ T.w j x := by
      apply Classical.byContradiction
      exact fun no => seen ⟨j,hj,fun x hx => Classical.byContradiction (fun h => no ⟨_,hx,h⟩)⟩
    have no : i ∉ l := fun h => seen ⟨i,h,fun _ _ => rfl⟩
    refine ⟨i::l,List.nodup_cons.mpr ⟨no,nd⟩,List.cons_subset_cons _ sub,?_,?_⟩
    · intro j hj
      rcases List.mem_cons.mp hj with rfl|p
      · exact ⟨_,List.mem_cons_self,fun _ _ => rfl⟩
      obtain ⟨l',hl',q⟩ := cover j p
      exact ⟨_,List.mem_cons_of_mem _ hl',q⟩
    intro j hj k hk diff
    rcases List.mem_cons.mp hj with rfl|p
    · exact ne k ((List.mem_cons.mp hk).resolve_left (Ne.symm diff))
    rcases List.mem_cons.mp hk with rfl|q
    · obtain ⟨x,hx,n⟩ := ne j p
      exact ⟨_,hx,Ne.symm n⟩
    exact sep _ p _ q diff

def owns (A : List (Edge n)) (z x : Fin n) :=
  ∃ e ∈ A, e x ∧ x ≠ z

def links (T : Table n t m) (G : List (Fin n)) (A B : List (Edge n)) (z : Fin n) (i : Fin t) :=
  ∃ e ∈ A, ∃ f ∈ B, Meets T G i e f z

theorem ground (p : links T G A B z i) : T.w i z = false := by
  obtain ⟨_,_,_,_,p⟩ := p
  obtain ⟨x,hx,nx,_,_,_,spot⟩ := p.spot
  obtain ⟨_,a⟩ := p.first.through p.ez hx (Ne.symm nx)
  exact a.line.blocked ((spot i).mpr rfl).1

theorem make (P : Pool T G E) (sub : A ⊆ arms E z)
    (cross : ∀ i ∈ u, links T G A B z i)
    (sep : ∀ i ∈ u, ∀ j ∈ u, i ≠ j → ∃ x, owns A z x ∧ T.w i x ≠ T.w j x) :
    Contrast T (owns A z) u := by
  refine ⟨?_,sep,?_⟩
  · intro i hi
    obtain ⟨e,he,_,_,p⟩ := cross _ hi
    obtain ⟨x,hx,nx,_,_,_,spot⟩ := p.spot
    exact ⟨_,⟨_,he,hx,nx⟩,((spot i).mpr rfl).1⟩
  rintro x ⟨e,he,hx,nx⟩
  obtain ⟨a,h⟩ := in_arms.mp (sub he)
  obtain ⟨b,arm⟩ := ((P.mem _).mp a).through h hx (Ne.symm nx)
  refine ⟨b,⟨_,he,arm.rotate.rotate.here,Ne.symm arm.xb⟩,?_⟩
  intro i hi
  have t := arm.line i
  rw [ground (cross _ hi)] at t
  cases p : T.w i x <;> cases q : T.w i b <;> simp [p,q,one] at *

theorem monochrome (P : Pool T G E) (side : B ⊆ arms E z)
    (nd : u.Nodup) (cross : ∀ i ∈ u, links T G A B z i)
    (same : ∀ i ∈ u, ∀ j ∈ u, agree T (owns A z) i j) : u.length ≤ max B.length 2 := by
  by_cases short : u.length ≤ 2
  · omega
  let ownsRow := fun (i : Fin t) (f : Edge n) => f ∈ B ∧ ∃ y, f y ∧ y ≠ z ∧ T.w i y = true ∧
    ∀ j ∈ u, T.w j y = true → j=i
  apply Nat.le_trans _ (Nat.le_max_left _ _)
  apply disjoint_charge _ _ ownsRow nd
  · intro i hi
    obtain ⟨e,he,f,hf,p⟩ := cross _ hi
    obtain ⟨x,hx,nx,y,hy,ny,sp⟩ := p.spot
    refine ⟨f,hf,hf,y,hy,ny,((sp i).mpr rfl).2,?_⟩
    intro j hj alive
    exact (sp j).mp ⟨(same j hj i hi x ⟨e,he,hx,nx⟩).trans ((sp i).mpr rfl).1,alive⟩
  rintro i hi j hj f ⟨here,x,hx,nx,active,oneX⟩ ⟨_,y,hy,ny,alive,oneY⟩
  by_cases eq : x=y
  · subst y
    exact oneY i hi active
  apply Classical.byContradiction
  intro ne
  have sub : u ⊆ [i,j] := by
    intro l hl
    have hz := ground (cross _ hl)
    obtain ⟨e,ez⟩ : f ∈ E ∧ f z := by
      exact in_arms.mp (side here)
    obtain ⟨b,arm⟩ := ((P.mem _).mp e).through ez hx (Ne.symm nx)
    have byy := ((arm.mark y).mp hy).resolve_left ny
    have yb := byy.resolve_left (Ne.symm eq)
    subst b
    have v := arm.line l
    rw [hz] at v
    by_cases a : T.w l x = true
    · exact List.mem_cons.mpr (.inl (oneX l hl a))
    have b : T.w l y = true := by cases p : T.w l x <;> cases q : T.w l y <;> simp [p,q,one] at *
    exact List.mem_cons.mpr (.inr (List.mem_singleton.mpr (oneY l hl b)))
  exact short (size_of_subset nd sub)

theorem compress (P : Pool T G E) (sa : A ⊆ arms E z) (sb : B ⊆ arms E z)
    (nd : u.Nodup) (cross : ∀ i ∈ u, links T G A B z i) :
    ∃ l : List (Fin t), l.Nodup ∧ l ⊆ u ∧ Contrast T (owns A z) l ∧
      u.length ≤ l.length * max B.length 2 := by
  obtain ⟨l,nl,sl,cover,sep⟩ := reps T (owns A z) u
  refine ⟨l,nl,sl,make P sa (fun _ h => cross _ (sl h)) sep,?_⟩
  rw [←tally_const]
  apply tally_cover nd cover
  intro j hj
  apply monochrome P sb (List.filter_sublist.nodup nd) (fun _ h => cross _ (kept.mp h).1)
  intro i hi v hv x hx
  exact ((kept.mp hi).2 x hx).trans ((kept.mp hv).2 x hx).symm

end Contrast
end Erasure.Star
#print axioms Erasure.Star.Contrast.compress
