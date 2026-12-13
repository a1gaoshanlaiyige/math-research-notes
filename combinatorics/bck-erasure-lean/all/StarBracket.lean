import StarCodingBits
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit

variable {i j : Fin t} {R : List (Fin n)}
/-- A square with the off-centre edges on its left and top, and the
central edges on its right and bottom. -/
def Bracket (T : Table n t m) (G L : List (Fin n)) (z : Fin n)
    (i : Fin t) (e f : Edge n) : Prop :=
  ∃ x r w a b u v, ArmAt T G e x r a ∧ ArmAt T G f x w b ∧
    Triple T b z u ∧ Triple T a z v ∧
    r∉L ∧ w∉L ∧ a∈L ∧ b∈L ∧ u∈L ∧ v∈L ∧
    Spot T i r u ∧ Spot T i w v ∧ ¬ Wedge T G i

theorem Bracket.flip (h : Bracket T G R z i e f) : Bracket T G R z i f e := by
  obtain ⟨x,r,w,a,b,u,v,h,g,j,k,l,m,n,o,p,q,r,s,t⟩ := h
  exact ⟨_,_,_,_,_,_,_,g,h,k,j,m,l,o,n,q,p,s,r,t⟩

theorem Bracket.unique (P : Pool T G E) (ne : e≠f)
    (p : Bracket T G R z i e f) (q : Bracket T G R z j e f) : i=j := by
  obtain ⟨x,r,w,a,b,u,v,A,B,X,Y,rn,wn,al,bl,_,_,s,m,_⟩ := p
  obtain ⟨x',r',w',a',b',u',v',A',B',X',Y',rn',wn',al',bl',_,_,s',m',_⟩ := q
  have xx : x=x' := Classical.byContradiction fun h =>
    ne (P.sep.unique A.hits B.hits A.here A'.here B.here B'.here h)
  subst x'
  have rr : r'=r := (((A.mark r').mp A'.rotate.here).resolve_left A'.xa.symm).resolve_right
    (fun h => rn' (h.symm ▸ al))
  have ww : w'=w := (((B.mark w').mp B'.rotate.here).resolve_left B'.xa.symm).resolve_right
    (fun h => wn' (h.symm ▸ bl))
  subst r';subst w'
  have u0 := (s' j).mpr rfl
  have w0 := (m' j).mpr rfl
  have jz := X'.rotate.blocked u0.2
  have jb := B.line.rotate.rotate.flip.blocked w0.1
  exact ((s j).mp ⟨u0.1,X.other jb jz⟩).symm

theorem Bracket.conflict (P : Pool T G E) (I : Indexing T G E z d)
    (hz : z∈G) (hs : Sparse T s) (hj : j∈s)
    (p : Bracket T G (z::I.leaves) z i e f) {y : Fin n} (m : Meets T G j e f y) :
    Through T G z j := by
  obtain ⟨x,r,w,a,b,u,v,A,B,X,Y,rn,wn,al,bl,ul,vl,s₀,m₀,nw⟩ := p
  have xy : x=y := Classical.byContradiction fun h =>
    m.diff (P.sep.unique A.hits B.hits A.here m.ez B.here m.fz h)
  subst y
  obtain ⟨l,el,lx,o,fo,ox,h⟩ := m.spot
  rcases ((A.mark _).mp el).resolve_left lx with rfl|rfl <;>
    rcases ((B.mark _).mp fo).resolve_left ox with rfl|rfl
  · have e := (h i).mp ⟨((s₀ i).mpr rfl).1,((m₀ i).mpr rfl).1⟩
    subst j
    exact False.elim (nw ⟨_,A.hx,_,A.ha,_,B.ha,_,A.hb,_,B.hb,A.line,B.line,h⟩)
  · have p : Spot T j v o := by
      intro l
      rw [←h l]
      constructor
      · rintro ⟨lv,lo⟩
        exact ⟨A.line.flip.other (B.line.flip.blocked lo) (Y.flip.blocked lv),lo⟩
      rintro ⟨lf,lo⟩
      exact ⟨Y.other (A.line.rotate.rotate.flip.blocked lf) (X.rotate.flip.blocked lo),lo⟩
    exact p.through P I hz vl bl hs hj
  · have p : Spot T j l u := by
      intro x'
      rw [←h x']
      constructor
      · rintro ⟨ll,xu⟩
        exact ⟨ll,B.line.flip.other (A.line.flip.blocked ll) (X.flip.blocked xu)⟩
      rintro ⟨ll,of'⟩
      exact ⟨ll,X.other (B.line.rotate.rotate.flip.blocked of') (Y.rotate.flip.blocked ll)⟩
    exact p.through P I hz al ul hs hj
  exact h.through P I hz al bl hs hj

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.Bracket.conflict
