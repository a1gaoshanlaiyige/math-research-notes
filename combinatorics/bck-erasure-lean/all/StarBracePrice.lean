import StarBracket
import StarWingCharge
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit

private theorem different {u v : Fin n} (A : ArmAt T G e x u a)
    (B : ArmAt T G f y v b) (hu : T.w i u = true) (hv : T.w i v = true) (d : u ≠ v) :
    e ≠ f := by
  rintro rfl
  rcases (A.mark _).mp B.rotate.here with eq|eq|eq
  · exact Bool.false_ne_true ((A.line.blocked hu).symm.trans (eq ▸ hv))
  · exact d eq.symm
  exact Bool.false_ne_true ((A.line.rotate.rotate.flip.blocked hu).symm.trans (eq ▸ hv))

private theorem offB (P : Pool T G E) (I : Indexing T G E z d) (A : ArmAt T G e x a b)
    (miss : a∉z::I.leaves) : e∈without E (arms E z) := by
  have p := (P.mem _).mpr A.hits
  have h : a ≠ z := fun eq => miss (List.mem_cons.mpr (.inl eq))
  exact omitted.mpr ⟨p, fun g => miss (List.mem_cons.mpr (.inr ((I.adj P).mpr
    ⟨h,_,p,(in_arms.mp g).2,A.rotate.here⟩)))⟩

private theorem orient (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Sparse T s) (hi : i∈s) (miss : ¬ Wedge T G i) (g : Grid T U i)
    (J : Giant T U G k) (hr : g.r∈G) :
    ∃ g : Grid T U i, g.r∈G ∧ g.r∉z::I.leaves ∧ g.w∉z::I.leaves := by
  obtain ⟨_,_,r,_,_,u,w,v⟩ := g.inside J.shut hr
  have rr : g.r∉z::I.leaves ∨ g.u∉z::I.leaves :=
    by by_cases l : g.r∈z::I.leaves; exact .inr fun b => miss (g.spot.star P I hz l b hs hi); exact .inl l
  have ww : g.w∉z::I.leaves ∨ g.v∉z::I.leaves :=
    by by_cases l : g.w∈z::I.leaves; exact .inr fun b => miss (g.otherSpot.star P I hz l b hs hi); exact .inl l
  rcases rr with hr|hu <;> rcases ww with hw|hv
  · exact ⟨g,r,hr,hw⟩
  · exact ⟨g.turn.back.turn,r,hr,hv⟩
  · exact ⟨g.back,u,hu,hw⟩
  exact ⟨g.back.turn.back.turn,u,hu,hv⟩

theorem bracket_pay (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Sparse T s) (hi : i∈s) (miss : ¬ Wedge T G i)
    (J : Giant T U G k) (small : (without U G).length ≤ 3)
    (two : (without E (arms E z)).length ≤ 2) :
    ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z), e≠f ∧
      Bracket T G (z::I.leaves) z i e f := by
  obtain ⟨g₀⟩ := hs.grid J.reps hi
  obtain ⟨g,hr,rn,wn⟩ := orient P I hz hs hi miss g₀ J (g₀.sparse_inside J small hs hi)
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.arm hs hi x r a g.top.flip
  have B := g.spot.flip.arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.arm hs hi a v y g.right.flip
  obtain ⟨rw,rv,uw,uv⟩ := g.separate J hr miss
  have re := offB P I R rn
  have we := offB P I W wn
  have ne := different R W h₁.1 h₂.1 rw
  let e := tri g.x g.r g.a
  let f := tri g.x g.w g.b
  have cen {l} (o : Ordinary T G l) (d₁ : e ≠ l) (d₂ : f ≠ l) : l ∈ arms E z := by
    apply Classical.byContradiction
    intro h
    have sz := size_of_subset (show [e,f,l].Nodup by simp [d₁,d₂,show e≠f from ne])
      (show [e,f,l] ⊆ without E (arms E z) by
        exact List.cons_subset.mpr ⟨re,List.cons_subset.mpr ⟨we,List.cons_subset.mpr
          ⟨omitted.mpr ⟨(P.mem _).mpr o,h⟩,by simp⟩⟩⟩)
    simp at sz
    omega
  have hb := cen B.hits (different R B h₁.1 h₁.2 (g.spot.ne hs hi)) (different W B h₂.1 h₁.2 uw.symm)
  have hv := cen V.hits (different R V h₁.1 h₂.2 rv) (different W V h₂.1 h₂.2 (g.otherSpot.ne hs hi))
  have yz : g.y=z := Classical.byContradiction fun d => different B V h₁.2 h₂.2 uv
    (P.off hb hv B.rotate.rotate.here V.rotate.rotate.here (Ne.symm d))
  have inc {l} {x} (h : l ∈ arms E z) (q : l x) : x∈z::I.leaves := by
    by_cases d : x=z
    · exact List.mem_cons.mpr (.inl d)
    exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨d,_,(in_arms.mp h).1,(in_arms.mp h).2,q⟩))
  exact ⟨_,re,_,we,ne,_,_,_,_,_,_,_,R,W,yz ▸ g.bottom,yz ▸ g.right,rn,wn,
    inc hv V.here,inc hb B.here,inc hb B.rotate.here,inc hv V.rotate.here,g.spot,g.otherSpot,miss⟩

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.bracket_pay
