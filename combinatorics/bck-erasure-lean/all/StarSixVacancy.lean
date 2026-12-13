import StarSixPrice
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
set_option maxHeartbeats 900000
private theorem diffExit {u v : Fin n} (A : ArmAt T G e x u a)
    (B : ArmAt T G f y v b) (hu : T.w i u = true) (hv : T.w i v = true) (d : u ≠ v) :
    e ≠ f := by
  rintro rfl
  rcases (A.mark _).mp B.rotate.here with eq|eq|eq
  · exact Bool.false_ne_true ((A.line.blocked hu).symm.trans (eq ▸ hv))
  · exact d eq.symm
  exact Bool.false_ne_true ((A.line.rotate.rotate.flip.blocked hu).symm.trans (eq ▸ hv))

private theorem offExit (P : Pool T G E) (I : Indexing T G E z d) (A : ArmAt T G e x a b)
    (miss : a∉z::I.leaves) : e∈without E (arms E z) := by
  have p := (P.mem _).mpr A.hits
  have h : a ≠ z := fun eq => miss (List.mem_cons.mpr (.inl eq))
  exact omitted.mpr ⟨p, fun g => miss (List.mem_cons.mpr (.inr ((I.adj P).mpr
    ⟨h,_,p,(in_arms.mp g).2,A.rotate.here⟩)))⟩

private theorem rotateExit (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬ Wedge T G i) (g : Grid T U i)
    (J : Arena T U G) (hr : g.r∈G) :
    ∃ g : Grid T U i, g.r∈G ∧ g.r∉z::I.leaves ∧ g.w∉z::I.leaves := by
  obtain ⟨_,_,r,_,_,u,w,v⟩ := g.inside J.shut hr
  have rr : g.r∉z::I.leaves ∨ g.u∉z::I.leaves :=
    by by_cases l : g.r∈z::I.leaves; exact .inr fun b => miss (g.spot.raw_star P I hz l b hs hi); exact .inl l
  have ww : g.w∉z::I.leaves ∨ g.v∉z::I.leaves :=
    by by_cases l : g.w∈z::I.leaves; exact .inr fun b => miss (g.otherSpot.raw_star P I hz l b hs hi); exact .inl l
  rcases rr with hr|hu <;> rcases ww with hw|hv
  · exact ⟨g,r,hr,hw⟩
  · exact ⟨g.turn.back.turn,r,hr,hv⟩
  · exact ⟨g.back,u,hu,hw⟩
  exact ⟨g.back.turn.back.turn,u,hu,hv⟩

theorem vacancy (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬ Wedge T G i)
    (J : Arena T U G)
    :
    ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z), e≠f ∧
      (∀ j∈s, Charge T G j e f → Through T G z j) := by
  obtain ⟨g₀⟩ := hs.grid J.reps hi
  obtain ⟨g,hr,rn,wn⟩ := rotateExit P I hz hs hi miss g₀ J (J.inside g₀ (hs.clear _ hi))
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.hard_arm hs hi x r a g.top.flip
  have B := g.spot.flip.hard_arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.hard_arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.hard_arm hs hi a v y g.right.flip
  obtain ⟨rw,rv,uw,uv⟩ := g.distinct6 J hr miss
  have re := offExit P I R rn
  have we := offExit P I W wn
  have ne := diffExit R W h₁.1 h₂.1 rw
  let e := tri g.x g.r g.a
  let f := tri g.x g.w g.b
  have sep (e f : Edge n) (A : Ordinary T G e) (B : Ordinary T G f) (h : ∀v, e v → f v → False)
      (a : e∈without E (arms E z)) (b : f∉arms E z) :
      ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z), e≠f ∧
       (∀ j∈s, Charge T G j e f → Through T G z j) := by
    have nn : e≠f := by
      obtain ⟨v,_,_,C⟩ := A
      exact fun eq => h _ C.here (eq ▸ C.here)
    refine ⟨_,a,_,omitted.mpr ⟨(P.mem _).mpr B,b⟩,nn,?_⟩
    rintro _ _ ⟨_,p⟩
    exact False.elim (h _ p.ez p.fz)
  have xy : g.x ≠ g.y := fun h =>
    miss ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,h.symm ▸ g.bottom.rotate,g.spot⟩
  have ab : g.a ≠ g.b := fun h =>
    miss ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,h.symm ▸ g.bottom.flip,g.spot⟩
  by_cases hb : tri g.b g.u g.y ∈ arms E z
  · by_cases hv : tri g.a g.v g.y ∈ arms E z
    · have c : Bracket T G (z::I.leaves) z i e f := by
        have yz : g.y=z := Classical.byContradiction fun d => diffExit B V h₁.2 h₂.2 uv
          (P.off hb hv B.rotate.rotate.here V.rotate.rotate.here (Ne.symm d))
        have inc {l} {x} (h : l ∈ arms E z) (q : l x) : x∈z::I.leaves := by
          by_cases d : x=z
          · exact List.mem_cons.mpr (.inl d)
          exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨d,_,(in_arms.mp h).1,(in_arms.mp h).2,q⟩))
        exact ⟨_,_,_,_,_,_,_,R,W,yz ▸ g.bottom,yz ▸ g.right,rn,wn,
          inc hv V.here,inc hb B.here,inc hb B.rotate.here,inc hv V.rotate.here,g.spot,g.otherSpot,miss⟩
      refine ⟨_,re,_,we,ne,?_⟩
      rintro j hj ⟨w,m⟩
      exact c.conflict P I hz hs hj m
    apply sep _ _ W.hits V.hits _ we hv
    intro t ht vt
    have fw := W.line.blocked h₂.1
    have fb := W.line.rotate.rotate.flip.blocked h₂.1
    have fa := V.line.blocked h₂.2
    have fy := V.line.rotate.rotate.flip.blocked h₂.2
    have f := (g.otherSpot.essential (hs.clear _ hi)).1
    have xa := R.xb
    have by' := B.xb
    have u := (W.mark t).mp ht
    have v := (V.mark t).mp vt
    grind
  apply sep _ _ R.hits B.hits _ re hb
  intro t ht vt
  have fx := R.line.blocked h₁.1
  have fa := R.line.rotate.rotate.flip.blocked h₁.1
  have fb := B.line.blocked h₁.2
  have fy := B.line.rotate.rotate.flip.blocked h₁.2
  have f := (g.spot.essential (hs.clear _ hi)).1
  have xb := W.xb
  have ay := V.xb
  have j := (R.mark t).mp ht
  have l := (B.mark t).mp vt
  grind

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.vacancy
