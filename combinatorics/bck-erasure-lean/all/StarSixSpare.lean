import StarSixVacancy
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice

theorem spare (nd : r.Nodup) (extra : i∉r) (Q : Fin t → Edge n → Edge n → Prop)
    (flip : ∀ j p q, Q j p q → Q j q p)
    (live : ∀ j∈r, ∃ e∈L, ∃ f∈L, e≠f ∧ Q j e f)
    (only : ∀ j∈r, ∀l∈r, ∀ p q, Q j p q → Q l p q → j=l)
    (he : e∈L) (hf : f∈L) (ne : e≠f) (none : ∀ j∈r, ¬Q j e f) :
    r.length+1 ≤ Anchor.bin L.length := by
  let Z := fun j p q => (j=i ∧ ((p=e ∧ q=f) ∨ (p=f ∧ q=e))) ∨ j∈r ∧ Q j p q
  change (i::r).length ≤ _
  apply PairCharge.count _ (List.nodup_cons.mpr ⟨extra,nd⟩) _ Z
  · rintro j p q (⟨ji,⟨a,b⟩|⟨a,b⟩⟩|⟨h,l⟩)
    · exact .inl ⟨ji,.inr ⟨b,a⟩⟩
    · exact .inl ⟨ji,.inl ⟨b,a⟩⟩
    exact .inr ⟨h,flip _ _ _ l⟩
  · intro j hj
    rcases List.mem_cons.mp hj with rfl|h
    · exact ⟨_,he,_,hf,ne,.inl ⟨rfl,.inl ⟨rfl,rfl⟩⟩⟩
    obtain ⟨p,hp,q,hq,d,c⟩ := live j h
    exact ⟨_,hp,_,hq,d,.inr ⟨h,c⟩⟩
  have off (j) (h:j∈r) (p q) (c:Q j p q) : ¬((p=e ∧ q=f) ∨ (p=f ∧ q=e)) := by
    rintro (⟨rfl,rfl⟩|⟨rfl,rfl⟩)
    · exact none _ h c
    exact none _ h (flip _ _ _ c)
  rintro j _ l _ p q (⟨jj,jp⟩|⟨hj,cj⟩) (⟨ll,lp⟩|⟨hl,cl⟩)
  · exact jj.trans ll.symm
  · exact False.elim (off _ hl _ _ cl jp)
  · exact False.elim (off _ hj _ _ cj lp)
  exact only _ hj _ hl _ _ cj cl

theorem strict_mix (J : Arena T U G) (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬Wedge T G i)
    (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i) :
    r.length+1 ≤ Anchor.bin (deg E z) + (without E (arms E z)).length +
      Anchor.bin (without E (arms E z)).length := by
  obtain ⟨a,b,na,nb,sa,sb,l,i₀,o⟩ := partition r nd (Through T G z)
  have aa := P.raw_through hs na (sa.trans sub) i₀
  obtain ⟨c,e,nc,ne,sc,se,h,j,k⟩ := partition b nb (Across T G z E)
  have cc := mix P I hz hs nc (sc.trans (sb.trans sub)) (fun _ t => o _ (sc t)) j
  obtain ⟨u,hu,v,hv,d,g⟩ := vacancy P I hz hs hi miss J
  have extra : i∉e := fun f => miss (wed _ (sb (se f)))
  have last : e.length+1 ≤ Anchor.bin (without E (arms E z)).length := by
    refine spare ne extra (Charge T G) ?_ ?_ ?_ hu hv d ?_
    · rintro _ _ _ ⟨_,p⟩
      exact ⟨_,p.flip⟩
    · exact fun _ h => classify P hs (sub (sb (se h))) (o _ (se h)) (k _ h) (wed _ (sb (se h)))
    · rintro _ hi _ hj _ _ ⟨x,p⟩ ⟨y,q⟩
      have eq := Meets.axis P.sep p q
      subst y
      exact Meets.unique hs (sub (sb (se hi))) (sub (sb (se hj))) p q
    exact fun _ f c => o _ (se f) (g _ (sub (sb (se f))) c)
  omega

theorem corner (J : Arena T U G) (P : Pool T G E)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬Wedge T G i) :
    ∃ x∈G, ∃ y∈G, x≠y ∧ ∃ e∈arms E x, ∃ f∈arms E x, e≠f ∧
      (∀ j∈s, Meets T G j e f x → Through T G y j) := by
  obtain ⟨g⟩ := hs.grid J.reps hi
  have hr := J.inside g (hs.clear _ hi)
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.hard_arm hs hi x r a g.top.flip
  have B := g.spot.flip.hard_arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.hard_arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.hard_arm hs hi a v y g.right.flip
  have rw := (g.distinct6 J hr miss).1
  have ne : tri g.x g.r g.a ≠ tri g.x g.w g.b := by
    intro eq
    have h := (R.mark _).mp (eq.symm ▸ W.rotate.here)
    have fx := R.line.blocked h₁.1
    have fa := R.line.rotate.rotate.flip.blocked h₁.1
    grind
  have xy : g.x ≠ g.y := fun h =>
    miss ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,h.symm ▸ g.bottom.rotate,g.spot⟩
  obtain ⟨I⟩ := P.index g.y
  have inc {l} {x} (h : Ordinary T G l) (q : l x) (k : l g.y) : x∈g.y::I.leaves := by
    by_cases d : x=g.y
    · exact List.mem_cons.mpr (.inl d)
    exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨d,_,(P.mem _).mpr h,k,q⟩))
  have ul := inc B.hits B.rotate.here B.rotate.rotate.here
  have vl := inc V.hits V.rotate.here V.rotate.rotate.here
  have bracket : Bracket T G (g.y::I.leaves) g.y i (tri g.x g.r g.a) (tri g.x g.w g.b) :=
    ⟨_,_,_,_,_,_,_,R,W,g.bottom,g.right,fun h => miss (g.spot.raw_star P I y h ul hs hi),
      fun h => miss (g.otherSpot.raw_star P I y h vl hs hi),inc V.hits V.here V.rotate.rotate.here,
      inc B.hits B.here B.rotate.rotate.here,ul,vl,g.spot,g.otherSpot,miss⟩
  exact ⟨_,x,_,y,xy,_,in_arms.mpr ⟨(P.mem _).mpr R.hits,R.here⟩,
    _,in_arms.mpr ⟨(P.mem _).mpr W.hits,W.here⟩,ne,fun _ hj m => bracket.conflict P I y hs hj m⟩
end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.corner
