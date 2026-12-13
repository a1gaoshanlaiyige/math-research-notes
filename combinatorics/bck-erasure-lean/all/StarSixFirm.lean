import StarSixWing
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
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
    (hz : z∈G) (hs : Loose T G s) (hj : j∈s)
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
    exact p.hard_through P I hz vl bl (hs.clear _ hj)
  · have p : Spot T j l u := by
      intro x'
      rw [←h x']
      constructor
      · rintro ⟨ll,xu⟩
        exact ⟨ll,B.line.flip.other (A.line.flip.blocked ll) (X.flip.blocked xu)⟩
      rintro ⟨ll,of'⟩
      exact ⟨ll,X.other (B.line.rotate.rotate.flip.blocked of') (Y.rotate.flip.blocked ll)⟩
    exact p.hard_through P I hz al ul (hs.clear _ hj)
  exact h.hard_through P I hz al bl (hs.clear _ hj)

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

theorem bracket_pay (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬ Wedge T G i)
    (J : Arena T U G)
    (two : (without E (arms E z)).length ≤ 2) :
    ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z), e≠f ∧
      Bracket T G (z::I.leaves) z i e f := by
  obtain ⟨g₀⟩ := hs.grid J.reps hi
  obtain ⟨g,hr,rn,wn⟩ := orient P I hz hs hi miss g₀ J (J.inside g₀ (hs.clear _ hi))
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.hard_arm hs hi x r a g.top.flip
  have B := g.spot.flip.hard_arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.hard_arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.hard_arm hs hi a v y g.right.flip
  obtain ⟨rw,rv,uw,uv⟩ := g.distinct6 J hr miss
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
  have hb := cen B.hits (different R B h₁.1 h₁.2 ((g.spot.essential (hs.clear _ hi)).1)) (different W B h₂.1 h₁.2 uw.symm)
  have hv := cen V.hits (different R V h₁.1 h₂.2 rv) (different W V h₂.1 h₂.2 ((g.otherSpot.essential (hs.clear _ hi)).1))
  have yz : g.y=z := Classical.byContradiction fun d => different B V h₁.2 h₂.2 uv
    (P.off hb hv B.rotate.rotate.here V.rotate.rotate.here (Ne.symm d))
  have inc {l} {x} (h : l ∈ arms E z) (q : l x) : x∈z::I.leaves := by
    by_cases d : x=z
    · exact List.mem_cons.mpr (.inl d)
    exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨d,_,(in_arms.mp h).1,(in_arms.mp h).2,q⟩))
  exact ⟨_,re,_,we,ne,_,_,_,_,_,_,_,R,W,yz ▸ g.bottom,yz ▸ g.right,rn,wn,
    inc hv V.here,inc hb B.here,inc hb B.rotate.here,inc hv V.rotate.here,g.spot,g.otherSpot,miss⟩

theorem firm (J : Arena T U G) (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (nd : s.Nodup)
    (two : (without E (arms E z)).length ≤ 2) :
    s.length ≤ Anchor.bin (deg E z)+(without E (arms E z)).length+
      Anchor.bin (without E (arms E z)).length := by
  obtain ⟨a,b,na,nb,sa,sb,l,g,o⟩ := partition s nd (Through T G z)
  have aa := P.raw_through hs na sa g
  obtain ⟨c,r,nc,nr,sc,sr,h,j,k⟩ := partition b nb (Across T G z E)
  have cc := mix P I hz hs nc (sc.trans sb) (fun _ t => o _ (sc t)) j
  have last : r.length ≤ Anchor.bin (without E (arms E z)).length := by
    apply PairCharge.count r nr (without E (arms E z))
      (fun i e f => e≠f ∧ (Charge T G i e f ∨ Bracket T G (z::I.leaves) z i e f))
    · rintro _ _ _ ⟨ne,⟨w,p⟩|p⟩
      · exact ⟨ne.symm,.inl ⟨_,p.flip⟩⟩
      exact ⟨ne.symm,.inr p.flip⟩
    · intro i hi
      have is := sb (sr hi)
      by_cases yes : Wedge T G i
      · obtain ⟨e,a,f,b,d,g⟩ := classify P hs is (o _ (sr hi)) (k _ hi) yes
        exact ⟨_,a,_,b,d,d,.inl g⟩
      obtain ⟨e,a,f,b,d,g⟩ := bracket_pay P I hz hs is yes J two
      exact ⟨_,a,_,b,d,d,.inr g⟩
    rintro _ hi _ hj _ _ ⟨d,⟨x,p⟩|p⟩ ⟨_,⟨y,q⟩|q⟩
    · have eq := Meets.axis P.sep p q
      subst y
      exact Meets.unique hs (sb (sr hi)) (sb (sr hj)) p q
    · exact False.elim (o _ (sr hi) (q.conflict P I hz hs (sb (sr hi)) p))
    · exact False.elim (o _ (sr hj) (p.conflict P I hz hs (sb (sr hj)) q))
    exact p.unique P d q
  omega

def price (a w d : Nat) :=
  let b := a-d
  let p := Anchor.bin d+b+Anchor.bin b
  let g := min p (d*(3*a-w)/2) + (2^(2*a+1-w)-1)
  if b ≤ 2 then min p g else g

theorem boundary (J : Arena T U G) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (hs : Loose T G s) (nd : s.Nodup)
    (mx : ∀ v∈G, deg E v ≤ deg E z)
    {a w : Nat} (cap : E.length≤a) (sz : w≤(window T G).length) :
    s.length ≤ price a w (deg E z) := by
  obtain ⟨b,c,bd,left,right,low⟩ := sparse_bounds J P hz mz hs nd mx
  have move := Nat.mul_le_mul_left (deg E z) sz
  have high := Nat.mul_le_mul_left (deg E z) (Nat.mul_le_mul_left 3 cap)
  have pay := Nat.pow_le_pow_right (n:=2) (by decide) (show 2*E.length+1-(window T G).length ≤
    2*a+1-w by omega)
  have h := Anchor.bin_mono (show b ≤ a-deg E z by omega)
  have rem : 2*c ≤ deg E z*(3*a-w) := by rw [Nat.mul_sub]; omega
  have g : s.length ≤ min (Anchor.bin (deg E z)+(a-deg E z)+Anchor.bin (a-deg E z))
      (deg E z*(3*a-w)/2) + (2^(2*a+1-w)-1) := by omega
  unfold price
  dsimp only
  split
  · rename_i e
    obtain ⟨I⟩ := P.index z
    have sum : deg E z + (without E (arms E z)).length = E.length :=
      omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
    have f := firm J P I hz hs nd (by omega)
    rw [show (without E (arms E z)).length=b by omega] at f
    omega
  exact g

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.boundary
