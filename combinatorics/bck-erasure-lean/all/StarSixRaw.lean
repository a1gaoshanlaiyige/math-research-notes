import StarSixDebt
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

theorem Wedge.raw (w : Wedge T G i) (h : Loose T G s) (hi : i ∈ s) :
    ∃ z ∈ G, ∃ e f, Meets T G i e f z := by
  obtain ⟨z,hz,x,hx,y,hy,a,ha,b,hb,l,r,q⟩ := w
  obtain ⟨zx,za,xa⟩ := q.hard_simple (h.clear _ hi) l
  obtain ⟨zy,zb,yb⟩ := q.flip.hard_simple (h.clear _ hi) r
  have A : ArmAt T G (tri z x a) z x a := ⟨hz,hx,ha,zx,za,xa,l,fun _ => Iff.rfl⟩
  have B : ArmAt T G (tri z y b) z y b := ⟨hz,hy,hb,zy,zb,yb,r,fun _ => Iff.rfl⟩
  refine ⟨_,hz,_,_,A.hits,B.hits,?_,A.here,B.here,_,A.rotate.here,
    Ne.symm zx,_,B.rotate.here,Ne.symm zy,q⟩
  intro eq
  obtain ⟨_,p⟩ := A.hits.through A.rotate.here (eq.symm ▸ B.rotate.here) ((q.essential (h.clear _ hi)).1)
  have on := (q i).mpr rfl
  have off := p.line.blocked on.2
  rw [on.1] at off
  contradiction

theorem Spot.hard_arm (p : Spot T i x y) (hs : Loose T G s) (hi : i ∈ s)
    (ha : a ∈ G) (hx : x ∈ G) (hb : b ∈ G) (line : Triple T a x b) :
    ArmAt T G (tri a x b) a x b := by
  obtain ⟨l,h,r⟩ := p.hard_simple (hs.clear _ hi) line
  exact ⟨ha,hx,hb,l,h,r,line,fun _ => Iff.rfl⟩

theorem Grid.distinct6 (g : Grid T U i) (J : Arena T U G)
    (hr : g.r ∈ G) (miss : ¬ Wedge T G i) :
    g.r ≠ g.w ∧ g.r ≠ g.v ∧ g.u ≠ g.w ∧ g.u ≠ g.v := by
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  exact ⟨fun t => miss ⟨_,b,_,r,_,u,_,x,_,y,t.symm ▸ g.left.rotate,g.bottom.flip,g.spot⟩,
    fun t => miss ⟨_,y,_,r,_,u,_,a,_,b,t.symm ▸ g.right.rotate,g.bottom.rotate,g.spot⟩,
    fun t => miss ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,t.symm ▸ g.left.flip,g.spot⟩,
    fun t => miss ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,t.symm ▸ g.right.flip,g.spot⟩⟩

theorem Spot.raw_star (P : Pool T G E) (I : Indexing T G E z d)
    (hz : z ∈ G) (p : Spot T i a b)
    (ha : a ∈ z::I.leaves) (hb : b ∈ z::I.leaves)
    (hs : Loose T G s) (hi : i ∈ s) : Wedge T G i := by
  have atI := (p i).mpr rfl
  rcases List.mem_cons.mp ha with rfl|u
  · rcases List.mem_cons.mp hb with h|v
    · exact False.elim ((p.essential (hs.clear _ hi)).1 h.symm)
    have f := ((I.adj P).mp v).off P atI.1
    exact False.elim (Bool.false_ne_true (f.symm.trans atI.2))
  have f := (I.adj P).mp u
  rcases List.mem_cons.mp hb with rfl|v
  · exact False.elim (Bool.false_ne_true ((f.off P atI.2).symm.trans atI.1))
  have g := (I.adj P).mp v
  obtain ⟨x,hx,h⟩ := f.line P
  obtain ⟨y,hy,l⟩ := g.line P
  exact ⟨z,hz,a,f.mem P,b,g.mem P,x,hx,y,hy,h,l,p⟩

theorem Pool.raw_through (P : Pool T G E) (hs : Loose T G s)
    (nd : r.Nodup) (sub : r ⊆ s) (live : ∀ i ∈ r, Through T G z i) :
    r.length ≤ Anchor.bin (deg E z) := by
  apply PairCharge.count r nd (arms E z) (fun i e f => Meets T G i e f z)
    (fun _ _ _ p => p.flip)
  · intro i hi
    obtain ⟨e,f,p⟩ := live _ hi
    exact ⟨e,in_arms.mpr ⟨(P.mem _).mpr p.first,p.ez⟩,
      f,in_arms.mpr ⟨(P.mem _).mpr p.second,p.fz⟩,p.diff,p⟩
  exact fun _ hi _ hj _ _ => Meets.unique hs (sub hi) (sub hj)

theorem Pool.raw_total (P : Pool T G E) (hs : Loose T G s) (nd : r.Nodup)
    (sub : r ⊆ s) (live : ∀ i ∈ r, Wedge T G i) :
    r.length ≤ tally G (fun v => Anchor.bin (deg E v)) := by
  apply tally_cover (R := fun i z => Through T G z i) nd
  · exact fun _ hi => (live _ hi).raw hs (sub hi)
  intro v _
  exact P.raw_through hs (List.filter_sublist.nodup nd) (fun _ h => sub (kept.mp h).1)
    (fun _ h => (kept.mp h).2)

theorem raw_fixed (J : Arena T U G) (P : Pool T G E)
    (hx : x ∈ G) (zero : deg E x = 0) :
    ∃ b : Bool, ∀ i, T.w i x = b := by
  have notall : ¬ G ⊆ [x] := by
    intro all
    have cap := size_of_subset J.conn.nd all
    have lo := J.big
    simp only [List.length_singleton] at cap
    omega
  obtain ⟨y,hy,a,ha,fa,b,hb,l⟩ := J.conn.cross [x] (by simp) (by simp [hx])
    (by simp) notall
  have eq := List.mem_singleton.mp hy
  subst y
  by_cases e : x = b
  · subst b
    refine ⟨false,fun i => ?_⟩
    have q := l i
    cases hx : T.w i x <;> cases ha : T.w i a <;> simp [hx,ha,one] at *
  by_cases d : a = b
  · subst b
    refine ⟨true,fun i => ?_⟩
    have q := l i
    cases hx : T.w i x <;> cases ha : T.w i a <;> simp [hx,ha,one] at *
  have A : ArmAt T G (tri x a b) x a b := ⟨hx,ha,hb,fun f => fa (by simp [f]),
     e,d,l,fun _ => Iff.rfl⟩
  have h : tri x a b ∈ arms E x := in_arms.mpr ⟨(P.mem _).mpr A.hits,A.here⟩
  have := List.length_pos_of_mem h
  unfold deg at zero
  omega

theorem raw_true (J : Arena T U G) (P : Pool T G E)
    (hx : x ∈ G) (zero : deg E x = 0) :
    ∀ i, T.w i x = true := by
  obtain ⟨b,v⟩ := raw_fixed J P hx zero
  cases b
  case true => exact v
  let V := keep G fun y => y = x ∨ ∀ i, T.w i y = true
  have nd : V.Nodup := List.filter_sublist.nodup J.conn.nd
  have sub : V ⊆ G := List.filter_sublist.subset
  have h : x ∈ V := kept.mpr ⟨hx,.inl rfl⟩
  have small : V.length ≤ 2 := by
    apply disjoint_charge V [false,true] (fun v b => ∀ i, T.w i v = b) nd
    · intro y hy
      rcases (kept.mp hy).2 with rfl|g
      · exact ⟨false,by simp,v⟩
      exact ⟨true,by simp,g⟩
    exact fun a ha b hb _ e f => P.sep a (sub ha) b (sub hb) (fun i => (e i).trans (f i).symm)
  have out : ¬ G ⊆ V := by
    intro all
    have cap := size_of_subset J.conn.nd all
    have := J.big
    omega
  obtain ⟨y,hy,a,ha,fa,b,hb,l⟩ := J.conn.cross V nd sub (List.length_pos_of_mem h) out
  have xa : x ≠ a := fun e => fa (e ▸ h)
  have eq : y = x := by
    apply Classical.byContradiction
    intro no
    have yt := (kept.mp hy).2.resolve_left no
    exact xa (P.sep _ hx _ ha fun i => (v i).trans (l.rotate.flip.blocked (yt i)).symm)
  subst y
  have xb : x ≠ b := by
    rintro rfl
    apply fa
    exact kept.mpr ⟨ha,.inr fun i => l.flip.other (v i) (v i)⟩
  have ab : a ≠ b := by
    rintro rfl
    have i : Fin t := ⟨0,Nat.lt_of_lt_of_le (by decide) J.large⟩
    have q := l i
    cases ha' : T.w i a <;> simp [one,v i,ha'] at q
  have A : ArmAt T G (tri x a b) x a b := ⟨hx,ha,hb,xa,xb,ab,l,fun _ => Iff.rfl⟩
  have g : tri x a b ∈ arms E x := in_arms.mpr ⟨(P.mem _).mpr A.hits,A.here⟩
  have := List.length_pos_of_mem g
  unfold deg at zero
  omega

end Erasure.Star
