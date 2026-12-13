import StarPlain
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


theorem Spot.essential {a b} (sp : Spot T i a b) (good : ¬Plain T i) :
    a ≠ b ∧ ∃ j, T.w j a = false := by
  constructor
  · intro e
    subst b
    exact good (.inr ⟨a,fun j => ⟨fun h => ((sp j).mp ⟨h,h⟩).symm,
      fun h => ((sp j).mpr h.symm).1⟩⟩)
  apply Classical.byContradiction
  intro no
  exact good (.inr ⟨b,fun j => ⟨fun h => ((sp j).mp ⟨by
    cases p : T.w j a
    · exact False.elim (no ⟨_,p⟩)
    rfl,h⟩).symm, fun h => ((sp j).mpr h.symm).2⟩⟩)

theorem Spot.hard_simple (e : Spot T i x y) (h : ¬Plain T i)
    (l : Triple T z x a) : z ≠ x ∧ z ≠ a ∧ x ≠ a := by
  have hx := ((e i).mpr rfl).1
  have f := l.blocked hx
  have g := l.rotate.rotate.flip.blocked hx
  obtain ⟨j,hj⟩ := (e.essential h).2
  refine ⟨fun q => by rw [q,hx] at f; contradiction,?_,fun q => by rw [←q,hx] at g; contradiction⟩
  intro q
  have p := l j
  rw [q,hj] at p
  cases ha : T.w j a <;> simp [one,ha] at p

theorem Spot.hard_through (P : Pool T G E) (I : Indexing T G E z d)
    (hz : z ∈ G) (p : Spot T i a b)
    (ha : a ∈ z::I.leaves) (hb : b ∈ z::I.leaves)
    (hs : ¬Plain T i) : Through T G z i := by
  have atI := (p i).mpr rfl
  rcases List.mem_cons.mp ha with rfl|u
  · rcases List.mem_cons.mp hb with h|v
    · exact False.elim ((p.essential hs).1 h.symm)
    have f := ((I.adj P).mp v).off P atI.1
    exact False.elim (Bool.false_ne_true (f.symm.trans atI.2))
  have f := (I.adj P).mp u
  rcases List.mem_cons.mp hb with rfl|v
  · exact False.elim (Bool.false_ne_true ((f.off P atI.2).symm.trans atI.1))
  have g := (I.adj P).mp v
  obtain ⟨u,hu,l⟩ := f.line P
  obtain ⟨v,hv,r⟩ := g.line P
  have hx := f.mem P
  have hy := g.mem P
  have q := p
  have h := hs
  obtain ⟨zx,za,xa⟩ := q.hard_simple h l
  obtain ⟨zy,zb,yb⟩ := q.flip.hard_simple h r
  have A : ArmAt T G (tri z a u) z a u := ⟨hz,hx,hu,zx,za,xa,l,fun _ => Iff.rfl⟩
  have B : ArmAt T G (tri z b v) z b v := ⟨hz,hy,hv,zy,zb,yb,r,fun _ => Iff.rfl⟩
  refine ⟨_,_,A.hits,B.hits,?_,A.here,B.here,_,A.rotate.here,
    Ne.symm zx,_,B.rotate.here,Ne.symm zy,q⟩
  intro eq
  obtain ⟨_,p⟩ := A.hits.through A.rotate.here (eq.symm ▸ B.rotate.here) ((q.essential h).1)
  have on := (q i).mpr rfl
  have off := p.line.blocked on.2
  rw [on.1] at off
  contradiction

theorem Grid.hard_inside (g : Grid T U i) (J : Giant T U G k)
    (small : (without U G).length ≤ 3) (hs : ¬Plain T i) :
    g.r ∈ G := by
  apply Classical.byContradiction
  intro hr
  have off : g.u ∉ G := fun h => hr ((Form.link g _ J.shut).mpr h)
  have ox : g.x ∉ G := fun h => hr (J.shut _ h _ g.memR _ g.memA g.top.flip)
  have oa : g.a ∉ G := fun h => hr (J.shut _ h _ g.memR _ g.memX g.top.rotate)
  obtain ⟨xr,xa,ra⟩ := g.spot.hard_simple hs g.top.flip
  have ru := (g.spot.essential hs).1
  have on := (g.spot i).mpr rfl
  have xu : g.x ≠ g.u := by
    have f := g.top.flip.blocked on.1
    intro e
    rw [e,on.2] at f
    contradiction
  have au : g.a ≠ g.u := by
    have f := g.top.rotate.blocked on.1
    intro e
    rw [e,on.2] at f
    contradiction
  have nd : [g.x,g.r,g.a,g.u].Nodup := by simp [xr,xa,xu,ra,ru,au]
  have sub : [g.x,g.r,g.a,g.u] ⊆ without U G := by
    intro a h
    simp at h
    rcases h with rfl|rfl|rfl|rfl
    · exact omitted.mpr ⟨g.memX,ox⟩
    · exact omitted.mpr ⟨g.memR,hr⟩
    · exact omitted.mpr ⟨g.memA,oa⟩
    · exact omitted.mpr ⟨g.memU,off⟩
  have h := size_of_subset nd sub
  simp only [List.length_cons,List.length_nil] at h
  omega


theorem Giant.star_plain (J : Giant T U G k) (P : Pool T G E) (I : Indexing T G E z d)
    (hz : z ∈ G) (size : G.length=2*d+1) (small : (without U G).length ≤ 3)
    (i : Fin t) (h : ¬Plain T i) : Through T G z i := by
  rcases J.reps.row i with ⟨x,_,a,_,b,_,l⟩|hg
  · exact False.elim (h (.inl ⟨_,_,_,l⟩))
  obtain ⟨g⟩ := hg
  have hr := g.hard_inside J small h
  have hu := g.link _ J.shut hr
  have e := I.expose P hz
  have cover : G ⊆ z::I.leaves := by
    have L := omit_len J.conn.nd e.nd e.sub
    change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at L
    rw [List.length_cons,I.len] at L
    have emp := List.length_eq_zero_iff.mp (show (without G (z::I.leaves)).length = 0 by omega)
    exact fun x hx => Classical.byContradiction fun u =>
      List.not_mem_nil (emp ▸ omitted.mpr (show x ∈ G ∧ x ∉ z::I.leaves from ⟨hx,u⟩))
  exact g.spot.hard_through P I hz (cover hr) (cover hu) h

end Erasure.Star
#print axioms Erasure.Star.Giant.star_plain
