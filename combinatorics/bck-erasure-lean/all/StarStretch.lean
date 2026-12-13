import StarForked
import StarLimit

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E L R : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}

theorem Connected.stretch {V : List (Fin n)} (cc : Connected T G) (P : Pool T G E)
    (live : ∀ x ∈ G, ¬Silent T x)
    (nd : V.Nodup) (sub : V ⊆ G) (pos : 0<V.length) :
    G.length+2*(within E V).length ≤ V.length+2*E.length := by
  by_cases done : G ⊆ V
  · have := size_of_subset cc.nd done
    have := size_of_subset (within_nd P V) (show within E V ⊆ E from List.filter_sublist.subset)
    omega
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := cc.cross V nd sub pos done
  have c : ArmAt T G (tri x a b) x a b :=
    ⟨sub hx,ha,hb,l.distinct (live _ (sub hx)),l.flip.distinct (live _ (sub hx)),
      l.rotate.distinct (live _ ha),l,fun _ => Iff.rfl⟩
  let X := if b ∈ V then a::V else b::a::V
  have old : V ⊆ X := by unfold X;split <;> simp
  have nx : X.Nodup := by unfold X;split <;> simp_all [c.ab.symm]
  have sg : X ⊆ G := by unfold X;split <;> simp [ha,hb,sub]
  have mem : a ∈ X ∧ b ∈ X := by unfold X;split <;> simp_all
  have plus : V.length < X.length ∧ X.length ≤ V.length+2 := by
    unfold X;split <;> simp <;> omega
  have prev := cc.stretch P live nx sg (by omega)
  have more : (within E V).length < (within E X).length := by
    apply strict_sub (within_nd P V)
    · intro e he
      obtain ⟨m,h⟩ := within_mem.mp he
      exact within_mem.mpr ⟨m,fun _ v => old (h _ v)⟩
    intro inc
    have mx : tri x a b ∈ within E X := by
      refine within_mem.mpr ⟨(P.mem _).mpr c.hits,?_⟩
      intro u hu
      rcases hu with rfl|rfl|rfl
      · exact old hx
      · exact mem.1
      exact mem.2
    exact fa ((within_mem.mp (inc mx)).2 _ c.rotate.here)
  omega
termination_by G.length - V.length
decreasing_by
  have := strict_sub nd sub done
  split <;> simp only [List.length_cons] <;> omega

def Opposing (L R : List (Edge n)) : Prop :=
  (∀ e ∈ L, e ∉ R) ∧ (∀ e ∈ L, ∀ x, e x → ∃ f ∈ R, f x)

theorem Opposing.lower (h : Opposing L R) (P : Pool T G E)
    (sL : L ⊆ E) (sR : R ⊆ E) (he : e ∈ L) : 3 ≤ R.length := by
  obtain ⟨x,y,z,c⟩ := (P.mem _).mp (sL he)
  apply disjoint_charge [x,y,z] R (fun u f => f u ∧ f ∈ R) (by simp [c.xa,c.xb,c.ab])
  · intro u hu
    obtain ⟨f,hf,p⟩ := h.2 _ he u ((c.mark _).mpr (by simpa using hu))
    exact ⟨f,hf,p,hf⟩
  intro u hu v hv f p q
  apply Classical.byContradiction
  intro ne
  have eq := P.sep.unique c.hits ((P.mem f).mp (sR p.2)) ((c.mark _).mpr (by simpa using hu))
    ((c.mark _).mpr (by simpa using hv)) p.1 q.1 ne
  exact h.1 _ he (eq.symm ▸ p.2)

theorem Opposing.size (h : Opposing L R) (g : Opposing R L)
    (P : Pool T G E) (cc : Connected T G) (live : ∀ x ∈ G, ¬Silent T x)
    (sL : L ⊆ E) (sR : R ⊆ E) (nl : L.Nodup) (nr : R.Nodup)
    (he : e ∈ L) (cap : 2*E.length ≤ G.length+3) :
    L.length = 3 ∧ R.length=3 ∧
      ∃ V ⊆ G, V.Nodup ∧ V.length=9 ∧
       (∀ x, x ∈ V ↔ ∃ l ∈ L, l x) ∧ (∀ x, x ∈ V ↔ ∃ r ∈ R, r x) := by
  let V := keep G (fun x => ∃ e ∈ L, e x)
  have sub : V ⊆ G := List.filter_sublist.subset
  have nd : V.Nodup := List.filter_sublist.nodup cc.nd
  have left (x) : x ∈ V ↔ ∃ l ∈ L, l x :=
    ⟨fun u => (kept.mp u).2,fun p => by
      obtain ⟨f,hf,q⟩ := p
      exact kept.mpr ⟨((P.mem _).mp (sL hf)).in_G q,_,hf,q⟩⟩
  have right (x) : x ∈ V ↔ ∃ r ∈ R, r x := by
    rw [left]
    constructor
    · rintro ⟨l,hl,ex⟩;exact h.2 _ hl _ ex
    rintro ⟨r,hr,ex⟩;exact g.2 _ hr _ ex
  obtain ⟨x,y,z,c⟩ := (P.mem _).mp (sL he)
  have pos := List.length_pos_of_mem ((left x).mpr ⟨e,he,c.here⟩)
  have nx : (L++R).Nodup := List.nodup_append.mpr ⟨nl,nr,fun _ hh _ gg eq => h.1 _ hh (eq.symm ▸ gg)⟩
  have ss : L++R ⊆ within E V := by
    intro u hu
    rcases List.mem_append.mp hu with a|b
    · exact within_mem.mpr ⟨sL a,fun y p => (left _).mpr ⟨_,a,p⟩⟩
    exact within_mem.mpr ⟨sR b,fun y p => (right _).mpr ⟨_,b,p⟩⟩
  have b := size_of_subset nx ss
  rw [List.length_append] at b
  have upper := cc.stretch P live nd sub pos
  have cv (L) (sb : L ⊆ E) (f : ∀ x, x ∈ V ↔ ∃ l ∈ L, l x) : V.length ≤ 3*L.length := by
    have v := tally_cover (r:=V) (l:=L) (R:=fun x e => e x) nd
      (fun x p => (f _).mp p) (fun _ => 3) (fun e he => ((P.mem _).mp (sb he)).small nd)
    rw [tally_const,Nat.mul_comm] at v
    exact v
  have a := cv L sL left
  have d := cv R sR right
  have r := h.lower P sL sR he
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos (show 0<R.length by omega)
  have l := g.lower P sR sL hj
  exact ⟨by omega,by omega,_,sub,nd,by omega,left,right⟩
end Erasure.Star
#print axioms Erasure.Star.Opposing.size
