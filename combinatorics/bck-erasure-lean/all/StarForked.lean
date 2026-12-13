import StarBarrierNine
import StarPulseFour
import StarNineStart

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}

/-- A live connected block that still needs the extra quadratic slot
    has a terminal line in every nontrivial connected subblock. -/
theorem Costly.budget {U : List (Fin n)} (u : Costly T G k) (cc : Connected T U) (sub : U ⊆ G)
    (P : Pool T G E) : 2*(within E U).length+1 ≤ U.length := by
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos cc.pos
  by_cases done : U ⊆ [x]
  · have empty : within E U = [] := by
      apply List.eq_nil_iff_forall_not_mem.mpr
      intro e he
      obtain ⟨h,seen⟩ := within_mem.mp he
      obtain ⟨r,a,b,l⟩ := (P.mem _).mp h
      exact l.xa ((List.mem_singleton.mp (done (seen _ l.here))).trans
        (List.mem_singleton.mp (done (seen _ l.rotate.here))).symm)
    rw [empty,List.length_nil];exact cc.pos
  obtain ⟨z,hz,a,ha,_,b,hb,l⟩ := cc.cross [x] (by simp) (by simp [hx]) (by simp) done
  have zx := List.mem_singleton.mp hz
  subst z
  have f := u.start (sub hx) (sub ha) (sub hb) l
  obtain ⟨r,hr,w,hw,c,hc,g,tip⟩ := f.terminal u sub List.mem_cons_self hx ha hb l
    (l.widen (u.live _ (sub ha)) (u.live _ (sub hb)))
  have rw' := g.distinct (u.live _ (sub hr))
  have rc := g.flip.distinct (u.live _ (sub hr))
  have wc := g.rotate.distinct (u.live _ (sub hw))
  have len := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at len
  have price := Costly.budget u (tip.reduce cc hr hw hc rw' rc)
    (fun _ h => sub (omitted.mp h).1) P
  let R := tri r w c
  have line : ArmAt T G R r w c := ⟨sub hr,sub hw,sub hc,rw',rc,wc,g,fun _ => Iff.rfl⟩
  have all : within E U ⊆ R::within E (without U [w,c]) := by
    intro e he
    obtain ⟨ee,inside⟩ := within_mem.mp he
    have o := (P.mem e).mp ee
    by_cases h : e=R
    · exact List.mem_cons.mpr (.inl h)
    apply List.mem_cons_of_mem
    refine within_mem.mpr ⟨ee,?_⟩
    intro y hy
    refine omitted.mpr ⟨inside _ hy,?_⟩
    intro b
    obtain ⟨a,d,A⟩ := o.at_vertex hy
    have ja := tip y b a (inside _ A.rotate.here) d (inside _ A.rotate.rotate.here) A.line
    have ry : R y := (line.mark _).mpr (.inr (by simpa using b))
    have ra : R a := (line.mark _).mpr (by simpa using ja)
    exact h (P.sep.unique o line.hits hy A.rotate.here ry ra A.xa)
  have total := size_of_subset (within_nd P U) all
  rw [List.length_cons] at total
  omega
termination_by U.length
decreasing_by
  have nlem := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at nlem
  omega

theorem Giant.unit_odd (J : Giant T U G k) (P : Pool T G E)
    (Z : Tight T G k) (chart : ChartOn T (List.finRange t) G D) (dk : D.length ≤ k)
    (odd : G.length=2*k+1) (strong : Anchor.bin k+1 < t)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+2 < t) : E.length ≤ k := by
  by_cases opt : ∃ y ∈ G, Silent T y
  · obtain ⟨y,hy,sy⟩ := opt
    have := Z.unit_start J.conn P hy sy J.size
    omega
  have u : Costly T G k := by
    refine ⟨fun _ h s => opt ⟨_,h,s⟩,P.sep,J.conn,⟨_,chart,dk⟩,?_⟩
    intro cheap
    have len := omit_len J.reps.nd J.conn.nd J.sub
    have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
    rw [List.length_finRange] at ub
    have openAll : Shut T U U := fun _ _ _ h _ _ _ => h
    have localG : Shut T U (without U G) := openAll.minus J.shut (List.Subset.refl U)
    have size := J.left
    obtain ⟨b,work,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
      (omit_sub _ _) (omit_nd _ J.reps.nd)
      (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
    have bound := Cost.bound J.reps ((cheap.cost U).join work (omit_cover U G) J.shut)
      (P1.Ordered.indices t)
    rw [List.length_finRange] at bound
    omega
  have su : E ⊆ within E G :=
    fun _ h => within_mem.mpr ⟨h,fun _ g => ((P.mem _).mp h).in_G g⟩
  have total := size_of_subset P.nd su
  have low := u.budget J.conn (List.Subset.refl _) P
  omega
end Erasure.Star
#print axioms Erasure.Star.Giant.unit_odd
