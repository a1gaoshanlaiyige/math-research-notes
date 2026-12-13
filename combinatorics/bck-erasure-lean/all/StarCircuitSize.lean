import StarSevenStart
import StarEdgeCase
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit
theorem active_size (J : Giant T U G k) (P : Pool T G E) (Z : Tight T G d)
    (gg : 2≤G.length) (upper : G.length ≤ 2*d+2)
    (pos : 0<t) (hz : z∈G) (mz : Mutable T z) :
    G.length ≤ (window T G).length+1 ∧
      (G.length ≤ (window T G).length ∨ E.length+d+2≤G.length) := by
  let L := window T G
  have nd : L.Nodup := List.filter_sublist.nodup J.conn.nd
  have low : G.length ≤ L.length+1 := by
    have sz := omit_len J.conn.nd nd (show L⊆G from List.filter_sublist.subset)
    have yes {x} (hx : x ∈ without G L) (i) : T.w i x = true := by
      cases b : T.w i x
      · exact False.elim ((omitted.mp hx).2 (in_window.mpr ⟨(omitted.mp hx).1,_,b⟩))
      rfl
    have bound := disjoint_charge (without G L) [true] (fun x b => ∀ i, T.w i x=b)
      (omit_nd L J.conn.nd) (fun _ h => ⟨true,by simp,yes h⟩)
      (fun _ h _ g _ a c => P.sep _ (omitted.mp h).1 _ (omitted.mp g).1 (fun i => (a i).trans (c i).symm))
    rw [List.length_singleton] at bound
    omega
  refine ⟨low,?_⟩
  by_cases yes : G.length≤L.length
  · exact .inl yes
  right
  obtain ⟨x,hx,hole⟩ : ∃ x∈G, x∉L :=
    Classical.byContradiction fun h => yes (size_of_subset J.conn.nd
      (fun x hx => Classical.byContradiction fun he => h ⟨x,hx,he⟩))
  have const (i) : T.w i x = true := by
    cases b : T.w i x
    · exact False.elim (hole (in_window.mpr ⟨hx,_,b⟩))
    rfl
  have no : ¬G ⊆ [x] := fun h => by
    have l := size_of_subset J.conn.nd h
    rw [List.length_singleton] at l
    omega
  obtain ⟨a,ha,y,hy,_,b,_,l⟩ := J.conn.cross [x] (by simp) (by simp [hx]) (by simp) no
  have ax := List.mem_singleton.mp ha
  subst a
  have sil : Silent T y := fun i => l.rotate.flip.blocked (const i)
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,hz,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  have sub : window T G ⊆ G := List.filter_sublist.subset
  have le := strict_sub cc.nd sub (fun h => by
    obtain ⟨i,ci⟩ := (in_window.mp (h hx)).2
    exact Bool.noConfusion (ci.symm.trans (const i)))
  have Z' : Tight T (window T G) d := by
    intro D chart
    apply Z
    intro f hf zero y hy
    by_cases openY : Mutable T y
    · exact chart f hf zero y (in_window.mpr ⟨hy,openY⟩)
    have const : ∀ i, T.w i y = true := by
      intro i
      cases g : T.w i y
      · exact False.elim (openY ⟨_,g⟩)
      rfl
    exact fixed_tangent T const hf
  have P' : Pool T (window T G) E := by
    refine ⟨fun _ h _ g => P.sep _ (sub h) _ (sub g),P.nd,?_⟩
    intro e
    rw [P.mem]
    constructor
    · rintro ⟨r,a,b,c⟩
      exact ⟨r,a,b,in_window.mpr ⟨c.hx,c.mutable_col P⟩,
        in_window.mpr ⟨c.ha,c.rotate.mutable_col P⟩,
        in_window.mpr ⟨c.hb,c.rotate.rotate.mutable_col P⟩,c.xa,c.xb,c.ab,c.line,c.mark⟩
    rintro ⟨r,a,b,c⟩
    exact ⟨r,a,b,sub c.hx,sub c.ha,sub c.hb,c.xa,c.xb,c.ab,c.line,c.mark⟩
  have := Z'.unit_start cc P' (in_window.mpr ⟨hy,⟨⟨0,pos⟩,sil _⟩⟩) sil (by omega)
  omega

theorem short_silent (J : Giant T U G k) (P : Pool T G E)
    (chart : ChartOn T (List.finRange t) G D) (small : D.length < k)
    (hk : k=7) (large : 22 ≤ t) (wide : 2*k ≤ G.length+1) :
    ∃ w ∈ G, Silent T w := by
  apply Classical.byContradiction
  intro no
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos J.conn.pos
  have u : Unused T G E [] [x] := fun _ h g => False.elim (no ⟨_,h,g⟩)
  have work := begin_block P J.conn hx u chart
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have openAll : Shut T U U := fun _ _ _ h _ _ _ => h
  have localG : Shut T U (without U G) := openAll.minus J.shut (List.Subset.refl U)
  obtain ⟨b,c,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have bound := Cost.bound J.reps ((work.cost U).join c (omit_cover U G) J.shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at bound
  have a := Anchor.bin_mono (show D.length ≤ 6 by omega)
  rw [show Anchor.bin 6=15 by decide] at a
  simp only [List.length_nil] at bound
  omega


end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.active_size
