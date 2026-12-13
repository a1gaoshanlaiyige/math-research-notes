import StarActual
/-!
# Charging the missing arms at actual rank

Every sparse grid needs four different columns, hence lives in the large
component. Its rectangle charge can be confined to that component too.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace


theorem Grid.sparse_inside (g : Grid T U i) (J : Giant T U G k)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (hi : i ∈ s) :
    g.r ∈ G := by
  apply Classical.byContradiction
  intro hr
  have off : g.u ∉ G := fun h => hr ((Form.link g _ J.shut).mpr h)
  have ox : g.x ∉ G := fun h => hr (J.shut _ h _ g.memR _ g.memA g.top.flip)
  have oa : g.a ∉ G := fun h => hr (J.shut _ h _ g.memR _ g.memX g.top.rotate)
  obtain ⟨xr,xa,ra⟩ := g.spot.simple hs hi g.top.flip
  have ru := g.spot.ne hs hi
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

theorem Active.clamped (J : Giant T U G k) (P : Pool T G E) (I : Indexing T G E z d)
    (R : Active T G E z V D) (done : Filled E z V)
    (small : (without U G).length ≤ 3)
    (hs : Sparse T s) (hi : i ∈ s) (miss : ¬Through T G z i) :
    ∃ x ∈ without G (z::I.leaves), ∃ y ∈ V, Spot T i x y := by
  obtain ⟨g⟩ := hs.grid J.reps hi
  have hr := g.sparse_inside J small hs hi
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have wv : g.w ∈ V ∧ g.v ∈ V := by
    by_cases p : g.r ∈ z::I.leaves
    · have off : g.u ∉ z::I.leaves := fun h =>
        miss (g.spot.through P I (R.ex.sub R.root) p h hs hi)
      obtain ⟨hb,db,hy,dy⟩ := Active.closeRim P I R done
        (g.spot.flip.arm hs hi b u y g.bottom.flip) off
      exact ⟨R.closeAll P done (g.otherSpot.arm hs hi b w x g.left.rotate) hb db,
        R.closeAll P done (g.otherSpot.flip.arm hs hi y v a g.right.rotate) hy dy⟩
    obtain ⟨hx,dx,ha,da⟩ := Active.closeRim P I R done
      (g.spot.arm hs hi x r a g.top.flip) p
    exact ⟨R.closeAll P done (g.otherSpot.arm hs hi x w b g.left.flip) hx dx,
      R.closeAll P done (g.otherSpot.flip.arm hs hi a v y g.right.flip) ha da⟩
  by_cases p : g.w ∈ z::I.leaves
  · have off : g.v ∉ z::I.leaves := fun h =>
      miss (g.otherSpot.through P I (R.ex.sub R.root) p h hs hi)
    exact ⟨_,omitted.mpr ⟨v,off⟩,_,wv.1,g.otherSpot.flip⟩
  exact ⟨_,omitted.mpr ⟨w,p⟩,_,wv.2,g.otherSpot⟩

open Active in
theorem Tight.narrow_exact (Z : Tight T G d) (J : Giant T U G k) (P : Pool T G E) {V D : List (Fin n)} (R : Active T G E z V D) :
    ∃ X F, Active T G E z X F ∧ V ⊆ X ∧ D ⊆ F ∧ Filled E z X ∧
      2*F.length + V.length + 2*d ≤ 4*D.length+G.length := by
  by_cases done : Filled E z V
  · obtain ⟨L,_,cl,c⟩ := J.conn.extend R.ex.nd R.ex.sub R.ex.pos R.ex.inside R.ex.chart
    have := Z L cl
    exact ⟨_,_,R,List.Subset.refl _,List.Subset.refl _,done,by omega⟩
  obtain ⟨Y,L,E',sub,inside,grow,fee,c,_⟩ := R.crossing P done
  have small := size_of_subset E'.ex.nd E'.ex.sub
  obtain ⟨X,F,r,s,f,ok,fin⟩ := Z.narrow_exact J P E'
  exact ⟨X,F,r,sub.trans s,inside.trans f,ok,by omega⟩
termination_by G.length - V.length
decreasing_by omega

theorem Tight.rebate_exact (Z : Tight T G d) (J : Giant T U G k) (P : Pool T G E) (C : Chief G E k z q)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (nd : r.Nodup) (sub : r ⊆ s)
    (miss : ∀ i ∈ r, ¬Through T G z i) :
    ∃ a b : Nat, a + 2*deg E z + 1 = G.length ∧ b+d+deg E z ≤ G.length+1 ∧
      r.length ≤ Anchor.bin (a+1)+a*b := by
  obtain ⟨I⟩ := P.index z
  let A := z::I.leaves
  let R := without G A
  let W := without G I.leaves
  have zero : Active T G E z W W := Active.start P C.root I J.conn.nd
  obtain ⟨V,F,L,_,incl,ready,fee⟩ := Z.narrow_exact J P zero
  let B := z::without F W
  have bill : r.length ≤ Anchor.bin (R.length+1) + R.length * B.length := by
    apply Form.rectangle (V := V) nd
      (fun i h => L.clamped J P I ready small hs (sub h) (miss i h))
    intro f hf hz
    obtain ⟨r₀,b₀⟩ := zero_append.mp hz
    have clear : Zero F f := by
      intro x hx
      by_cases old : x ∈ W
      · by_cases eq : x = z
        · exact b₀ x (List.mem_cons.mpr (.inl eq))
        obtain ⟨seen,off⟩ := omitted.mp old
        exact r₀ x (omitted.mpr ⟨seen,fun a => off ((List.mem_cons.mp a).resolve_left eq)⟩)
      exact b₀ _ (List.mem_cons_of_mem _ (omitted.mpr ⟨hx,old⟩))
    exact L.ex.chart _ hf clear
  have rem : R.length + 2*deg E z + 1 = G.length := by
    have e := I.expose P C.root
    have a := omit_len J.conn.nd e.nd e.sub
    rw [List.length_cons,I.len] at a
    unfold R A
    omega
  have extra : B.length + d + deg E z ≤ G.length+1 := by
    have a := omit_len L.nd zero.nd incl
    have b := omit_len J.conn.nd (I.nd P) (show I.leaves ⊆ G from
      fun x h => ((I.adj P).mp h).mem P)
    have c := J.size
    have d := C.size
    rw [I.len] at b
    change 2 * deg E z + W.length = G.length at b
    unfold B
    rw [List.length_cons]
    omega
  exact ⟨_,_,rem,extra,bill⟩

end Erasure.Star
#print axioms Erasure.Star.Tight.rebate_exact
