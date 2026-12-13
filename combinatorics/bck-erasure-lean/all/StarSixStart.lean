import StarPlainGrid
import StarSevenStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}


structure Arena (T : Table n t m) (U G : List (Fin n)) : Prop where
  reps : Reps T U
  sub : G ⊆ U
  shut : Shut T U G
  conn : Connected T G
  big : 7 ≤ G.length
  up : n ≤ 14
  large : 12 ≤ t
  odd : n ≤ 13 ∨ 17 ≤ t
  focus : (9 ≤ G.length ∧ 16 ≤ t) ∨ (n≤12 ∧ n<t)

theorem Arena.left (J : Arena T U G) : U.length ≤ n := by
  have h := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  simpa using h

theorem Arena.size (J : Arena T U G) : G.length ≤ n :=
  Nat.le_trans (size_of_subset J.conn.nd J.sub) J.left

theorem Arena.rest (J : Arena T U G) : (without U G).length ≤ 5 := by
  have := omit_len J.reps.nd J.conn.nd J.sub
  have := J.left
  have := J.big
  have := J.up
  have := J.focus
  omega

theorem Reps.six_giant (u : Reps T U) (up : n ≤ 14) (large : 16 ≤ t)
    (odd : n ≤ 13 ∨ 17 ≤ t) : ∃ G, Arena T U G ∧ 9 ≤ G.length ∧ 16 ≤ t := by
  have total := size_of_subset u.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at total
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have big : ∃ G, G ⊆ U ∧ Shut T U G ∧ Connected T G ∧ 9 ≤ G.length := by
    apply Classical.byContradiction
    intro no
    obtain ⟨d,price,bill⟩ := sh.nine_cost (p:=8) u (by decide) (by decide) (by decide)
      (List.Subset.refl _) u.nd
      (fun g he cut c => Nat.le_of_not_gt fun h => no ⟨_,he,cut,c,h⟩)
    have p := Form.Cost.bound u price (P1.Ordered.indices t)
    rw [List.length_finRange] at p
    omega
  obtain ⟨G,sub,shut,cc,lower⟩ := big
  exact ⟨_,⟨u,sub,shut,cc,by omega,up,by omega,odd,.inl ⟨lower,large⟩⟩,lower,large⟩

theorem Shut.around {V : List (Fin n)} (sh : Shut T U V)
    (sub : V ⊆ U) (nd : V.Nodup) (hx : x ∈ V) :
    ∃ H, H ⊆ V ∧ Shut T U H ∧ Connected T H ∧ x ∈ H := by
  obtain ⟨K,sk,hk,ck⟩ := sh.component sub nd (List.length_pos_of_mem hx)
  by_cases p : x ∈ K
  · exact ⟨_,sk,hk,ck,p⟩
  obtain ⟨H,a,b,c,d⟩ := (sh.minus hk sub).around ((omit_sub _ _).trans sub)
    (omit_nd _ nd) (omitted.mpr ⟨hx,p⟩)
  exact ⟨_,a.trans (omit_sub _ _),b,c,d⟩
termination_by V.length
decreasing_by have := omit_len nd ck.nd sk; have := ck.pos; omega

theorem Grid.raw_inside (g : Grid T U i) (J : Arena T U G)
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


theorem Arena.inside (J : Arena T U G) (g : Grid T U i) (h : ¬ Plain T i) : g.r ∈ G := by
  apply Classical.byContradiction
  intro no
  have all : Shut T U U := fun _ _ _ h _ _ _ => h
  have out := all.minus J.shut (List.Subset.refl _)
  have nd := omit_nd G J.reps.nd
  have sub := omit_sub U G
  obtain ⟨H,a,b,c,d⟩ := out.around sub nd (omitted.mpr ⟨g.memR,no⟩)
  have pos : 2 ≤ H.length := by
    have ne := (g.spot.essential h).1
    have du := g.link H b d
    have e := size_of_subset (show [g.r,g.u].Nodup by simp [ne])
      (show [g.r,g.u] ⊆ H by intro x hx; simp at hx; rcases hx with rfl|rfl <;> assumption)
    simpa using e
  have rem := J.rest
  have mx := size_of_subset c.nd a
  have bill := c.half_bill (fun _ h _ e => J.reps.sep _ (sub (a h)) _ (sub (a e))) d
  have disc : Anchor.bin ((H.length+1)/2)+1 < H.length := by
    have f : ∀ u : Fin 6, 2 ≤ u.val → Anchor.bin ((u.val+1)/2)+1 < u.val := by decide +kernel
    exact f ⟨H.length,by omega⟩ pos
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have diff := omit_len nd c.nd a
  have up := J.up
  have big := J.big
  have left := J.left
  have odd := J.odd
  have large := J.focus
  by_cases ok : G.length ≤ 10
  · obtain ⟨z,hz⟩ := List.exists_mem_of_length_pos J.conn.pos
    have block := J.conn.half_bill (fun _ h _ e => J.reps.sep _ (J.sub h) _ (J.sub e)) hz
    obtain ⟨v,price,p⟩ := (out.minus b sub).nine_cost (p:=8)
      J.reps (by decide) (by decide) (by decide) ((omit_sub _ _).trans sub) (omit_nd _ nd)
      (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
    have cost := (bill.cost U).join price (omit_cover _ H) b
    have limit := Form.Cost.bound J.reps ((block.cost U).join cost (omit_cover U G) J.shut) (P1.Ordered.indices t)
    rw [List.length_finRange] at limit
    by_cases sm : G.length≤8
    · have bb := Anchor.bin_mono (show (G.length+1)/2 ≤ 4 by omega)
      rw [show Anchor.bin 4=6 by decide] at bb
      omega
    by_cases low : n≤12
    · exact no (g.raw_inside J (by omega) h)
    have bb := Anchor.bin_mono (show (G.length+1)/2 ≤ 5 by omega)
    rw [show Anchor.bin 5=10 by decide] at bb
    omega
  exact no (g.raw_inside J (by omega) h)

private theorem min_chart6 (J : Arena T U G) (D : List (Fin n))
    (h : ChartOn T (List.finRange t) G D) :
    ∃ F, ChartOn T (List.finRange t) G F ∧ Tight T G F.length := by
  by_cases good : Tight T G D.length
  · exact ⟨D,h,good⟩
  obtain ⟨F,hf,step⟩ : ∃ F, ChartOn T (List.finRange t) G F ∧ F.length < D.length := by
    apply Classical.byContradiction
    intro none
    exact good fun W c => Nat.le_of_not_lt fun e => none ⟨_,c,e⟩
  exact min_chart6 J F hf
termination_by D.length

theorem Arena.actual (J : Arena T U G) :
    ∃ D, ChartOn T (List.finRange t) G D ∧ Tight T G D.length ∧
      4 ≤ D.length ∧ 2*D.length ≤ G.length+1 := by
  obtain ⟨A,_,chart,sz⟩ := J.conn.chart (List.finRange t)
  obtain ⟨D,ok,tight⟩ := min_chart6 J _ chart
  have upper := tight A chart
  refine ⟨D,ok,tight,?_,by omega⟩
  have rem := J.rest
  have a := charge U ok
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  obtain ⟨d,b,p⟩ := (sh.minus J.shut (List.Subset.refl U)).nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) (by omega))
  have upper := Form.Cost.bound J.reps (a.join b (omit_cover U G) J.shut) (P1.Ordered.indices t)
  rw [List.length_finRange] at upper
  apply Classical.byContradiction
  intro hn
  have ll := omit_len J.reps.nd J.conn.nd J.sub
  have up := J.up
  have big := J.big
  have large := J.focus
  have left := J.left
  have limit := Anchor.bin_mono (show D.length+1 ≤ 4 by omega)
  rw [show Anchor.bin 4=6 by decide] at limit
  omega

theorem Arena.star_plain (J : Arena T U G) (P : Pool T G E) (I : Indexing T G E z d)
    (hz : z ∈ G) (size : G.length=2*d+1) (small : (without U G).length ≤ 3)
    (i : Fin t) (h : ¬Plain T i) : Through T G z i := by
  rcases J.reps.row i with ⟨x,_,a,_,b,_,l⟩|hg
  · exact False.elim (h (.inl ⟨_,_,_,l⟩))
  obtain ⟨g⟩ := hg
  have hr := g.raw_inside J small h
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
#print axioms Erasure.Star.Arena.actual
