import StarRadial

/-!
# Restricting the window to arms actually touched

For an affine chart of size k+1, there can be very few noncentral
triples.  Every residual label has to appear on them unless it is the
unique all-true label.  A star arm activated by such a triple accounts
for an additional, distinct occurrence.
-/

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace


theorem Thin.surplus (J : Giant T U G k) (P : Pool T G E) (Z : Tight T G (k+1))
    (hz : z ∈ G) (mz : Mutable T z) (hx : x ∈ G) (ex : deg E x = 0) :
    E.length ≤ k := by
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,hz,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  have sub : window T G ⊆ G := List.filter_sublist.subset
  have le := strict_sub cc.nd sub (fun h => by
    obtain ⟨i,ci⟩ := (in_window.mp (h hx)).2
    exact Bool.noConfusion (ci.symm.trans (isolated_true J P hx ex i)))
  have Z' : Tight T (window T G) (k+1) := by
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
  have sz := J.size
  have := (Z'.connected_surplus cc (by omega) P').2.2 (by omega)
  omega


theorem Thin.scope (J : Giant T U G k) (P : Pool T G E) (Z : Tight T G (k+1))
    (C : Chief G E k z q) (I : Indexing T G E z (deg E z)) (mz : Mutable T z) :
    let W := without G I.leaves
    ∃ V, Active T G E z V V ∧ W ⊆ V ∧ Active.Filled E z V ∧
      (suburbs V E z).length ≤ q+2 ∧ (G.length ≤ 2*k+1 → (suburbs V E z).length ≤ q) := by
  intro W
  let N := without E (arms E z)
  let Y := keep G (fun x => ∃ e ∈ N, e x)
  let M := keep Y (fun x => x ∈ I.leaves)
  let V := keep G (fun x => x ∉ I.leaves ∨ ∃ e ∈ arms E z, e x ∧ ∃ y ∈ M, e y)
  have sub : V ⊆ G := List.filter_sublist.subset
  have incl : W ⊆ V := fun _ h => kept.mpr ⟨(omitted.mp h).1,.inl (omitted.mp h).2⟩
  have inside : Y ⊆ V := by
    intro x hx
    refine kept.mpr ⟨(kept.mp hx).1,?_⟩
    by_cases old : x ∈ I.leaves
    · obtain ⟨_,e,h,u,v⟩ := (I.adj P).mp old
      exact .inr ⟨e,in_arms.mpr ⟨h,u⟩,v,x,kept.mpr ⟨hx,old⟩,v⟩
    exact .inl old
  have root : z ∈ V := incl (omitted.mpr ⟨C.root,fun h => ((I.adj P).mp h).1 rfl⟩)
  have nd : V.Nodup := List.filter_sublist.nodup J.conn.nd
  have claim (e) (he : e ∈ arms E z) (x) (on : e x) (hv : x ∈ V) (ne : x ≠ z) : ∃ y ∈ M, e y := by
    have p := in_arms.mp he
    have leaf : x ∈ I.leaves := (I.adj P).mpr ⟨ne,_,p.1,p.2,on⟩
    obtain ⟨f,hf,hx,u⟩ := (kept.mp hv).2.resolve_left (fun a => a leaf)
    exact (P.off he hf on hx ne.symm).symm ▸ u
  have active : Active T G E z V V := by
    refine ⟨⟨nd,sub,List.length_pos_of_mem root,List.Subset.refl _,fun _ _ h => h⟩,
      nd,root,?_,?_⟩
    · intro x h no
      exact (I.adj P).mp (Classical.byContradiction fun e => no (incl (omitted.mpr ⟨h,e⟩)))
    intro e he x h hv ne y hy
    exact kept.mpr ⟨((P.mem _).mp (in_arms.mp he).1).in_G hy,
      .inr ⟨e,he,hy,claim e he x h hv ne⟩⟩
  have fill : Active.Filled E z V := by
    intro e he ne _ _ _ x hx
    exact inside (kept.mpr ⟨((P.mem _).mp he).in_G hx,e,
      omitted.mpr ⟨he,fun h => ne (in_arms.mp h).2⟩,hx⟩)
  have out : (suburbs V E z).length ≤ M.length := by
    apply disjoint_charge _ _ (fun e y => y ∈ M ∧ e y)
      (List.filter_sublist.nodup (P.arm_nd _))
    · intro e h
      obtain ⟨he,cover⟩ := in_suburbs.mp h
      obtain ⟨a,b,u⟩ := P.arm he
      obtain ⟨y,hy,pay⟩ := claim e he a u.rotate.here (cover _ u.rotate.here) u.xa.symm
      exact ⟨y,hy,hy,pay⟩
    rintro e h f g y ⟨hy,ey⟩ ⟨_,fy⟩
    exact P.off (in_suburbs.mp h).1 (in_suburbs.mp g).1 ey fy
      (Ne.symm ((I.adj P).mp (kept.mp hy).2).1)
  have ny : Y.Nodup := List.filter_sublist.nodup J.conn.nd
  have pay : Y.length ≤ 3*N.length := by
    have c : Y.length ≤ tally N (fun _ => 3) := by
      apply tally_cover (R:=fun x e => e x) ny (fun _ h => (kept.mp h).2)
      intro e he
      obtain ⟨x,a,b,u⟩ := (P.mem e).mp (omitted.mp he).1
      have q : keep Y (fun x => e x) ⊆ [x,a,b] := by
        intro v hv
        simpa using (u.mark v).mp (kept.mp hv).2
      exact size_of_subset (List.filter_sublist.nodup ny) q
    rw [tally_const,Nat.mul_comm] at c
    exact c
  let L := without G (z::I.leaves)
  let K := without L Y
  have nl : L.Nodup := omit_nd _ J.conn.nd
  have off (x) (hx : x ∈ K) : x ∈ G ∧ deg E x = 0 := by
    obtain ⟨v,no⟩ := omitted.mp hx
    obtain ⟨g,notleaf⟩ := omitted.mp v
    refine ⟨g,?_⟩
    apply Nat.eq_zero_of_not_pos
    intro pos
    obtain ⟨e,h⟩ := List.exists_mem_of_length_pos (show 0 < (arms E x).length from pos)
    obtain ⟨p,q⟩ := in_arms.mp h
    exact no (kept.mpr ⟨g,e,omitted.mpr ⟨p,fun seen => notleaf
      (List.mem_cons_of_mem _ ((I.adj P).mpr ⟨fun eq => notleaf (List.mem_cons.mpr (.inl eq)),e,p,
        (in_arms.mp seen).2,q⟩))⟩,q⟩)
  have idle : K.length ≤ 1 := by
    apply disjoint_charge K [true] (fun v b => ∀ i, T.w i v = b) (omit_nd _ nl)
    · intro v h
      exact ⟨true,by simp,isolated_true J P (off _ h).1 (off _ h).2⟩
    exact fun v hv w hw _ e f => P.sep v (off _ hv).1 w (off _ hw).1
      (fun i => (e i).trans (f i).symm)
  have extra : K.length = 0 ∨ E.length ≤ k := by
    by_cases h : K.length = 0
    · exact .inl h
    obtain ⟨v,hv⟩ := List.exists_mem_of_length_pos (Nat.pos_of_ne_zero h)
    exact .inr (Thin.surplus J P Z C.root mz (off _ hv).1 (off _ hv).2)
  have surplus := Z.connected_surplus J.conn (by have := J.size;omega) P
  have bill : L.length ≤ (without Y M).length + K.length := by
    have h : L ⊆ without Y M ++ K := by
      intro x hx
      by_cases yes : x ∈ Y
      · exact List.mem_append_left _ (omitted.mpr ⟨yes,fun h => (omitted.mp hx).2
          (List.mem_cons_of_mem _ (kept.mp h).2)⟩)
      exact List.mem_append_right _ (omitted.mpr ⟨hx,yes⟩)
    simpa using size_of_subset nl h
  have yn : M.length + (without Y M).length = Y.length :=
    omit_len ny (List.filter_sublist.nodup ny) List.filter_sublist.subset
  have zn : deg E z + N.length = E.length :=
    omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
  have area : 2*deg E z+1+L.length=G.length := by
    have g := I.expose P C.root
    have a := omit_len J.conn.nd g.nd g.sub
    rw [List.length_cons,I.len] at a
    unfold L
    omega
  have total := C.size
  have sz := J.size
  have c := (Z.connected_surplus J.conn (by omega) P).2.2
  have b := (Z.connected_surplus J.conn (by omega) P).2.1 (by omega)
  obtain ⟨D0,_,hx,bd⟩ := J.conn.chart (List.finRange t)
  have lb := Z D0 hx
  have rate := c (by omega)
  refine ⟨V,active,incl,fill,?_,?_⟩
  · omega
  intro high
  have idle' : K.length = 0 := by
    apply Nat.eq_zero_of_not_pos
    intro pos
    obtain ⟨v,hv⟩ := List.exists_mem_of_length_pos pos
    obtain ⟨mem,d⟩ := off _ hv
    have zero : ChartOn T (List.finRange t) [v] [] := by
      intro f hf _ x hx
      have eq := List.mem_singleton.mp hx
      subst x
      exact fixed_tangent T (isolated_true J P mem d) hf
    obtain ⟨A,_,hA,lim⟩ := J.conn.extend (by simp) (by simp [mem]) (by simp) (by simp) zero
    have := Z _ hA
    rw [List.length_singleton,List.length_nil] at lim
    omega
  omega

end Erasure.Star
