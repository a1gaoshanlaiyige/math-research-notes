import StarQuiet
import StarRouted
import StarScope

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace



theorem Remote.of_full (P : Pool T G E) (sub : L ⊆ E)
    (nd : Y.Nodup) (cover : ∀ x ∈ Y, ∃ e ∈ L, e x)
    (full : Y.length = 3*L.length) : Remote L := by
  classical
  intro e he f hf x ex fx
  apply Classical.byContradiction
  intro ne
  obtain ⟨a,b,c⟩ := ((P.mem _).mp (sub he)).at_vertex ex
  let W := without Y [a,b]
  have low : Y.length ≤ 2+W.length := by
    have := size_of_subset nd (omit_cover Y [a,b])
    simp only [List.length_cons,List.length_append,List.length_nil] at this
    exact this
  have top : W.length ≤ tally (L.erase e) (fun _ => 3) := by
    have nw := omit_nd [a,b] nd
    apply tally_cover (R:=fun x e => e x) nw
    · intro y hy
      obtain ⟨u,ho⟩ := omitted.mp hy
      obtain ⟨g,hg,gy⟩ := cover _ u
      by_cases h : g=e
      · subst g
        rcases (c.mark y).mp gy with rfl|rfl|rfl
        · exact ⟨_,(List.mem_erase_of_ne (Ne.symm ne)).mpr hf,fx⟩
        · exact False.elim (ho (by simp))
        exact False.elim (ho (by simp))
      exact ⟨_,(List.mem_erase_of_ne h).mpr hg,gy⟩
    intro g hg
    obtain ⟨r,s,t,A⟩ := (P.mem g).mp (sub (List.mem_of_mem_erase hg))
    have q : keep W (fun x => g x) ⊆ [r,s,t] := by
      intro v hv
      simpa using (A.mark v).mp (kept.mp hv).2
    exact size_of_subset (List.filter_sublist.nodup nw) q
  rw [tally_const,List.length_erase_of_mem he,Nat.mul_comm] at top
  have := List.length_pos_of_mem he
  unfold W at low
  unfold W at top
  omega

theorem Thin.limit {ell : Nat} (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (I : Indexing T G E z (deg E z))
    (cap : E.length ≤ ell)
    (discount : ∀ x ∈ G, deg E x=0 → E.length < ell)
    (small : (without U G).length ≤ 3) (ndS : s.Nodup) (hs : Sparse T s) :
    let W := without G I.leaves
    ∃ V, Active T G E z V V ∧ W ⊆ V ∧ Active.Filled E z V ∧
      let a := (suburbs V E z).length
      a + G.length + deg E z ≤ 3*ell + 1 ∧
      (a + G.length + deg E z = 3*ell + 1 → s.length ≤ Anchor.bin (deg E z)+a) := by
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

  have extra : K.length = 0 ∨ E.length < ell := by
    by_cases h : K.length = 0
    · exact .inl h
    obtain ⟨v,hv⟩ := List.exists_mem_of_length_pos (Nat.pos_of_ne_zero h)
    exact .inr (discount _ (off _ hv).1 (off _ hv).2)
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

  refine ⟨V,active,incl,fill,by omega,?_⟩
  intro eq
  have rem := Remote.of_full (L:=N) P (omit_sub _ _) ny (fun _ h => (kept.mp h).2) (by omega)
  have upper : s.length ≤ Anchor.bin (deg E z)+M.length := J.remote_bill P I C.root small rem ndS hs
  omega

end Erasure.Star
#print axioms Erasure.Star.Thin.limit
