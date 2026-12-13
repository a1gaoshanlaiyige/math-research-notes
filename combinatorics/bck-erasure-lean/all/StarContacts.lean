import StarPackets

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form

theorem standard_fee (P : Pool T G E) (sub : L ⊆ E) (C : Data n → Prop) :
    AtCost T G L (Anchor.bin L.length) C := by
  intro s
  obtain ⟨S,u,p⟩ := all_pairs P sub s
  exact ⟨S,u,fun M v g h _ => p M v g h⟩

theorem target_set (P : Pool T G E) (sub : L ⊆ arms E z) (nd : L.Nodup)
    (A : List (Fin n)) (na : A.Nodup) (cover : ∀ x ∈ A, x ≠ z ∧ ∃ f ∈ L, f x) :
    ∃ B : List (Edge n), B.Nodup ∧ B ⊆ L ∧ A.length ≤ 2*B.length ∧
      ∀ f, f ∈ B ↔ f ∈ L ∧ ∃ x ∈ A, f x := by
  let B := keep L (fun f => ∃ x ∈ A, f x)
  have nb : B.Nodup := List.filter_sublist.nodup nd
  have sb : B ⊆ L := List.filter_sublist.subset
  obtain ⟨H,_,len,mem⟩ := paired P nb (List.Subset.trans sb sub)
  have inc : A ⊆ H := by
    intro x hx
    obtain ⟨ne,f,fx,ex⟩ := cover _ hx
    exact (mem _).mpr ⟨ne,f,kept.mpr ⟨fx,x,hx,ex⟩,ex⟩
  exact ⟨B,nb,sb,Nat.le_trans (size_of_subset na inc) (Nat.le_of_eq len),fun _ => kept⟩

theorem crossings (P : Pool T G E) (_ng : G.Nodup) (hz : z ∈ G)
    (hw : w ∈ G) (sub : L ⊆ arms E w) (nd : L.Nodup) (out : ∀ e ∈ L, ¬ e z)
    (ne : w ≠ z) :
    ∃ A : List (Fin n), A.Nodup ∧
      (∀ x ∈ A, Adj E z x ∧ x ≠ w ∧ ∃ e ∈ L, e x) ∧
      2*deg E z+2*L.length+1 ≤ G.length+A.length ∧
      (¬Adj E z w → 2*deg E z+2*L.length+2 ≤ G.length+A.length) := by
  obtain ⟨I⟩ := P.index z
  have b := I.expose P hz
  obtain ⟨D,nD,len,mem⟩ := paired P nd sub
  let A := keep D (Adj E z)
  have na : A.Nodup := List.filter_sublist.nodup nD
  have cn (x) (hx : x ∈ A) : Adj E z x ∧ x ≠ w ∧ ∃ e ∈ L, e x :=
    ⟨(kept.mp hx).2,(mem x).mp (kept.mp hx).1⟩
  let R := without D A
  have sr : R ⊆ G := by
    intro x hx
    obtain ⟨_,e,h,ex⟩ := (mem _).mp (omitted.mp hx).1
    exact ((P.mem _).mp (in_arms.mp (sub h)).1).in_G ex
  have dis : ∀ x ∈ R, x ∉ (z::I.leaves) := by
    intro x hx h
    obtain ⟨d,u⟩ := omitted.mp hx
    rcases List.mem_cons.mp h with rfl|h
    · obtain ⟨_,e,a,ex⟩ := (mem _).mp d
      exact out e a ex
    exact u (kept.mpr ⟨d,(I.adj P).mp h⟩)
  have length := omit_len nD na (show A ⊆ D from List.filter_sublist.subset)
  have sup : R++(z::I.leaves) ⊆ G := List.append_subset.mpr ⟨sr,b.sub⟩
  have nds : (R++(z::I.leaves)).Nodup := List.nodup_append.mpr ⟨omit_nd _ nD,b.nd,fun a ha b hb eq => dis _ ha (eq.symm ▸ hb)⟩
  have l := size_of_subset nds sup
  rw [List.length_append,List.length_cons,I.len] at l
  change A.length+R.length=_ at length
  refine ⟨A,na,cn,by omega,?_⟩
  intro no
  have free : w ∉ R++(z::I.leaves) := by
    intro h
    rcases List.mem_append.mp h with u|u
    · exact ((mem _).mp (omitted.mp u).1).1 rfl
    exact no ((I.adj P).mp ((List.mem_cons.mp u).resolve_left ne))
  have cut := size_of_subset (List.nodup_cons.mpr ⟨free,nds⟩)
    (show w::(R++(z::I.leaves)) ⊆ G by
      intro a h
      rcases List.mem_cons.mp h with rfl|h
      · exact hw
      exact sup h)
  rw [List.length_cons,List.length_append,List.length_cons,I.len] at cut
  omega

/-- Contacts with the main star save from one or both star accounts. -/
theorem crossed_fees (P : Pool T G E) (ng : G.Nodup) (hz : z ∈ G)
    (hw : w ∈ G) (sub : L ⊆ arms E w) (nd : L.Nodup) (out : ∀ e ∈ L, ¬ e z)
    (ne : w ≠ z) (len : G.length ≤ 2*deg E z + 2*q+2) :
    ∃ a b, AtCost T G (arms E z) a (fun _ => True) ∧
      AtCost T G L b (fun M => wedgeZero T G M z) ∧ a+b+L.length ≤ Anchor.bin (deg E z)+Anchor.bin L.length+q := by
  have zsub : arms E z ⊆ E := List.filter_sublist.subset
  have lsub : L ⊆ E := fun _ h => (in_arms.mp (sub h)).1
  obtain ⟨A,na,meet,pay,plus⟩ := crossings P ng hz hw sub nd out ne
  by_cases small : L.length ≤ q
  · exact ⟨_,_,standard_fee P zsub _,standard_fee P lsub _,by unfold deg;omega⟩
  by_cases adj : Adj E z w
  · obtain ⟨_,g,hg,gz,gw⟩ := adj
    obtain ⟨B,nb,sb,wid,iff'⟩ := target_set P (List.Subset.refl (arms E z)) (P.arm_nd z) A na
      (fun x h => by
        obtain ⟨n,e,he,ez,ex⟩ := (meet _ h).1
        exact ⟨n,e,in_arms.mpr ⟨he,ez⟩,ex⟩)
    have bad : g ∉ B := by
      intro h
      obtain ⟨_,x,hx,gx⟩ := (iff' _).mp h
      obtain ⟨_,xn,e,he,ex⟩ := meet _ hx
      have eq : e=g := P.sep.unique ((P.mem _).mp (lsub he)) ((P.mem _).mp hg)
        (in_arms.mp (sub he)).2 ex gw gx xn.symm
      exact out _ he (eq.symm ▸ gz)
    have g' := (in_arms (E:=E) (e:=g) (x:=z)).mpr ⟨hg,gz⟩
    obtain ⟨a,lim,h⟩ := discounts P zsub (P.arm_nd _) g' nb sb bad (C:=fun _ => True) (by
      intro s M v diag _ f hf
      obtain ⟨h,x,hx,fx⟩ := (iff' _).mp hf
      obtain ⟨xz,xn,e,he,ex⟩ := meet _ hx
      obtain ⟨_,_,line⟩ := (show Adj E w x from ⟨xn,e,lsub he,(in_arms.mp (sub he)).2,ex⟩).line P
      exact corner_join P g' h v diag gw fx ne xz.1 (v.disjoint line))
    change a+B.length ≤ Anchor.bin (deg E z) at lim
    exact ⟨_,_,h,standard_fee P lsub _,by omega⟩
  have len' := plus adj
  obtain ⟨B,nb,sb,wid,iff'⟩ := target_set P sub nd A na (fun x h => (meet _ h).2)
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos (show 0 < B.length by omega)
  let H := without B [e]
  have length : 1+H.length=B.length := omit_len nb (V:=[e]) (by simp) (by simp [he])
  obtain ⟨b,cost,bill⟩ := discounts P lsub nd (sb he) (omit_nd [e] nb)
    (List.Subset.trans (omit_sub B [e]) sb) (fun h => (omitted.mp h).2 (by simp))
    (C:=fun M => wedgeZero T G M z) (by
      intro s M v diag paid f hf
      obtain ⟨hl,y,hy,fy⟩ := (iff' _).mp (omitted.mp hf).1
      obtain ⟨el,x,hx,ex⟩ := (iff' _).mp he
      obtain ⟨ox,xw,_⟩ := meet _ hx
      obtain ⟨oy,yw,_⟩ := meet _ hy
      obtain ⟨u,hu,m⟩ := ox.line P
      obtain ⟨t,ht,l⟩ := oy.line P
      exact corner_join P (sub el) (sub hl) v diag ex fy xw yw
        (paid _ (ox.mem P) _ hu _ (oy.mem P) _ ht m l))
  change b+H.length ≤ _ at cost
  by_cases duo : ∃ e ∈ L, ∃ x ∈ A, ∃ y ∈ A, x ≠ y ∧ e x ∧ e y
  · obtain ⟨e,he,x,hx,y,hy,xy,ex,ey⟩ := duo
    obtain ⟨xz,g,hg,gz,gx⟩ := (meet _ hx).1
    obtain ⟨yz,f,hf,fz,fy⟩ := (meet _ hy).1
    have diff : g ≠ f := by
      intro q
      subst f
      have eq : e = g := P.sep.unique ((P.mem _).mp (lsub he)) ((P.mem _).mp hg)
        ex ey gx fy xy
      exact out _ he (eq.symm ▸ gz)
    have g' := (in_arms (E:=E) (e:=g) (x:=z)).mpr ⟨hg,gz⟩
    have f' := (in_arms (E:=E) (e:=f) (x:=z)).mpr ⟨hf,fz⟩
    obtain ⟨_,_,line⟩ := (show Adj E x y from ⟨xy.symm,e,lsub he,ex,ey⟩).line P
    obtain ⟨a,lim,h⟩ := discounts P zsub (P.arm_nd _) g' (B:=[f]) (by simp) (by simp [f'])
      (by simp [diff]) (C:=fun _ => True) (by
        intro s M v diag _ f1 f1'
        have eq := List.mem_singleton.mp f1'
        subst f1
        exact corner_join P g' f' v diag gx fy xz yz (v.disjoint line))
    change a+1 ≤ Anchor.bin (deg E z) at lim
    exact ⟨_,_,h,bill,by omega⟩
  have paid : A.length ≤ B.length := by
    have b := tally_cover (l:=B) (R:=fun x (f : Edge n) => f x) na (by
      intro x hx
      obtain ⟨_,_,u,hu,ux⟩ := meet _ hx
      exact ⟨u,(iff' _).mpr ⟨hu,x,hx,ux⟩,ux⟩) (fun _ => 1) (by
        intro f hf
        obtain ⟨hl,x,hx,fx⟩ := (iff' _).mp hf
        let S := keep A fun x => f x
        refine Nat.le_trans (show S.length ≤ [x].length from ?_) (by simp)
        apply size_of_subset (List.filter_sublist.nodup na)
        intro y hy
        exact List.mem_singleton.mpr (Classical.byContradiction (fun ne =>
            duo ⟨f,hl,y,(kept.mp hy).1,x,hx,ne,(kept.mp hy).2,fx⟩))
      )
    simpa [tally_const] using b
  exact ⟨_,_,standard_fee P zsub _,bill,by unfold deg;omega⟩

end Form
end Erasure.Star
