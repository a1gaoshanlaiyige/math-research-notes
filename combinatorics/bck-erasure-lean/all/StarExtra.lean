import StarStrips

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



def Bridge (T : Table n t m) (E : List (Edge n)) (z : Fin n) (W D : List (Fin n)) : Prop :=
  ¬Silent T z → ∀ a ∈ D, a ∉ W → ∃ y ∈ W, y ≠ z ∧ ∃ x, Triple T y a x ∧ Adj E z x

theorem Bridge.bond (r : Bridge T E z W D) : Bond T z W D := by
  intro s x hx out
  obtain ⟨y,hy,ny,a,l,_⟩ := r s x hx out
  exact ⟨_,hy,ny,_,l⟩

namespace Active
theorem crossing_plus (R : Active T G E z V D) (P : Pool T G E)
    (more : ¬ Filled E z V) :
    ∃ X F, Active T G E z X F ∧ V ⊆ X ∧ D ⊆ F ∧ V.length < X.length ∧
      F.length ≤ D.length+1 ∧ X.length + 2*D.length = V.length + 2*F.length + 2 ∧
      (∀ u ∈ F, u ∉ D → ∃ y ∈ G, y ≠ z ∧ ∃ x, Triple T y u x ∧ Adj E z x ∧
         ∀ i, T.w i z = true → T.w i y = true) := by
  obtain ⟨e,he,no,y,hy,seen,x,hx,out⟩ :
      ∃ e ∈ E, ¬e z ∧ ∃ y, e y ∧ y ∈ V ∧ ∃ x, e x ∧ x ∉ V := by
    apply Classical.byContradiction
    exact fun h => more fun e he no y hy seen x hx =>
      Classical.byContradiction fun p => h ⟨_,he,no,_,hy,seen,_,hx,p⟩
  have g := (P.mem _).mp he
  obtain ⟨b,A⟩ := g.through hx hy (fun eq => out (eq.symm ▸ seen))
  obtain ⟨X,F,R₂,y₂,l₂,o₂,hb,fee₂,c₂,fresh⟩ :=
    R.prepare P g no hx out A.rotate.rotate.here A.xb
  obtain ⟨f,u,Q,ou⟩ := R₂.partner P A.hx o₂
  have sub : X ⊆ x::u::X :=
    List.subset_cons_of_subset _ (List.subset_cons_of_subset _ (List.Subset.refl _))
  have ready : ∀ v, Space T (List.finRange t) v → Zero F v → v x = 0 := by
    intro v hv zero
    have p := R₂.ex.chart v hv zero
    have c := hv.sum A.line
    rw [p y (y₂ seen),p b hb] at c
    grind
  have lift := R₂.add_pair P Q o₂ ou R₂.nd (List.Subset.refl _) (R₂.ex.inside.trans sub) ready
  have grow := size_of_subset R.ex.nd y₂
  refine ⟨_,_,lift,y₂.trans sub,l₂,
    by rw [List.length_cons,List.length_cons];omega,by omega,
    by rw [List.length_cons,List.length_cons];omega,?_⟩
  intro u hu out'
  obtain ⟨eq,ob⟩ := fresh _ hu out'
  subst u
  refine ⟨y,A.ha,fun eq => no (eq ▸ hy),x,A.line.rotate,R.rest _ A.hx out,?_⟩
  intro i on
  exact A.line.rotate.rotate.other ((R.rest _ A.hb ob).off P on) ((R.rest _ A.hx out).off P on)


end Active
open Active in
theorem Tight.exhaust_plus (Z : Tight T G d) (J : Giant T U G k) (P : Pool T G E)
    (I : Indexing T G E z q) {V D : List (Fin n)} (R : Active T G E z V D)
    (bd : Bridge T E z (without G I.leaves) D) :
    ∃ X F, Active T G E z X F ∧ V ⊆ X ∧ D ⊆ F ∧ Filled E z X ∧
      2*F.length + V.length + 2*d ≤ 4*D.length+G.length ∧
      4*F.length + V.length ≤ 4*D.length+X.length ∧ Bridge T E z (without G I.leaves) F := by
  by_cases done : Filled E z V
  · obtain ⟨L,_,cl,c⟩ := J.conn.extend R.ex.nd R.ex.sub R.ex.pos R.ex.inside R.ex.chart
    have := Z L cl
    exact ⟨_,_,R,List.Subset.refl _,List.Subset.refl _,done,by omega,by omega,bd⟩
  obtain ⟨Y,L,E',sub,inside,grow,fee,c,paid⟩ := R.crossing_plus P done
  have small := size_of_subset E'.ex.nd E'.ex.sub
  have step : Bridge T E z (without G I.leaves) L := by
    intro live a ha out
    by_cases old : a ∈ D
    · exact bd live a old out
    obtain ⟨y,hy,ne,x,b,j,e⟩ := paid a ha old
    refine ⟨y,omitted.mpr ⟨hy,?_⟩,ne,x,b,j⟩
    intro leaf
    apply live
    intro j
    cases h : T.w j z with
    | false => rfl
    | true => exact Bool.noConfusion ((e j h).symm.trans (((I.adj P).mp leaf).off P h))
  obtain ⟨X,F,r,s,f,ok,fin,mv,bind⟩ := Z.exhaust_plus J P I E' step
  exact ⟨X,F,r,sub.trans s,inside.trans f,ok,by omega,by omega,bind⟩
termination_by G.length - V.length
decreasing_by omega

def tight_price (u f : Nat) := Anchor.bin f + u - ((f-u)+(u+1)/2)
theorem Active.strong_plus (J : Giant T U G k) (P : Pool T G E) (I : Indexing T G E z d)
    (L : Active T G E z V F) (incl : without G I.leaves ⊆ F)
    (bd : Bridge T E z (without G I.leaves) F) (sil : ¬Silent T z) (size : (without G I.leaves).length < F.length) :
    Form.Block T (List.finRange t) V (tight_price (without G I.leaves).length F.length) := by
  classical
  let W := without G I.leaves
  have hw : z ∈ W := omitted.mpr ⟨L.ex.sub L.root,fun h => ((I.adj P).mp h).1 rfl⟩
  have zf := incl hw
  let S : List (Slot n) := slots (F.erase z) ++ W.map (fun x => some (z,x))
  let p := fun v => decide (DeadAfter T z v)
  let K := S.filter p
  have nw : W.Nodup := omit_nd _ J.conn.nd

  let visible := fun a => decide (∃ x ∈ W, InnerPair W x a)
  let K₀ := K.filter visible
  let K₁ := K.filter (fun p => !visible p)
  have access (x) (hx : x ∈ F) (nx : x ≠ z) (y) (hy : y ∈ W) (ny : y ≠ z)
      (pay : ∀ M, Valid T (List.finRange t) M → matrix M x y = 0) :
      ∃ a ∈ K, InnerPair W x a := by
    rcases slots_mem (F.erase z) ((List.mem_erase_of_ne nx).mpr hx)
        ((List.mem_erase_of_ne ny).mpr (incl hy)) with hv|hv
    · exact ⟨_,List.mem_filter.mpr ⟨List.mem_append_left _ hv,decide_eq_true
        (show DeadAfter T z (some (x,y)) from ⟨by simp [nx],fun M hm _ => pay M hm⟩)⟩,y,hy,.inl rfl⟩
    exact ⟨_,List.mem_filter.mpr ⟨List.mem_append_left _ hv,decide_eq_true
        (show DeadAfter T z (some (y,x)) from ⟨by simp [ny],fun M hm _ => (hm.sym _ _).trans (pay M hm)⟩)⟩,
        y,hy,.inr rfl⟩
  have inner : W.length ≤ 2*K₀.length := by
    apply two_slots _ _ (W:=W) nw
    intro x h
    by_cases nx : x = z
    · subst x
      have eq := omit_len L.nd nw incl
      change W.length < F.length at size
      obtain ⟨v,hv⟩ := List.exists_mem_of_length_pos (show 0 < (without F W).length by omega)
      obtain ⟨vh,vo⟩ := omitted.mp hv
      have va := ((I.adj P).mp (Classical.byContradiction (fun e =>
        vo (omitted.mpr ⟨L.ex.sub (L.ex.inside vh),e⟩))))
      obtain ⟨y,hy,ny,b,line,ab⟩ := bd sil v vh vo
      obtain ⟨u,_,ub⟩ := va.line P
      obtain ⟨w,_,wb⟩ := ab.line P
      have dz : DeadAfter T z (some (z,y)) := by
        refine ⟨by simp [ny],?_⟩
        intro M hm nz
        have pay := (hm.col_tangent nz).sum line
        rw [hm.disjoint ub,hm.disjoint wb] at pay
        simpa [Rat.add_zero] using pay
      have az : some (z,y) ∈ K :=
        List.mem_filter.mpr ⟨List.mem_append_right _ (List.mem_map.mpr ⟨y,hy,rfl⟩),decide_eq_true dz⟩
      exact ⟨_,List.mem_filter.mpr ⟨az,decide_eq_true (show ∃ x ∈ W, InnerPair W x (some (z,y)) from
        ⟨_,hw,_,hy,.inl rfl⟩)⟩,y,hy,.inl rfl⟩
    obtain ⟨a,ka,xa⟩ : ∃ a ∈ K, InnerPair W x a := by
      rcases forced_pair P J I h nx with c|⟨y,hy,ny,_,a,l⟩
      · exact ⟨_,List.mem_filter.mpr ⟨List.mem_append_right _ (List.mem_map.mpr ⟨x,h,rfl⟩),
          decide_eq_true (show DeadAfter T z (some (z,x)) from ⟨by simp [nx],c⟩)⟩,z,hw,.inr rfl⟩
      exact access x (incl h) nx y hy ny (fun _ v => v.disjoint l)
    exact ⟨a,List.mem_filter.mpr ⟨ka,decide_eq_true (show ∃ x ∈ W, InnerPair W x a from ⟨_,h,xa⟩)⟩,xa⟩
  have outer : (without F W).length ≤ K₁.length := by
    apply disjoint_charge _ _ (InnerPair W) (omit_nd _ L.nd)
    · intro x h
      obtain ⟨hx,ex⟩ := omitted.mp h
      have ne : x ≠ z := fun e => ex (e.symm ▸ hw)
      obtain ⟨y,hy,ny,b,line,_⟩ := bd sil x hx ex
      obtain ⟨a,ka,xa⟩ := access x hx ne y hy ny (fun _ hm => (hm.sym x y).trans (hm.disjoint line))
      have no : ¬∃ u ∈ W, InnerPair W u a := by
        obtain ⟨l,hl,r⟩ := xa
        rintro ⟨d,hd,w,hw,eq⟩
        grind
      exact ⟨_,List.mem_filter.mpr ⟨ka,by simp [visible,no]⟩,xa⟩
    · intro x hx y _ j a b
      obtain ⟨_,ha,u⟩ := a
      obtain ⟨_,hb,v⟩ := b
      have out := (omitted.mp hx).2
      grind
  have gain : (F.length-W.length)+(W.length+1)/2 ≤ (S.filter p).length := by
    have l := omit_len L.nd nw incl
    have l' := List.length_erase_of_mem hw
    have sum : K₀.length+K₁.length=K.length := by have := filter_split K visible;unfold K₀ K₁;omega
    change _ ≤ K.length
    omega
  refine ⟨S.filter (fun v => !p v),?_,?_⟩
  · have spl := filter_split S p
    have eq : S.length = Anchor.bin F.length + W.length := by
      unfold S
      rw [List.length_append,List.length_map,Form.slots_length,List.length_erase_of_mem zf,
          Nat.sub_add_cancel (List.length_pos_of_mem zf)]
    change _ ≤ tight_price W.length F.length
    unfold tight_price
    omega
  intro M hm hz zero
  have pivot : diag M z = 0 := by
    have h : some (z,z) ∈ S := List.mem_append_right _ (List.mem_map.mpr ⟨z,hw,rfl⟩)
    exact zero _ (List.mem_filter.mpr ⟨h,by simp [p,DeadAfter]⟩)
  have test : Zero S M := by
    intro v hv
    by_cases dead : DeadAfter T z v
    · exact dead.2 M hm pivot
    exact zero _ (List.mem_filter.mpr ⟨hv,by simp [p,dead]⟩)
  have root (x) (hx : x ∈ F) : matrix M z x = 0 := by
    by_cases h : x ∈ I.leaves
    · obtain ⟨b,_,line⟩ := ((I.adj P).mp h).line P
      exact hm.disjoint line
    have v : x ∈ W := omitted.mpr ⟨L.ex.sub (L.ex.inside hx),h⟩
    exact test _ (List.mem_append_right _ (List.mem_map.mpr ⟨x,v,rfl⟩))
  have v (x) (hx : x ∈ F) (y) (hy : y ∈ F) : matrix M x y = 0 := by
    by_cases l : x = z
    · exact l.symm ▸ root _ hy
    by_cases r : y = z
    · subst y
      exact (hm.sym _ _).trans (root _ hx)
    rcases slots_mem (F.erase z) ((List.mem_erase_of_ne l).mpr hx) ((List.mem_erase_of_ne r).mpr hy) with hv|hv
    · exact test _ (List.mem_append_left _ hv)
    exact (hm.sym x y).trans (test _ (List.mem_append_left _ hv))
  have h := L.ex.chart
  have hd : Zero V (diag M) := h _ (hm.lin_tangent hz) (fun x hx => v x hx x hx)
  have rows (x) (hx : x ∈ F) : Zero V (matrix M x) :=
    h _ (hm.col_tangent (v x hx x hx)) (v x hx)
  intro x hx y hy
  exact h _ (hm.col_tangent (hd x hx)) (fun a ha => (hm.sym x a).trans (rows a ha x hx)) y hy




end Erasure.Star
#print axioms Erasure.Star.Active.strong_plus
#print axioms Erasure.Star.Tight.exhaust_plus
