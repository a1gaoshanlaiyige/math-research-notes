import StarHinge

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


def DeadAfter (T : Table n t m) (z : Fin n) (p : Slot n) :=
  p ≠ some (z,z) ∧ ∀ M, Valid T (List.finRange t) M → diag M z = 0 → M p = 0

theorem forced_pair (P : Pool T G E) (J : Giant T U G k)
    (I : Indexing T G E z d) (hx : x ∈ without G I.leaves) (ne : x ≠ z) :
    (∀ M, Valid T (List.finRange t) M → diag M z = 0 → matrix M z x = 0) ∨
    ∃ y ∈ without G I.leaves, y ≠ z ∧ y ≠ x ∧ ∃ a, Triple T x y a := by
  by_cases haveEdge : deg E x = 0
  · exact .inl (fun _ h r => fixed_tangent T (isolated_true J P (omitted.mp hx).1 haveEdge) (h.col_tangent r))
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos (show 0 < (arms E x).length from Nat.pos_of_ne_zero haveEdge)
  obtain ⟨a,b,A⟩ := P.arm he
  have notz (a) (ea : e a) : a ≠ z := by
    rintro rfl
    exact (omitted.mp hx).2 ((I.adj P).mpr ⟨ne,e,(in_arms.mp he).1,ea,A.here⟩)
  by_cases ae : a ∈ I.leaves
  · by_cases be : b ∈ I.leaves
    · left
      intro M h r
      obtain ⟨_,_,al⟩ := ((I.adj P).mp ae).line P
      obtain ⟨_,_,bl⟩ := ((I.adj P).mp be).line P
      have u := (h.col_tangent r).sum A.line
      rw [h.disjoint al,h.disjoint bl] at u
      simpa [Rat.add_zero] using u
    exact .inr ⟨_,omitted.mpr ⟨A.hb,be⟩,notz b A.flip.rotate.here,A.xb.symm,a,A.line.flip⟩
  exact .inr ⟨_,omitted.mpr ⟨A.ha,ae⟩,notz a A.rotate.here,A.xa.symm,b,A.line⟩

def InnerPair (W : List (Fin n)) (x : Fin n) (a : Slot n) :=
  ∃ y ∈ W, a = some (x,y) ∨ a = some (y,x)

theorem two_slots (r : List (Fin n)) (K : List (Slot n)) (nd : r.Nodup)
    (cover : ∀ x ∈ r, ∃ a ∈ K, InnerPair W x a) : r.length ≤ 2*K.length := by
  rw [Nat.mul_comm,←tally_const]
  apply tally_cover nd cover
  intro a ha
  cases a with
  | none =>
    have h : keep r (fun x => InnerPair W x none) = [] :=
      List.eq_nil_iff_forall_not_mem.mpr (fun x hx => by
        obtain ⟨_,y,_,e|e⟩ := kept.mp hx <;> contradiction)
    rw [h];simp
  | some p =>
    refine Nat.le_trans (show (keep r fun x => InnerPair W x (some p)).length ≤ [p.1,p.2].length from ?_) (by simp)
    apply size_of_subset (List.filter_sublist.nodup nd)
    intro x hx
    obtain ⟨_,y,_,e⟩ := kept.mp hx
    rcases e with h|h <;> simp [Option.some.inj h]

def stronger (u f : Nat) := Anchor.bin f + u - ((f-u)+u/2)
theorem Active.strong (J : Giant T U G k) (P : Pool T G E) (I : Indexing T G E z d)
    (L : Active T G E z V F) (incl : without G I.leaves ⊆ F)
    (bd : Bond T z (without G I.leaves) F) (sil : ¬Silent T z) :
    Form.Block T (List.finRange t) V (stronger (without G I.leaves).length F.length) := by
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
  have inner : (W.erase z).length ≤ 2*K₀.length := by
    apply two_slots _ _ (W:=W) (nw.erase _)
    intro x hx
    have h : x ∈ W := List.mem_of_mem_erase hx
    have nx : x ≠ z := by intro e;subst x;exact nw.not_mem_erase hx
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
      obtain ⟨y,hy,ny,b,line⟩ := bd sil x hx ex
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
  have gain : (F.length-W.length)+W.length/2 ≤ (S.filter p).length := by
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
    change _ ≤ stronger W.length F.length
    unfold stronger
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
#print axioms Erasure.Star.Active.strong
