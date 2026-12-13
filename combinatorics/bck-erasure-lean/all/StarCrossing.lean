import StarPivot

/-!
# Overlaps at full rank

Two centres share at most four leaves. A second high degree uses
the slack available to every other centre simultaneously.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace


private theorem Tight.free (Z : Tight T G k) (J : Giant T U G k) (h : Exposure T G V D)
    {B : List (Fin n)} (nd : B.Nodup) (sub : B ⊆ G)
    (fresh : ∀ x ∈ B, x ∉ V)
    (chart : ∀ f, Space T (List.finRange t) f → Zero V f → Zero B f) :
    V.length + B.length ≤ 2*D.length + 2 := by
  have exp : Exposure T G (V++B) D := by
    refine ⟨List.nodup_append.mpr ⟨h.nd,nd,fun _ hx _ hy e => fresh _ hy (e ▸ hx)⟩,
      fun _ hv => (List.mem_append.mp hv).elim (fun a => h.sub a) (fun a => sub a),
      by rw [List.length_append]; have := h.pos; omega,
      fun _ hd => List.mem_append.mpr (.inl (h.inside hd)),?_⟩
    intro f hf he v hv
    have hz := h.chart f hf he
    exact (List.mem_append.mp hv).elim (hz v) (chart _ hf hz v)
  rw [←List.length_append]
  exact Z.short J exp

private theorem Tight.common_oriented (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (hz : z ∈ G) (hw : w ∈ G) {i : Fin t} (on : T.w i z = true) (off : T.w i w = false)
    {L : List (Fin n)} (nd : L.Nodup) (both : ∀ y ∈ L, Adj E z y ∧ Adj E w y) :
    L.length ≤ 4 := by
  obtain ⟨I⟩ := P.index z
  let V := z::I.leaves
  have xv : Exposure T G V I.basis := I.expose P hz
  let B := keep G fun b => b ≠ z ∧ ∃ y ∈ L, Triple T w y b
  have nb : B.Nodup := List.filter_sublist.nodup J.conn.nd
  have sub : B ⊆ G := List.filter_sublist.subset
  have fresh (b) (hb : b ∈ B) : b ∉ w::V := by
    obtain ⟨_,ne,y,hy,e⟩ := kept.mp hb
    have one := e.other off ((both _ hy).1.off P on)
    intro eq
    rcases List.mem_cons.mp eq with rfl|eq
    · simp [off] at one
    have h := ((I.adj P).mp ((List.mem_cons.mp eq).resolve_left ne)).off P on
    simp [h] at one
  have chart (f) (hf : Space T (List.finRange t) f) (zero : Zero (w::V) f) :
      Zero B f := by
    intro b hb
    obtain ⟨_,_,y,hy,e⟩ := kept.mp hb
    have ew := zero w (by simp)
    have ey := zero y (List.mem_cons_of_mem _ (List.mem_cons_of_mem _
      ((I.adj P).mpr (both _ hy).1)))
    have g := hf.sum e
    grind
  have inj (x) (hx : x ∈ L) (y) (hy : y ∈ L) (b) (p : Triple T w x b)
      (q : Triple T w y b) : x = y :=
    P.sep.third ((both _ hx).1.mem P) ((both _ hy).1.mem P) p.flip q.flip
  have vlen : V.length = 2*deg E z+1 := by rw [show V = z::I.leaves by rfl,List.length_cons,I.len]
  have dlen : I.basis.length = deg E z+1 := by simp [Indexing.basis]
  by_cases seen : w ∈ V
  · have cap := Z.free J xv nb sub (fun b hb v => fresh _ hb (List.mem_cons_of_mem _ v))
      (fun f hf zero => chart f hf (fun a ha => zero a ((List.mem_cons.mp ha).elim
        (fun e => e.symm ▸ seen) id)))
    have pay : L.length ≤ (z::B).length := by
      apply disjoint_charge L _ (fun x b => Triple T w x b) nd _ inj
      intro y hy
      obtain ⟨b,hb,g⟩ := (both _ hy).2.line P
      by_cases e : b = z
      · exact ⟨_,List.mem_cons.mpr (.inl e),g⟩
      exact ⟨b,List.mem_cons_of_mem _ (kept.mpr ⟨hb,e,y,hy,g⟩),g⟩
    rw [List.length_cons] at pay
    omega
  have cap := Z.free J (xv.add hw seen) nb sub fresh chart
  have pay : L.length ≤ B.length := by
    apply disjoint_charge L _ (fun x b => Triple T w x b) nd _ inj
    intro y hy
    obtain ⟨d,e,h,ew,ey⟩ := (both _ hy).2
    obtain ⟨b,A⟩ := ((P.mem _).mp h).through ew ey (Ne.symm d)
    have ne : b ≠ z := by
      intro eq
      have f : Adj E z w :=
        ⟨fun t => by rw [t,on] at off; contradiction,e,h,eq ▸ A.rotate.rotate.here,ew⟩
      exact seen (List.mem_cons_of_mem _ ((I.adj P).mpr f))
    exact ⟨b,kept.mpr ⟨A.hb,ne,y,hy,A.line⟩,A.line⟩
  simp only [List.length_cons] at cap
  omega

theorem Tight.common (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (hz : z ∈ G) (hw : w ∈ G) (ne : z ≠ w)
    {L : List (Fin n)} (nd : L.Nodup) (both : ∀ y ∈ L, Adj E z y ∧ Adj E w y) :
    L.length ≤ 4 := by
  obtain ⟨i,f⟩ : ∃ i, T.w i z ≠ T.w i w := by
    apply Classical.byContradiction
    exact fun h => ne (P.sep _ hz _ hw (fun i => Classical.byContradiction
      fun r => h ⟨i,r⟩))
  cases a : T.w i z <;> cases b : T.w i w
  · exact False.elim (f (a.trans b.symm))
  · exact Z.common_oriented J P hw hz b a nd (fun _ h => (both _ h).symm)
  · exact Z.common_oriented J P hz hw a b nd both
  exact False.elim (f (a.trans b.symm))

theorem Tight.covered (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E) {H : List (Fin n)}
    (zh : z ∈ G) (sub : H ⊆ G) (fr : z ∉ H) :
    2*deg E z + (linkUnion E G H).length ≤ (linkUnion E G (z::H)).length + 4*H.length := by
  obtain ⟨I⟩ := P.index z
  let L := linkUnion E G H
  let r := keep I.leaves fun x => x ∈ L
  have inc : r ⊆ I.leaves := List.filter_sublist.subset
  have nd : r.Nodup := List.filter_sublist.nodup (I.nd P)
  have pay : r.length ≤ H.length*4 := by
    rw [←tally_const]
    apply tally_cover (R := fun a b => Adj E b a) nd
    · intro a ha
      exact (linkUnion_at.mp (kept.mp ha).2).2
    intro w hw
    apply Z.common J P zh (sub hw) (fun e => fr (e.symm ▸ hw)) (List.filter_sublist.nodup nd)
    exact fun x hx => ⟨(I.adj P).mp (inc (kept.mp hx).1),(kept.mp hx).2⟩
  have total : (L ++ without I.leaves r).length ≤ (linkUnion E G (z::H)).length := by
    apply size_of_subset
    · apply List.nodup_append.mpr
      refine ⟨List.filter_sublist.nodup J.conn.nd,omit_nd _ (I.nd P),?_⟩
      intro x hx y hy eq
      subst y
      exact (omitted.mp hy).2 (kept.mpr ⟨(omitted.mp hy).1,hx⟩)
    intro x hx
    apply linkUnion_at.mpr
    rcases List.mem_append.mp hx with g|g
    · obtain ⟨xg,w,hw,a⟩ := linkUnion_at.mp g
      exact ⟨xg,_,List.mem_cons_of_mem _ hw,a⟩
    have a := (I.adj P).mp (omitted.mp g).1
    exact ⟨a.mem P,z,by simp,a⟩
  rw [List.length_append] at total
  have len := omit_len (I.nd P) nd inc
  rw [I.len] at len
  unfold L at total
  omega

theorem Tight.tally_degree (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    {H : List (Fin n)} (nd : H.Nodup) (sub : H ⊆ G) :
    tally H (deg E) ≤ k + 1 + 2*Anchor.bin H.length := by
  have total : 2*tally H (deg E) ≤ (linkUnion E G H).length + 4*Anchor.bin H.length := by
    induction H with
    | nil => simp
    | cons z H ih =>
      obtain ⟨fr,d⟩ := List.nodup_cons.mp nd
      have s : H ⊆ G := fun _ h => sub (List.mem_cons_of_mem _ h)
      have a := ih d s
      have q := Z.covered J P (sub (show z ∈ z::H by simp)) s fr
      rw [tally_cons,List.length_cons,Anchor.bin_add,show Anchor.bin 1 = 0 by decide,Nat.mul_one]
      omega
  have cnt := size_of_subset (show (linkUnion E G H).Nodup from
    List.filter_sublist.nodup J.conn.nd) (show linkUnion E G H ⊆ G from List.filter_sublist.subset)
  have := J.size
  omega

theorem isolated_true (J : Giant T U G k) (P : Pool T G E)
    (hx : x ∈ G) (zero : deg E x = 0) :
    ∀ i, T.w i x = true := by
  obtain ⟨b,v⟩ := isolate_fixed J P hx zero
  cases b
  case true => exact v
  let V := keep G fun y => y = x ∨ ∀ i, T.w i y = true
  have nd : V.Nodup := List.filter_sublist.nodup J.conn.nd
  have sub : V ⊆ G := List.filter_sublist.subset
  have h : x ∈ V := kept.mpr ⟨hx,.inl rfl⟩
  have small : V.length ≤ 2 := by
    apply disjoint_charge V [false,true] (fun v b => ∀ i, T.w i v = b) nd
    · intro y hy
      rcases (kept.mp hy).2 with rfl|g
      · exact ⟨false,by simp,v⟩
      exact ⟨true,by simp,g⟩
    exact fun a ha b hb _ e f => P.sep a (sub ha) b (sub hb) (fun i => (e i).trans (f i).symm)
  have out : ¬ G ⊆ V := by
    intro all
    have cap := size_of_subset J.conn.nd all
    have := J.threshold
    have := J.refined.1
    omega
  obtain ⟨y,hy,a,ha,fa,b,hb,l⟩ := J.conn.cross V nd sub (List.length_pos_of_mem h) out
  have xa : x ≠ a := fun e => fa (e ▸ h)
  have eq : y = x := by
    apply Classical.byContradiction
    intro no
    have yt := (kept.mp hy).2.resolve_left no
    exact xa (P.sep _ hx _ ha fun i => (v i).trans (l.rotate.flip.blocked (yt i)).symm)
  subst y
  have xb : x ≠ b := by
    rintro rfl
    apply fa
    exact kept.mpr ⟨ha,.inr fun i => l.flip.other (v i) (v i)⟩
  have ab : a ≠ b := by
    rintro rfl
    have hk := Nat.le_trans (Anchor.bin_mono J.threshold) J.large
    have i : Fin t := ⟨0,by rw [show Anchor.bin 7=21 by decide] at hk;omega⟩
    have q := l i
    cases ha' : T.w i a <;> simp [one,v i,ha'] at q
  have A : ArmAt T G (tri x a b) x a b := ⟨hx,ha,hb,xa,xb,ab,l,fun _ => Iff.rfl⟩
  have g : tri x a b ∈ arms E x := in_arms.mpr ⟨(P.mem _).mpr A.hits,A.here⟩
  have := List.length_pos_of_mem g
  unfold deg at zero
  omega

theorem Tight.rapid (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z) {a : Nat} (budget : 3*E.length+2 ≤ G.length+k+a)
    (idle_fee : ∀ v ∈ G, deg E v = 0 → 3*E.length+3 ≤ G.length+k+a) :
    ∃ d : Nat, 1 ≤ d ∧ d ≤ q+3 ∧ d + q ≤ k ∧
      2*tally G (price E) ≤ 2*price E z + d*(d-1) + min d (q+7-d)*(q+a-d) := by
  let V := without G [z]
  let Y := keep V fun v => deg E v = 0
  let W := without V Y
  have nv : V.Nodup := omit_nd _ J.conn.nd
  have ny : Y.Nodup := List.filter_sublist.nodup nv
  have sy : Y ⊆ V := List.filter_sublist.subset
  have idle : Y.length ≤ 1 := by
    apply disjoint_charge Y [true] (fun v b => ∀ i, T.w i v = b) ny
    · intro v h
      exact ⟨true,by simp,isolated_true J P (omitted.mp (sy h)).1 (kept.mp h).2⟩
    exact fun v hv w hw _ e f => P.sep v (omitted.mp (sy hv)).1 w (omitted.mp (sy hw)).1
      (fun i => (e i).trans (f i).symm)
  have saved : Y.length = 0 ∨ 3*E.length+3 ≤ G.length+k+a := by
    by_cases none : Y.length = 0
    · exact .inl none
    obtain ⟨v,h⟩ := List.exists_mem_of_length_pos (Nat.pos_of_ne_zero none)
    exact .inr (idle_fee v (omitted.mp (sy h)).1 (kept.mp h).2)
  have zero : tally Y (price E) ≤ tally Y (fun _ => 0) :=
    tally_mono fun v h => by rw [price,(kept.mp h).2]; decide
  rw [tally_const,Nat.mul_zero] at zero
  have pos (v) (h : v ∈ W) : 0 < deg E v := by
    obtain ⟨inV,notY⟩ := omitted.mp h
    exact Nat.pos_of_ne_zero fun eq => notY (kept.mpr ⟨inV,eq⟩)
  have side (v) (h : v ∈ W) : v ∈ G ∧ v ≠ z := by
    simpa using omitted.mp (omitted.mp h).1

  have n1 : 1 + V.length = G.length :=
    omit_len J.conn.nd (V:=[z]) (by simp) (by simp [C.root])
  have n2 : Y.length + W.length = V.length := omit_len nv ny sy
  have tail : tally V (price E) ≤ tally Y (price E) + tally W (price E) :=
    tally_partition nv _
  have main : tally G (price E) ≤ tally [z] (price E) + tally V (price E) :=
    tally_partition J.conn.nd _
  rw [tally_cons,tally_nil] at main
  have nw : W.Nodup := omit_nd _ nv
  have len := (Z.scale J).1
  have hk := J.threshold
  obtain ⟨x,hx,big⟩ := maximum_of W (deg E) (by omega)
  let R := without W [x]
  let u := deg E x
  let v := min u (q+7-u)
  have h₁ : 1 ≤ u := pos _ hx
  have h₂ : u ≤ q + 3 := by
    obtain ⟨p,ne⟩ := side _ hx
    have q := Z.tally_degree J P (H:=[x,z]) (by simp [ne]) (by simp [p,C.root])
    rw [tally_cons,tally_cons,tally_nil,show Anchor.bin [x,z].length = 1 by simp;decide] at q
    have := C.size
    unfold u
    omega
  have n3 : 1 + R.length = W.length := omit_len nw (V:=[x]) (by simp) (by simp [hx])
  have rsub : R ⊆ W := omit_sub _ _
  have nx (y) (hy : y ∈ R) : y ≠ x := fun eq => (omitted.mp hy).2 (List.mem_singleton.mpr eq)
  have eq := C.size
  have cap (y) (hy : y ∈ R) : deg E y ≤ v := by
    obtain ⟨h,ne⟩ := side _ (rsub hy)
    obtain ⟨p,d⟩ := side _ hx
    have g := Z.tally_degree J P (H:=[y,x,z]) (by simp [nx y hy,ne,d]) (by simp [h,p,C.root])
    rw [tally_cons,tally_cons,tally_cons,tally_nil,show Anchor.bin [y,x,z].length = 3 by simp;decide] at g
    exact Nat.le_min.mpr ⟨big _ (rsub hy),by unfold u;omega⟩
  obtain ⟨r,hi,cut⟩ := bound_pair (V:=R) (omit_nd _ nw)
    (fun y hy => pos _ (rsub hy)) cap P (z:=z) (x:=x)
    (fun h => (side _ (rsub h)).2 rfl) (fun h => nx _ h rfl) (side _ hx).2.symm
  have fee := Nat.mul_le_mul_left v (show r ≤ q+a-u by unfold u;omega)
  have pay : tally W (price E) ≤ tally [x] (price E) + tally R (price E) :=
    tally_partition nw _
  rw [tally_cons,tally_nil] at pay
  have usd : 2*price E x = u*(u-1) := by
    have c := bin_eq u
    have d := congrArg (fun z => u*z) (show u-1+1=u by omega)
    change 2*Anchor.bin u = _
    grind
  refine ⟨u,h₁,h₂,by have := mx _ (side _ hx).1;unfold u;omega,?_⟩
  change 2*tally G (price E) ≤ 2*price E z + u*(u-1) + v*(q+a-u)
  omega

theorem Tight.faster (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z) {a : Nat} (budget : 3*E.length+3 ≤ G.length+k+a) :
    ∃ d : Nat, 1 ≤ d ∧ d ≤ q+3 ∧ d + q ≤ k ∧
      2*tally G (price E) ≤ 2*price E z + d*(d-1) + min d (q+7-d)*(q+a-d) := by
  apply Z.rapid J P C mx
  · omega
  intro v _ _
  omega

theorem Tight.two_velocities (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z) {a : Nat} (budget : 3*E.length+3 ≤ G.length+k+a) :
    ∃ d : Nat, 1 ≤ d ∧ d ≤ q+3 ∧ d + q ≤ k ∧
      2*tally G (price E) ≤ 2*price E z + d*(d-1) + min d (q+7-d)*(q+a+1-d) := by
  obtain ⟨d,h₁,h₂,h₃,p⟩ := Z.faster J P C mx budget
  refine ⟨d,h₁,h₂,h₃,?_⟩
  have h := Nat.mul_le_mul_left (min d (q+7-d)) (show q+a-d ≤ q+a+1-d by omega)
  omega

end Erasure.Star
#print axioms Erasure.Star.Tight.two_velocities
