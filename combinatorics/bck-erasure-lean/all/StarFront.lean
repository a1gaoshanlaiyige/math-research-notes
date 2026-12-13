import StarWindowPrice

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

theorem Reps.heavy (u : Reps T U) (hk : 10 ≤ k) (hn : n ≤ 2*k+2)
    (large : Anchor.bin k < t)
    (sub : G ⊆ U) (sh : Shut T U G) (con : Connected T G)
    (c : 2*k ≤ G.length+11) : 2*k ≤ G.length+1 := by
  apply Classical.byContradiction
  intro no
  have ub := size_of_subset u.nd (show U ⊆ List.finRange n from
    fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have aux : Shut T U (without U G) :=
    (show Shut T U U from fun _ _ _ h _ _ _ => h).minus sh (List.Subset.refl U)
  have len := omit_len u.nd con.nd sub
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos con.pos
  have block := con.half_bill (fun _ h _ e => u.sep _ (sub h) _ (sub e)) hx
  have pay (p) (small : (without U G).length ≤ p) :
      ∃ d, 8*d ≤ (without U G).length*(p+7) ∧ t ≤ Anchor.bin ((G.length+1)/2)+2+d := by
    obtain ⟨d,b,bill⟩ := aux.local_cost (p:=p) (List.finRange t)
      (omit_sub _ _) (omit_nd _ u.nd)
      (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) small)
    have upper := Form.Cost.bound u ((block.cost U).join b (omit_cover U G) sh) (P1.Ordered.indices t)
    rw [List.length_finRange] at upper
    exact ⟨d,bill,by omega⟩
  by_cases big : 2*k ≤ G.length+3
  · obtain ⟨d,bill,cost⟩ := pay 5 (by omega)
    have m := Anchor.bin_mono (show (G.length+1)/2 ≤ k-1 by omega)
    have e := Anchor.bin_add (k-1) 1
    rw [show k-1+1=k by omega,show Anchor.bin 1=0 by decide,Nat.mul_one] at e
    omega
  by_cases mid : 2*k ≤ G.length+6
  · obtain ⟨d,bill,cost⟩ := pay 8 (by omega)
    have m := Anchor.bin_mono (show (G.length+1)/2 ≤ k-2 by omega)
    have e := Anchor.bin_add (k-2) 2
    rw [show k-2+2=k by omega,show Anchor.bin 2=1 by decide,Nat.mul_comm _ 2] at e
    omega
  by_cases late : 2*k ≤ G.length+8
  · obtain ⟨d,bill,cost⟩ := pay 10 (by omega)
    have m := Anchor.bin_mono (show (G.length+1)/2 ≤ k-3 by omega)
    have e := Anchor.bin_add (k-3) 3
    rw [show k-3+3=k by omega,show Anchor.bin 3=3 by decide,Nat.mul_comm _ 3] at e
    omega
  by_cases last : 2*k ≤ G.length+9
  · obtain ⟨d,bill,cost⟩ := pay 11 (by omega)
    have m := Anchor.bin_mono (show (G.length+1)/2 ≤ k-4 by omega)
    have e := Anchor.bin_add (k-4) 4
    rw [show k-4+4=k by omega,show Anchor.bin 4=6 by decide,Nat.mul_comm _ 4] at e
    omega
  obtain ⟨d,bill,cost⟩ := pay 13 (by omega)
  have m := Anchor.bin_mono (show (G.length+1)/2 ≤ k-5 by omega)
  have e := Anchor.bin_add (k-5) 5
  rw [show k-5+5=k by omega,show Anchor.bin 5=10 by decide,Nat.mul_comm _ 5] at e
  omega
open P1.Dynamic Form
theorem Form.Block.separate (h : Form.Block T (List.finRange t) V d)
    (nd : r.Nodup) (short : r.length < t)
    (charge : ∀ i ∈ r, ∃ x ∈ V, ∃ y ∈ V, Spot T i x y) :
    r.length ≤ d := by
  let s := List.finRange t
  obtain ⟨w,unused⟩ : ∃ w, w ∉ r := by
    apply Classical.byContradiction
    intro no
    have len := size_of_subset (P1.Ordered.indices t)
      (show List.finRange t ⊆ r from fun i _ => Classical.byContradiction fun a => no ⟨i,a⟩)
    rw [List.length_finRange] at len
    omega
  let pass := fun (i : Fin t) (F : Data n) =>
    Valid T s F ∧ F none = 0 ∧ ∀ x ∈ V, ∀ y ∈ V, Spot T i x y → matrix F x y = 0
  let hit := fun (i : Fin t) (F : Data n) =>
    Valid T s F ∧ F none = 0 ∧ ∃ x ∈ V, ∃ y ∈ V, Spot T i x y ∧ matrix F x y ≠ 0
  have h₀ := valid_closed T s
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    obtain ⟨x,hx,y,hy,p,z⟩ := hf.2.2
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,by simp [axpy,hf.2.1,hg.2.1,Rat.zero_add],x,hx,y,hy,p,?_⟩
    change matrix f x y + c * matrix g x y ≠ 0
    rw [hg.2.2 x hx y hy p,Rat.mul_zero,Rat.add_zero]
    exact z
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,rfl,fun _ _ _ _ _ => rfl⟩,?_⟩
    intro f g c hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,by simp [axpy,hf.2.1,hg.2.1,Rat.zero_add],?_⟩
    intro x hx y hy p
    change matrix f x y + c * matrix g x y = 0
    rw [hg.2.2 _ hx _ hy p,hf.2.2 _ hx _ hy p,Rat.mul_zero,Rat.add_zero]
  have val (i j : Fin t) (x y) (p : Spot T i x y) :
      matrix (feature (row T j)) x y = 0 ↔ j ≠ i := by
    rw [Ne,←p j]
    cases hr : T.w j x <;> cases hu : T.w j y <;>
      simp [matrix,feature,row,bit,hr,hu] <;> grind
  let X := fun i => axpy (feature (row T i)) (feature (row T w)) (-1)
  have read (i j : Fin t) (x y) (p : Spot T i x y) (hi : i ∈ r) :
      matrix (X j) x y = 0 ↔ j ≠ i := by
    have neq : w ≠ i := fun e => unused (e.symm ▸ hi)
    change matrix (feature (row T j)) x y + (-1) * matrix (feature (row T w)) x y = 0 ↔ _
    rw [(val i w x y p).mpr neq,Rat.mul_zero,Rat.add_zero]
    exact val _ _ _ _ p
  have tri : Tri pass hit r X := by
    intro i hi
    obtain ⟨x,hx,y,hy,p⟩ := charge i hi
    have ok : Valid T s (X i) := h₀.2 _ _ _ (square T (List.mem_finRange i))
      (square T (List.mem_finRange w))
    have zero : (X i) none = 0 := by simp [X,axpy,feature,Rat.add_neg_cancel]
    exact ⟨⟨ok,zero,x,hx,y,hy,p,fun e => (read _ _ _ _ p hi).mp e rfl⟩,
      fun j hj h => ⟨ok,zero,fun _ _ _ _ q => (read _ _ _ _ q hj).mpr (by omega)⟩⟩
  obtain ⟨L,fee,kill⟩ := h
  obtain ⟨l,F,_,_,len,hf,hz⟩ := clear_tri pass hit closed add r nd _ tri L
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    obtain ⟨valid,z,x,hx,y,hy,_,no⟩ := (hf i hi).1
    exact no (kill _ valid z (hz _ hi) x hx y hy)
  rw [empty,List.length_nil] at len
  omega
theorem Active.sharp (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) (ready : Filled E z V) (mz : Mutable T z)
    (nd : r.Nodup) (sub : r ⊆ s) (hs : Sparse T s) (inside : ∀ i ∈ r, LocalRow T V i)
    (short : r.length < t) :
    r.length ≤ Anchor.bin ((V.length+1)/2)+1 ∧ r.length ≤ Anchor.bin (D.length+1) := by
  have C := L.window_connected P cc ready mz
  have subG : window T V ⊆ G := List.filter_sublist.subset.trans L.ex.sub
  have sep : Separated T (window T V) := fun _ h _ g => P.sep _ (subG h) _ (subG g)
  have bd := C.half_bill sep (in_window.mpr ⟨L.root,mz⟩)
  have lim := size_of_subset C.nd (show window T V ⊆ V from List.filter_sublist.subset)
  have a : ∀ i ∈ r, LocalRow T (window T V) i := by
    intro i hi
    obtain ⟨x,hx,y,hy,sp⟩ := inside _ hi
    exact ⟨_,in_window.mpr ⟨hx,sp.fresh hs (sub hi)⟩,_,
      in_window.mpr ⟨hy,sp.flip.fresh hs (sub hi)⟩,sp⟩
  exact ⟨Nat.le_trans (bd.separate nd short a)
    (Nat.add_le_add_right (Anchor.bin_mono (by omega)) 1),(chart_block L.ex.chart).separate nd short inside⟩


theorem Tight.idle_pay (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (root : z ∈ G) (mz : Mutable T z) (hx : x ∈ G) (ex : deg E x = 0) :
    3*E.length+3 ≤ G.length+k+7 := by
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,root,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  have sub : window T G ⊆ G := List.filter_sublist.subset
  have le := strict_sub cc.nd sub (fun h => by
    obtain ⟨i,ci⟩ := (in_window.mp (h hx)).2
    exact Bool.noConfusion (ci.symm.trans (isolated_true J P hx ex i)))
  have Z' : Tight T (window T G) k := by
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
  have := (Z'.connected_surplus cc (by omega) P').2.1 (by omega)
  omega

theorem Active.star_block (P : Pool T G E) (I : Indexing T G E z d)
    (L : Active T G E z V F) (incl : without G I.leaves ⊆ F) :
    Form.Block T (List.finRange t) V (Anchor.bin F.length + (without G I.leaves).length) := by
  let W := without G I.leaves
  have hw : z ∈ W := omitted.mpr ⟨L.ex.sub L.root,fun h => ((I.adj P).mp h).1 rfl⟩
  have zf := incl hw
  refine ⟨slots (F.erase z) ++ W.map (fun x => some (z,x)),?_,?_⟩
  · rw [List.length_append,List.length_map,Form.slots_length,List.length_erase_of_mem zf,
      Nat.sub_add_cancel (List.length_pos_of_mem zf)]
    exact Nat.le_refl _
  intro M hm hz test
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
