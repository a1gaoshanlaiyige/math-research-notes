import StarWindow

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

noncomputable def suburbs (V : List (Fin n)) (E : List (Edge n)) (z : Fin n) :=
  keep (arms E z) (Inside V)

theorem in_suburbs : e ∈ suburbs V E z ↔ e ∈ arms E z ∧ Inside V e := kept

theorem Active.width (P : Pool T G E) (L : Active T G E z V D)
    (I : Indexing T G E z d) :
    V.length ≤ (without G I.leaves).length+2*(suburbs V E z).length := by
  let M := keep V fun x => x ∈ I.leaves
  have mn : M.Nodup := List.filter_sublist.nodup L.ex.nd
  have take : M ⊆ V := List.filter_sublist.subset
  have charge : M.length ≤ tally (suburbs V E z) (fun _ => 2) := by
    apply tally_cover (R := fun x e => e x) mn
    · intro x hx
      obtain ⟨p,q⟩ := kept.mp hx
      obtain ⟨nx,e,he,hz,h⟩ := (I.adj P).mp q
      have ah : e ∈ arms E z := in_arms.mpr ⟨he,hz⟩
      exact ⟨_,in_suburbs.mpr ⟨ah,L.shut e ah x h p nx⟩,h⟩
    intro e he
    obtain ⟨a,b,A⟩ := P.arm (in_suburbs.mp he).1
    have c : keep M (fun x => e x) ⊆ [a,b] := by
      intro x hx
      obtain ⟨hy,h⟩ := kept.mp hx
      have nx := ((I.adj P).mp (kept.mp hy).2).1
      simpa using ((A.mark x).mp h).resolve_left nx
    exact size_of_subset (List.filter_sublist.nodup mn) c
  rw [tally_const] at charge
  have rem : without V M ⊆ without G I.leaves := by
    intro x hx
    obtain ⟨p,q⟩ := omitted.mp hx
    exact omitted.mpr ⟨L.ex.sub p,fun h => q (kept.mpr ⟨p,h⟩)⟩
  have lo := size_of_subset (omit_nd _ L.ex.nd) rem
  have len := omit_len L.ex.nd mn take
  omega

open Form

theorem Connected.half_bill (cc : Connected T H) (sep : Separated T H)
    (hz : z ∈ H) :
    Block T (List.finRange t) H (Anchor.bin ((H.length+1)/2)+1) := by
  obtain ⟨E,P⟩ := sep.pool
  by_cases yes : ∃ w ∈ H, Silent T w
  · obtain ⟨w,hw,sil⟩ := yes
    have c : ChartOn T (List.finRange t) [w] [] := by
      intro f hf _ y hy
      have := List.mem_singleton.mp hy
      subst y
      exact fixed_tangent T sil hf
    obtain ⟨A,_,ok,cost⟩ := cc.extend (by simp) (by simp [hw]) (by simp) (by simp) c
    simp only [List.length_singleton,List.length_nil] at cost
    exact (chart_block ok).relax (Nat.le_trans (Anchor.bin_mono (show A.length+1 ≤ (H.length+1)/2 by omega)) (by omega))
  obtain ⟨A,_,ok,cost⟩ := cc.chart (List.finRange t)
  have u : Unused T H E [] [z] := fun x h sil => False.elim (yes ⟨_,h,sil⟩)
  exact (begin_block P cc hz u ok).relax (by
    simp only [List.length_nil,Nat.add_zero]
    exact Nat.add_le_add_right (Anchor.bin_mono (by omega)) 1)

def LocalRow (T : Table n t m) (V : List (Fin n)) (i : Fin t) :=
  ∃ x ∈ V, ∃ y ∈ V, Spot T i x y

theorem Active.inner (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) (ready : Filled E z V) (mz : Mutable T z)
    (nd : r.Nodup) (sub : r ⊆ s) (hs : Sparse T s) (inside : ∀ i ∈ r, LocalRow T V i) :
    r.length ≤ Anchor.bin ((V.length+1)/2)+2 ∧ r.length ≤ Anchor.bin (D.length+1)+1 := by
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
  exact ⟨Nat.le_trans (bd.count nd a)
    (Nat.add_le_add_right (Anchor.bin_mono (by omega)) 2),(chart_block L.ex.chart).count nd inside⟩

private theorem boxlen {α : Type} (A B : List α) :
    (A.flatMap fun a => B.map fun b => (a,b)).length = A.length * B.length := by
  induction A with
  | nil => simp
  | cons a A ih => simp [ih,Nat.add_mul,Nat.add_comm]

theorem Pool.outer (P : Pool T G E) (hs : Sparse T s)
    (nd : r.Nodup) (sub : r ⊆ s) (live : ∀ i ∈ r, Through T G z i)
    (miss : ∀ i ∈ r, ¬LocalRow T V i) :
    r.length + Anchor.bin (suburbs V E z).length ≤ Anchor.bin (deg E z) := by
  let A := suburbs V E z
  let B := without (arms E z) A
  let cross (i : Fin t) := ∃ e ∈ A, ∃ f ∈ B, Meets T G i e f z
  let M := keep r cross
  have mn : M.Nodup := List.filter_sublist.nodup nd
  have sm : M ⊆ r := List.filter_sublist.subset
  have mix : M.length ≤ (A.flatMap fun a => B.map fun b => (a,b)).length := by
    apply disjoint_charge _ _ (fun i ef => Meets T G i ef.1 ef.2 z) mn
    · intro i hi
      obtain ⟨e,he,f,hf,p⟩ := (kept.mp hi).2
      exact ⟨(e,f),List.mem_flatMap.mpr ⟨e,he,List.mem_map.mpr ⟨f,hf,rfl⟩⟩,p⟩
    exact fun _ hi _ _ _ => Meets.only hs (sub (sm hi))
  have diag : (without r M).length ≤ Anchor.bin B.length := by
    apply PairCharge.count _ (omit_nd M nd) B (fun i e f => Meets T G i e f z)
      (fun _ _ _ h => h.flip)
    · intro i hi
      obtain ⟨h,fresh⟩ := omitted.mp hi
      obtain ⟨e,f,p⟩ := live _ h
      have outside (e f) (p : Meets T G i e f z) : e ∉ A := by
        intro he
        have no : f ∉ A := by
          intro hf
          obtain ⟨x,hx,_,y,hy,_,sp⟩ := p.spot
          exact miss _ h ⟨_,(in_suburbs.mp he).2 _ hx,_,(in_suburbs.mp hf).2 _ hy,sp⟩
        exact fresh (kept.mpr ⟨h,e,he,_,omitted.mpr ⟨in_arms.mpr ⟨(P.mem _).mpr p.second,p.fz⟩,no⟩,p⟩)
      exact ⟨e,omitted.mpr ⟨in_arms.mpr ⟨(P.mem _).mpr p.first,p.ez⟩,outside _ _ p⟩,
        f,omitted.mpr ⟨in_arms.mpr ⟨(P.mem _).mpr p.second,p.fz⟩,outside _ _ p.flip⟩,p.diff,p⟩
    exact fun _ hi _ _ _ _ => Meets.only hs (sub (omitted.mp hi).1)
  rw [boxlen] at mix
  have len := omit_len nd mn sm
  have na : A.Nodup := List.filter_sublist.nodup (P.arm_nd z)
  have num : A.length + B.length = deg E z := omit_len (P.arm_nd z) na List.filter_sublist.subset
  change r.length + Anchor.bin A.length ≤ Anchor.bin (deg E z)
  rw [←num,Anchor.bin_add]
  omega

end Erasure.Star
#print axioms Erasure.Star.Active.inner
#print axioms Erasure.Star.Pool.outer
