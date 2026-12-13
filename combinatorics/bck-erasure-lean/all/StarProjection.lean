import StarImages

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
private theorem boxlen {α : Type} (A B : List α) :
    (A.flatMap fun a => B.map fun b => (a,b)).length = A.length * B.length := by
  induction A with
  | nil => simp
  | cons a A ih => simp [ih,Nat.add_mul,Nat.add_comm]


/-- Directional isolation of at most seven rows in an active
projection. The moment calculation is over the full witness table. -/
def PatternBill (T : Table n t m) (r : List (Fin t)) (V : List (Fin n)) (d : Nat) :=
  ∀ (X : Fin n → Prop) (u : List (Fin t)), u.Nodup → Contrast T X u →
    (∀ x, X x → x ∈ V ∧ Mutable T x) → (∀ i ∈ u, i ∉ r) →
    r.length + min 7 u.length ≤ d+1

theorem Active.pattern_bill (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) {dx : Nat} (budget : Block T (List.finRange t) V dx)
    (ready : Filled E z V) (mz : Mutable T z)
    (nr : r.Nodup) (sub : r ⊆ s) (hs : Sparse T s) (inside : ∀ i ∈ r, LocalRow T V i) :
    PatternBill T r V
      (min (Anchor.bin ((V.length+1)/2)+1) dx) := by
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
  intro X u nd test part off
  have p := test.count nd bd nr a (fun _ h => in_window.mpr (part _ h)) off
  have q := test.count nd budget nr inside (fun _ h => (part _ h).1) off
  have h := Anchor.bin_mono (show ((window T V).length+1)/2 ≤ (V.length+1)/2 by omega)
  omega

def rebate (a b : Nat) :=
  if b=0 then 0 else if b=1 then min 6 ((a-1)/2) else min 6 (a-1)

private theorem rank_saving {a b m d r l : Nat}
    (mixed : m ≤ a*b) (cost : m ≤ l*max b 2) (gain : r+min 7 l ≤ d+1) (fee : r ≤ d) :
    m + r + rebate a b ≤ a*b + d := by
  unfold rebate
  split
  · omega
  split
  · rename_i _ one
    subst b
    rw [Nat.mul_one] at mixed ⊢
    rw [show max 1 2=2 by decide,Nat.mul_comm] at cost
    omega
  have hi : 2 ≤ b := by omega
  rw [Nat.max_eq_left hi] at cost
  by_cases lo : a ≤ l
  · omega
  have g := Nat.le_mul_of_pos_right (a-l) (show 0 < b by omega)
  rw [Nat.sub_mul] at g
  omega
theorem Pool.outer_credit (P : Pool T G E) (hs : Sparse T s)
    (nd : r.Nodup) (sub : r ⊆ s) (live : ∀ i ∈ r, Through T G z i)
    (price : PatternBill T u V d) (fee : u.length ≤ d)
    (diff : ∀ i ∈ r, i ∉ u) (miss : ∀ i ∈ r, ¬LocalRow T V i) :
    r.length + u.length + Anchor.bin (suburbs V E z).length +
      rebate (suburbs V E z).length (deg E z - (suburbs V E z).length) ≤
        Anchor.bin (deg E z) + d := by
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
  have partA : A ⊆ arms E z := List.filter_sublist.subset
  obtain ⟨l,nl,sl,test,direct⟩ := Contrast.compress P partA (omit_sub (arms E z) A) mn
    (fun _ h => (kept.mp h).2)
  have gain := price _ l nl test (by
    rintro x ⟨e,he,hx,ne⟩
    obtain ⟨h,hz⟩ := in_arms.mp (partA he)
    obtain ⟨b,Q⟩ := ((P.mem _).mp h).through hz hx (Ne.symm ne)
    exact ⟨(in_suburbs.mp he).2 x hx,Q.rotate.mutable_col P⟩)
    (fun _ h => diff _ (sm (sl h)))
  rw [boxlen] at mix
  have saved := rank_saving mix direct gain fee
  have len := omit_len nd mn sm
  have na : A.Nodup := List.filter_sublist.nodup (P.arm_nd z)
  have num : A.length + B.length = deg E z := omit_len (P.arm_nd z) na List.filter_sublist.subset
  change r.length + u.length + Anchor.bin A.length + rebate A.length (deg E z-A.length) ≤ Anchor.bin (deg E z)+d
  rw [show deg E z - A.length = B.length by omega,←num,Anchor.bin_add]
  omega

theorem Active.earn (J : Giant T U G k) (P : Pool T G E)
    (L : Active T G E z V D) (I : Indexing T G E z d) {dx : Nat} (budget : Block T (List.finRange t) V dx)
    (ready : Filled E z V)
    (nd : s.Nodup) (hs : Sparse T s) (mz : Mutable T z)
    (small : (without U G).length ≤ 3)
    (low : dx+1 < t) :
    s.length + Anchor.bin (suburbs V E z).length +
        rebate (suburbs V E z).length (deg E z - (suburbs V E z).length) ≤ Anchor.bin (deg E z) +
      min (Anchor.bin ((V.length+1)/2)+1) dx := by
  let Y := keep s (LocalRow T V)
  have ny : Y.Nodup := List.filter_sublist.nodup nd
  have sub : Y ⊆ s := List.filter_sublist.subset
  have inner := budget.count ny (fun _ h => (kept.mp h).2)
  have cut := L.sharp P J.conn ready mz ny sub hs (fun _ h => (kept.mp h).2) (by omega)
  have de := budget.separate ny (by omega) (fun i h => (kept.mp h).2)
  have miss : ∀ i ∈ without s Y, ¬LocalRow T V i := fun _ h g =>
    (omitted.mp h).2 (kept.mpr ⟨(omitted.mp h).1,g⟩)
  have live : ∀ i ∈ without s Y, Through T G z i := by
    intro i hi
    apply Classical.byContradiction
    intro no
    obtain ⟨x,hx,y,hy,sp⟩ := L.clamped J P I ready small hs (omitted.mp hi).1 no
    have v : x ∈ V := by
      apply Classical.byContradiction
      intro out
      exact (omitted.mp hx).2 (List.mem_cons_of_mem _ ((I.adj P).mpr (L.rest _ (omitted.mp hx).1 out)))
    exact miss _ hi ⟨_,v,_,hy,sp⟩
  have outer := P.outer_credit hs (omit_nd _ nd) (omit_sub _ _) live
    (L.pattern_bill P J.conn budget ready mz ny sub hs (fun _ h => (kept.mp h).2))
    (Nat.le_min.mpr ⟨cut.1,de⟩) (fun _ h => (omitted.mp h).2) miss
  have eq := omit_len nd ny sub
  omega


end Erasure.Star
#print axioms Erasure.Star.Active.earn
