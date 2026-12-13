import StarProjection

/-!
# Distinct dead mixed slots in the active component

Every paid step in the closure of a star gives an extra column
incident with an original non-leaf. Mixed products on those incidences
are identically zero. A silent centre pays by erasing its own row.
-/

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

def Bond (T : Table n t m) (z : Fin n) (W D : List (Fin n)) : Prop :=
  ¬Silent T z → ∀ a ∈ D, a ∉ W → ∃ y ∈ W, y ≠ z ∧ ∃ x, Triple T y a x

open Active in
theorem Tight.exhaust (Z : Tight T G d) (J : Giant T U G k) (P : Pool T G E)
    (I : Indexing T G E z q) {V D : List (Fin n)} (R : Active T G E z V D)
    (bd : Bond T z (without G I.leaves) D) :
    ∃ X F, Active T G E z X F ∧ V ⊆ X ∧ D ⊆ F ∧ Filled E z X ∧
      2*F.length + V.length + 2*d ≤ 4*D.length+G.length ∧
      4*F.length + V.length ≤ 4*D.length+X.length ∧ Bond T z (without G I.leaves) F := by
  by_cases done : Filled E z V
  · obtain ⟨L,_,cl,c⟩ := J.conn.extend R.ex.nd R.ex.sub R.ex.pos R.ex.inside R.ex.chart
    have := Z L cl
    exact ⟨_,_,R,List.Subset.refl _,List.Subset.refl _,done,by omega,by omega,bd⟩
  obtain ⟨Y,L,E',sub,inside,grow,fee,c,paid⟩ := R.crossing P done
  have small := size_of_subset E'.ex.nd E'.ex.sub
  have step : Bond T z (without G I.leaves) L := by
    intro live a ha out
    by_cases old : a ∈ D
    · exact bd live a old out
    obtain ⟨y,hy,ne,x,b,e⟩ := paid a ha old
    refine ⟨y,omitted.mpr ⟨hy,?_⟩,ne,x,b⟩
    intro leaf
    apply live
    intro j
    cases h : T.w j z with
    | false => rfl
    | true => exact Bool.noConfusion ((e j h).symm.trans (((I.adj P).mp leaf).off P h))
  obtain ⟨X,F,r,s,f,ok,fin,mv,bind⟩ := Z.exhaust J P I E' step
  exact ⟨X,F,r,sub.trans s,inside.trans f,ok,by omega,by omega,bind⟩
termination_by G.length - V.length
decreasing_by omega

def Dead (T : Table n t m) (p : Slot n) :=
  ∀ M, Valid T (List.finRange t) M → M p = 0

def rate (u f : Nat) := Anchor.bin f + u - min u (f-u)

theorem rate_mono {u f g : Nat} (pos : 1 ≤ u) (s : u ≤ f) (le : f ≤ g) :
    rate u f ≤ rate u g := by
  have b := Anchor.bin_add f (g-f)
  rw [Nat.add_sub_of_le le] at b
  have a := Nat.mul_le_mul_right (g-f) (show 1 ≤ f by omega)
  rw [Nat.one_mul] at a
  unfold rate
  omega

theorem Active.savings (P : Pool T G E) (I : Indexing T G E z d)
    (L : Active T G E z V F) (incl : without G I.leaves ⊆ F)
    (bd : Bond T z (without G I.leaves) F) (ng : G.Nodup) :
    Form.Block T (List.finRange t) V (rate (without G I.leaves).length F.length) := by
  classical
  let W := without G I.leaves
  have hw : z ∈ W := omitted.mpr ⟨L.ex.sub L.root,fun h => ((I.adj P).mp h).1 rfl⟩
  have zf := incl hw
  let S : List (Slot n) := slots (F.erase z) ++ W.map (fun x => some (z,x))
  let p := fun v => decide (Dead T v)
  let K := S.filter p
  have nw : W.Nodup := omit_nd _ ng
  have gain : min W.length (F.length-W.length) ≤ K.length := by
    by_cases sil : Silent T z
    · refine Nat.le_trans (Nat.min_le_left _ _) (disjoint_charge W K (fun x h => h=some (z,x)) nw ?_ ?_)
      · intro x hx
        refine ⟨_,List.mem_filter.mpr ⟨List.mem_append_right _ (List.mem_map.mpr ⟨x,hx,rfl⟩),?_⟩,rfl⟩
        apply decide_eq_true
        intro M hm
        rw [←show matrix M z x = M (some (z,x)) from rfl, hm.sym]
        have h := hm.quad x (fun f => f z) 0 (fun _ _ _ => rfl)
          (fun i _ => by simp [row,bit,sil i])
        simpa using h
      · intro i _ j _ h e f
        exact (Prod.mk.inj (Option.some.inj (e.symm.trans f))).2
    have lens := omit_len L.nd nw incl
    have l : F.length-W.length = (without F W).length := by omega
    refine Nat.le_trans (Nat.min_le_right _ _) ?_
    rw [l]
    refine disjoint_charge (without F W) K
      (fun x h => ∃ y ∈ W, h = some (x,y) ∨ h = some (y,x)) (omit_nd _ L.nd) ?_ ?_
    · intro x hx
      obtain ⟨hx,ex⟩ := omitted.mp hx
      have ne : x ≠ z := fun e => ex (e.symm ▸ hw)
      obtain ⟨y,hy,ny,a,line⟩ := bd sil x hx ex
      rcases slots_mem (F.erase z) ((List.mem_erase_of_ne ne).mpr hx)
          ((List.mem_erase_of_ne ny).mpr (incl hy)) with hv|hv
      · exact ⟨_,List.mem_filter.mpr ⟨List.mem_append_left _ hv,decide_eq_true
          (show Dead T (some (x,y)) from fun M hm => (hm.sym x y).trans (hm.disjoint line))⟩,y,hy,.inl rfl⟩
      · exact ⟨_,List.mem_filter.mpr ⟨List.mem_append_left _ hv,decide_eq_true
          (show Dead T (some (y,x)) from fun _ hm => hm.disjoint line)⟩,y,hy,.inr rfl⟩
    · intro x hx y _ j a b
      obtain ⟨_,ha,u⟩ := a
      obtain ⟨_,hb,v⟩ := b
      have out := (omitted.mp hx).2
      grind
  refine ⟨S.filter (fun v => !p v),?_,?_⟩
  · have spl := filter_split S p
    have eq : S.length = Anchor.bin F.length + W.length := by
      unfold S
      rw [List.length_append,List.length_map,Form.slots_length,List.length_erase_of_mem zf,
          Nat.sub_add_cancel (List.length_pos_of_mem zf)]
    change min W.length (F.length-W.length) ≤ (S.filter p).length at gain
    change _ ≤ rate W.length F.length
    unfold rate
    omega
  intro M hm hz zero
  have test : Zero S M := by
    intro v hv
    by_cases dead : Dead T v
    · exact dead M hm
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


theorem Giant.coupon (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) :
    Form.Block T (List.finRange t) G (Anchor.bin D.length+max 1 (deg E z)) := by
  by_cases h : ∃ w ∈ G, Silent T w ∧ 0 < (arms E w).length
  · obtain ⟨w,hw,sil,pos⟩ := h
    obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
    obtain ⟨a,b,A⟩ := P.arm he
    let R := without (arms E w) [e]
    have u : Unused T G E R [a] := by
      intro x hx s f hf pa
      have := P.sep x hx w hw (fun i => (s i).trans (sil i).symm)
      subst x
      refine omitted.mpr ⟨hf,?_⟩
      intro eq
      have := List.mem_singleton.mp eq
      subst f
      exact A.xa (pa a A.rotate.here (by simp)).symm
    have len := omit_len (P.arm_nd w) (show [e].Nodup by simp)
      (show [e] ⊆ arms E w by simp [he])
    change 1 + R.length = _ at len
    have bd := mx w hw
    unfold deg at bd ⊢
    exact (begin_block P J.conn A.ha u chart).relax (by omega)
  have u : Unused T G E [] [z] := fun x hx s f hf _ =>
    False.elim (h ⟨x,hx,s,List.length_pos_of_mem hf⟩)
  exact (begin_block P J.conn C.root u chart).relax (by simp;omega)

theorem Giant.coupon_bound (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D)
    (strong : Anchor.bin k < t) (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t)
    (fail : D.length < k) : q + G.length + 1 ≤ 2*k+3 := by
  have hk := J.enough
  have lim := Anchor.bin_mono (show D.length ≤ k-1 by omega)
  have be := Anchor.bin_add (k-1) 1
  rw [show k-1+1=k by omega,show Anchor.bin 1 = 0 by decide,Nat.mul_one] at be
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have aux := sh.minus J.shut (List.Subset.refl U)
  have nd := P1.Ordered.indices t
  have work := J.coupon P C mx chart
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have rem := (J.small_both P C mx strong chart fail ex).1
  obtain ⟨d,b,p⟩ := aux.local_cost (p:=3) (List.finRange t)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) (by omega))
  have upper := Form.Cost.bound J.reps ((work.cost U).join b (omit_cover U G) J.shut) nd
  rw [List.length_finRange] at upper
  have sz := C.size
  omega

theorem Active.cheap (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) (ready : Active.Filled E z V) (mz : Mutable T z) :
    Form.Block T (List.finRange t) V (Anchor.bin ((V.length+1)/2)+1) := by
  have C := L.window_connected P cc ready mz
  have subG : window T V ⊆ G := List.filter_sublist.subset.trans L.ex.sub
  have sep : Separated T (window T V) := fun _ h _ g => P.sep _ (subG h) _ (subG g)
  have bd := C.half_bill sep (in_window.mpr ⟨L.root,mz⟩)
  have lim := size_of_subset C.nd (show window T V ⊆ V from List.filter_sublist.subset)
  obtain ⟨S,len,cert⟩ := bd
  refine ⟨S,Nat.le_trans len (Nat.add_le_add_right (Anchor.bin_mono (by omega)) 1),?_⟩
  intro M h hz zero
  have ck := cert M h hz zero
  have full (x : Fin n) (no : ¬Mutable T x) : ∀ i, T.w i x = true := by
    intro i
    cases e : T.w i x
    · exact False.elim (no ⟨i,e⟩)
    rfl
  have diag0 (x) (hx : x ∈ V) : matrix M x x = 0 := by
    by_cases m : Mutable T x
    · have h' := in_window.mpr ⟨hx,m⟩
      exact ck _ h' _ h'
    change diag M x = 0
    exact fixed_tangent T (full x m) (h.lin_tangent hz)
  intro x hx y hy
  by_cases mx : Mutable T x
  · by_cases my : Mutable T y
    · exact ck x (in_window.mpr ⟨hx,mx⟩) y (in_window.mpr ⟨hy,my⟩)
    exact fixed_tangent T (full y my) (h.col_tangent (diag0 _ hx))
  exact (h.sym x y).trans (fixed_tangent T (full x mx) (h.col_tangent (diag0 _ hy)))

end Erasure.Star
