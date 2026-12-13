import StarSixFirm
import StarSixChart
import StarSixReserve
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
theorem active_size (J : Arena T U G) (P : Pool T G E) (Z : Tight T G d)
    (gg : 2≤G.length) (upper : G.length ≤ 2*d+2)
    (pos : 0<t) (hz : z∈G) (mz : Mutable T z) :
    G.length ≤ (window T G).length+1 ∧
      (G.length ≤ (window T G).length ∨ E.length+d+2≤G.length) := by
  let L := window T G
  have nd : L.Nodup := List.filter_sublist.nodup J.conn.nd
  have low : G.length ≤ L.length+1 := by
    have sz := omit_len J.conn.nd nd (show L⊆G from List.filter_sublist.subset)
    have yes {x} (hx : x ∈ without G L) (i) : T.w i x = true := by
      cases b : T.w i x
      · exact False.elim ((omitted.mp hx).2 (in_window.mpr ⟨(omitted.mp hx).1,_,b⟩))
      rfl
    have bound := disjoint_charge (without G L) [true] (fun x b => ∀ i, T.w i x=b)
      (omit_nd L J.conn.nd) (fun _ h => ⟨true,by simp,yes h⟩)
      (fun _ h _ g _ a c => P.sep _ (omitted.mp h).1 _ (omitted.mp g).1 (fun i => (a i).trans (c i).symm))
    rw [List.length_singleton] at bound
    omega
  refine ⟨low,?_⟩
  by_cases yes : G.length≤L.length
  · exact .inl yes
  right
  obtain ⟨x,hx,hole⟩ : ∃ x∈G, x∉L :=
    Classical.byContradiction fun h => yes (size_of_subset J.conn.nd
      (fun x hx => Classical.byContradiction fun he => h ⟨x,hx,he⟩))
  have const (i) : T.w i x = true := by
    cases b : T.w i x
    · exact False.elim (hole (in_window.mpr ⟨hx,_,b⟩))
    rfl
  have no : ¬G ⊆ [x] := fun h => by
    have l := size_of_subset J.conn.nd h
    rw [List.length_singleton] at l
    omega
  obtain ⟨a,ha,y,hy,_,b,_,l⟩ := J.conn.cross [x] (by simp) (by simp [hx]) (by simp) no
  have ax := List.mem_singleton.mp ha
  subst a
  have sil : Silent T y := fun i => l.rotate.flip.blocked (const i)
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,hz,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  have sub : window T G ⊆ G := List.filter_sublist.subset
  have le := strict_sub cc.nd sub (fun h => by
    obtain ⟨i,ci⟩ := (in_window.mp (h hx)).2
    exact Bool.noConfusion (ci.symm.trans (const i)))
  have Z' : Tight T (window T G) d := by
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
  have := Z'.unit_start cc P' (in_window.mpr ⟨hy,⟨⟨0,pos⟩,sil _⟩⟩) sil (by omega)
  omega

theorem root_mutable (J : Arena T U G) (P : Pool T G E)
    (h : 2≤G.length) (mx : ∀v∈G,deg E v≤deg E z) : Mutable T z := by
  have pos : 0 < (arms E z).length := by
    change 0 < deg E z
    apply Nat.lt_of_not_ge
    intro no
    have low := disjoint_charge G [true] (fun x b => ∀i,T.w i x=b) J.conn.nd
      (fun x hx => ⟨true,by simp,raw_true J P hx (by have := mx x hx;omega)⟩)
      (fun _ hx _ hy _ a b => P.sep _ hx _ hy fun i => (a i).trans (b i).symm)
    rw [List.length_singleton] at low
    omega
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨x,y,A⟩ := P.arm he
  exact A.mutable_col P

theorem surplus (J : Arena T U G) (P : Pool T G E)
    (Z : Tight T G k) (six : k=6) (sz : G.length=2*k+1) (strong : Anchor.bin k < t)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : E.length ≤ k+1 := by
  have := J.up
  have := J.size
  by_cases opt : ∃ y ∈ G, Silent T y
  · obtain ⟨y,hy,sy⟩ := opt
    have := Z.unit_start J.conn P hy sy (by omega)
    omega
  apply Nat.le_of_not_gt
  intro excess
  obtain ⟨a,cheap,lt⟩ := Z.expensive_grid P J.conn (fun _ h s => opt ⟨_,h,s⟩) sz excess
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have openAll : Shut T U U := fun _ _ _ h _ _ _ => h
  have localG : Shut T U (without U G) := openAll.minus J.shut (List.Subset.refl U)
  have size := J.left
  have rest := J.rest
  obtain ⟨b,work,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have bound := Cost.bound J.reps ((cheap.cost U).join work (omit_cover U G) J.shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at bound
  omega
theorem full_silent (J : Arena T U G) (P : Pool T G E)
    (chart : ChartOn T (List.finRange t) G D) (cap : D.length ≤ k) (six : k=6)
    (full : G.length=2*k+2) (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    ∃ w ∈ G, Silent T w := by
  have := J.up
  have := J.size
  have fk : k=6 := by omega
  apply Classical.byContradiction
  intro no
  have live (w) (hw : w ∈ G) : ¬Silent T w := fun h => no ⟨_,hw,h⟩
  have disc := J.conn.even_discount P.sep live chart (by omega)
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have gg : U ⊆ G := by
    intro x hx
    apply Classical.byContradiction
    intro ng
    have pos := List.length_pos_of_mem (omitted.mpr (show x ∈ U ∧ x ∉ G from ⟨hx,ng⟩))
    have low := J.left
    omega
  obtain ⟨L,hL,c⟩ := disc
  have price : Cost T (List.finRange t) U U (Anchor.bin D.length) :=
    ⟨_,hL,fun _ f g h x hx y hy _ => c _ f g h x (gg hx) y (gg hy)⟩
  have a := Cost.bound J.reps price (P1.Ordered.indices t)
  rw [List.length_finRange] at a
  have lim := Anchor.bin_mono cap
  omega


theorem low_silent (J : Arena T U G) (hi : 9 ≤ G.length ∧ 16 ≤ t) (P : Pool T G E)
    (chart : ChartOn T (List.finRange t) G D) (small : D.length ≤ 5) (gap : 10≤G.length ∨ D.length≤4) :
    ∃ w ∈ G, Silent T w := by
  apply Classical.byContradiction
  intro no
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos J.conn.pos
  have u : Unused T G E [] [x] := fun _ h g => False.elim (no ⟨_,h,g⟩)
  have work := begin_block P J.conn hx u chart
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have g := J.big
  have n := J.up
  have lg := J.large
  have odd := J.odd
  have openAll : Shut T U U := fun _ _ _ h _ _ _ => h
  have localG : Shut T U (without U G) := openAll.minus J.shut (List.Subset.refl U)
  obtain ⟨b,c,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have bound := Cost.bound J.reps ((work.cost U).join c (omit_cover U G) J.shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at bound
  have a := Anchor.bin_mono small
  rw [show Anchor.bin 5=10 by decide] at a
  simp only [List.length_nil] at bound
  rcases gap with gt|sm
  · omega
  have b4 := Anchor.bin_mono sm
  rw [show Anchor.bin 4=6 by decide] at b4
  omega

theorem profile (J : Arena T U G) (hi : 9 ≤ G.length ∧ 16 ≤ t) (P : Pool T G E)
    (Z : Tight T G D.length) (chart : ChartOn T (List.finRange t) G D)
    (lo : G.length ≤ 2*D.length+2) (cap : 2*D.length ≤ G.length+1) :
    E.length+D.length ≤ G.length ∧
    (D.length ≤ 5 ∧ (10≤G.length ∨ D.length≤4) ∨ (G.length=14 ∧ D.length=6) → E.length+D.length+1 ≤ G.length) := by
  have lg := J.large
  have odd := J.odd
  have ng := J.size
  have up := J.up
  have sz := J.big
  have h : Anchor.bin 6 < t := by rw [show Anchor.bin 6=15 by decide];omega
  have ee : n ≤ 2*6+1 ∨ Anchor.bin 6+1 < t := by rw [show Anchor.bin 6=15 by decide];omega
  by_cases small : D.length≤5 ∧ (10≤G.length ∨ D.length≤4)
  · obtain ⟨w,hw,sw⟩ := low_silent J hi P chart small.1 small.2
    have := Z.unit_start J.conn P hw sw lo
    omega
  by_cases tight : G.length≤2*D.length
  · have := (Z.connected_surplus J.conn lo P).2.2 tight
    omega
  by_cases g : G.length=14
  · obtain ⟨w,hw,sw⟩ := full_silent J P chart (by omega) rfl g ee
    have := Z.unit_start J.conn P hw sw lo
    omega
  have d : D.length=6 := by omega
  rw [d] at Z
  have := surplus J P Z rfl (by omega) h ee
  omega

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.profile
