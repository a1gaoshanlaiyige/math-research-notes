import StarLastTree
import StarLastBudget
import StarLastStrict
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

theorem lines (J : Arena T U G) (P : Pool T G E) (test : Tested T)
    (small : n≤12) (many : n<t) (hz : z∈G) (mz : Mutable T z)
    (c : ChartOn T (List.finRange t) G D) (Z : Tight T G D.length)
    (lo : 4≤D.length) (cap : 2*D.length ≤ G.length+1) :
    2*E.length ≤ G.length ∧ 2*E.length ≤ (window T G).length := by
  have upper := (Invoice.actual6 J test c).1
  have big := J.big
  have sz := J.size
  have top : 2*E.length ≤ G.length := by
    by_cases h : G.length≤2*D.length
    · have := (Z.connected_surplus J.conn upper P).2.2 h
      omega
    by_cases sil : ∃ x∈G, Silent T x
    · obtain ⟨x,hx,l⟩ := sil
      have := Z.unit_start J.conn P hx l upper
      omega
    have live : ∀ x∈G,¬Silent T x := fun _ hx s => sil ⟨_,hx,s⟩
    have bill : Anchor.bin D.length < G.length := by
      by_cases h4 : D.length≤4
      · have := Anchor.bin_mono h4
        rw [show Anchor.bin 4=6 by decide] at this
        omega
      rw [show D.length=5 by omega,show Anchor.bin 5=10 by decide]
      omega
    have high : Costly T G D.length := by
      refine ⟨live,P.sep,J.conn,⟨_,c,Nat.le_refl _⟩,?_⟩
      intro block
      have all : Shut T U U := fun _ _ _ h _ _ _ => h
      obtain ⟨v,work,fee⟩ := (all.minus J.shut (List.Subset.refl _)).nine_cost (p:=8)
        J.reps (by decide) (by decide) (by decide) (omit_sub _ _) (omit_nd _ J.reps.nd)
        (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (Nat.le_trans J.rest (by decide)))
      have bound := Cost.bound J.reps ((block.cost U).join work (omit_cover U G) J.shut)
        (P1.Ordered.indices t)
      rw [List.length_finRange] at bound
      have := J.left
      have := omit_len J.reps.nd J.conn.nd J.sub
      omega
    have := tree high J.conn (List.Subset.refl _) P.nd (fun _ he => (P.mem _).mp he)
    omega
  obtain ⟨low,strong⟩ := Invoice.active_size J P Z (by omega) upper (by omega) hz mz
  omega

set_option maxHeartbeats 1800000 in
theorem hub (J : Arena T U G) (P : Pool T G E) (test : Tested T)
    (small : n≤12) (many : n<t) (hz : z∈G)
    (mx : ∀v∈G,deg E v≤deg E z) :
    deg E z=5 ∧ E.length≤6 := by
  obtain ⟨D,c,Z,lo,cap⟩ := J.actual
  have sz := J.size
  have big := J.big
  have mz := Invoice.root_mutable J P (by omega) mx
  obtain ⟨smallE,W⟩ := lines J P test small many hz mz c Z lo cap
  refine ⟨?_,by omega⟩
  obtain ⟨I⟩ := P.index z
  have e := I.expose P hz
  have l := size_of_subset e.nd e.sub
  change (z::I.leaves).length ≤ _ at l
  rw [List.length_cons,I.len] at l
  apply Classical.byContradiction
  intro no
  obtain ⟨s,nd,hs,u,v,w⟩ := budget J c cap many
  obtain ⟨p3,p4,p5,p6⟩ := prices ⟨deg E z,by omega⟩
  simp only at p3 p4 p5 p6
  have rem : deg E z + (without E (arms E z)).length = E.length :=
    omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
  by_cases a : E.length≤3
  · have bound := Invoice.boundary J P hz mz hs nd mx (a:=3) (w:=6) a (by
      obtain ⟨low,_⟩ := Invoice.active_size J P Z (by omega) (Invoice.actual6 J test c).1
        (by omega) hz mz
      omega)
    omega
  by_cases b : E.length≤4
  · have bound := Invoice.boundary J P hz mz hs nd mx (a:=4) (w:=8) b (by omega)
    omega
  by_cases d : E.length≤5
  · have bound := Invoice.boundary J P hz mz hs nd mx (a:=5) (w:=10) d (by omega)
    omega
  have bound := Invoice.boundary J P hz mz hs nd mx (a:=6) (w:=12) (by omega) (by omega)
  have extra := strict J P hz mz hs nd mx (by omega) (by omega) (by omega)
  omega
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.hub
