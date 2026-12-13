import PrivateNineteen
import StarEightStart
import StarCutEight
/-!
# Exact private families starting at 17 variables

These are ordinary private witnesses for prescribed mixtures, not
relative witnesses, and not ordered chains. This high-end result does
not rely on a conjectured rule for any smaller variable budget.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace

theorem Table.stability_8 (T : Table n t m) {h : Nat} (hk : 8 ≤ k)
    (budget : n ≤ 2*k+1+h) (small : h ≤ 1) (large : Anchor.bin k < t) (odd : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    Nonempty (Frame T k h) := by

  by_cases high : 9 ≤ k
  · exact T.stability_9 high budget small large odd
  have k8 : k=8 := by omega
  obtain ⟨U,u⟩ := T.reps
  have hn : n ≤ 2*k+2 := by omega
  obtain ⟨G,sub,sh,con,c⟩ := u.eight_giant hk hn large
  have J : Giant T U G k := ⟨u,hn,Nat.le_of_lt large,by omega,sub,sh,con,by omega⟩
  obtain ⟨E,P⟩ := J.pool
  obtain ⟨s,r,_,hs,nr,sr,live,near⟩ := J.wedges
  obtain ⟨z,q,C,mx⟩ := J.leader P hs nr sr live near
  have zero := J.concentration8 P C mx (J.tiny_empty P C large k8 odd) large k8 odd
  have eq : deg E z = k := by have := C.size; omega
  obtain ⟨I⟩ : Nonempty (Indexing T G E z k) := eq ▸ P.index z
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have e := I.expose P C.root
  have l := omit_len J.conn.nd e.nd e.sub
  change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
  rw [List.length_cons,I.len] at l
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  have hit {s : List (Fin t)} (hs : Sparse T s) : ∀ i ∈ s, Through T G z i := by
    intro i hi
    by_cases less : G.length ≤ 2*k+1
    · apply Classical.byContradiction
      intro no
      obtain ⟨a,b,toll,_,bill⟩ := Z.rebate_exact J P C (by omega) hs (r:=[i]) (by simp)
        (by simpa using hi) (by simpa using no)
      rw [show a=0 by omega, Nat.zero_mul, show Anchor.bin (0+1)=0 by decide,List.length_singleton] at bill
      omega
    have rem : deg E z + (without E (arms E z)).length = E.length :=
      omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
    have one : E.length ≤ k+1 := by
      by_cases big : k+1 ≤ D.length
      · have w := (Z.connected_surplus J.conn (by omega) P).2.2 (by omega)
        omega
      have dd : k ≤ D.length := by
        apply Nat.le_of_not_gt
        intro hd
        have cut : ChartOn T (List.finRange t) U D := by
          intro f hf hz x hx
          have sub : x ∈ G := Classical.byContradiction (fun hg => by
            have := List.length_pos_of_mem (show x ∈ without U G from omitted.mpr ⟨hx,hg⟩)
            omega)
          exact chart f hf hz x sub
        have w := Form.Cost.bound u (charge U cut) (P1.Ordered.indices t)
        rw [List.length_finRange] at w
        have p := Anchor.bin_mono (show D.length+1≤k by omega)
        omega
      obtain ⟨w,hw,sw⟩ := J.full_silent P chart (by omega) (by omega) odd
      have := Z.unit_start J.conn P hw sw (by omega)
      omega
    exact J.sole P I C.root (by omega) (by omega) (by omega) hs hi
  obtain ⟨F,full,sz⟩ := I.standalone P C.root
  have init : History T (List.finRange t) (List.finRange t) [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  rw [k8,show Anchor.bin 8=28 by decide] at large odd
  obtain ⟨v,nd,hv,A,hist,ub⟩ :=
    history_eight J.reps full (by omega) large (P1.Ordered.indices _) init (by simp)
  have low := hist.cost
  rw [List.length_finRange] at low
  obtain ⟨p,hp⟩ := I.packing P (by omega) nd (List.Subset.refl _) (hit hv)
  have charge := hist.strict J.reps full hv nd
  have le : A.length ≤ 3 ∧ (n ≤ 17 → A.length ≤ 2) := by
    by_cases high : 18 ≤ n
    · exact ⟨hist.survive8 J.reps full hv nd (by omega) (by omega) ub,by omega⟩
    by_cases high : 4 ≤ A.length
    · have b := Anchor.bin_mono (show F.length - A.length+1 ≤ 6 by omega)
      rw [show Anchor.bin 6=15 by decide] at b
      omega
    by_cases high : 3 ≤ A.length
    · have b := Anchor.bin_mono (show F.length - A.length+1 ≤ 7 by omega)
      rw [show Anchor.bin 7=21 by decide] at b
      omega
    omega
  have near : Anchor.bin k ≤ p.rows.length+4 := by
    rw [hp,k8,show Anchor.bin 8=28 by decide]; omega
  have saving := I.loose_saved P C.root hist hv k8 near le.1
  apply p.five_frame hv budget small (M:=3) _ (by omega) (by omega)
  rw [hp,k8,show Anchor.bin 8=28 by decide]
  omega

theorem exact_private_8 (m : Fin t → Mode) {h : Nat} (hk : 8 ≤ k)
    (size : n = 2*k+1+h) (small : h ≤ 1) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  refine ⟨?_,attain m (by omega) (by omega)⟩
  intro family
  by_cases short : t ≤ Anchor.bin k+h
  · exact .inl (by omega)
  obtain ⟨T⟩ := table_iff.mp family
  obtain ⟨F⟩ := T.stability_8 hk (by omega) small (by omega) (by omega)
  exact F.upper

theorem exact_all_17 (m : Fin t → Mode) (hn : 17 ≤ n) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 :=
  exact_private_8 m (by omega) (by omega) (by omega)

end Erasure.Star

#print axioms Erasure.Star.Table.stability_8
#print axioms Erasure.Star.exact_all_17
