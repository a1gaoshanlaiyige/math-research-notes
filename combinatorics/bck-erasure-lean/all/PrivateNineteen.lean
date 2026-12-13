import StarSole
import StarNineStart
import StarBarrierNine
import PrivateGram
/-!
# Exact private families starting at 19 variables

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

theorem Table.stability_9 (T : Table n t m) {h : Nat} (hk : 9 ≤ k)
    (budget : n ≤ 2*k+1+h) (small : h ≤ 1) (large : Anchor.bin k < t) (odd : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    Nonempty (Frame T k h) := by
  obtain ⟨U,u⟩ := T.reps
  have hn : n ≤ 2*k+2 := by omega
  obtain ⟨G,sub,sh,con,c⟩ := u.nine_giant hk hn large
  have J : Giant T U G k := ⟨u,hn,Nat.le_of_lt large,by omega,sub,sh,con,by omega⟩
  obtain ⟨E,P⟩ := J.pool
  obtain ⟨s,r,_,hs,nr,sr,live,near⟩ := J.wedges
  obtain ⟨z,q,C,mx⟩ := J.leader P hs nr sr live near
  have zero : q=0 := by
    by_cases high : 10 ≤ k
    · exact J.concentration P C mx large high odd
    exact J.concentration9 P C mx (J.small_empty P C large (by omega) odd) large (by omega) odd
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  obtain ⟨v,nd,loss,hv⟩ := J.trim_two chart cap (by omega)
  let W := keep v (Through T G z)
  have nw : W.Nodup := List.filter_sublist.nodup nd
  have part : W ⊆ v := List.filter_sublist.subset
  have on : ∀ i ∈ W, Through T G z i := fun _ h => (kept.mp h).2
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have eq : deg E z = k := by have := C.size; omega
  have bd : 2*deg E z + 1 ≤ G.length := by
    obtain ⟨I⟩ := P.index z
    have e := I.expose P C.root
    have a := size_of_subset e.nd e.sub
    rw [List.length_cons,I.len] at a
    omega
  obtain ⟨a,b,ast,bst,pay⟩ := Z.rebate_exact J P C (by omega) hv (omit_nd W nd) (omit_sub _ _)
    (fun i h g => (omitted.mp h).2 (kept.mpr ⟨(omitted.mp h).1,g⟩))
  have total := omit_len nd nw part
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have charge : k+1 ≤ D.length → (without v W).length = 0 := by
    intro big
    obtain ⟨I⟩ := P.index z
    have e := I.expose P C.root
    have l := omit_len J.conn.nd e.nd e.sub
    change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
    rw [List.length_cons,I.len] at l
    have rem : deg E z + (without E (arms E z)).length = E.length :=
      omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
    have u := (Z.connected_surplus J.conn (by omega) P).2.2 (by omega)
    apply Nat.eq_zero_of_not_pos
    intro pos
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos pos
    obtain ⟨h,no⟩ := omitted.mp hi
    exact no (kept.mpr ⟨h,J.sole P I C.root (by omega) (by omega) (by omega) hv h⟩)
  have fee : Anchor.bin k ≤ W.length + 4 := by
    rw [if_neg (show ¬(k≤10 ∧ D.length+(without U G).length=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ D.length+(without U G).length=k+2) by omega)] at loss
    have aa : a=0 ∨ a=1 := by omega
    rcases aa with rfl|rfl
    · rw [show Anchor.bin (0+1)=0 by decide,Nat.zero_mul] at pay; omega
    rw [show Anchor.bin (1+1)=1 by decide,Nat.one_mul] at pay; omega
  have pick : Nonempty (Indexing T G E z k) := eq ▸ P.index z
  obtain ⟨I⟩ := pick
  obtain ⟨pack,agree⟩ := I.packing P (by omega) nw part on
  apply pack.five_frame hv budget small (M := 4) _ (by omega) (by omega)
  rw [agree]
  omega

theorem exact_private_9 (m : Fin t → Mode) {h : Nat} (hk : 9 ≤ k)
    (size : n = 2*k+1+h) (small : h ≤ 1) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  refine ⟨?_,attain m (by omega) (by omega)⟩
  intro family
  by_cases short : t ≤ Anchor.bin k+h
  · exact .inl (by omega)
  obtain ⟨T⟩ := table_iff.mp family
  obtain ⟨F⟩ := T.stability_9 hk (by omega) small (by omega) (by omega)
  exact F.upper

theorem exact_all_19 (m : Fin t → Mode) (hn : 19 ≤ n) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 :=
  exact_private_9 m (by omega) (by omega) (by omega)

end Erasure.Star

#print axioms Erasure.Star.Table.stability_9
#print axioms Erasure.Star.exact_all_19
