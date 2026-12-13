import StarScale
/-!
# Exact private families starting at 49 variables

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

theorem Table.stability_24 (T : Table n t m) {h : Nat} (hk : 24 ≤ k)
    (budget : n ≤ 2*k+1+h) (small : h ≤ 1) (large : Anchor.bin k < t) :
    Nonempty (Frame T k h) := by
  obtain ⟨U,u⟩ := T.reps
  have hn : n ≤ 2*k+2 := by omega
  obtain ⟨G,sub,sh,con,c⟩ := u.giant (by omega) hn (Nat.le_of_lt large)
  have J : Giant T U G k := ⟨u,hn,Nat.le_of_lt large,by omega,sub,sh,con,c⟩
  obtain ⟨E,P⟩ := J.pool
  obtain ⟨s,r,_,hs,nr,sr,live,near⟩ := J.wedges
  obtain ⟨z,q,C,mx⟩ := J.leader P hs nr sr live near
  obtain ⟨v,W,_,nw,part,hv,on,zero,fee⟩ := J.low_bill P C mx large hk
  have eq : deg E z = k := by have := C.size; omega
  have pick : Nonempty (Indexing T G E z k) := eq ▸ P.index z
  obtain ⟨I⟩ := pick
  obtain ⟨pack,agree⟩ := I.packing P (by omega) nw part on
  apply pack.short_frame hv budget small (M := 8) _ (by omega)
  rw [agree]
  omega

theorem exact_private_24 (m : Fin t → Mode) {h : Nat} (hk : 24 ≤ k)
    (size : n = 2*k+1+h) (small : h ≤ 1) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  refine ⟨?_,attain m (by omega) (by omega)⟩
  intro family
  by_cases short : t ≤ Anchor.bin k
  · exact .inl (by omega)
  obtain ⟨T⟩ := table_iff.mp family
  obtain ⟨F⟩ := T.stability_24 hk (by omega) small (by omega)
  exact F.upper

theorem exact_all_49 (m : Fin t → Mode) (hn : 49 ≤ n) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 :=
  exact_private_24 m (by omega) (by omega) (by omega)

end Erasure.Star

#print axioms Erasure.Star.Table.stability_24
#print axioms Erasure.Star.exact_all_49
