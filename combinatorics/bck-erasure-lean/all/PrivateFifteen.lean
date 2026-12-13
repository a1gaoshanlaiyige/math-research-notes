import StarCircuitSeven
/-!
# Exact private families from 15 variables

An alternating square not captured by a single vertex injects into
the binary cycle space of the incidence graph. For a 7-spoke candidate,
this graph has at most two spare bits in all surviving cases. When
only two noncentral triples remain, their square and their mutual
contact cannot be invoiced twice. See StarSpanning, StarLoopFour,
StarMixedFee, StarBracket, StarFirmCharge and StarSevenCut.
-/
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



theorem Table.stability_7 (T : Table n t m) (test : Tested T) {h : Nat} (hk : 7 ≤ k)
    (budget : n ≤ 2*k+1+h) (small : h ≤ 1)
    (large : Anchor.bin k < t) (odd : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    Nonempty (Frame T k h) := by
  by_cases high : 8 ≤ k
  · exact T.stability_8 high budget small large odd
  have k7 : k=7 := by omega
  subst k
  obtain ⟨U,u⟩ := T.reps
  have hn : n ≤ 2*7+2 := by omega
  obtain ⟨G,sub,sh,con,c⟩ := u.seven_giant hk hn large odd
  have J : Giant T U G 7 := ⟨u,hn,Nat.le_of_lt large,by omega,sub,sh,con,by omega⟩
  obtain ⟨E,P⟩ := J.pool
  obtain ⟨z,hz,mx⟩ := maximum_of G (deg E) J.conn.pos
  rw [show Anchor.bin 7=21 by decide] at large odd
  obtain ⟨eq,lim⟩ := Circuit.seven J P hz mx test (by omega) large odd
  obtain ⟨I⟩ : Nonempty (Indexing T G E z 7) := eq ▸ P.index z
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have raw := J.left
  have e := I.expose P hz
  have l := omit_len J.conn.nd e.nd e.sub
  change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
  rw [List.length_cons,I.len] at l
  have rem : deg E z + (without E (arms E z)).length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  obtain ⟨r,D,nd,cost,chart,sz⟩ := I.cost_centre test P hz (h:=n-15) (by omega) (by omega)
  obtain ⟨s,ns,hs,_,_,_,loss,_⟩ := u.seven_rows nd chart (by omega) (by omega)
  have hit : ∀i∈s, Through T G z i := fun _ hi => J.sole P I hz (by omega) (by omega) (by omega) hs hi
  obtain ⟨p,hp⟩ := I.packing P (by omega) ns (List.Subset.refl _) hit
  apply p.five_frame hs budget small (M:=2) _ (by omega) (by omega)
  specialize loss (by omega)
  rw [hp,show Anchor.bin 7=21 by decide]
  omega

theorem exact_private_7 (m : Fin t → Mode) {h : Nat} (hk : 7 ≤ k)
    (size : n = 2*k+1+h) (small : h ≤ 1) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  refine ⟨?_,attain m (by omega) (by omega)⟩
  intro family
  by_cases short : t ≤ Anchor.bin k+h
  · exact .inl (by omega)
  obtain ⟨T⟩ := table_iff.mp family
  obtain ⟨S,test⟩ := T.tested
  obtain ⟨F⟩ := S.stability_7 test hk (by omega) small (by omega) (by omega)
  exact F.upper

theorem exact_all_15 (m : Fin t → Mode) (hn : 15 ≤ n) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 :=
  exact_private_7 m (by omega) (by omega) (by omega)

end Erasure.Star

#print axioms Erasure.Star.Table.stability_7
#print axioms Erasure.Star.exact_all_15
