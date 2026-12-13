import StarSixCut
import PrivateFifteen
/-!
# Exact private families at 13 and 14 variables

The surviving 6-spoke packing misses at most two unordered pairs.
A degree-five arm is coherently oriented; its five incident rows
force full rank on any projection away from a different arm. The
peeled test can touch at most two arms; two more suffice to recover
the sole exterior coordinate. This leaves a projection contradicting
any additional loss. Thus all fifteen pairs survive.
-/
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

theorem Table.stability_6 (T : Table n t m) (test : Tested T) {h : Nat}
    (budget : n ≤ 2*6+1+h) (small : h ≤ 1)
    (large : 15 < t) (odd : n ≤ 13 ∨ 16 < t) :
    Nonempty (Frame T 6 h) := by
  obtain ⟨U,u⟩ := T.reps
  obtain ⟨G,J,hi⟩ := u.six_giant (by omega) (by omega) odd
  have sep : Separated T G := fun _ a _ b => J.reps.sep _ (J.sub a) _ (J.sub b)
  obtain ⟨E,P⟩ := sep.pool
  obtain ⟨z,hz,mx⟩ := maximum_of G (deg E) J.conn.pos
  obtain ⟨eq,lim⟩ := Invoice.six J hi P hz mx test
  obtain ⟨I⟩ : Nonempty (Indexing T G E z 6) := eq ▸ P.index z
  have raw := J.size
  have e := I.expose P hz
  have l := omit_len J.conn.nd e.nd e.sub
  change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
  rw [List.length_cons,I.len] at l
  have rem : deg E z + (without E (arms E z)).length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  obtain ⟨r,D,B,nd,cost,chart,sz,zero,bsize,_,loc⟩ := I.base_rows test P hz (h:=n-13) (by omega) (by omega)
  have big : 15 ≤ r.length := by omega
  obtain ⟨s,A,ns,hs,his,alen,_,_⟩ := Invoice.pay6 u nd chart (by omega) big
  have hit : ∀i∈s, Through T G z i := fun _ hi => J.sole P I hz (by omega) (by omega) hs hi
  obtain ⟨p,hp⟩ := I.packing P (by omega) ns (List.Subset.refl _) hit
  have near : Anchor.bin 6 ≤ p.rows.length+2 := by
    have := his.cost
    rw [hp,show Anchor.bin 6=15 by decide]
    omega
  have good := I.no_loss P p hs near zero bsize loc A his alen
  obtain ⟨N,_⟩ := p.saturated6 hs (by rw [hp,show Anchor.bin 6=15 by decide];omega) (by decide)
  exact N.frame hs budget small

theorem exact_private_6 (m : Fin t → Mode) {h : Nat} (hk : 6 ≤ k)
    (size : n = 2*k+1+h) (small : h ≤ 1) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  by_cases high : 7 ≤ k
  · exact exact_private_7 m high size small
  have k6 : k=6 := by omega
  subst k
  refine ⟨?_,attain m (by omega) (by omega)⟩
  intro family
  by_cases short : t ≤ Anchor.bin 6+h
  · exact .inl (by omega)
  obtain ⟨T⟩ := table_iff.mp family
  obtain ⟨S,test⟩ := T.tested
  rw [show Anchor.bin 6=15 by decide] at short
  obtain ⟨F⟩ := S.stability_6 test (by omega) small (by omega) (by omega)
  exact F.upper

theorem exact_all_13 (m : Fin t → Mode) (hn : 13 ≤ n) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 :=
  exact_private_6 m (by omega) (by omega) (by omega)

end Erasure.Star
#print axioms Erasure.Star.Table.stability_6
#print axioms Erasure.Star.exact_all_13
