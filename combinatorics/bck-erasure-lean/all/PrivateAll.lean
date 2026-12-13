import PrivateTen
import PrivateThirteen
import StarLastLoss

/-!
# Exact ordinary private families, all variable budgets

The four patterns may be prescribed independently, row by row; variables
may repeat. Every witness must satisfy *every other* row, not just the
preceding ones. No order or promise is imposed on witnesses.

For 11 and 12 variables an excess would force a five-arm hub. After
cutting the centre and the optional exterior letter at least eleven
witnesses remain. A sparse packing on five arms has at most ten rows;
the only possible further loss is excluded by a rank-three projection.
This closes the interval between exact_ten and exact_all_13.
-/
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

theorem Table.upper_last (T : Table n t m) (low : 11 ≤ n) (up : n ≤ 12) : t ≤ n := by
  apply Nat.le_of_not_gt
  intro many
  obtain ⟨S,test⟩ := T.tested
  obtain ⟨U,u⟩ := S.reps
  obtain ⟨G,J⟩ := u.final_giant many low up
  have sep : Separated S G := fun _ a _ b => J.reps.sep _ (J.sub a) _ (J.sub b)
  obtain ⟨E,P⟩ := sep.pool
  obtain ⟨z,hz,mx⟩ := maximum_of G (deg E) J.conn.pos
  obtain ⟨eq,lim⟩ := Last.hub J P test up many hz mx
  obtain ⟨I⟩ : Nonempty (Indexing S G E z 5) := eq ▸ P.index z
  have raw := J.size
  have e := I.expose P hz
  have l := omit_len J.conn.nd e.nd e.sub
  change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
  rw [List.length_cons,I.len] at l
  have rem : deg E z + (without E (arms E z)).length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  obtain ⟨r,D,B,nd,cost,chart,sz,zero,_,bind,loc⟩ := I.base_rows test P hz (h:=n-11) (by omega) (by omega)
  have big : 11 ≤ r.length := by omega
  obtain ⟨s,A,ns,hs,his,alen⟩ := Last.pay u nd chart (by omega) big
  have hit : ∀i∈s, Through S G z i := fun _ hi => J.sole P I hz (by omega) (by omega) hs hi
  obtain ⟨p,hp⟩ := I.packing P (by omega) ns (List.Subset.refl _) hit
  have near : Anchor.bin 5 ≤ p.rows.length+1 := by
    have := his.cost
    rw [hp,show Anchor.bin 5=10 by decide]
    omega
  have good := Last.no_loss I P p hs near zero bind loc A his alen
  have stop := P.through hs ns (List.Subset.refl s) hit
  rw [eq,show Anchor.bin 5=10 by decide] at stop
  omega

theorem exact_twelve (m : Fin t → Mode) (hn : n ≤ 12) : Private n t m ↔ t ≤ n := by
  by_cases h : n ≤ 10
  · exact exact_ten m h
  refine ⟨?_,linear_lower m⟩
  intro p
  obtain ⟨T⟩ := table_iff.mp p
  exact T.upper_last (by omega) hn

/-- The entire finite spectrum of ordinary private families. -/
theorem exact_private_all (m : Fin t → Mode) :
    let k := (n-1)/2
    let h := (n-1)%2
    Private n t m ↔
      if n ≤ 12 then t ≤ n
      else t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  dsimp only
  split
  · exact exact_twelve m (by omega)
  exact exact_all_13 m (by omega)

end Erasure.Star
#print axioms Erasure.Star.Table.upper_last
#print axioms Erasure.Star.exact_twelve
#print axioms Erasure.Star.exact_private_all
