import StarSixStrict
import StarSixPrice
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice

private theorem rates : ∀ d : Fin 6, price 4 8 d.val ≤ 10 ∧ price 5 9 d.val ≤ 10 ∧
    price 6 11 d.val ≤ 12 ∧ price 7 14 d.val ≤ 13 ∧
    (15 ≤ price 7 13 d.val → d.val = 3 ∨ d.val = 4) := by decide +kernel

set_option maxHeartbeats 2800000 in
theorem six (J : Arena T U G) (hi : 9 ≤ G.length ∧ 16 ≤ t) (P : Pool T G E) (hz : z∈G)
    (mx : ∀x∈G,deg E x ≤ deg E z) (test : Tested T) :
    deg E z = 6 ∧ E.length ≤ 7 := by
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  obtain ⟨up,extra⟩ := actual6 J test chart
  obtain ⟨sz,strict⟩ := profile J hi P Z chart up cap
  have gg := J.big
  have nup := J.up
  have bound := J.size
  have large := J.large
  have odd := J.odd
  have mz := root_mutable J P (by omega) mx
  obtain ⟨w1,w2⟩ := active_size J P Z (by omega) up (by omega) hz mz
  obtain ⟨I⟩ := P.index z
  have a := I.expose P hz
  have l := omit_len J.conn.nd a.nd a.sub
  change (z::I.leaves).length + (without G (z::I.leaves)).length = _ at l
  rw [List.length_cons,I.len] at l
  have lim : E.length ≤ 7 := by omega
  refine ⟨?_,lim⟩
  apply Classical.byContradiction
  intro small
  obtain ⟨s,nd,hs,low,high⟩ := residual J hi chart cap
  obtain ⟨r1,r2,r3,r4,r5⟩ := rates ⟨deg E z, by omega⟩
  simp only at r1 r2 r3 r4 r5
  by_cases e4 : E.length ≤ 4
  · have h := boundary J P hz mz hs nd mx (a:=4) (w:=8) e4 (by omega)
    omega
  by_cases e5 : E.length ≤ 5
  · have h := boundary J P hz mz hs nd mx (a:=5) (w:=9) e5 (by omega)
    omega
  by_cases e6 : E.length ≤ 6
  · have h := boundary J P hz mz hs nd mx (a:=6) (w:=11) e6 (by omega)
    omega
  by_cases g14 : 14 ≤ G.length
  · have h := boundary J P hz mz hs nd mx (a:=7) (w:=14) lim (by omega)
    omega
  have h := boundary J P hz mz hs nd mx (a:=7) (w:=13) lim (by omega)
  have big := high (by omega) (by omega)
  have rare := critical J P hz mz hs nd mx (by omega) (by omega) (r5 (by omega))
  omega

#print axioms six

end Invoice
end Erasure.Star
