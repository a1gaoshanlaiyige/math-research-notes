import StarLastStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

theorem strict (J : Arena T U G) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (hs : Loose T G s) (nd : s.Nodup) (max : ∀ v∈G, deg E v ≤ deg E z)
    (ed : E.length≤6) (wd : 12 ≤ (window T G).length) (du : deg E z=3) :
    s.length ≤ 9 := by
  obtain ⟨a,b,na,nb,sa,sb,l,h,o⟩ := Invoice.partition s nd (Wedge T G)
  have bill := Invoice.count J P hz mz hs nb sb o
  have small : b.length≤1 := by
    have p := Nat.pow_le_pow_right (n:=2) (by decide)
      (show 2*E.length+1-(window T G).length ≤ 1 by omega)
    rw [show (2:Nat)^1=2 by decide] at p
    omega
  have p := Invoice.volume J P hs na sa h max
  by_cases ne : b.length=0
  · rw [du] at p; omega
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (Nat.pos_of_ne_zero ne)
  have c := Invoice.strict_volume J P hs na sa h (sb hi) (o _ hi) max
  rw [du] at c;omega

theorem prices : ∀ d : Fin 5,
    (d.val≤3 → Invoice.price 3 6 d.val≤4) ∧
    Invoice.price 4 8 d.val ≤ 6 ∧ Invoice.price 5 10 d.val ≤ 7 ∧
    (d.val ≠ 3 → Invoice.price 6 12 d.val ≤ 9) := by decide +kernel

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.strict
