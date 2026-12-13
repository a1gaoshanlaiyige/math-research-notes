import StarNet
import StarNine
import StarNineStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}


theorem Giant.eight_budget (J : Giant T U G k) (P : Pool T G E)
    (Z : Tight T G k) (sz : G.length=2*k+1) (strong : Anchor.bin k < t)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : E.length ≤ k+1 := by
  by_cases opt : ∃ y ∈ G, Silent T y
  · obtain ⟨y,hy,sy⟩ := opt
    have := Z.unit_start J.conn P hy sy J.size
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
  obtain ⟨b,work,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have bound := Cost.bound J.reps ((cheap.cost U).join work (omit_cover U G) J.shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at bound
  omega
end Erasure.Star
#print axioms Erasure.Star.Giant.eight_budget
