import StarAbsent
import StarRateNine

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


theorem Giant.small_empty {q : Nat} (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (strong : Anchor.bin k < t) (hk : k=9)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) (tiny : q=1 ∧ G.length+1=2*k) : False := by
  subst k
  have width := J.small
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have eq := C.size
  have deg8 : deg E z=8 := by omega
  rw [show Anchor.bin 9=36 by decide] at strong ex
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  have hit {s : List (Fin t)} (hs : Sparse T s) : ∀ i ∈ s, Through T G z i := by
    intro i hi
    apply Classical.byContradiction
    intro no
    obtain ⟨a,b,toll,_,bill⟩ := Z.rebate_exact J P C (by omega) hs (r:=[i]) (by simp)
      (by simpa using hi) (by simpa using no)
    rw [show a=0 by omega, Nat.zero_mul, show Anchor.bin (0+1)=0 by decide,List.length_singleton] at bill
    omega
  have cap8 {s : List (Fin t)} (hs : Sparse T s) (nd : s.Nodup) : s.length ≤ 28 := by
    have c := P.through hs nd (List.Subset.refl _) (hit hs)
    rw [deg8,show Anchor.bin 8=28 by decide] at c
    exact c
  have big : 38 ≤ t := by
    obtain ⟨s,nd,loss,hs⟩ := J.trim_two chart cap (by omega)
    have := cap8 hs nd
    split at loss <;> omega
  obtain ⟨I⟩ : Nonempty (Indexing T G E z 8) := deg8 ▸ P.index z
  obtain ⟨F,c,l⟩ := I.standalone P C.root
  have init : History T (List.finRange t) (List.finRange t) [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,nd,hs,A,hist,ub⟩ :=
    run_history J.reps c (by omega) big (P1.Ordered.indices _) init (by simp)
  have low := hist.cost
  rw [List.length_finRange] at low
  obtain ⟨p,hp⟩ := I.packing P (by decide) nd (List.Subset.refl _) (hit hs)
  obtain ⟨N,f⟩ := p.complete hs (by rw [hp,show Anchor.bin 8=28 by decide];omega) (by decide)
  have := I.saved P C.root hist hs f (by omega)
  have := cap8 hs nd
  omega
end Erasure.Star

#print axioms Erasure.Star.Giant.small_empty
