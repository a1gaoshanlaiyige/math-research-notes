import StarSixChart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
theorem prune (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) D)
    (cap : D.length ≤ 5) (large : 11 ≤ r.length)
    {s : List (Fin t)} {A : List (List (Fin n))} (ns : s.Nodup)
    (his : History T r s A) (budget : A.length ≤ 3) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      ∃ B, History T r s B ∧ B.length ≤ 2 := by
  have loss := his.cost
  have bound : A.length ≤ 2 := by
    apply Nat.le_of_not_gt
    intro gt
    obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) chart
    have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
    have lim := Form.Cost.bound u (charge U cut) ns
    have b := Anchor.bin_mono (show F.length+1 ≤ 3 by omega)
    rw [show Anchor.bin 3=3 by decide] at b
    omega
  by_cases good : Sparse T s
  · exact ⟨s,ns,good,A,his,bound⟩
  obtain ⟨v,nv,sub,c,B,ind,d⟩ := record_fail ns (by omega) good
  exact prune u nd chart cap large nv (his.push sub c ind d) (by rw [List.length_cons];omega)
termination_by 3-A.length
decreasing_by rw [List.length_cons];omega

theorem pay (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) D) (cap : D.length ≤ 5)
    (need : 11≤r.length) :
    ∃ s A, s.Nodup ∧ Sparse T s ∧ History T r s A ∧ A.length≤1 := by
  have init : History T r r [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,ns,hs,A,his,ub⟩ := prune u nd chart cap need nd init (by simp)
  have cost := his.cost
  have lim := his.sharp u chart hs ns
  refine ⟨_,_,ns,hs,his,?_⟩
  apply Nat.le_of_not_gt
  intro e
  have b := Anchor.bin_mono (show D.length-A.length+1≤4 by omega)
  rw [show Anchor.bin 4=6 by decide] at b
  omega
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.pay
