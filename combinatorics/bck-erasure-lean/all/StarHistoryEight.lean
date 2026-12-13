import StarPulseFour
namespace Erasure.Star
open P1.Trace Forest Form

variable {n t k : Nat} {m : Fin t → Mode} {T : Star.Table n t m}
  {s r : List (Fin t)} {U G D : List (Fin n)}


theorem history_eight (u : Reps T U) (h : ChartOn T (List.finRange t) (List.finRange n) D)
    (sz : D.length ≤ 11) (large : 29 ≤ t) {s : List (Fin t)} {A : List (List (Fin n))}
    (nd : s.Nodup) (his : History T (List.finRange t) s A) (cap : A.length ≤ 6) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      ∃ B, History T (List.finRange t) s B ∧ B.length ≤ 5 := by
  have loss := his.cost
  rw [List.length_finRange] at loss
  have bound : A.length ≤ 5 := by
    apply Nat.le_of_not_gt
    intro gt
    obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) h
    have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
    have lim := Form.Cost.bound u (charge U cut) nd
    have b := Anchor.bin_mono (show F.length+1 ≤ 6 by omega)
    rw [show Anchor.bin 6=15 by decide] at b
    omega
  by_cases good : Sparse T s
  · exact ⟨s,nd,good,A,his,bound⟩
  obtain ⟨r,nr,sub,c,B,ind,d⟩ := record_fail nd (by omega) good
  exact history_eight u h sz large nr (his.push sub c ind d) (by rw [List.length_cons];omega)
termination_by 6-A.length
decreasing_by rw [List.length_cons];omega


theorem History.strict {A : List (List (Fin n))} (u : Reps T U)
    (h : ChartOn T (List.finRange t) (List.finRange n) D)
    (hs : Sparse T s) (nd : s.Nodup) (his : History T (List.finRange t) s A) :
    s.length ≤ Anchor.bin (D.length-A.length+1) := by
  obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) h
  have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
  exact Nat.le_trans (hs.strict_chart u nd cut) (Anchor.bin_mono (by omega))

theorem History.survive8 {A : List (List (Fin n))} (u : Reps T U)
    (h : ChartOn T (List.finRange t) (List.finRange n) D)
    (hs : Sparse T s) (nd : s.Nodup) (his : History T (List.finRange t) s A)
    (size : D.length ≤ 10) (big : 30 ≤ t) (len : A.length ≤ 5) :
    A.length ≤ 3 := by
  have bd := his.strict u h hs nd
  have l := his.cost
  rw [List.length_finRange] at l
  by_cases gt : 5 ≤ A.length
  · have w := Anchor.bin_mono (show D.length-A.length+1 ≤ 6 by omega)
    rw [show Anchor.bin 6=15 by decide] at w
    omega
  apply Nat.le_of_not_gt
  intro gg
  have w := Anchor.bin_mono (show D.length-A.length+1 ≤ 7 by omega)
  rw [show Anchor.bin 7=21 by decide] at w
  omega

end Erasure.Star
#print axioms Erasure.Star.history_eight
#print axioms Erasure.Star.History.survive8
