import StarTested
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


theorem prune7 (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) D)
    (d9 : D.length ≤ 9) (large : 21 ≤ r.length)
    {s : List (Fin t)} {A : List (List (Fin n))} (ns : s.Nodup)
    (his : History T r s A) (cap : A.length ≤ 6) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      ∃ B, History T r s B ∧ B.length ≤ 5 := by
  have loss := his.cost
  have bound : A.length ≤ 5 := by
    apply Nat.le_of_not_gt
    intro gt
    obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) chart
    have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
    have lim := Form.Cost.bound u (charge U cut) ns
    have b := Anchor.bin_mono (show F.length+1 ≤ 4 by omega)
    rw [show Anchor.bin 4=6 by decide] at b
    omega
  by_cases good : Sparse T s
  · exact ⟨s,ns,good,A,his,bound⟩
  obtain ⟨v,nv,sub,c,B,ind,d⟩ := record_fail ns (by omega) good
  exact prune7 u nd chart d9 large nv (his.push sub c ind d) (by rw [List.length_cons];omega)
termination_by 6-A.length
decreasing_by rw [List.length_cons];omega

theorem History.sharp {A : List (List (Fin n))} (u : Reps T U)
    (h : ChartOn T r (List.finRange n) D)
    (hs : Sparse T s) (nd : s.Nodup) (his : History T r s A) :
    s.length ≤ Anchor.bin (D.length-A.length+1) := by
  obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) h
  have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
  exact Nat.le_trans (hs.strict_chart u nd cut) (Anchor.bin_mono (by omega))

theorem Reps.seven_rows (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) D)
    (d9 : D.length ≤ 9) (large : 21 ≤ r.length) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      r.length ≤ s.length+8 ∧ (D.length≤8 → r.length ≤ s.length+6) ∧
      (D.length≤8 → 22≤r.length → r.length ≤ s.length+4) ∧
      (D.length≤7 → r.length ≤ s.length+2) ∧ (D.length≤6 → r.length ≤ s.length) := by
  have init : History T r r [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,ns,hs,A,his,ub⟩ := prune7 u nd chart d9 large nd init (by simp)
  have bound := his.sharp u chart hs ns
  have low := his.cost
  have g4 : D.length ≤ A.length+4 → False := by
    intro h
    have b := Anchor.bin_mono (show D.length-A.length+1≤5 by omega)
    rw [show Anchor.bin 5=10 by decide] at b
    omega
  have g5 : D.length ≤ A.length+5 → r.length ≤ 15+2*A.length := by
    intro h
    have b := Anchor.bin_mono (show D.length-A.length+1≤6 by omega)
    rw [show Anchor.bin 6=15 by decide] at b
    omega
  have c := Nat.lt_of_not_ge g4
  have d : A.length+5 < D.length ∨ r.length ≤ 15+2*A.length := by
    exact (Nat.lt_or_ge _ _).imp_right g5
  exact ⟨_,ns,hs,by omega,by omega,by omega,by omega,by omega⟩

end Erasure.Star
#print axioms Erasure.Star.Reps.seven_rows
