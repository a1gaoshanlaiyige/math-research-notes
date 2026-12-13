import StarSixStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
theorem prune6 (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) D)
    (d9 : D.length ≤ 6) (large : 15 ≤ r.length)
    {s : List (Fin t)} {A : List (List (Fin n))} (ns : s.Nodup)
    (his : History T r s A) (cap : A.length ≤ 3) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      ∃ B, History T r s B ∧ B.length ≤ 2 := by
  have loss := his.cost
  have bound : A.length ≤ 2 := by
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
  exact prune6 u nd chart d9 large nv (his.push sub c ind d) (by rw [List.length_cons];omega)
termination_by 3-A.length
decreasing_by rw [List.length_cons];omega


theorem pay6 (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) F) (cap : F.length ≤ 6)
    (need : 15≤r.length) :
    ∃ s A, s.Nodup ∧ Sparse T s ∧ History T r s A ∧
    A.length ≤ 1 ∧ (16 ≤ r.length → 6 ≤ F.length) ∧
    (18 ≤ r.length → s.length ≥ r.length) := by
  have init : History T r r [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,ns,hs,A,his,ub⟩ := prune6 u nd chart cap need nd init (by simp)
  have cost := his.cost
  have lim := his.sharp u chart hs ns
  have low : 5+A.length≤F.length := by
    apply Nat.le_of_not_gt
    intro e
    have b := Anchor.bin_mono (show F.length-A.length+1≤5 by omega)
    rw [show Anchor.bin 5=10 by decide] at b
    omega
  have six : 5 + A.length < F.length ∨ s.length ≤ 15 := by
    by_cases e : 5 + A.length < F.length
    · exact .inl e
    have b := Anchor.bin_mono (show F.length-A.length+1≤6 by omega)
    rw [show Anchor.bin 6=15 by decide] at b
    omega
  exact ⟨_,_,ns,hs,his,by omega,by omega,by omega⟩

theorem actual6 (J : Arena T U G) (test : Tested T)
    (c : ChartOn T (List.finRange t) G D) :
    G.length ≤ 2*D.length + 2 ∧ (13 ≤ G.length → 6 ≤ D.length) := by
  have a := J.focus
  have b := J.odd
  have g := J.big
  have up := J.up
  have p := J.size
  have large : 13 ≤ G.length → 6 ≤ D.length := by
    intro h
    apply Nat.le_of_not_gt
    intro no
    obtain ⟨r,nd,low,F,c',fee,d⟩ := test.project J.conn.nd c
    obtain ⟨_,_,_,_,_,_,bound,_⟩ := pay6 J.reps nd c' (by omega) (by omega)
    exact Nat.not_lt_of_ge (bound (by omega)) (by omega)
  have small : 11 ≤ G.length → 5 ≤ D.length := by
    intro h
    apply Nat.le_of_not_gt
    intro no
    obtain ⟨v,aux,pass⟩ := (show Shut T U U from fun _ _ _ h _ _ _ => h).minus J.shut
      (List.Subset.refl U) |>.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
      (omit_sub _ _) (omit_nd _ J.reps.nd)
      (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (Nat.le_trans J.rest (by decide)))
    have limit := Cost.bound J.reps ((charge U c).join aux (omit_cover U G) J.shut)
      (P1.Ordered.indices t)
    rw [List.length_finRange] at limit
    have := Anchor.bin_mono (show D.length+1≤5 by omega)
    rw [show Anchor.bin 5=10 by decide] at this
    have := omit_len J.reps.nd J.conn.nd J.sub
    have := J.left
    omega
  obtain ⟨_,_,z,lo,_⟩ := J.actual
  have := z D c
  exact ⟨by omega,large⟩

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.actual6
