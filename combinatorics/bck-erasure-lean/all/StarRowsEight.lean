import StarHistoryEight
import StarBoundEight
import StarLimit

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



theorem Giant.eight_rows (J : Giant T U G k) (chart : ChartOn T (List.finRange t) G D)
    (wide : 2*k ≤ G.length+1) (cap : 2*D.length ≤ G.length+1)
    (strong : 29 ≤ t) (hk : k=8) (ex : n≤17 ∨ 30≤t) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧ 20 ≤ s.length ∧
      (D.length+n ≤ G.length+10 → 30≤t → 24≤s.length) ∧
      (D.length+n ≤ G.length+9 → t ≤ s.length+4) ∧
      (D.length+n ≤ G.length+8 → t ≤ s.length+2) := by
  let X := List.finRange n
  let F := D++without X G
  have h : ChartOn T (List.finRange t) X F := by
    intro f hf hz x hx
    obtain ⟨p,q⟩ := zero_append.mp hz
    exact (List.mem_append.mp (omit_cover X G hx)).elim (chart f hf p x) (q x)
  have l : F.length + G.length = n+D.length := by
    have e := omit_len (P1.Ordered.indices n) J.conn.nd
      (show G ⊆ List.finRange n from fun _ _ => List.mem_finRange _)
    rw [List.length_finRange] at e
    unfold F X
    rw [List.length_append]
    omega
  have side := J.small
  have init : History T (List.finRange t) (List.finRange t) [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,nd,hs,A,hist,ub⟩ := history_eight J.reps h (by omega) strong (P1.Ordered.indices _) init (by simp)
  have low := hist.cost
  rw [List.length_finRange] at low
  have b := hist.strict J.reps h hs nd
  have u : 5 ≤ A.length → 11 ≤ F.length := by
    intro v
    apply Nat.le_of_not_gt
    intro w
    have a := Anchor.bin_mono (show F.length-A.length+1 ≤ 6 by omega)
    rw [show Anchor.bin 6=15 by decide] at a
    omega
  have v : F.length ≤ 9 → A.length ≤ 2 := by
    intro small
    apply Nat.le_of_not_gt
    intro gt
    by_cases v : A.length ≥ 4
    · have a := Anchor.bin_mono (show F.length-A.length+1 ≤ 6 by omega)
      rw [show Anchor.bin 6=15 by decide] at a
      omega
    have a := Anchor.bin_mono (show F.length-A.length+1 ≤ 7 by omega)
    rw [show Anchor.bin 7=21 by decide] at a
    omega
  have w : F.length ≤ 8 → A.length ≤ 1 := by
    intro small
    apply Nat.le_of_not_gt
    intro gt
    have a := Anchor.bin_mono (show F.length-A.length+1 ≤ 7 by omega)
    rw [show Anchor.bin 7=21 by decide] at a
    omega
  refine ⟨s,nd,hs,by omega,?_,by omega,by omega⟩
  intro a big
  have := hist.survive8 J.reps h hs nd (by omega) big ub
  omega

theorem Giant.short_silent (J : Giant T U G k) (P : Pool T G E)
    (chart : ChartOn T (List.finRange t) G D) (small : D.length < k)
    (hk : k=8) (large : 29 ≤ t) (wide : 2*k ≤ G.length+1) :
    ∃ w ∈ G, Silent T w := by
  apply Classical.byContradiction
  intro no
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos J.conn.pos
  have u : Unused T G E [] [x] := fun _ h g => False.elim (no ⟨_,h,g⟩)
  have work := begin_block P J.conn hx u chart
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have openAll : Shut T U U := fun _ _ _ h _ _ _ => h
  have localG : Shut T U (without U G) := openAll.minus J.shut (List.Subset.refl U)
  obtain ⟨b,c,cap⟩ := localG.nine_cost (p:=8) J.reps (by decide) (by decide) (by decide)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have bound := Cost.bound J.reps ((work.cost U).join c (omit_cover U G) J.shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at bound
  have a := Anchor.bin_mono (show D.length ≤ 7 by omega)
  rw [show Anchor.bin 7=21 by decide] at a
  simp only [List.length_nil] at bound
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.eight_rows
#print axioms Erasure.Star.Giant.short_silent
