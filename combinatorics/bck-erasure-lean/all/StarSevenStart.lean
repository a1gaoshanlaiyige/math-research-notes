import StarSevenCentre

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

theorem Reps.seven_giant (u : Reps T U) (hk : 7 ≤ k) (hn : n ≤ 2*k+2)
    (large : Anchor.bin k < t) (odd : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    ∃ G : List (Fin n), G ⊆ U ∧ Shut T U G ∧ Connected T G ∧ 2*k ≤ G.length+1 := by
  by_cases high : 8 ≤ k
  · exact u.eight_giant high hn large
  rw [show k=7 by omega,show Anchor.bin 7=21 by decide] at large odd
  have total := size_of_subset u.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at total
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have big : ∃ G, G ⊆ U ∧ Shut T U G ∧ Connected T G ∧ 11 ≤ G.length := by
    apply Classical.byContradiction
    intro no
    obtain ⟨d,price,bill⟩ := sh.nine_cost (p:=10) u (by decide) (by decide) (by decide)
      (List.Subset.refl _) u.nd
      (fun g he cut c => Nat.le_of_not_gt fun h => no ⟨_,he,cut,c,h⟩)
    have p := Form.Cost.bound u price (P1.Ordered.indices t)
    rw [List.length_finRange] at p
    omega
  obtain ⟨G,sub,shut,cc,lower⟩ := big
  refine ⟨_,sub,shut,cc,?_⟩
  apply Classical.byContradiction
  intro no
  have len := omit_len u.nd cc.nd sub
  obtain ⟨z,hz⟩ := List.exists_mem_of_length_pos cc.pos
  have block := cc.half_bill (fun _ h _ e => u.sep _ (sub h) _ (sub e)) hz
  obtain ⟨d,price,bill⟩ := (sh.minus shut (List.Subset.refl U)).nine_cost (p:=8)
    u (by decide) (by decide) (by decide) (omit_sub _ _) (omit_nd _ u.nd)
    (fun _ sub _ e => Nat.le_trans (size_of_subset e.nd sub) (by omega))
  have p := Form.Cost.bound u ((block.cost U).join price (omit_cover U G) shut) (P1.Ordered.indices t)
  rw [List.length_finRange] at p
  have b := Anchor.bin_mono (show (G.length+1)/2 ≤ 6 by omega)
  rw [show Anchor.bin 6=15 by decide] at b
  omega

end Erasure.Star
#print axioms Erasure.Star.Reps.seven_giant
