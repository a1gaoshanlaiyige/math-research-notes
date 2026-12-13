import StarFront

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}
private theorem tab9 : ∀ p m : Fin 15, 8≤p.val → p.val%2=0 → 0<m.val → m.val≤p.val →
    8*(Anchor.bin ((m.val+1)/2)+1) ≤ m.val*p.val := by decide +kernel

theorem Shut.nine_cost {V : List (Fin n)} {p : Nat} (sh : Shut T U V) (u : Reps T U)
    (hp : p ≤ 14) (floor : 8 ≤ p) (even : p%2=0)
    (sub : V ⊆ U) (nd : V.Nodup)
    (small : ∀ G : List (Fin n), G ⊆ V → Shut T U G → Connected T G → G.length ≤ p) :
    ∃ d, Form.Cost T (List.finRange t) U V d ∧ 8*d ≤ V.length*p := by
  by_cases e : V = []
  · subst V
    exact ⟨0,⟨[],by simp,fun _ _ _ _ _ hx => False.elim (by simp at hx)⟩,by simp⟩
  obtain ⟨X,hx,sx,g⟩ := sh.component sub nd (List.length_pos_iff.mpr e)
  have size := small X hx sx g
  have length := omit_len nd g.nd hx
  have pos := g.pos
  obtain ⟨z,hz⟩ := List.exists_mem_of_length_pos g.pos
  have block := g.half_bill (fun _ h _ e => u.sep _ (sub (hx h)) _ (sub (hx e))) hz
  have c := block.cost U
  obtain ⟨b,d,f⟩ := (sh.minus sx sub).nine_cost u hp floor even ((omit_sub _ _).trans sub) (omit_nd _ nd)
    (fun _ hg => small _ (hg.trans (omit_sub _ _)))
  refine ⟨Anchor.bin ((X.length+1)/2)+1+b,c.join d (omit_cover V X) sx,?_⟩
  have z := tab9 ⟨p,by omega⟩ ⟨X.length,by omega⟩ floor even pos size
  simp only at z
  rw [←length,Nat.add_mul]
  omega
termination_by V.length
decreasing_by omega


theorem Reps.nine_giant (u : Reps T U) (hk : 9 ≤ k) (hn : n ≤ 2*k+2)
    (large : Anchor.bin k < t) :
    ∃ G : List (Fin n), G ⊆ U ∧ Shut T U G ∧ Connected T G ∧ 2*k ≤ G.length+1 := by
  by_cases high : 10 ≤ k
  · obtain ⟨G,sub,sh,con,c⟩ := u.giant high hn (Nat.le_of_lt large)
    exact ⟨_,sub,sh,con,u.heavy high hn large sub sh con c⟩
  rw [show k=9 by omega,show Anchor.bin 9=36 by decide] at large
  have total := size_of_subset u.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at total
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have big : ∃ G, G ⊆ U ∧ Shut T U G ∧ Connected T G ∧ 15 ≤ G.length := by
    apply Classical.byContradiction
    intro no
    obtain ⟨d,price,bill⟩ := sh.nine_cost (p:=14) u (by decide) (by decide) (by decide)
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
  have b := Anchor.bin_mono (show (G.length+1)/2 ≤ 8 by omega)
  rw [show Anchor.bin 8=28 by decide] at b
  omega

end Erasure.Star
#print axioms Erasure.Star.Reps.nine_giant
