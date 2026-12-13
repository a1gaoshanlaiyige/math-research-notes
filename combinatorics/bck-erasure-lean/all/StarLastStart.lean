import PrivatePin
import PrivateThirteen
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}


/-- A hypothetical counterexample with 11 or 12 letters needs one large component.
A component of size two through six saves a slot even after its constant
term has been counted. An unpinned row supplies such a component if all
components are small. -/
theorem Reps.final_giant (u : Reps T U) (many : n<t) (low : 11 ≤ n) (up : n ≤ 12) :
    ∃ G, Arena T U G := by
  have total := size_of_subset u.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at total
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  apply Classical.byContradiction
  intro no
  have small : ∀ G, G ⊆ U → Shut T U G → Connected T G → G.length ≤ 6 :=
    fun _ sub shut cc => Nat.le_of_not_gt fun h =>
      no ⟨_,u,sub,shut,cc,h,by omega,by omega,.inl (by omega),.inr ⟨up,many⟩⟩
  obtain ⟨i,g,free⟩ := u.unpinned many
  obtain ⟨G,sub,shut,cc,hx⟩ := sh.around (List.Subset.refl U) u.nd g.memR
  have hy := g.link _ shut hx
  have ne := (g.spot.unpinned free).1
  have len := size_of_subset (show [g.r,g.u].Nodup by simp [ne])
    (show [g.r,g.u] ⊆ G by intro x h; simp at h; rcases h with rfl|rfl <;> assumption)
  simp only [List.length_cons,List.length_nil] at len
  have cap := small _ sub shut cc
  have disc : ∀ v : Fin 7, 2 ≤ v.val → Anchor.bin ((v.val+1)/2)+1 < v.val := by decide +kernel
  have dd := disc ⟨_,by omega⟩ len
  simp only at dd
  have l := omit_len u.nd cc.nd sub
  have block := cc.half_bill (fun _ h _ e => u.sep _ (sub h) _ (sub e)) hx
  obtain ⟨d,price,bill⟩ := (sh.minus shut (List.Subset.refl U)).nine_cost (p:=8)
    u (by decide) (by decide) (by decide) (omit_sub _ _) (omit_nd _ u.nd)
    (fun _ a b c => Nat.le_trans (small _ (a.trans (omit_sub _ _)) b c) (by decide))
  have p := Form.Cost.bound u ((block.cost U).join price (omit_cover U G) shut)
    (P1.Ordered.indices t)
  rw [List.length_finRange] at p
  omega

end Erasure.Star
#print axioms Erasure.Star.Reps.final_giant
