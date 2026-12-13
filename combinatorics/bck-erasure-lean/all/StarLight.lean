import StarTriangle

/-!
# Intersection budget with sparse bottom levels

At maximum degree two each hinge consumes two of the three ports
on its supporting triples. Higher levels still have the option of
paying across a whole star at once.
-/

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form

theorem low_degree_slots (P : Pool T G E) (sub : L ⊆ E) (s : List (Fin t))
    (small : ∀ w ∈ V, deg L w ≤ 2) :
    ∃ S : List (Slot n), 2*S.length ≤ tally V (deg L) ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → ∀ e ∈ L, ∀ f ∈ L, e ≠ f →
        ∀ h ∈ V, e h → f h → ∀ x, e x → ∀ y, f y → matrix F x y = 0 := by
  induction V with
  | nil => exact ⟨[],by simp,by simp⟩
  | cons a V ih =>
    obtain ⟨S,hS,c⟩ := ih (fun _ h => small _ (List.mem_cons_of_mem _ h))
    obtain ⟨B,fee,p⟩ := all_pairs P (show arms L a ⊆ E from
      fun _ h => sub (in_arms.mp h).1) s
    have cost : 2*B.length ≤ deg L a := by
      change B.length ≤ Anchor.bin (deg L a) at fee
      have maxd := small a List.mem_cons_self
      have h : deg L a = 0 ∨ deg L a = 1 ∨ deg L a = 2 := by omega
      rcases h with h|h|h <;> rw [h] at fee ⊢ <;>
        simp only [show Anchor.bin 0=0 by decide,show Anchor.bin 1=0 by decide,show Anchor.bin 2=1 by decide] at fee <;> omega
    refine ⟨B++S,by rw [List.length_append,tally_cons]; omega,?_⟩
    intro F hf diag paid e he f hf' ne x hx ex fx
    obtain ⟨i,j⟩ := zero_append.mp paid
    rcases List.mem_cons.mp hx with rfl|h
    · exact p F hf diag i e (in_arms.mpr ⟨he,ex⟩) f (in_arms.mpr ⟨hf',fx⟩) ne _ ex fx
    exact c F hf diag j e he f hf' ne x h ex fx

theorem low_degree (P : Pool T G E) (sub : L ⊆ E) (nd : G.Nodup)
    (small : ∀ w ∈ G, deg L w ≤ 2) :
    Merged T G L (3*L.length/2) := by
  intro s
  obtain ⟨S,h,c⟩ := low_degree_slots P sub s small
  have := sum_incidence P sub nd
  exact ⟨S,by omega,fun F hf diag paid e he f hf' ne x ex fx =>
    c F hf diag paid e he f hf' ne x (((P.mem _).mp (sub he)).in_G ex) ex fx⟩

def fee2 (b d : Nat) :=
  if d ≤ 2 then min (3*b/2) (bill b d) else
  if d ≤ 3 then min (bill b d) (match b with
    | 7 => 11 | 8 => 14 | 9 => 18 | 10 => 21 | 11 => 25 | _ => b*b)
  else if d=4 ∧ 9 ≤ b then min (bill b d) (match b with
    | 9 => 18 | 10 => 21 | 11 => 25 | _ => b*b)
  else bill b d

set_option maxHeartbeats 2400000 in
theorem fee2_step :
    ∀ b d a : Fin 12, 3 ≤ a.val → a.val ≤ d.val → a.val ≤ b.val →
      Anchor.bin a.val + (b.val-a.val) + fee2 (b.val-a.val) a.val ≤ fee2 b.val d.val := by
  decide +kernel

theorem Merged.relax {b : Nat} (h : Merged T G L d) (le : d ≤ b) :
    Merged T G L b := by
  intro s
  obtain ⟨S,len,p⟩ := h s
  exact ⟨S,Nat.le_trans len le,p⟩

theorem merge_upgrade (P : Pool T G E) (sub : L ⊆ E) (nd : L.Nodup)
    (ng : G.Nodup) (pos : 0 < G.length) (b : Nat) (small : b ≤ 11) (len : L.length ≤ b)
    (cap : d ≤ 11) (mx : ∀ w ∈ G, deg L w ≤ d) : Merged T G L (fee2 b d) := by
  induction b using Nat.strongRecOn generalizing L d with
  | ind b ih =>
    obtain ⟨z,hz,big⟩ := maximum_of G (deg L) pos
    by_cases high : 3 ≤ deg L z
    · let R := without L (arms L z)
      have spl : deg L z + R.length = L.length :=
        omit_len nd (List.filter_sublist.nodup nd) (show arms L z ⊆ L from List.filter_sublist.subset)
      have sr : R ⊆ L := omit_sub _ _
      have nr : R.Nodup := omit_nd _ nd
      have c := mx _ hz
      have u := ih (b-deg L z) (by omega) (List.Subset.trans sr sub) nr (by omega)
        (by omega) (d:=deg L z) (by omega) (fun x h => Nat.le_trans (deg_le nr sr x) (big _ h))
      have r := fee2_step ⟨b,by omega⟩ ⟨d,by omega⟩ ⟨deg L z,by omega⟩ high c (by simp;omega)
      simp only at r
      apply (merge_star P sub u).relax
      change Anchor.bin (deg L z) + R.length + fee2 (b-deg L z) (deg L z) ≤ _
      omega
    have thin := low_degree P sub ng (fun x h => by have := big x h;omega)
    have classic := merge_budget P sub nd pos b small len cap mx
    by_cases c : bill b d ≤ fee2 b d
    · exact classic.relax c
    have le : ∀ r v : Fin 12, ¬bill r.val v.val ≤ fee2 r.val v.val → 3*r.val/2 ≤ fee2 r.val v.val := by decide +kernel
    have a := le ⟨b,by omega⟩ ⟨d,by omega⟩ c
    simp only at a
    exact thin.relax (by omega)

end Form
end Erasure.Star
#print axioms Erasure.Star.Form.merge_upgrade
