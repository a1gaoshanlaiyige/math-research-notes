import StarSixReserve
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
variable {Q : List (Fin t)}
/-- Erase a whole chosen list of sponsors. Only the selected clause must still
be present at each pivot. Partners may overlap at this stage. -/
theorem strip (nd : r.Nodup) (c : ChartOn T r G D)
    (p : Fin t → Fin t) (nq : Q.Nodup) (inc : Q ⊆ r)
    (spon : ∀i∈Q, p i∉Q ∧ Sponsor T G i (p i))
    (big : 2*Q.length+1 ≤ r.length) :
    ∃ s F, s.Nodup ∧ s ⊆ r ∧ r.length ≤ s.length+2*Q.length ∧
      ChartOn T s G F ∧ F.length+Q.length ≤ D.length ∧
      (∀ x∈r, x∉Q → x∉Q.map p → x∈s) ∧ (∀ x∈s, x∉Q ∧ x∉Q.map p) := by
  induction Q generalizing D r with
  | nil => exact ⟨_,_,nd,List.Subset.refl _,by simp,c,by simp,by simp,by simp⟩
  | cons i Q ih =>
    obtain ⟨hj,pa⟩ := spon i List.mem_cons_self
    have hi := inc List.mem_cons_self
    have len := List.length_erase_of_mem hi
    let R := (r.erase i).erase (p i)
    have sub : R ⊆ r := List.erase_subset.trans List.erase_subset
    have nr : R.Nodup := (nd.erase i).erase (p i)
    have loss : r.length ≤ R.length+2 := by
      unfold R
      by_cases jj : p i∈r.erase i
      · rw [List.length_erase_of_mem jj];omega
      rw [List.erase_of_not_mem jj];omega
    rw [List.length_cons] at big
    have off : i ∉ R := fun h => nd.not_mem_erase (List.erase_subset h)
    have pj : p i ∉ R := (nd.erase i).not_mem_erase
    have peel := pa.cut hi sub off pj (by omega)
    obtain ⟨F,hf,l⟩ := peel _ _ (List.Subset.refl G) c
    obtain ⟨no,nq⟩ := List.nodup_cons.mp nq
    have keep : Q ⊆ R := by
      intro x hx
      have xi : x≠i := fun e => no (e ▸ hx)
      have xj : x≠p i := fun e => hj (List.mem_cons_of_mem _ (e ▸ hx))
      exact (List.mem_erase_of_ne xj).mpr ((List.mem_erase_of_ne xi).mpr (inc (List.mem_cons_of_mem _ hx)))
    obtain ⟨s,B,ns,sr,rem,cs,cost,a,b⟩ := ih nr hf nq keep (fun x hx =>
      ⟨fun h => (spon x (List.mem_cons_of_mem _ hx)).1 (List.mem_cons_of_mem _ h),
        (spon x (List.mem_cons_of_mem _ hx)).2⟩) (by omega)
    rw [List.length_cons]
    refine ⟨_,_,ns,sr.trans sub,by omega,cs,by omega,?_,?_⟩
    · intro x hx no np
      rw [List.map_cons] at np
      have xi : x≠i := fun e => no (e ▸ List.mem_cons_self)
      have xj : x≠p i := fun e => np (e ▸ List.mem_cons_self)
      exact a _ ((List.mem_erase_of_ne xj).mpr ((List.mem_erase_of_ne xi).mpr hx))
        (fun h => no (List.mem_cons_of_mem _ h)) (fun h => np (List.mem_cons_of_mem _ h))
    intro x hx
    rw [List.map_cons]
    exact ⟨fun h => (b _ hx).1 ((List.mem_cons.mp h).resolve_left (fun e => off (e ▸ sr hx))),
      fun h => (b _ hx).2 ((List.mem_cons.mp h).resolve_left (fun e => pj (e ▸ sr hx)))⟩
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.strip
