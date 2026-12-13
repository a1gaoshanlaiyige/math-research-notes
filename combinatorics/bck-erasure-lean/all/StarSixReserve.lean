import StarSixDebt
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
theorem reserve (J : Arena T U G) (nd : r.Nodup) (h : ∀i∈r, ¬ Plain T i)
    (c : ChartOn T r G D) (large : 2*D.length+2 ≤ r.length)
    (Q : List (Fin t)) (nq : Q.Nodup) (inc : Q ⊆ r)
    (spon : ∀i∈Q, ∃j, j∉Q ∧ Sponsor T G i j) :
    Q.length+4 ≤ D.length ∧ (Q.length+4 = D.length → r.length ≤ 11+2*Q.length) := by
  induction Q generalizing D r with
  | nil =>
    have limit := cover_bound J c nd h
    have l : ∀ d : Fin 4, Anchor.bin (d.val+1)+1 < 2*d.val+2 := by decide +kernel
    simp only [List.length_nil]
    constructor
    · apply Nat.le_of_not_gt
      intro bad
      exact Nat.not_lt_of_ge (Nat.le_trans large limit) (l ⟨_,bad⟩)
    intro d
    rw [show D.length = 4 by omega,show Anchor.bin (4+1)=10 by decide] at limit
    omega
  | cons i Q ih =>
    obtain ⟨j,hj,p⟩ := spon i List.mem_cons_self
    have hi := inc List.mem_cons_self
    have len := List.length_erase_of_mem hi
    let R := (r.erase i).erase j
    have sub : R ⊆ r := List.erase_subset.trans List.erase_subset
    have nr : R.Nodup := (nd.erase i).erase j
    have loss : r.length ≤ R.length+2 := by
      unfold R
      by_cases jj : j∈r.erase i
      · rw [List.length_erase_of_mem jj];omega
      rw [List.erase_of_not_mem jj];omega
    have ne : 0 < R.length := by
      apply Nat.lt_of_not_ge
      intro d
      have e := cover_bound J c nd h
      rw [show D.length=0 by omega,show Anchor.bin (0+1)=0 by decide] at e
      omega
    have peel := p.cut hi sub (fun f => nd.not_mem_erase (List.erase_subset f)) (nd.erase i).not_mem_erase ne
    obtain ⟨F,hf,l⟩ := peel _ _ (List.Subset.refl G) c
    obtain ⟨no,nq⟩ := List.nodup_cons.mp nq
    have keep : Q ⊆ R := by
      intro x hx
      have xi : x≠i := fun e => no (e ▸ hx)
      have xj : x≠j := fun e => hj (List.mem_cons_of_mem _ (e ▸ hx))
      exact (List.mem_erase_of_ne xj).mpr ((List.mem_erase_of_ne xi).mpr (inc (List.mem_cons_of_mem _ hx)))
    have cost := ih nr (fun _ hh => h _ (sub hh)) hf (by omega) nq keep (by
      intro x hx
      obtain ⟨a,ha,pa⟩ := spon x (List.mem_cons_of_mem _ hx)
      exact ⟨_,fun f => ha (List.mem_cons_of_mem _ f),pa⟩)
    rw [List.length_cons];omega

theorem residual (J : Arena T U G) (hi : 9 ≤ G.length ∧ 16 ≤ t) (c : ChartOn T (List.finRange t) G D)
    (upper : 2*D.length ≤ G.length+1) :
    ∃ s, s.Nodup ∧ Loose T G s ∧ t + G.length + 4 ≤ s.length + D.length + n ∧
    (13 ≤ G.length → D.length≤6 → 15 ≤ s.length) := by
  have nG := J.size
  have big := J.big
  have lg := J.large
  have up := J.up
  have odd := J.odd
  let V := without (List.finRange n) G
  have l := omit_len (P1.Ordered.indices n) J.conn.nd (show G ⊆ List.finRange n from fun _ _ => List.mem_finRange _)
  change G.length + V.length = _ at l
  rw [List.length_finRange] at l
  have all : ChartOn T (List.finRange t) (List.finRange n) (D++V) := by
    intro f hf hz x hx
    obtain ⟨d,v⟩ := zero_append.mp hz
    by_cases g : x∈G
    · exact c _ hf d _ g
    exact v _ (omitted.mpr ⟨hx,g⟩)
  obtain ⟨r,nd,sub,h,F,b,fee⟩ := plain_drop (P1.Ordered.indices _) all
    (by rw [List.length_append,List.length_finRange];omega)
  rw [List.length_finRange,List.length_append] at fee
  have both : ∃ B, ChartOn T r G B ∧ B.length≤D.length ∧ B.length≤F.length := by
    by_cases q : D.length≤F.length
    · exact ⟨_,fun f hf => c _ (hf.restrict sub),Nat.le_refl _,q⟩
    exact ⟨_,fun f hf hz x _ => b _ hf hz x (List.mem_finRange _),by omega,Nat.le_refl _⟩
  obtain ⟨B,cb,d₀,d₁⟩ := both
  obtain ⟨s,ns,sr,hs,coins⟩ := Loose.choose G nd h
  have claim := reserve J nd h cb (by omega) _ (omit_nd s nd) (omit_sub r s) (by
    intro i hi
    obtain ⟨a,c⟩ := omitted.mp hi
    obtain ⟨j,hj,p⟩ := coins _ a c
    exact ⟨_,fun h => (omitted.mp h).2 hj,p⟩)
  have := omit_len nd ns sr
  exact ⟨_,ns,hs,by omega,by omega⟩


end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.residual
