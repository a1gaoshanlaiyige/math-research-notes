import StarLastStart
import StarLastReserve
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

theorem optimal {D : List (Fin n)} (c : ChartOn T r G D) :
    ∃ B, ChartOn T r G B ∧ (∀V, ChartOn T r G V → B.length≤V.length) := by
  by_cases good : ∀V, ChartOn T r G V → D.length≤V.length
  · exact ⟨_,c,good⟩
  obtain ⟨F,hf,step⟩ : ∃ F, ChartOn T r G F ∧ F.length < D.length := by
    apply Classical.byContradiction
    intro none
    exact good fun W c => Nat.le_of_not_lt fun e => none ⟨_,c,e⟩
  exact optimal hf
termination_by D.length

theorem budget (J : Arena T U G) (c : ChartOn T (List.finRange t) G D)
    (upper : 2*D.length ≤ G.length+1) (many : n<t) :
    ∃ s, s.Nodup ∧ Loose T G s ∧
      (G.length+3 ≤ s.length + D.length) ∧
      (2*D.length ≤ G.length → G.length+4 ≤ s.length+D.length) ∧
      (2*D.length < G.length → G.length+5 ≤ s.length+D.length) := by
  have nG := J.size
  have big := J.big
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
  obtain ⟨r,nd,sub,h,F,b,fee⟩ := Invoice.plain_drop (P1.Ordered.indices _) all
    (by rw [List.length_append,List.length_finRange];omega)
  rw [List.length_finRange,List.length_append] at fee
  obtain ⟨B,cb,tight⟩ := optimal (show ChartOn T r G D from fun f hf => c _ (hf.restrict sub))
  have d₀ := tight D (fun f hf => c _ (hf.restrict sub))
  have d₁ := tight F (fun f hf hz x _ => b _ hf hz x (List.mem_finRange _))
  have b2 : 2≤B.length := by
    apply Nat.le_of_not_gt
    intro low
    have := Invoice.cover_bound J cb nd h
    have f := Anchor.bin_mono (show B.length+1≤2 by omega)
    rw [show Anchor.bin 2=1 by decide] at f
    omega
  obtain ⟨s,ns,sr,hs,coins⟩ := Loose.choose G nd h
  let Q := without r s
  have eq : s.length + Q.length = r.length := omit_len nd ns sr
  have nq : Q.Nodup := omit_nd s nd
  have inc : Q⊆r := omit_sub r s
  have spon : ∀i∈Q, ∃j,j∉Q ∧ Sponsor T G i j := by
    intro i hi
    obtain ⟨a,c⟩ := omitted.mp hi
    obtain ⟨j,hj,p⟩ := coins _ a c
    exact ⟨_,fun h => (omitted.mp h).2 hj,p⟩
  refine ⟨_,ns,hs,?_⟩
  by_cases hi : 2*B.length+2≤r.length
  · have v := Invoice.debt J nd h cb hi Q nq inc spon
    omega
  classical
  let p := fun i => if w : i∈Q then Classical.choose (spon i w) else i
  have ok : ∀i∈Q,p i∉Q ∧ Sponsor T G i (p i) := by
    intro i hi
    simp only [p,dif_pos hi]
    exact Classical.choose_spec (spon i hi)
  by_cases mi : 2*B.length+1≤r.length
  · have v := reserve1 J nd cb h p nq inc ok mi b2
    omega
  have v := reserve J nd cb h p nq inc ok (by omega) b2 (by omega) tight
  omega

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.budget
