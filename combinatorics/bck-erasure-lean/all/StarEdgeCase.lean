import StarOneHole
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


theorem Giant.edge_case (J : Giant T U G k) (P : Pool T G E)
    (hz : z∈G) (k7 : k=7) (d6 : deg E z=6) (sz : G.length=13)
    (hs : Sparse T s) (nd : s.Nodup) (lb : 14 ≤ s.length) : t ≤ n+6 := by
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have small : (without U G).length ≤ 3 := by
    have sz := J.left
    omega
  obtain ⟨I⟩ := P.index z
  have permit := J.star_plain P I hz (by omega) small
  let Q := keep (List.finRange t) (Plain T)
  let S := without (List.finRange t) Q
  let O := without S s
  have nq : Q.Nodup := List.filter_sublist.nodup (P1.Ordered.indices t)
  have sn : S.Nodup := omit_nd _ (P1.Ordered.indices t)
  have on : O.Nodup := omit_nd _ sn
  have sub : s ⊆ S := by
    intro i hi
    exact omitted.mpr ⟨List.mem_finRange _,fun h => (kept.mp h).2.off hs hi⟩
  have all (i) (hi : i∈S) : Through T G z i :=
    permit i (fun p => (omitted.mp hi).2 (kept.mpr ⟨List.mem_finRange _,p⟩))
  obtain ⟨p,hp⟩ := I.packing P (by omega) nd (List.Subset.refl _) (fun i h => all i (sub h))
  have bound := P.through hs nd (List.Subset.refl _) (fun i h => all i (sub h))
  have cb : Anchor.bin (deg E z)=15 := by rw [d6];decide
  have heel := p.one_hole hs (by rw [hp];omega) (by rw [hp];omega) (by rw [hp];omega) on
    (fun _ hi => (omitted.mp hi).2) (fun i h => I.ticket P (all i (omitted.mp h).1))
  rw [hp] at heel
  obtain ⟨D,c,f⟩ := I.standalone P hz
  have cut := count_plain J.reps hs nd (by omega) (P1.Ordered.indices t)
    (fun _ _ => List.mem_finRange _) nq (fun _ _ => List.mem_finRange _) (fun _ h => (kept.mp h).2) c
  have l₁ : Q.length + S.length=t := by
    have l := omit_len (P1.Ordered.indices t) nq (show Q ⊆ List.finRange t from fun _ _ => List.mem_finRange _)
    rw [List.length_finRange] at l
    exact l
  have l₂ : s.length + O.length=S.length := omit_len sn nd sub
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.edge_case
