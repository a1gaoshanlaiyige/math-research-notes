import StarExactFee
/-!
# Scalar checks for large and small deficits

The table on intermediate deficits depends only on integers. It contains
no data about private families. For large deficits the chart used in the
Gram argument takes one linear pivot per coordinate of the actual chart.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace


private theorem q3 :
    ∀ q : Fin 18, ∀ d : Fin 21, 3 ≤ q.val → 1 ≤ d.val → d.val ≤ q.val+3 →
      let base := q.val*q.val + q.val + d.val*(d.val-1)
      let m := min d.val (q.val+7-d.val)
      base + m*(q.val+14-d.val) + 52 < 48*q.val + 2 ∧
        base + m*(q.val+9-d.val) + 64 < 48*q.val + 2 := by
  decide

private theorem high3 (hk : 24 ≤ k) (hq : 3 ≤ q) (li : 1 ≤ d)
    (hi : d ≤ q+3) (hd : d + q ≤ k) :
    let base := q*q+q+d*(d-1)
    let m := min d (q+7-d)
    base + m*(q+14-d) + 2*k+4 < 2*(k*q)+2 ∧
      base + m*(q+9-d) + 2*k+16 < 2*(k*q)+2 := by
  simp only
  by_cases large : 18 ≤ q
  · have cost := Nat.mul_le_mul (Nat.min_le_left d (q+7-d)) (show q+14-d ≤ q+17-d by omega)
    have cost' := Nat.mul_le_mul (Nat.min_le_left d (q+7-d)) (show q+9-d ≤ q+17-d by omega)
    have eq : d*(d-1)+d*(q+17-d) = d*(q+16) := by
      rw [← Nat.mul_add,show d-1+(q+17-d)=q+16 by omega]
    have bound := Nat.mul_le_mul_right (q+16) hd
    rw [Nat.add_mul,Nat.mul_add d,Nat.mul_add q,Nat.mul_add k] at bound
    rw [Nat.mul_add] at eq
    have mix := Nat.mul_le_mul_left k large
    omega
  have small := q3 ⟨q,by omega⟩ ⟨d,by omega⟩ hq li hi
  simp only at small
  have mix := Nat.mul_le_mul_left (k-24) hq
  have eq : (k-24)*q + 24*q = k*q := by rw [←Nat.add_mul,show k-24+24=k by omega]
  omega

theorem Tight.tiny_deficit (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) (cap : 2*D.length ≤ G.length+1)
    (strong : Anchor.bin k < t) (hk : 24 ≤ k) : q ≤ 2 := by
  apply Nat.le_of_not_gt
  intro hq
  have eq := C.size
  have sq : deg E z * deg E z + 2*(k*q) = k*k + q*q := by rw [←eq]; grind
  have ub := bin_eq k
  have vb : 2*price E z + deg E z = deg E z * deg E z := bin_eq _
  have m := Form.wedge_bound J.reps (P1.Ordered.indices t) P J.shut chart
  rw [List.length_finRange] at m
  have s := J.size
  have h := Anchor.bin_mono (Nat.add_le_add_right (Z.scale J).2 1)
  rw [show Anchor.bin (3+1)=6 by decide] at h
  by_cases full : G.length = 2*k+2
  · have len := omit_len J.reps.nd J.conn.nd J.sub
    have b := J.left
    rw [show (without U G).length=0 by omega,show Anchor.bin (0+1)=0 by decide] at m
    obtain ⟨d,lo,hi,bd,fee⟩ := Z.two_velocities J P C mx (Z.surplus J P).1
    rw [show q+13+1=q+14 by omega] at fee
    have a := (high3 hk hq lo hi bd).1
    simp only at a
    omega
  obtain ⟨d,lo,hi,bd,fee⟩ := Z.two_velocities J P C mx ((Z.surplus J P).2.1 (by omega))
  rw [show q+8+1=q+9 by omega] at fee
  have a := (high3 hk hq lo hi bd).2
  simp only at a
  omega

set_option synthInstance.maxSize 4096 in
private theorem cash :
    ∀ q : Fin 6, ∀ p : Fin 3, ∀ v : Fin 4,
      2*p.val ≤ v.val+2 → (p.val=0 → q.val ≤ 5-v.val) →
      (q.val ≤ 2 ∨ p.val=0) → 2 ≤ 2*q.val+v.val →
      let a := 2*q.val+v.val-2
      let b := q.val+1+v.val-p.val
      let loss := 3*(p.val+3-v.val)
      let bill := Anchor.bin (a+1) + a*b + loss
      (q.val=0 → bill ≤ 9) ∧
        (0 < q.val → 2*bill + q.val*q.val+q.val ≤ 48*q.val) := by
  decide

theorem Giant.low_bill (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (strong : Anchor.bin k < t) (hk : 24 ≤ k) :
    ∃ s W : List (Fin t), s.Nodup ∧ W.Nodup ∧ W ⊆ s ∧ Sparse T s ∧
      (∀ i ∈ W, Through T G z i) ∧ q = 0 ∧ t ≤ W.length + 9 := by
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  have ub := J.left
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have hq : 2*k ≤ G.length+1 ∧ (D.length < k → q ≤ (without U G).length+2) ∧
      (q ≤ 2 ∨ D.length < k) := by
    by_cases d : D.length < k
    · have v := J.small_rank P C mx strong chart d
      exact ⟨v.1,fun _ => v.2,.inr d⟩
    have z : Tight T G k := fun _ h => Nat.le_trans (Nat.le_of_not_gt d) (Z _ h)
    exact ⟨by omega,fun h => False.elim (d h),.inl (z.tiny_deficit J P C mx chart cap strong (by omega))⟩
  obtain ⟨s,nd,loss,hs⟩ := J.trim_exact chart cap (by omega)
  rw [if_neg (by omega)] at loss
  let W := keep s (Through T G z)
  have nw : W.Nodup := List.filter_sublist.nodup nd
  have sub : W ⊆ s := List.filter_sublist.subset
  have on : ∀ i ∈ W, Through T G z i := fun _ h => (kept.mp h).2
  obtain ⟨a,b,ast,bst,pay⟩ := Z.rebate_exact J P C (by omega) hs (omit_nd W nd) (omit_sub _ _)
    (fun i h g => (omitted.mp h).2 (kept.mpr ⟨(omitted.mp h).1,g⟩))
  have total := omit_len nd nw sub
  have left := P.through hs nw sub on
  have eq := C.size
  let p := D.length+1-k
  let v := G.length+1-2*k
  have pp : p+k = D.length+1 := Nat.sub_add_cancel lo
  have vv : v+2*k = G.length+1 := Nat.sub_add_cancel hq.1
  have bd : q < 6 := by omega
  have x := cash ⟨q,bd⟩ ⟨p,by omega⟩ ⟨v,by omega⟩ (by simp; omega) (by simp; omega)
    (by simp;omega) (by simp;omega)
  simp only at x
  rw [show 2*q+v-2=a by omega] at x
  have extra := Nat.mul_le_mul_left a (show b ≤ q+1+v-p by omega)
  have used : t ≤ W.length + (Anchor.bin (a+1) + a*(q+1+v-p) + 3*(p+3-v)) := by omega
  by_cases e : q=0
  · have fee := x.1 e
    exact ⟨_,_,nd,nw,sub,hs,on,e,by omega⟩
  have fee := x.2 (by omega)
  have sq : deg E z * deg E z + 2*(k*q) = k*k + q*q := by rw [←eq]; grind
  have ub' := bin_eq k
  have vb := bin_eq (deg E z)
  have m := Nat.mul_le_mul_right q hk
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.low_bill
