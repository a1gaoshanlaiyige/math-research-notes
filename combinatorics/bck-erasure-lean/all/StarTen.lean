import StarDeal
import StarHinge

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

private theorem q8 :
    ∀ q : Fin 18, ∀ d : Fin 21, 8 ≤ q.val → 1 ≤ d.val → d.val ≤ q.val+3 →
      let base := q.val*q.val + q.val + d.val*(d.val-1)
      let m := min d.val (q.val+7-d.val)
      let k := max 10 (d.val+q.val)
      base + m*(q.val+12-d.val) + 2*k+4 ≤ 2*(k*q.val)+2 ∧
        base + m*(q.val+8-d.val) + 2*k+16 < 2*(k*q.val)+2 := by
  decide +kernel

private theorem high8 (hk : 10 ≤ k) (hq : 8 ≤ q) (li : 1 ≤ d)
    (hi : d ≤ q+3) (hd : d + q ≤ k) :
    let base := q*q+q+d*(d-1)
    let m := min d (q+7-d)
    base + m*(q+12-d) + 2*k+4 ≤ 2*(k*q)+2 ∧
      base + m*(q+8-d) + 2*k+16 < 2*(k*q)+2 := by
  simp only
  by_cases large : 18 ≤ q
  · have cost := Nat.mul_le_mul (Nat.min_le_left d (q+7-d)) (show q+12-d ≤ q+17-d by omega)
    have cost' := Nat.mul_le_mul (Nat.min_le_left d (q+7-d)) (show q+8-d ≤ q+17-d by omega)
    have eq : d*(d-1)+d*(q+17-d) = d*(q+16) := by
      rw [← Nat.mul_add,show d-1+(q+17-d)=q+16 by omega]
    have bound := Nat.mul_le_mul_right (q+16) hd
    rw [Nat.add_mul,Nat.mul_add d,Nat.mul_add q,Nat.mul_add k] at bound
    rw [Nat.mul_add] at eq
    have mix := Nat.mul_le_mul_left k large
    omega

  have small := q8 ⟨q,by omega⟩ ⟨d,by omega⟩ hq li hi
  simp only at small
  let h := max 10 (d+q)
  have mix := Nat.mul_le_mul_left (k-h) hq
  have eq : (k-h)*q + h*q = k*q := by rw [←Nat.add_mul,show k-h+h=k by unfold h; omega]
  unfold h at *
  omega

theorem Tight.seven_deficit (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) (cap : 2*D.length ≤ G.length+1)
    (strong : Anchor.bin k < t) (hk : 10 ≤ k)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : q ≤ 7 := by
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
    have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
    rw [List.length_finRange] at ub
    have pos : 0 < (arms E z).length := by
      obtain ⟨u,lo,_,high,_⟩ := Z.faster J P C mx (Z.surplus J P).1
      change 0 < deg E z
      omega
    obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
    obtain ⟨a,b,r⟩ := P.arm he
    have fe := (Z.surplus J P).1
    obtain ⟨d,lo,hi,bd,fee⟩ := Z.rapid J P C mx (a:=12) (by omega)
      (fun _ hu e => Nat.le_trans (Z.idle_pay J P C.root (r.mutable_col P) hu e) (by omega))
    have a := (high8 hk hq lo hi bd).1
    simp only at a
    omega
  obtain ⟨d,lo,hi,bd,fee⟩ := Z.faster J P C mx ((Z.surplus J P).2.1 (by omega))
  have a := (high8 hk hq lo hi bd).2
  simp only at a
  omega





open Form

private theorem ten_table : ∀ q a : Fin 8, 3 ≤ q.val → a.val ≤ q.val + 2 → a.val + q.val ≤ 10 →
    Anchor.bin (10-q.val) + new_fee (q.val+4) a.val q.val + q.val + 10 + 1 ≤ 46 := by
  decide +kernel

private theorem small_tables :
    ∀ q : Fin 8, ∀ j : Fin 4, 3 ≤ q.val →
      let h := 10+j.val
      let a := if j.val<3 then min (q.val+2) (10+j.val-q.val) else q.val+2
      (j.val>0 → 2*Form.bill (q.val+4) a + q.val*q.val + 3*q.val + 2*h+2 ≤ 2*(h*q.val)+2) ∧
      2*Form.bill (q.val+2) a + q.val*q.val + 3*q.val + 2*h+2 ≤ 2*(h*q.val) ∧
      2*Form.bill (q.val+1) a + q.val*q.val + 3*q.val + 2*h+4 ≤ 2*(h*q.val) ∧
      2*Form.bill q.val a + q.val*q.val + 3*q.val + 2*h+10 ≤ 2*(h*q.val) := by
  decide +kernel

theorem Tight.two_deficit (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) (minimal : Tight T G D.length) (cap : 2*D.length ≤ G.length+1)
    (strong : Anchor.bin k < t) (hk : 10 ≤ k)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : q ≤ 2 := by
  have lim := Z.seven_deficit J P C mx chart cap strong hk ex
  apply Nat.le_of_not_gt
  intro hq
  let j := min (k-10) 3
  let a := if j<3 then min (q+2) (10+j-q) else q+2
  obtain ⟨b,c,cc,d⟩ := small_tables ⟨q,by omega⟩ ⟨j,by unfold j;omega⟩ hq
  simp only at b c cc d
  have eq := C.size
  have sq : deg E z * deg E z + 2*(k*q) = k*k + q*q := by rw [←eq]; grind
  have ub := bin_eq k
  have vb := bin_eq (deg E z)
  have s := J.size
  have jh : 10+j ≤ k := by unfold j; omega
  have e := Nat.mul_le_mul_left (k-(10+j)) (show 1 ≤ q by omega)
  rw [Nat.mul_one,Nat.sub_mul,Nat.sub_le_iff_le_add] at e
  have mult := Nat.mul_le_mul_right q jh
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have u := J.left
  have high := Z.scale J
  let N := without E (arms E z)
  have off (w) (hw : w ∈ G) : deg N w ≤ a := by
    have bound : deg N w ≤ q+2 := Z.offDegree J P C hw
    have up : deg N w ≤ deg E z := Nat.le_trans
      (Form.deg_le (omit_nd _ P.nd) (omit_sub _ _) w) (mx _ hw)
    unfold a j; split <;> omega
  have lens : deg E z + N.length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  have price (l : Nat) (ll : l ≤ 11) (nl : N.length ≤ l) :
      t ≤ Anchor.bin (deg E z) + Form.bill l a + (G.length-1-2*deg E z)/2 + D.length +
        Anchor.bin ((without U G).length+1)+1 := by
    have combined := Form.merge_budget P (omit_sub _ _) (omit_nd _ P.nd) J.conn.pos l ll nl
      (by unfold a; split <;>omega) off
    have r := Form.radial_refined C.root J.conn.nd J.reps (P1.Ordered.indices t) P J.shut chart combined
    simpa using r
  by_cases full : G.length = 2*k+2
  · have fe := (Z.surplus J P).1
    have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
    rw [List.length_finRange] at ub
    have h : Anchor.bin ((without U G).length+1) = 0 := by
      rw [show (without U G).length=0 by omega]; decide
    by_cases lower : D.length ≤ k
    · by_cases seven : 11 ≤ k
      · have p := price (q+4) (by omega) (by omega)
        have up := b (by unfold j;omega)
        unfold a at p
        omega
      obtain ⟨w,hw,mx'⟩ := maximum_of G (deg N) J.conn.pos
      have db : deg N w ≤ deg E z := Nat.le_trans
        (Form.deg_le (omit_nd _ P.nd) (omit_sub _ _) w) (mx _ hw)
      have dc : deg N w ≤ q+2 := Z.offDegree J P C hw
      have out := trade_all J P C chart lower s hq (by omega)
        (q+4) (by omega) (by change N.length ≤ _;omega) hw mx' db
      change t ≤ Anchor.bin (deg E z) + new_fee (q+4) (deg N w) q + q + D.length +
        Anchor.bin ((without U G).length+1)+1 at out
      have pay := ten_table ⟨q,by omega⟩ ⟨deg N w,by omega⟩ hq dc (by simp;omega)
      simp only at pay
      rw [show deg E z=10-q by omega] at out
      rw [show k=10 by omega,show Anchor.bin 10=45 by decide] at ex
      omega
    have big : Tight T G (k+1) := fun _ h => Nat.le_trans (Nat.lt_of_not_ge lower) (by exact minimal _ h)
    have fe' := (big.connected_surplus J.conn (by omega) P).2.2 (by omega)
    have p := price (q+1) (by omega) (by omega)
    unfold a at p
    omega
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  by_cases large : G.length = 2*k+1
  · have fe := (Z.surplus J P).2.1 (by omega)
    have h := Anchor.bin_mono (show (without U G).length+1 ≤ 2 by omega)
    rw [show Anchor.bin 2 = 1 by decide] at h
    have adj : (without U G).length = 0 ∨ Anchor.bin k+1 < t := by omega
    have bill : Anchor.bin ((without U G).length+1) + Anchor.bin k < t := by
      rcases adj with h'|h'
      · rw [h',show Anchor.bin (0+1)=0 by decide];omega
      omega
    by_cases lower : D.length ≤ k
    · have p := price (q+2) (by omega) (by omega)
      unfold a at p;omega
    have big : Tight T G (k+1) := fun _ h => Nat.le_trans (Nat.lt_of_not_ge lower) (by exact minimal _ h)
    have fe' := (big.connected_surplus J.conn (by omega) P).2.2 (by omega)
    have p := price (q+1) (by omega) (by omega)
    unfold a at p;omega
  have fe := (Z.surplus J P).2.2 (by omega)
  have p := price q (by omega) (by omega)
  unfold a at p
  by_cases eq' : G.length=2*k
  · have h := Anchor.bin_mono (show (without U G).length+1 ≤ 3 by omega)
    rw [show Anchor.bin 3 = 3 by decide] at h
    omega
  have h := Anchor.bin_mono (show (without U G).length+1 ≤ 4 by omega)
  rw [show Anchor.bin 4=6 by decide] at h
  by_cases o : (without U G).length=3
  · have est := (Z.surplus J P).2.2 (by omega)
    have price' := price q (by omega) (by omega)
    unfold a at price'
    omega
  have h' := Anchor.bin_mono (show (without U G).length+1 ≤ 3 by omega)
  rw [show Anchor.bin 3=3 by decide] at h'
  omega

end Erasure.Star
#print axioms Erasure.Star.Tight.two_deficit
