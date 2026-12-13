import StarBudgetEight
import StarDealSmall

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



private theorem eight_table : ∀ q : Fin 7, 2 ≤ q.val →
      let a := min (q.val+2) (8-q.val)
      let p := Anchor.bin (8-q.val)
      (3 ≤ q.val → p + fee2 (q.val-1) a + q.val ≤ 14) ∧
      p + fee2 q.val a + q.val ≤ 18 ∧
      (3 ≤ q.val → p + fee2 (q.val+1) a + q.val ≤ 19) ∧
      p + fee2 (q.val+1) a + q.val ≤ 20 := by
  decide +kernel

private theorem eight_two : ∀ a : Fin 4, Anchor.bin 6 + new_fee 3 a.val 2 + 2 ≤ 19 := by
  decide +kernel

set_option maxHeartbeats 700000 in
theorem Tight.eight_deficit (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) (minimal : Tight T G D.length) (cap : 2*D.length ≤ G.length+1)
    (strong : Anchor.bin k < t) (hk : k=8)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    q ≤ 1 ∨ q=2 ∧ (G.length+1=2*k ∨ G.length=2*k+2 ∧ D.length=k+1) := by
  apply Classical.byContradiction
  intro bad
  have hq : 2 ≤ q := by omega
  have eq := C.size
  have base := strong
  have ex' := ex
  rw [hk,show Anchor.bin 8=28 by decide] at ex' strong
  have s := J.size
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have up := J.left
  have lower := Z.scale J
  let N := without E (arms E z)

  have short : q ≤ 6 := by
    apply Nat.le_of_not_gt
    intro large
    have cheap : Merged T G N 0 := by
      intro W
      refine ⟨[],by simp,?_⟩
      intro F _ _ _ e he f hf ne w ew fw
      have l : [e,f] ⊆ arms E w := by
        simp [in_arms, (omitted.mp he).1,(omitted.mp hf).1,ew,fw]
      have h := size_of_subset (by simp [ne] : [e,f].Nodup) l
      change 2 ≤ deg E w at h
      have g := mx _ (((P.mem _).mp (omitted.mp he).1).in_G ew)
      omega
    have bill := radial_refined C.root J.conn.nd J.reps (P1.Ordered.indices t) P J.shut chart cheap
    rw [List.length_finRange] at bill
    have small := Anchor.bin_mono (show deg E z ≤ 1 by omega)
    have rest := Anchor.bin_mono (show (without U G).length+1 ≤ 4 by omega)
    rw [show Anchor.bin 1=0 by decide] at small
    rw [show Anchor.bin 4=6 by decide] at rest
    omega
  let a := min (q+2) (8-q)
  obtain ⟨b,c,d,e⟩ := eight_table ⟨q,by omega⟩ hq
  simp only at b c d e
  have off (w) (hw : w ∈ G) : deg N w ≤ a := by
    have bound : deg N w ≤ q+2 := Z.offDegree J P C hw
    have hi : deg N w ≤ deg E z := Nat.le_trans
      (deg_le (omit_nd _ P.nd) (omit_sub _ _) w) (mx _ hw)
    unfold a;omega
  have lens : deg E z + N.length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  have price (l : Nat) (ll : l ≤ 11) (nl : N.length ≤ l) :
      t ≤ Anchor.bin (8-q) + fee2 l a + (G.length-1-2*deg E z)/2 + D.length +
        Anchor.bin ((without U G).length+1)+1 := by
    have combined := merge_upgrade P (omit_sub _ _) (omit_nd _ P.nd) J.conn.nd J.conn.pos l ll nl
      (by unfold a;omega) off
    have r := radial_refined C.root J.conn.nd J.reps (P1.Ordered.indices t) P J.shut chart combined
    rw [List.length_finRange] at r
    rw [show 8-q=deg E z by omega]
    exact r

  have out_two : 2*k ≤ G.length → Anchor.bin ((without U G).length+1)+26 < t := by
    intro lim
    by_cases o : (without U G).length=2
    · rw [o,show Anchor.bin (2+1)=3 by decide]
      omega
    have h := Anchor.bin_mono (show (without U G).length+1 ≤ 2 by omega)
    rw [show Anchor.bin 2=1 by decide] at h
    omega
  by_cases tiny : G.length+1=2*k
  · have fe := (Z.surplus J P).2.2 (by omega)
    have r := price (q-1) (by omega) (by omega)
    have bb := b (by omega)
    have h := Anchor.bin_mono (show (without U G).length+1 ≤ 4 by omega)
    rw [show Anchor.bin 4=6 by decide] at h
    unfold a at r;omega
  have bill := out_two (by omega)
  by_cases two : G.length=2*k
  · have fe := (Z.surplus J P).2.2 (by omega)
    have r := price q (by omega) (by omega)
    unfold a at r;omega
  have outside : Anchor.bin ((without U G).length+1)+28 < t := by
    by_cases o : (without U G).length=0
    · rw [o,show Anchor.bin (0+1)=0 by decide];omega
    have h := Anchor.bin_mono (show (without U G).length+1 ≤ 2 by omega)
    rw [show Anchor.bin 2=1 by decide] at h
    omega
  have fullOut : G.length=2*k+2 → Anchor.bin ((without U G).length+1)=0 := by
    intro goal
    rw [show (without U G).length=0 by omega];decide
  by_cases high : k < D.length
  · have big : Tight T G (k+1) := fun _ h => Nat.le_trans high (by exact minimal _ h)
    have fe := (big.connected_surplus J.conn (by omega) P).2.2 (by omega)
    by_cases full : G.length=2*k+2
    · have r := price (q+1) (by omega) (by omega)
      have _bb := fullOut full
      have dd := d (by omega)
      unfold a at r;omega
    have r := price q (by omega) (by omega)
    unfold a at r;omega
  by_cases full : G.length=2*k+2
  · obtain ⟨w,hw,sil⟩ := J.full_silent P chart (by omega) full ex
    have _bb := fullOut full
    have fe := Z.unit_start J.conn P hw sil s
    have r := price (q+1) (by omega) (by omega)
    unfold a at r; omega
  have fe := J.eight_budget P Z (by omega) (by omega) ex
  by_cases h : 3 ≤ q
  · have r := price (q+1) (by omega) (by omega)
    have dd := d h
    unfold a at r;omega
  obtain ⟨w,hw,mx'⟩ := maximum_of G (deg N) J.conn.pos
  have db : deg N w ≤ N.length := List.length_filter_le _ _
  have out := trade_small J P C chart (by omega) s (by omega)
    (show deg N w ≤ q+2 by omega) (by omega)
    3 (by omega) (by change N.length ≤ _;omega) hw mx' (by change deg N w ≤ _;omega)
  change t ≤ Anchor.bin (deg E z) + new_fee 3 (deg N w) q + q + D.length +
    Anchor.bin ((without U G).length+1)+1 at out
  have pay := eight_two ⟨deg N w,by omega⟩
  simp only at pay
  rw [show deg E z=6 by omega,show q=2 by omega] at out
  omega

end Erasure.Star
#print axioms Erasure.Star.Tight.eight_deficit
