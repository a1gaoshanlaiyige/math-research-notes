import StarSilent
import StarTen

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

open Form

theorem Giant.full_silent (J : Giant T U G k) (P : Pool T G E)
    (chart : ChartOn T (List.finRange t) G D) (cap : D.length ≤ k)
    (full : G.length=2*k+2) (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) :
    ∃ w ∈ G, Silent T w := by
  apply Classical.byContradiction
  intro no
  have live (w) (hw : w ∈ G) : ¬Silent T w := fun h => no ⟨_,hw,h⟩
  have disc := J.conn.even_discount P.sep live chart (by omega)
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have gg : U ⊆ G := by
    intro x hx
    apply Classical.byContradiction
    intro ng
    have pos := List.length_pos_of_mem (omitted.mpr (show x ∈ U ∧ x ∉ G from ⟨hx,ng⟩))
    have low := J.left
    omega
  obtain ⟨L,hL,c⟩ := disc
  have price : Cost T (List.finRange t) U U (Anchor.bin D.length) :=
    ⟨_,hL,fun _ f g h x hx y hy _ => c _ f g h x (gg hx) y (gg hy)⟩
  have a := Cost.bound J.reps price (P1.Ordered.indices t)
  rw [List.length_finRange] at a
  have lim := Anchor.bin_mono cap
  omega

private theorem nine_table : ∀ q : Fin 9, 3 ≤ q.val →
      let a := min (q.val+2) (9-q.val)
      let p := Anchor.bin (9-q.val)
      (4 ≤ q.val → p + fee2 (q.val+2) a + q.val + 10 ≤ 36) ∧
      p + fee2 (q.val+1) a + q.val + 11 ≤ 36 ∧
      p + fee2 q.val a + q.val + 14 ≤ 36 := by
  decide +kernel

private theorem nine3 : ∀ a : Fin 6, Anchor.bin 6 + new_fee 5 a.val 3 + 13 ≤ 36 := by
  decide +kernel

theorem Tight.nine_deficit (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (chart : ChartOn T (List.finRange t) G D) (minimal : Tight T G D.length) (cap : 2*D.length ≤ G.length+1)
    (strong : Anchor.bin k < t) (hk : k=9)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : q ≤ 2 := by
  apply Nat.le_of_not_gt
  intro hq
  have eq := C.size
  have ex' := ex
  rw [hk,show Anchor.bin 9=36 by decide] at ex' strong
  obtain ⟨u,lo,_,high,_⟩ := Z.faster J P C mx (Z.surplus J P).1
  let a := min (q+2) (9-q)
  obtain ⟨b,c,d⟩ := nine_table ⟨q,by omega⟩ hq
  simp only at b c d
  have s := J.size
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at ub
  have up := J.left
  have lower := Z.scale J
  let N := without E (arms E z)
  have off (w) (hw : w ∈ G) : deg N w ≤ a := by
    have bound : deg N w ≤ q+2 := Z.offDegree J P C hw
    have hi : deg N w ≤ deg E z := Nat.le_trans
      (deg_le (omit_nd _ P.nd) (omit_sub _ _) w) (mx _ hw)
    unfold a;omega
  have lens : deg E z + N.length = E.length :=
    omit_len P.nd (P.arm_nd _) (show arms E z ⊆ E from List.filter_sublist.subset)
  have price (l : Nat) (ll : l ≤ 11) (nl : N.length ≤ l) :
      t ≤ Anchor.bin (9-q) + fee2 l a + (G.length-1-2*deg E z)/2 + D.length +
        Anchor.bin ((without U G).length+1)+1 := by
    have combined := merge_upgrade P (omit_sub _ _) (omit_nd _ P.nd) J.conn.nd J.conn.pos l ll nl
      (by unfold a;omega) off
    have r := radial_refined C.root J.conn.nd J.reps (P1.Ordered.indices t) P J.shut chart combined
    rw [List.length_finRange] at r
    rw [show 9-q=deg E z by omega]
    exact r
  by_cases large : 2*k+1 ≤ G.length
  · have h := Anchor.bin_mono (show (without U G).length+1 ≤ 2 by omega)
    rw [show Anchor.bin 2=1 by decide] at h
    have bill : Anchor.bin ((without U G).length+1)+36 < t := by
      by_cases v : (without U G).length=0
      · rw [v,show Anchor.bin (0+1)=0 by decide]; omega
      omega
    by_cases low : D.length ≤ k
    · have fe : E.length ≤ k+2 := by
        by_cases full : G.length=2*k+2
        · obtain ⟨w,hw,sil⟩ := J.full_silent P chart low full ex
          exact (Z.silent_count J P hw sil).1
        have u := (Z.surplus J P).2.1 (by omega);omega
      by_cases gt : 4 ≤ q
      · have r := price (q+2) (by omega) (by omega)
        have v := b gt
        unfold a at r; omega
      obtain ⟨w,hw,mx'⟩ := maximum_of G (deg N) J.conn.pos
      have db : deg N w ≤ deg E z := Nat.le_trans (deg_le (omit_nd _ P.nd) (omit_sub _ _) w) (mx _ hw)
      have dc : deg N w ≤ q+2 := Z.offDegree J P C hw
      have out := trade_all J P C chart low s hq (by omega)
        5 (by omega) (by change N.length ≤ _;omega) hw mx' db
      change t ≤ Anchor.bin (deg E z) + new_fee 5 (deg N w) q + q + D.length +
        Anchor.bin ((without U G).length+1)+1 at out
      have pay := nine3 ⟨deg N w,by omega⟩
      simp only at pay
      rw [show deg E z=6 by omega,show q=3 by omega] at out
      omega
    have big : Tight T G (k+1) := fun _ h => Nat.le_trans (Nat.lt_of_not_ge low) (by exact minimal _ h)
    have fe' := (big.connected_surplus J.conn (by omega) P).2.2 (by omega)
    have r := price (q+1) (by omega) (by omega)
    unfold a at r;omega
  have fe := (Z.surplus J P).2.2 (by omega)
  have r := price q (by omega) (by omega)
  unfold a at r
  by_cases o : (without U G).length=3
  · rw [o,show Anchor.bin (3+1)=6 by decide] at r; omega
  have h := Anchor.bin_mono (show (without U G).length+1 ≤ 3 by omega)
  rw [show Anchor.bin 3=3 by decide] at h
  omega

end Erasure.Star
#print axioms Erasure.Star.Tight.nine_deficit
