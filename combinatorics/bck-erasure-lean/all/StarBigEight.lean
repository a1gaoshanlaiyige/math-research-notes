import StarRowsEight
import StarSingle
import StarExtra
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



theorem Giant.tiny_low (J : Giant T U G k) (P : Pool T G E) (C : Chief G E k z q)
    (hk : k=8) (strong : 29≤t) (tiny : G.length=15) (three : q=3)
    (h : ChartOn T (List.finRange t) G D) (Z : Tight T G D.length) (short : D.length=7) : False := by
  obtain ⟨w,hw,sil⟩ := J.short_silent P h (by omega) hk strong (by omega)
  have bound := Z.unit_start J.conn P hw sil (by omega)
  have eq := C.size
  have top := omit_len P.nd (P.arm_nd z) (show arms E z ⊆ E from List.filter_sublist.subset)
  change deg E z + _ = E.length at top
  let N := without E (arms E z)
  have len : N.length ≤ 2 := by unfold N; omega
  have level := merge_upgrade P (show N ⊆ E from omit_sub _ _) (omit_nd _ P.nd)
    J.conn.nd J.conn.pos 2 (by decide) len (d:=2) (by decide) (fun x _ =>
      Nat.le_trans (show deg N x ≤ N.length from List.length_filter_le _ _) len)
  have price := radial_refined C.root J.conn.nd J.reps (P1.Ordered.indices t) P J.shut h level
  rw [List.length_finRange,show deg E z = 5 by omega, show Anchor.bin 5=10 by decide,
      show fee2 2 2=1 by decide] at price
  have a := omit_len J.reps.nd J.conn.nd J.sub
  have b := J.left
  have c := Anchor.bin_mono (show (without U G).length+1 ≤ 4 by omega)
  rw [show Anchor.bin 4=6 by decide] at c
  omega

private theorem eight_big_calculation : ∀ q : Fin 3, 0 < q.val → ∀ a : Fin 4, a.val ≤ q.val+1 →
    Anchor.bin (8-q.val)+Anchor.bin (a.val+q.val+1) <
    26+Anchor.bin a.val+rebate a.val (8-q.val-a.val) := by
  decide +kernel

set_option maxHeartbeats 600000 in
theorem Giant.eight_big (J : Giant T U G k) (P : Pool T G E) (C : Chief G E k z q)
    (hk : k=8) (strong : 29≤t) (size : 17≤G.length) (q1 : 0<q)
    (q2 : q=1 ∨ G.length=18 ∧ q=2) (Z : Tight T G (k+1))
    (nd : s.Nodup) (hs : Sparse T s) (large : 24≤s.length) (larger : G.length=18 → 26≤s.length) :
    False := by
  have gg := J.size
  have eq := C.size
  have pos : 0 < (arms E z).length := by change 0 < deg E z; omega
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨x,y,A⟩ := P.arm he
  have mz := A.mutable_col P
  have small := omit_len J.reps.nd J.conn.nd J.sub
  have b := J.left
  obtain ⟨I⟩ := P.index z
  have top := (Z.connected_surplus J.conn (by omega) P).2.2 (by omega)
  have cap : E.length ≤ G.length-9 := by omega
  have discount (w) (hw : w ∈ G) (idle : deg E w = 0) : E.length < G.length-9 := by
    have no : ¬G ⊆ [w] := fun h => by
      have l := size_of_subset J.conn.nd h
      rw [List.length_singleton] at l
      omega
    obtain ⟨a,ha,c,hc,_,d,_,l⟩ := J.conn.cross [w] (by simp) (by simp [hw]) (by simp) no
    obtain rfl := List.mem_singleton.mp ha
    have sil : Silent T c := fun i => l.rotate.flip.blocked (isolated_true J P hw idle i)
    have pay := Z.unit_start J.conn P hc sil (by omega)
    omega
  obtain ⟨V,L,incl,ready,bound,star⟩ := Thin.limit J P C I cap discount (by omega) nd hs
  have w := L.width P I
  have sizeW := omit_len J.conn.nd (I.nd P) (show I.leaves ⊆ G from
    fun _ h => ((I.adj P).mp h).mem P)
  rw [I.len] at sizeW
  let a := (suburbs V E z).length
  change V.length ≤ _ + 2*a at w
  change a + G.length + deg E z ≤ _ at bound
  have sp : a + G.length + deg E z < 3*(G.length-9)+1 := by
    apply Nat.lt_of_le_of_ne bound
    intro eq'
    have r := star eq'
    change s.length ≤ Anchor.bin (deg E z) + a at r
    have D := Anchor.bin_mono (show deg E z ≤ 7 by omega)
    rw [show Anchor.bin 7 = 21 by decide] at D
    by_cases sg : G.length=18 <;> omega
  by_cases smallG : G.length=17
  · have r := Anchor.bin_mono (show (V.length+1)/2 ≤ 2 by omega)
    rw [show Anchor.bin 2=1 by decide] at r
    have charge := L.earn J P I (L.cheap P J.conn ready mz) ready nd hs mz (by omega) (by omega)
    rw [show deg E z = 7 by omega,show Anchor.bin 7=21 by decide] at charge
    omega
  have len : (V.length+1)/2 ≤ a+q+1 := by omega
  have up := Anchor.bin_mono len
  have mx := Anchor.bin_mono (show a+q+1 ≤ 6 by omega)
  rw [show Anchor.bin 6=15 by decide] at mx
  have coin := L.even_price J.conn P I ready mz Z (by omega) (by omega)
  have charge := L.earn J P I coin ready nd hs mz (by omega) (by omega)
  have test := eight_big_calculation ⟨q,by omega⟩ q1 ⟨a,by omega⟩ (by simp;omega)
  simp only at test
  rw [show 8-q=deg E z by omega] at test
  unfold a at test up
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.tiny_low
#print axioms Erasure.Star.Giant.eight_big
