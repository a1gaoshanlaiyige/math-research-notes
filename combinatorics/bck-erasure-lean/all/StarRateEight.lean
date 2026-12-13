import StarBigEight
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



private def eightCost (u f : Nat) :=
  if f ≤ u then Anchor.bin f + u else max (Anchor.bin f) (tight_price u f)

private def eightCount (p v : Nat) :=
  if p=1 ∧ v=0 then 20 else if p=v then 24 else if p+1=v then 26 else if v=3 then 28 else 27

set_option maxHeartbeats 1100000 in
private theorem eight_monotone :
    ∀ u : Fin 5, ∀ f g : Fin 8, f.val ≤ g.val →
      eightCost u.val f.val ≤ eightCost u.val g.val ∧ eightCost u.val g.val ≤ 25 := by
  decide +kernel

set_option synthInstance.maxSize 4096 in
set_option maxHeartbeats 1000000 in
private theorem ticket_price8 : ∀ q : Fin 3, ∀ p : Fin 2, ∀ v : Fin 4,
    (p.val=0 → q.val ≤ 3-v.val) → (q.val=1 ∨ q.val=2 ∧ (v.val=0 ∨ p.val=0)) →
    ¬(v.val=0 ∧ q.val=1) → ∀ a : Fin 8,
    let w := q.val+v.val/2
    let j := 3*q.val+2*v.val-p.val
    let u := 2*q.val+v.val-1
    Anchor.bin (8-q.val) +
      min (Anchor.bin (a.val+w)+1) (eightCost u (min (j-1) (u+a.val/2))) <
    eightCount p.val v.val + Anchor.bin a.val + rebate a.val (8-q.val-a.val) := by
  decide +kernel

set_option maxHeartbeats 1000000 in
theorem Giant.concentration8 (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (tighten : (q=1 ∧ G.length+1=2*k) → False) (strong : Anchor.bin k < t) (hk : k = 8)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : q=0 := by
  apply Classical.byContradiction
  intro neq
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  have ub := J.small
  have uu := J.left
  have big := J.enough
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have eq := C.size
  have wide : 2*k ≤ G.length+1 := by omega
  have top := J.size
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have loT := strong
  have extra := ex
  rw [hk,show Anchor.bin 8=28 by decide] at loT extra
  let p := D.length+1-k
  let v := G.length+1-2*k
  have pp : p+k = D.length+1 := Nat.sub_add_cancel lo
  have vv : v+2*k = G.length+1 := Nat.sub_add_cancel wide
  have cp : p=0 → q ≤ 3-v := by
    intro h
    have c := J.coupon_bound P C mx chart strong ex (by omega)
    omega
  have hq : q=1 ∨ q=2 ∧ (v=0 ∨ p=0 ∨ v=3 ∧ p=2) := by
    by_cases d : D.length < k
    · by_cases hi : q≥3
      · have a := cp (by omega)
        exact False.elim (J.tiny_low P C hk loT (by omega) (by omega) chart Z (by omega))
      omega
    have high : Tight T G k := fun _ h => Nat.le_trans (Nat.le_of_not_gt d) (Z _ h)
    have b := high.eight_deficit J P C mx chart Z cap strong hk ex
    omega
  obtain ⟨s,nd,hs,base,b1,b2,b3⟩ := J.eight_rows chart wide cap loT hk extra
  by_cases high : k < D.length
  · have zx : Tight T G (k+1) := fun _ h => Nat.le_trans high (Z _ h)
    exact J.eight_big P C hk loT (by omega) (by omega) (by omega) zx nd hs (by omega) (by omega)
  have lb : eightCount p v ≤ s.length := by
    unfold eightCount
    split
    · omega
    split
    · omega
    split
    · omega
    split <;> omega
  obtain ⟨I⟩ := P.index z
  have pos : 0 < (arms E z).length := by change 0 < deg E z;omega
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨x,y,c⟩ := P.arm he
  let W := without G I.leaves
  have zero : Active T G E z W W := Active.start P C.root I J.conn.nd
  obtain ⟨V,F,L,_,incl,done,fee,dd,bind⟩ := Z.exhaust_plus J P I zero (fun _ _ h no => (no h).elim)
  have width := L.width P I
  change V.length ≤ W.length+2*(suburbs V E z).length at width
  have wl : 2 * deg E z + W.length = G.length := by
    have h := omit_len J.conn.nd (I.nd P) (show I.leaves ⊆ G from
      fun x h => ((I.adj P).mp h).mem P)
    rw [I.len] at h
    exact h
  have uf := size_of_subset zero.nd incl
  change W.length ≤ F.length at uf
  have coin : Form.Block T (List.finRange t) V (eightCost W.length F.length) := by
    unfold eightCost
    split
    · exact (L.savings P I incl bind.bond J.conn.nd).relax (by unfold rate W;omega)
    by_cases sil : Silent T z
    · have zf : z ∈ F := incl zero.root
      have ok : ChartOn T (List.finRange t) V (F.erase z) := by
        intro h hh u
        apply L.ex.chart h hh
        intro x hx
        by_cases xz : x=z
        · subst x;exact fixed_tangent T sil hh
        exact u _ ((List.mem_erase_of_ne xz).mpr hx)
      have r := chart_block ok
      rw [List.length_erase_of_mem zf,Nat.sub_add_cancel (List.length_pos_of_mem zf)] at r
      exact r.relax (Nat.le_max_left _ _)
    exact (L.strong_plus J P I incl bind sil (by change W.length < _;omega)).relax (Nat.le_max_right _ _)
  let a := (suburbs V E z).length
  have al : a ≤ deg E z := List.length_filter_le _ _
  let g := min (3*q+2*v-p-1) (2*q+v-1+a/2)
  have wdef : W.length = 2*q+v-1 := by omega
  have gc : F.length ≤ g := by unfold g a; omega
  have gu : g ≤ 7 := by unfold g;omega
  have m := eight_monotone ⟨W.length,by omega⟩ ⟨F.length,by omega⟩ ⟨g,by omega⟩ gc
  simp only at m
  have cost := L.earn J P I coin done nd hs (c.mutable_col P) (by omega) (by omega)
  have t' : ¬(v=0 ∧ q=1) := by intro h; exact tighten (by omega)
  have check := ticket_price8 ⟨q,by omega⟩ ⟨p,by omega⟩ ⟨v,by omega⟩ cp
    (by simp; omega) t' ⟨a,by omega⟩
  simp only at check
  have fst := Anchor.bin_mono (show (V.length+1)/2 ≤ a+(q+v/2) by unfold a;omega)
  rw [show 8-q=deg E z by omega] at check
  rw [wdef] at m cost
  unfold g a at m
  unfold a at check fst
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.concentration8
