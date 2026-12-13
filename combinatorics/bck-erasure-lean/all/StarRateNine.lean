import StarSingle
import StarQuiet
import StarExtra
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

private theorem monotone {a b c : Nat} (h : b ≤ c) : rebate a b ≤ rebate a c := by
  unfold rebate
  split <;> split <;> (try split) <;> (try split) <;> omega


def nineFee (u f : Nat) := if u=5 then max 19 (Anchor.bin f) else rate u f

theorem nineFee_mono {u f g : Nat} (pos : 1 ≤ u) (s : u ≤ f) (le : f ≤ g) :
    nineFee u f ≤ nineFee u g := by
  have b := rate_mono pos s le
  have a := Anchor.bin_mono le
  unfold nineFee
  split <;> omega

set_option synthInstance.maxSize 4096 in
set_option maxHeartbeats 800000 in
private theorem ticket_price9 :
    ∀ q : Fin 4, ∀ p : Fin 3, ∀ v : Fin 4,
      2*p.val ≤ v.val+2 → (p.val=0 → q.val ≤ 3-v.val) →
      (q.val ≤ 2 ∨ p.val=0) → 0 < q.val →
      ¬(p.val = 2 ∨ v.val=3) → ¬(v.val = 0 ∧ q.val = 1) →
      ∀ a : Fin 10,
      let w := q.val+v.val/2
      let j := 3*q.val+2*v.val-p.val
      let u := 2*q.val+v.val-1
      let loss := 2*(p.val+3-v.val)+(if p.val=1 ∧ v.val=0 then 2 else 0)
      2*(min (Anchor.bin (a.val+w)+1) (nineFee u (min (j-1) (u+a.val/2))) + loss) + q.val*q.val + q.val ≤
        18*q.val + 2*(Anchor.bin a.val+rebate a.val (9-q.val-a.val)) + 2 := by
  decide +kernel

set_option maxHeartbeats 900000 in
theorem Giant.concentration9 (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (tighten : (q=1 ∧ G.length+1=2*k) → False) (strong : Anchor.bin k < t) (hk : k = 9)
    (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : q=0 := by
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  have ub := J.left
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have hq : 2*k ≤ G.length+1 ∧ (D.length < k → q+G.length+1 ≤ 2*k+4) ∧
      (q ≤ 2 ∨ D.length < k) := by
    by_cases d : D.length < k
    · have v := J.small_both P C mx strong chart d ex
      exact ⟨v.1,fun _ => v.2,.inr d⟩
    have z : Tight T G k := fun _ h => Nat.le_trans (Nat.le_of_not_gt d) (Z _ h)
    exact ⟨by omega,fun h => False.elim (d h),.inl (z.nine_deficit J P C mx chart Z cap strong hk ex)⟩
  have short : q ≤ 3 := by
    by_cases d : D.length < k
    · have b := J.coupon_bound P C mx chart strong ex d
      omega
    omega
  apply Classical.byContradiction
  intro neq
  obtain ⟨s,nd,loss,hs⟩ := J.trim_two chart cap (by omega)
  obtain ⟨I⟩ := P.index z
  have eq := C.size
  have pos : 0 < (arms E z).length := by change 0 < deg E z; omega
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨a,b,c⟩ := P.arm he
  have loss' : t + 2*k ≤ s.length + 2*(D.length+(without U G).length+1) +
      (if (D.length+(without U G).length=k+3 ∨ D.length+(without U G).length=k+2 ∧ n≤2*k+1) then 2 else 0) := by split at loss <;> split <;> omega
  clear loss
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
  let p := D.length+1-k
  let v := G.length+1-2*k
  have pp : p+k = D.length+1 := Nat.sub_add_cancel lo
  have vv : v+2*k = G.length+1 := Nat.sub_add_cancel hq.1
  have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at raw
  have bt : Anchor.bin k = 36 := by rw [hk]; decide
  rw [bt] at strong ex
  have diff (h : q = 1) : Anchor.bin k = Anchor.bin (deg E z) + deg E z := by
    have b := Anchor.bin_add (deg E z) 1
    rw [show deg E z+1=k by omega,show Anchor.bin 1=0 by decide,Nat.mul_one] at b
    omega
  by_cases lowTiny : v=0 ∧ q=1
  · exact tighten (by omega)
  have adjust : Anchor.bin k + 1 < s.length+2*(p+3-v)+(if p=1 ∧ v=0 then 2 else 0) := by split at loss' <;> split <;> omega

  have coup : p=0 → q ≤ 3-v := by
    intro h
    have b := J.coupon_bound P C mx chart (by omega) (by omega) (by omega)
    omega
  by_cases fullTiny : p=2 ∨ v=3
  · rcases (show p=2 ∨ p=1 ∧ v=3 by omega) with h2|h1
    · have high : Tight T G (k+1) := by rw [show k+1 = D.length by omega]; exact Z
      by_cases slim : v=2 ∧ q=1
      · have top := (high.connected_surplus J.conn (by omega) P).2.2 (by omega)
        have e : deg E z + (without E (arms E z)).length = E.length :=
          omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
        have one := J.one_off P I C.root (by omega) (by omega) nd hs
        have de := diff slim.2
        rw [if_neg (show ¬(p=1 ∧ v=0) by omega)] at adjust
        omega
      obtain ⟨A,L',_,done',lim,better⟩ := Thin.scope J P high C I (c.mutable_col P)
      have w := L'.width P I
      change A.length ≤ W.length+2*(suburbs A E z).length at w
      have b := Anchor.bin_mono (show (A.length+1)/2 ≤ 7 by omega)
      rw [show Anchor.bin 7=21 by decide] at b
      have coin : Form.Block T (List.finRange t) A
          (Anchor.bin ((A.length+1)/2)+(if v=3 then 0 else 1)) := by
        split
        · exact L'.even_price J.conn P I done' (c.mutable_col P) high (by omega) (by omega)
        exact L'.cheap P J.conn done' (c.mutable_col P)
      have pay := L'.earn J P I coin done' nd hs (c.mutable_col P) (by omega) (by split <;> omega)
      rw [if_neg (show ¬(p=1 ∧ v=0) by omega)] at adjust
      let a := (suburbs A E z).length
      have reb := monotone (a:=a) (show 2 ≤ deg E z-a by unfold a;omega)
      rw [show rebate a 2 = min 6 (a-1) by simp [rebate]] at reb
      unfold a at reb
      by_cases u : q=1
      · have de := diff u
        have up := Anchor.bin_mono (show (A.length+1)/2 ≤ (suburbs A E z).length+2 by omega)
        rw [Anchor.bin_add,show Anchor.bin 2=1 by decide,Nat.mul_comm _ 2] at up
        split at pay <;> omega
      have de := Anchor.bin_add (deg E z) 2
      rw [show deg E z+2=k by omega,show Anchor.bin 2=1 by decide,Nat.mul_comm _ 2] at de
      have up := Anchor.bin_mono (show (A.length+1)/2 ≤ (suburbs A E z).length+3 by omega)
      rw [Anchor.bin_add,show Anchor.bin 3=3 by decide,Nat.mul_comm _ 3] at up
      split at pay <;> omega
    obtain ⟨y,hy,sil⟩ := J.full_silent P chart (by omega) (by omega) (by omega)
    have high : Tight T G k := by rw [show k = D.length by omega]; exact Z
    obtain ⟨A,L',_,done',lim⟩ := Thin.silent_scope J P high hy sil (by omega) C I (c.mutable_col P)
    have w := L'.width P I
    change A.length ≤ W.length+2*(suburbs A E z).length at w
    have b := Anchor.bin_mono (show (A.length+1)/2 ≤ 7 by omega)
    rw [show Anchor.bin 7=21 by decide] at b
    have pay := L'.earn J P I (L'.cheap P J.conn done' (c.mutable_col P)) done' nd hs
      (c.mutable_col P) (by omega) (by omega)
    rw [if_neg (show ¬(p=1 ∧ v=0) by omega)] at adjust
    let a := (suburbs A E z).length
    have reb := monotone (a:=a) (show 2 ≤ deg E z-a by unfold a;omega)
    rw [show rebate a 2 = min 6 (a-1) by simp [rebate]] at reb
    unfold a at reb
    by_cases u : q=1
    · have de := diff u
      have up := Anchor.bin_mono (show (A.length+1)/2 ≤ (suburbs A E z).length+2 by omega)
      rw [Anchor.bin_add,show Anchor.bin 2=1 by decide,Nat.mul_comm _ 2] at up
      omega
    have de := Anchor.bin_add (deg E z) 2
    rw [show deg E z+2=k by omega,show Anchor.bin 2=1 by decide,Nat.mul_comm _ 2] at de
    have up := Anchor.bin_mono (show (A.length+1)/2 ≤ (suburbs A E z).length+3 by omega)
    rw [Anchor.bin_add,show Anchor.bin 3=3 by decide,Nat.mul_comm _ 3] at up
    omega

  have small : F.length ≤ 8 := by omega
  have wdef : (without G I.leaves).length = 2*q+v-1 := by change W.length = _; omega
  have coin : Form.Block T (List.finRange t) V (nineFee (without G I.leaves).length F.length) := by
    have cheap := L.savings P I incl bind.bond J.conn.nd
    unfold nineFee
    split
    rotate_left
    · exact cheap
    rename_i five
    by_cases low : F.length ≤ 6
    · refine cheap.relax ?_
      have u := Anchor.bin_mono low
      rw [show Anchor.bin 6=15 by decide] at u
      have uf := size_of_subset zero.nd incl
      change (without G I.leaves).length ≤ F.length at uf
      by_cases six : F.length = 6
      · rw [six,five];decide
      have l := Anchor.bin_mono (show F.length ≤ 5 by omega)
      rw [show Anchor.bin 5=10 by decide] at l
      unfold rate;omega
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
      exact r.relax (Nat.le_max_right _ _)
    have pay := L.strong_plus J P I incl bind sil (by omega)
    apply pay.relax
    unfold tight_price;omega
  have cost := L.earn J P I coin done nd hs (c.mutable_col P) (by omega) (by
    have u := Anchor.bin_mono small
    rw [show Anchor.bin 8=28 by decide] at u
    rw [wdef]
    unfold nineFee rate
    split <;> omega)
  rw [wdef] at cost
  let a := (suburbs V E z).length
  have al : a ≤ 9 := by
    have u : a ≤ deg E z := List.length_filter_le _ _
    omega
  have check := ticket_price9 ⟨q,by omega⟩ ⟨p,by omega⟩ ⟨v,by omega⟩
    (by simp; omega) (by simp; omega) (by simp;omega) (by simp;omega) (by simpa using fullTiny) (by simpa using lowTiny)
    ⟨a,by omega⟩
  simp only at check
  have fst := Anchor.bin_mono (show (V.length+1)/2 ≤ a+(q+v/2) by unfold a;omega)
  have uf := size_of_subset zero.nd incl
  change W.length ≤ F.length at uf
  have snd := nineFee_mono (u:=2*q+v-1) (by omega) (f:=F.length) (by omega)
    (g:=min (3*q+2*v-p-1) (2*q+v-1+a/2)) (by unfold a; omega)

  unfold a at check fst snd
  have sq : deg E z * deg E z + 2*(k*q) = k*k + q*q := by rw [←eq]; grind
  have ub' := bin_eq k
  have vb := bin_eq (deg E z)
  subst k
  rw [show 9-q=deg E z by omega] at check
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.concentration9
