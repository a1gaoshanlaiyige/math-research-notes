import StarAdapt

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form
theorem AtCost.from_merged {K : Data n → Prop} (v : Merged T G L d) : AtCost T G L d K := by
  intro s
  obtain ⟨S,len,p⟩ := v s
  exact ⟨S,len,fun _ a b c _ => p _ a b c⟩

def new_fee (b d q : Nat) :=
  if d ≤ q then fee2 b d else Anchor.bin d + (b-d) + fee2 (b-d) d - (d-q)

theorem trade_all (J : Giant T U G k) (P : Pool T G E) (C : Chief G E k z q)
    (chart : ChartOn T (List.finRange t) G D) (cap : D.length ≤ k)
    (cost : G.length ≤ 2*k+2) (l : 3 ≤ q) (lo : 3 ≤ deg E z)
    (b : Nat) (small : b ≤ 11) (len : (without E (arms E z)).length ≤ b)
    (hw : w ∈ G)
    (big : ∀ x ∈ G, deg (without E (arms E z)) x ≤ deg (without E (arms E z)) w)
    (db : deg (without E (arms E z)) w ≤ deg E z) :
    t ≤ Anchor.bin (deg E z) + new_fee b (deg (without E (arms E z)) w) q + q +
      D.length + Anchor.bin ((without U G).length+1) + 1 := by
  let N := without E (arms E z)
  let a := deg N w
  have nd : N.Nodup := omit_nd _ P.nd
  have sub : N ⊆ E := omit_sub _ _
  have H : (arms N w).Nodup := List.filter_sublist.nodup nd
  have toN : arms N w ⊆ N := List.filter_sublist.subset
  have wa : arms N w ⊆ arms E w :=
    fun e h => in_arms.mpr ⟨sub (toN h),(in_arms.mp h).2⟩
  have out : ∀ e ∈ arms N w, ¬e z :=
    fun e he hz => (omitted.mp (toN he)).2 (in_arms.mpr ⟨sub (toN he),hz⟩)
  let R := without N (arms N w)
  have nr := omit_nd (arms N w) nd
  have sr : R ⊆ N := omit_sub _ _
  have cnt : a+R.length=N.length := omit_len nd H toN
  change N.length ≤ b at len
  change a ≤ deg E z at db
  have eq := C.size
  change t ≤ Anchor.bin (deg E z) + new_fee b a q + q + D.length + Anchor.bin ((without U G).length+1)+1
  unfold new_fee
  by_cases few : a ≤ q
  · rw [if_pos few]
    have u := merge_upgrade P sub nd J.conn.nd J.conn.pos b small len (d:=a) (by omega) big
    have deal := trade C.root J.reps (P1.Ordered.indices t) P J.shut chart
      (standard_fee P (show arms E z ⊆ E from List.filter_sublist.subset) _)
      (AtCost.from_merged u) (q:=q) (b:=fee2 b a) (δ:=0) (by omega)
      (by unfold deg; omega) (by omega) (by omega)
    simpa using deal
  rw [if_neg few]
  have ne : w ≠ z := by
    intro e
    obtain ⟨f,hm⟩ := List.exists_mem_of_length_pos (show 0 < (arms N w).length by change 0 < a;omega)
    exact out f hm (e ▸ (in_arms.mp hm).2)
  have extra := merge_upgrade P (List.Subset.trans sr sub) nr J.conn.nd J.conn.pos (b-a)
    (by omega) (by omega) (d:=a) (by omega) (fun x h => Nat.le_trans (deg_le nr sr x) (big x h))
  obtain ⟨c,d,p₁,p₂,total⟩ := crossed_fees P J.conn.nd C.root hw wa H out ne (q:=q) (by omega)
  change c + d + a ≤ Anchor.bin (deg E z) + Anchor.bin a + q at total
  have sound := Anchor.bin_add (a-1) 1
  rw [show a-1+1=a by omega,show Anchor.bin 1=0 by decide,Nat.mul_one] at sound
  obtain ⟨d,p₂,total,low⟩ : ∃ d, AtCost T G (arms N w) d (fun M => wedgeZero T G M z) ∧
      c+d+a ≤ Anchor.bin (deg E z) + Anchor.bin a + q ∧ d ≤ Anchor.bin a := by
    by_cases u : d ≤ Anchor.bin a
    · exact ⟨d,p₂,total,u⟩
    exact ⟨_,standard_fee P (List.Subset.trans toN sub) _,by change c+Anchor.bin a+a ≤ _;omega,Nat.le_refl _⟩
  have deal := trade C.root J.reps (P1.Ordered.indices t) P J.shut chart
    p₁ (merged_center P sub p₂ extra) (q:=q) (b:=Anchor.bin a+(b-a)+fee2 (b-a) a)
    (δ:=a-q)
    (by change d+R.length+_ ≤ _;omega)
    (by change c+(d+R.length+_)+_ ≤ _;omega) (by omega) (by omega)
  rw [List.length_finRange] at deal
  omega

end Form
end Erasure.Star
