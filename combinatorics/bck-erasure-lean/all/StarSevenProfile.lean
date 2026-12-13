import StarCircuitSize
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



namespace Circuit

theorem row_seven (u : Reps T U) (nd : r.Nodup)
    (chart : ChartOn T r (List.finRange n) F) (need : 22≤r.length) : 7≤F.length := by
  apply Nat.le_of_not_gt
  intro sm
  have init : History T r r [] :=
    ⟨List.Subset.refl _,by simp,by simp,fun _ _ _ b => ⟨_,b,by simp⟩⟩
  obtain ⟨s,ns,hs,A,his,ub⟩ := prune7 u nd chart (by omega) (by omega) nd init (by simp)
  have cost := his.cost
  have lim := his.sharp u chart hs ns
  by_cases a : 2≤A.length
  · have b := Anchor.bin_mono (show F.length-A.length+1≤5 by omega)
    rw [show Anchor.bin 5=10 by decide] at b
    omega
  by_cases a : 1≤A.length
  · have b := Anchor.bin_mono (show F.length-A.length+1≤6 by omega)
    rw [show Anchor.bin 6=15 by decide] at b
    omega
  have b := Anchor.bin_mono (show F.length-A.length+1≤7 by omega)
  rw [show Anchor.bin 7=21 by decide] at b
  omega

theorem profile (J : Giant T U G 7) (P : Pool T G E)
    (Z : Tight T G D.length) (chart : ChartOn T (List.finRange t) G D)
    (sz : 13≤G.length) (lo : 6≤D.length) (cap : 2*D.length ≤ G.length+1)
    (high : 15≤G.length → 7≤D.length) (large : 22≤t) (odd : n≤15 ∨ 23≤t) :
    (G.length=13 → E.length≤6) ∧ (G.length=14 → E.length≤7) ∧
    (G.length=15 → E.length≤8 ∧ (E.length=8 → D.length=7)) ∧ E.length≤8 := by
  have up : G.length ≤ 16 := J.size
  have ee : n ≤ 2*7+1 ∨ Anchor.bin 7+1<t := by rw [show Anchor.bin 7=21 by decide];omega
  have disc : E.length+D.length≤G.length := by
    by_cases tight : G.length≤2*D.length
    · have := (Z.connected_surplus J.conn (by omega) P).2.2 tight
      omega
    by_cases small : D.length<7
    · obtain ⟨w,hw,sw⟩ := short_silent J P chart small rfl large (by omega)
      have := Z.unit_start J.conn P hw sw (by omega)
      omega
    by_cases full : G.length=16
    · obtain ⟨w,hw,sw⟩ := J.full_silent P chart (by omega) full ee
      have := Z.unit_start J.conn P hw sw (by omega)
      omega
    have top : D.length=7 := by omega
    rw [top] at Z
    have := J.eight_budget P Z (by omega) (by rw [show Anchor.bin 7=21 by decide];omega) ee
    omega
  have more (h : D.length=6 ∨ G.length=16 ∧ D.length=7) : E.length+D.length<G.length := by
    rcases h with h|⟨h,d⟩
    · obtain ⟨w,hw,sw⟩ := short_silent J P chart (by omega) rfl large (by omega)
      have := Z.unit_start J.conn P hw sw (by omega)
      omega
    obtain ⟨w,hw,sw⟩ := J.full_silent P chart (by omega) h ee
    have := Z.unit_start J.conn P hw sw (by omega)
    omega
  by_cases h : D.length=6 ∨ G.length=16 ∧ D.length=7
  · have := more h
    omega
  omega

theorem root_mutable (J : Giant T U G k) (P : Pool T G E)
    (h : 2≤G.length) (mx : ∀v∈G,deg E v≤deg E z) : Mutable T z := by
  have pos : 0 < (arms E z).length := by
    change 0 < deg E z
    apply Nat.lt_of_not_ge
    intro no
    have low := disjoint_charge G [true] (fun x b => ∀i,T.w i x=b) J.conn.nd
      (fun x hx => ⟨true,by simp,isolated_true J P hx (by have := mx x hx;omega)⟩)
      (fun _ hx _ hy _ a b => P.sep _ hx _ hy fun i => (a i).trans (b i).symm)
    rw [List.length_singleton] at low
    omega
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨x,y,A⟩ := P.arm he
  exact A.mutable_col P

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.profile
