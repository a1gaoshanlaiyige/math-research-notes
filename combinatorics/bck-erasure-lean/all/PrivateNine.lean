import PrivateBench
import PrivateRidge

/-!
# Private families on at most nine variables

The hypotheses of the finite bit-mask certificates follow from the
fourth-arm theorem. The table size never exceeds the variable budget.
The matching construction works with any prescribed modes.
-/

namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board

private theorem read_masks (i : Fin t) (C : List Nat) (code : Fin t → Nat)
    (L : List (Fin n))
    (p : ∀ j, C.map (fun X => X.testBit (code j)) = L.map (T.w j)) :
    ∀ v ∈ L, ∃ X ∈ C, ∀ j, X.testBit (code j) = T.w j v := by
  induction L generalizing C with
  | nil => simp
  | cons a l ih =>
    cases C with
    | nil => have bad := p i; simp at bad
    | cons x c =>
      simp only [List.map_cons,List.cons.injEq] at p
      intro v h
      rcases List.mem_cons.mp h with rfl|h
      · exact ⟨x,by simp,fun j => (p j).1⟩
      obtain ⟨X,hX,q⟩ := ih c (fun j => (p j).2) v h
      exact ⟨X,List.mem_cons_of_mem x hX,q⟩

theorem Thorn.fails {F : Twin T U i} (R : Thorn F) (u : Reps T U)
    (hn : n ≤ 9) (ht : 10 ≤ t) : False := by
  obtain ⟨r,hr,f,hf,g,hg,ff,fg,ne,l,off⟩ := R.fourth_arm u hn ht
  let L := f :: g :: R.cols
  have nd : L.Nodup :=
    List.nodup_cons.mpr ⟨by simp [ff,ne],List.nodup_cons.mpr ⟨fg,R.distinct⟩⟩
  have sub : L ⊆ U := by
    intro v hv
    rcases List.mem_cons.mp hv with rfl|hv
    · exact hf
    rcases List.mem_cons.mp hv with rfl|hv
    · exact hg
    exact R.subset hv
  have all : U ⊆ [F.z,F.x,F.a,F.y,F.b,R.d,R.e,f,g] := by
    have rev : U ⊆ L := by
      apply Classical.byContradiction
      intro miss
      have too : 9 < U.length := strict_sub nd sub miss
      have bound := u.col_bound
      omega
    intro x hx
    have w := rev hx
    simp [L,cols,Twin.nodes] at w ⊢
    grind
  have a : ∃ v : Nat, v < 3 ∧
      ∀ j, [T.w j F.z,T.w j F.x,T.w j F.a].getD v false = T.w j R.v := by
    rcases R.side with h|h|h
    · exact ⟨0,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨1,by decide,fun j => by rw [h]; rfl⟩
    exact ⟨2,by decide,fun j => by rw [h]; rfl⟩
  have b : ∃ w : Nat, w < 7 ∧ ∀ j,
      [T.w j F.z,T.w j F.x,T.w j F.a,T.w j F.y,T.w j F.b,T.w j R.d,T.w j R.e].getD w false =
       T.w j r := by
    simp [cols,Twin.nodes] at hr
    rcases hr with h|h|h|h|h|h|h
    · exact ⟨5,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨6,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨0,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨1,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨2,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨3,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨4,by decide,fun j => by rw [h]; rfl⟩
  obtain ⟨v,hv,p⟩ := a
  obtain ⟨w,hw,q⟩ := b
  obtain ⟨N,C,ok,table⟩ := certified v w hv hw
  have decoded (j : Fin t) := table (T.w j F.z) (T.w j F.x) (T.w j F.a) (T.w j F.y) (T.w j F.b)
    (T.w j R.d) (T.w j R.e) (T.w j f) (T.w j g) (F.l j) (F.r j)
    (by rw [p]; exact R.l j) (by rw [q]; exact l j)
    (fun h => by have e := (F.p j).mp h; rw [e]; exact ⟨R.first,off⟩)
  let code (j : Fin t) := (Classical.choose (decoded j)).val
  let W := [F.z,F.x,F.a,F.y,F.b,R.d,R.e,f,g]
  have read : ∀ j, C.map (fun X => X.testBit (code j)) = W.map (T.w j) :=
    fun j => Classical.choose_spec (decoded j)
  have small := ok.bound (u.all_tickets hn ht) code
    (fun j => (Classical.choose (decoded j)).isLt)
    (fun x hx => read_masks i C code W read x (all hx))
  omega

theorem Table.upper_nine (T : Table n t m) (hn : n ≤ 9) : t ≤ n := by
  by_cases h : n ≤ 8
  · exact T.upper_eight h
  apply Nat.le_of_not_gt
  intro many
  have ht : 10 ≤ t := by omega
  obtain ⟨U,u⟩ := T.reps
  obtain ⟨i,g,free⟩ := u.unpinned many
  obtain ⟨F⟩ := u.fan9 hn ht free g
  obtain ⟨G,hG⟩ := F.branch (F.exposed9 u hn ht many)
  obtain ⟨R⟩ := hG
  exact R.fails u hn ht

theorem exact_nine (m : Fin t → Mode) (hn : n ≤ 9) : Private n t m ↔ t ≤ n := by
  refine ⟨?_, linear_lower m⟩
  intro p
  obtain ⟨T⟩ := table_iff.mp p
  exact T.upper_nine hn

end Erasure.Star

#print axioms Erasure.Star.Table.upper_nine
#print axioms Erasure.Star.exact_nine
