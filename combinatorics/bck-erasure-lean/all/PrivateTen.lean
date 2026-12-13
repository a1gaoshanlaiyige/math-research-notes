import PrivateRank
import PrivateNine

/-!
# Ten physical variables

An ordinary private family on ten or fewer variables has at most as
many tests as variables, for every prescribed sequence of modes.
No restriction on shared or repeated variable names is imposed.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


theorem Table.upper_ten (T : Table n t m) (hn : n ≤ 10) : t ≤ n := by
  by_cases h : n ≤ 9
  · exact T.upper_nine h
  apply Nat.le_of_not_gt
  intro many
  have ht : 11 ≤ t := by omega
  obtain ⟨U,u⟩ := T.reps
  obtain ⟨i,g,free⟩ := u.unpinned many
  obtain ⟨F⟩ := u.fan10 hn ht free g
  obtain ⟨G,hG⟩ := F.branch (F.exposed10 u hn ht many)
  obtain ⟨R⟩ := hG
  have col : Ten.Collide T R.cols := fun _ => R.collision9
  obtain ⟨r,nd,len,an⟩ := Ten.select (a:=3) col ht
  have pin (j) (hj : j ∈ r) : Pin (row T) j := by
    apply Classical.byContradiction
    intro no
    rcases u.row j with ⟨_,_,_,_,_,_,q⟩|⟨H⟩
    · exact no (q.pin F.l)
    obtain ⟨J⟩ := H
    obtain ⟨A⟩ := u.fan10 hn ht no J
    have into := R.absorbs u hn ht A
    obtain ⟨k,hk,p⟩ := an _ hj
    have eq : k = j := by
      apply (A.p _).mp
      rw [← p _ (into (show A.x ∈ A.nodes by simp [Twin.nodes])),
          ← p _ (into (show A.y ∈ A.nodes by simp [Twin.nodes]))]
      exact (A.p _).mpr rfl
    exact hk (eq ▸ hj)
  have seven : R.cols.length = 7 := rfl
  exact R.impossible u (Ten.board_by_rank u R.distinct nd (by omega) (by omega) an pin)

theorem exact_ten (m : Fin t → Mode) (hn : n ≤ 10) : Private n t m ↔ t ≤ n := by
  refine ⟨?_, linear_lower m⟩
  intro p
  obtain ⟨T⟩ := table_iff.mp p
  exact T.upper_ten hn

end Erasure.Star

#print axioms Erasure.Star.Table.upper_ten
#print axioms Erasure.Star.exact_ten
