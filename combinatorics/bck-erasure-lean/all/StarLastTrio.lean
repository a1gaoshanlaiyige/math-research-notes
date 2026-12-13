import StarHolesTwo
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

theorem fresh (A : List (Fin 5)) (ha : A.length≤4) : ∃ i, i∉A := by
  apply Classical.byContradiction
  intro no
  have sub : List.finRange 5 ⊆ A := fun i _ =>
    Classical.byContradiction fun out => no ⟨i,out⟩
  have := size_of_subset (P1.Ordered.indices 5) sub
  rw [List.length_finRange] at this
  omega

variable {C : Fan T 5}

theorem exception (N : Packing C s) (hs : Sparse T s)
    (near : Anchor.bin 5 ≤ N.rows.length+1) :
    ∃ a b : Fin 5, ∀ i j, i≠j → ¬N.link i j → (i=a ∧ j=b) ∨ (i=b ∧ j=a) := by
  classical
  obtain ⟨L,bd,miss⟩ := N.holes hs near
  by_cases absent : ∃ a b, a ≠ b ∧ ¬ N.link a b
  · obtain ⟨a,b,diff,off⟩ := absent
    refine ⟨a,b,?_⟩
    intro i j ne fail
    apply Classical.byContradiction
    intro no
    have nd : [(i,j),(a,b),(b,a)].Nodup := by simp [diff,no]
    have sub : [(i,j),(a,b),(b,a)] ⊆ L := by
      simp [List.cons_subset,miss _ _ ne fail,miss _ _ diff off,
        miss _ _ (Ne.symm diff) (fun h => off (Packing.symmetry h))]
    have e := size_of_subset nd sub
    simp at e
    omega
  exact ⟨0,0, fun i j ne off => False.elim (absent ⟨i,j,ne,off⟩)⟩

theorem trio (N : Packing C s) (hs : Sparse T s) (near : Anchor.bin 5 ≤ N.rows.length+1)
    (X Y : Fin 5 → Prop)
    (ex : ∀ i j, X i → X j → i ≠ j → ¬ N.link i j)
    (ey : ∀ i j, Y i → Y j → i ≠ j → ¬ N.link i j) :
    ∃ i j k, i≠j ∧ N.link i k ∧ N.link j k ∧ ∀ v, X v ∨ Y v → v=i ∨ v=j ∨ v=k := by
  classical
  obtain ⟨a,b,hole⟩ := exception N hs near
  have cover (Z : Fin 5 → Prop) (ez : ∀ i j, Z i → Z j → i ≠ j → ¬ N.link i j) :
      (∃ x, ∀ i, Z i → i=x) ∨ (a≠b ∧ ∀ i, Z i → i=a ∨ i=b) := by
    by_cases two : ∃ i j, Z i ∧ Z j ∧ i≠j
    · obtain ⟨i,j,zi,zj,ne⟩ := two
      have hg := hole _ _ ne (ez i j zi zj ne)
      right
      refine ⟨by grind,?_⟩
      intro v zv
      by_cases eq : v=i
      · grind
      have := hole _ _ eq (ez v i zv zi eq)
      grind
    left
    by_cases any : ∃ i,Z i
    · obtain ⟨i,hi⟩ := any
      exact ⟨i,fun j hj => Classical.byContradiction fun ne => two ⟨j,i,hj,hi,ne⟩⟩
    exact ⟨0,fun i hi => False.elim (any ⟨i,hi⟩)⟩
  have free (i k : Fin 5) (ne : k ≠ i) (ka : k≠a) (kb : k≠b) : N.link i k := by
    apply Classical.byContradiction
    intro off
    have := hole i k (Ne.symm ne) off
    grind
  have pair (x : Fin 5) (ne : a ≠ b)
      (all : ∀ i,X i ∨ Y i → i=a ∨ i=b ∨ i=x) :
      ∃ i j k, i≠j ∧ N.link i k ∧ N.link j k ∧ ∀ v, X v ∨ Y v → v=i ∨ v=j ∨ v=k := by
    by_cases tucked : x=a ∨ x=b
    · obtain ⟨k,hk⟩ := fresh [a,b] (by simp)
      simp at hk
      refine ⟨a,b,k,ne,free _ _ hk.1 hk.1 hk.2,free _ _ hk.2 hk.1 hk.2,?_⟩
      intro v hv
      have := all v hv
      grind
    have hx := not_or.mp tucked
    exact ⟨a,b,x,ne,free _ _ hx.1 hx.1 hx.2,free _ _ hx.2 hx.1 hx.2,all⟩
  rcases cover X ex with ⟨x,hx⟩|⟨nX,hx⟩ <;> rcases cover Y ey with ⟨y,hy⟩|⟨nY,hy⟩
  · have jx : ∃ j : Fin 5, x ≠ j ∧ (y=x ∨ y=j) := by
      by_cases neq : x=y
      · obtain ⟨j,hj⟩ := fresh [x] (by simp)
        exact ⟨j,Ne.symm (by simpa using hj),.inl neq.symm⟩
      exact ⟨y,neq,.inr rfl⟩
    obtain ⟨j,diff,opts⟩ := jx
    obtain ⟨k,hk⟩ := fresh [x,j,a,b] (by simp)
    simp at hk
    refine ⟨x,j,k,diff,free _ _ hk.1 hk.2.2.1 hk.2.2.2,free _ _ hk.2.1 hk.2.2.1 hk.2.2.2,?_⟩
    rintro v (h|h)
    · exact .inl (hx _ h)
    have := hy _ h
    grind
  · exact pair x nY (by rintro i (h|h);exact .inr (.inr (hx i h));have := hy i h;grind)
  · exact pair y nX (by rintro i (h|h);have := hx i h;grind;exact .inr (.inr (hy i h)))
  exact pair a nX (by rintro i (h|h);have := hx i h;grind;have := hy i h;grind)

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.trio
