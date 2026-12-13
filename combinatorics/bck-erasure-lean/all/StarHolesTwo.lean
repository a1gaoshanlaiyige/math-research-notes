import StarHoles
namespace Erasure.Star
open Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}


def link (N : Packing F s) (i j : Fin k) := ∃ r, N.hit i j r

theorem symmetry (h : N.link i j) : N.link j i := h.imp fun _ => flip

theorem identify (w : N.hit i j r) {x y} (v : N.hit x y r) : i=x ∨ i=y := by
  rcases w.2 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> rcases v.2 with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> simp

def onlyOne (N : Packing F s) :=
  ∀ x i j, x ≠ i → x ≠ j → i ≠ j → N.link x i ∨ N.link x j

theorem star_or_sparse (N : Packing F s) (hs : Sparse T s) (k8 : k=8)
    (near : Anchor.bin k ≤ N.rows.length+4) :
    (∃ i, ∀ j, i≠j → N.link i j) ∨ N.onlyOne := by
  classical
  obtain ⟨L,bd,mem⟩ := N.holes hs near
  apply Classical.or_iff_not_imp_left.mpr
  intro no
  have absent (i) : ∃ j, i ≠ j ∧ ¬N.link i j :=
    Classical.byContradiction fun h =>
      no ⟨i,fun j ne => Classical.byContradiction fun e => h ⟨j,ne,e⟩⟩
  intro x i j a b c
  apply Classical.byContradiction
  intro both
  have ne := not_or.mp both
  have size : (List.finRange k).length ≤ (L.erase (x,i)).length := by
    apply disjoint_charge _ _ (fun j p => j=p.1) (P1.Ordered.indices k)
    · intro y _
      by_cases eq : y=x
      · subst y
        have g : (x,j) ≠ (x,i) := fun h => c (Prod.mk.inj h).2.symm
        exact ⟨(x,j),(List.mem_erase_of_ne g).mpr (mem _ _ b ne.2),rfl⟩
      obtain ⟨l,nl,h⟩ := absent y
      have g : (y,l) ≠ (x,i) := fun h => eq (Prod.mk.inj h).1
      exact ⟨(y,l),(List.mem_erase_of_ne g).mpr (mem _ _ nl h),rfl⟩
    exact fun _ _ _ _ _ x y => x.trans y.symm
  rw [List.length_finRange,List.length_erase_of_mem (mem _ _ a ne.1)] at size
  omega

theorem no_partition {A B : List (Fin k)} (na : A.Nodup) (nb : B.Nodup)
    (dis : ∀ i ∈ A, i ∉ B) (pos : 0 < B.length) (ord : B.length ≤ A.length)
    {H : List (Fin k × Fin k)} (bd : H.length ≤ 2*(A.length+B.length) - 6)
    (all : ∀ i j, i∈A ∨ i∈B → j∈A ∨ j∈B → i ≠ j → ¬N.link i j → (i,j)∈H)
    (sz : A.length+B.length=7 ∨ A.length+B.length=6 ∧ N.onlyOne)
    (obstruct : ∀ x ∈ B, ∀ i ∈ A, ∀ j ∈ A,
      N.link x i → N.link x j → ¬N.link i j) : False := by
  classical
  let good (x : Fin k) := keep A (N.link x)
  obtain ⟨x,hx,top⟩ := maximum_of B (fun y => (good y).length) pos
  let C := good x
  have nc : C.Nodup := List.filter_sublist.nodup na
  have ca : C ⊆ A := List.filter_sublist.subset
  let H₁ := keep H fun e => e.1 ∈ B
  let H' := H.filter fun e => !(@decide (e.1 ∈ B) (Classical.propDecidable _))
  let H₂ := keep H' fun e => e.2 ∈ B
  let H₃ := H'.filter fun e => !(@decide (e.2 ∈ B) (Classical.propDecidable _))
  have h₁ : H₁.length+H'.length=H.length := filter_split _ _
  have h₂ : H₂.length+H₃.length=H'.length := filter_split _ _
  have own : ∀ i ∈ C, ∀ j ∈ C, ¬N.link i j := fun i hi j hj =>
    obstruct _ hx _ (ca hi) _ (ca hj) (kept.mp hi).2 (kept.mp hj).2
  have inside : C.length*(C.length-1) ≤ H₃.length := by
    apply diagonal nc
    intro i hi j hj ne
    have h := all _ _ (.inl (ca hi)) (.inl (ca hj)) ne (own _ hi _ hj)
    exact List.mem_filter.mpr ⟨List.mem_filter.mpr ⟨h,by simp [dis _ (ca hi)]⟩,by simp [dis _ (ca hj)]⟩
  have left : B.length*(A.length-C.length) ≤ H₁.length := by
    apply charge_rows nb H₁ Prod.fst
    intro j hj
    have eq := omit_len na (show (good j).Nodup from List.filter_sublist.nodup na)
      (show good j ⊆ A from List.filter_sublist.subset)
    have max : (good j).length ≤ C.length := top j hj
    apply Nat.le_trans (show A.length-C.length ≤ (without A (good j)).length by omega)
    apply disjoint_charge _ _ (fun i p => i=p.2) (omit_nd _ na)
    · intro i hi
      obtain ⟨ha,no⟩ := omitted.mp hi
      have ne : j≠i := fun e => dis _ ha (e ▸ hj)
      have h := all j i (.inr hj) (.inl ha) ne (fun h => no (kept.mpr ⟨ha,h⟩))
      exact ⟨(j,i),kept.mpr ⟨kept.mpr ⟨h,hj⟩,rfl⟩,rfl⟩
    exact fun _ _ _ _ _ x y => x.trans y.symm
  have right : B.length*(A.length-C.length) ≤ H₂.length := by
    apply charge_rows nb H₂ Prod.snd
    intro j hj
    have eq := omit_len na (show (good j).Nodup from List.filter_sublist.nodup na)
      (show good j ⊆ A from List.filter_sublist.subset)
    have max : (good j).length ≤ C.length := top j hj
    apply Nat.le_trans (show A.length-C.length ≤ (without A (good j)).length by omega)
    apply disjoint_charge _ _ (fun i p => i=p.1) (omit_nd _ na)
    · intro i hi
      obtain ⟨ha,no⟩ := omitted.mp hi
      have ne : i≠j := fun e => dis _ ha (e.symm ▸ hj)
      have h := all i j (.inl ha) (.inr hj) ne (fun h => no (kept.mpr ⟨ha,symmetry h⟩))
      exact ⟨(i,j),kept.mpr ⟨kept.mpr ⟨List.mem_filter.mpr ⟨h,by simp [dis _ ha]⟩,hj⟩,rfl⟩,rfl⟩
    exact fun _ _ _ _ _ x y => x.trans y.symm
  have small : A.length+B.length=6 → C.length≤2 := by
    intro eq
    have tw := (sz.resolve_left (by omega)).2
    cases he : C with
    | nil => simp
    | cons i l =>
      cases l with
      | nil => simp
      | cons j l =>
        cases l with
        | nil => simp
        | cons v l =>
          rw [he] at nc own
          have g := tw i j v (by simp at nc;grind) (by simp at nc;grind) (by simp at nc;grind)
          exact False.elim (g.elim (own i (by simp) j (by simp)) (own i (by simp) v (by simp)))
  have sub := size_of_subset nc ca
  have high : C.length ≤ 3 := by
    apply Nat.le_of_not_gt
    intro h
    have m := Nat.mul_le_mul (show 4≤C.length by omega) (show 3≤C.length-1 by omega)
    omega
  have x : C.length =0 ∨ C.length=1 ∨ C.length=2 ∨ C.length=3 := by omega
  have y : B.length=1 ∨ B.length=2 ∨ B.length=3 := by omega
  rcases x with e|e|e|e <;> rcases y with w|w|w <;>
    rw [e] at inside left right <;> rw [w] at left right <;> omega
end Packing
end Erasure.Star
