import StarForcedStep

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

theorem lit (h : ¬Silent T x) : ∃ i, T.w i x = true := by
  apply Classical.byContradiction
  intro no
  apply h
  intro i
  cases f : T.w i x
  · rfl
  exact False.elim (no ⟨_,f⟩)

theorem Triple.distinct (l : Triple T x a b) (live : ¬Silent T x) : x ≠ a := by
  obtain ⟨i,hi⟩ := lit live
  rintro rfl
  exact Bool.noConfusion (hi.symm.trans (l.blocked hi))

theorem free_witness {i j : Fin t} (same : ∀ y ∈ V, T.w i y = T.w j y)
    (dif : T.w i x ≠ T.w j x) : OpenAt T (List.finRange t) V x := by
  refine ⟨_,Space.diff (List.mem_finRange i) (List.mem_finRange j) T,?_,?_⟩
  · intro y hy
    simp only [axpy,row,same y hy]; grind
  cases f : T.w i x <;> cases g : T.w j x <;> simp [axpy,row,bit,f,g] at * <;> grind

theorem Triple.widen (l : Triple T x a b) (aa : ¬ Silent T a) (bb : ¬ Silent T b) :
    OpenAt T (List.finRange t) [x] a := by
  obtain ⟨i,hi⟩ := lit aa
  obtain ⟨j,hj⟩ := lit bb
  refine free_witness (i:=i) (j:=j) ?_ ?_
  · intro y hy
    have e := List.mem_singleton.mp hy
    rw [e,l.blocked hi,l.flip.blocked hj]
  rw [hi,l.rotate.blocked hj]
  decide

theorem Triple.far (l : Triple T x a b) (r : Triple T a w c)
    (sep : Separated T G) (hx : x ∈ G) (hw : w ∈ G) (hb : b ∈ G)
    (nw : w ≠ x) (nb : w ≠ b) (ww : ¬ Silent T w) (cc : ¬ Silent T c) :
    OpenAt T (List.finRange t) [x,a] w := by
  apply Classical.byContradiction
  intro no
  have det {i j : Fin t} (hq : T.w i x = T.w j x) (hp : T.w i a = T.w j a) :
      T.w i w = T.w j w := by
    apply Classical.byContradiction
    intro neq
    apply no
    apply free_witness _ neq
    intro y hy
    simp at hy
    rcases hy with rfl | rfl
    · exact hq
    exact hp
  obtain ⟨i,hi⟩ := lit ww
  obtain ⟨j,hj⟩ := lit cc
  have ia := r.blocked hi
  have ja := r.flip.blocked hj
  have jw := r.rotate.blocked hj
  have diff : T.w i x ≠ T.w j x := by
    intro e
    have bad := det e (ia.trans ja.symm)
    simp [hi,jw] at bad
  cases ix : T.w i x <;> cases jx : T.w j x <;> simp [ix,jx] at diff
  · apply nb
    apply sep _ hw _ hb
    intro p
    cases pa : T.w p a
    · cases px : T.w p x
      · exact (det (px.trans ix.symm) (pa.trans ia.symm)).trans (hi.trans (l.other px pa).symm)
      exact (det (px.trans jx.symm) (pa.trans ja.symm)).trans (jw.trans (l.rotate.rotate.blocked px).symm)
    exact (r.rotate.flip.blocked pa).trans (l.rotate.rotate.flip.blocked pa).symm
  apply nw
  apply sep _ hw _ hx
  intro p
  cases pa : T.w p a
  · cases px : T.w p x
    · exact (det (px.trans jx.symm) (pa.trans ja.symm)).trans jw
    exact (det (px.trans ix.symm) (pa.trans ia.symm)).trans hi
  exact (r.rotate.flip.blocked pa).trans (l.blocked pa).symm

end Erasure.Star
