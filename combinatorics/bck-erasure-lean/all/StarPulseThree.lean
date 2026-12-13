import StarPulseTwo

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}

variable {i j : Fin t}
def TagAt (T : Table n t m) (s : List (Fin t)) (i : Fin t) (x p : Fin n) :=
  ∀ j ∈ s, T.w j x=true ↔ T.w j p=T.w i p

theorem bool_fork : ∀ a b c : Bool, a ≠ c → b ≠ c → b = a := by decide

private theorem follow_rows
    (h : ∀ f, Space T s f → f p=0 → f x=0)
    (hi : i ∈ s) (hj : j ∈ s) (e : T.w i p = T.w j p) :
    T.w i x = T.w j x := by
  have z := h _ (Space.diff hi hj T) (by unfold axpy row;rw [e];grind)
  unfold axpy row bit at z
  cases a : T.w i x <;> cases b : T.w j x <;>
    simp only [a,b] at z ⊢ <;> grind

theorem Cube.names (R : Cube T s U D) (hx : x ∈ U) (hi : i ∈ s) (on : T.w i x=true)
    (hj : j ∈ s) (off : T.w j x=false) :
    ∃ p ∈ D, TagAt T s i x p ∧ ∀ f, Space T s f → f p=0 → f x=0 := by
  obtain ⟨p,hp,rule⟩ := R.select hx ⟨_,Space.diff hi hj T,by
    unfold axpy row bit
    rw [on,off]
    grind⟩
  refine ⟨p,hp,?_,rule⟩
  intro r hr
  constructor
  · intro h
    have neq (u) (hu : u ∈ s) (v : T.w u x=true) : T.w u p ≠ T.w j p := by
      intro e
      have := follow_rows rule hu hj e
      grind
    have n1 := neq _ hi on
    have n2 := neq _ hr h
    exact bool_fork _ _ _ n1 n2
  exact fun e => (follow_rows rule hr hi e).trans on

private theorem separate (e : Triple T x a b)
    (_hi : i ∈ s) (_xi : T.w i x=true) (hj : j ∈ s) (aj : T.w j a=true)
    {l : Fin t} (hl : l ∈ s) (bl : T.w l b=true)
    (v : TagAt T s i x p) (u : TagAt T s j a q) : p ≠ q := by
  intro eq
  subst q
  have h1 := (not_congr (v j hj)).mp (Bool.eq_false_iff.mp (e.blocked aj))
  have h2 := (not_congr (v l hl)).mp (Bool.eq_false_iff.mp (e.flip.blocked bl))
  have h3 := (not_congr (u l hl)).mp (Bool.eq_false_iff.mp (e.rotate.blocked bl))
  exact h3 (bool_fork _ _ _ h1 h2)

theorem Cube.silent (R : Cube T s U D) (e : Triple T x a b)
    (hx : x ∈ U) (ha : a ∈ U) (hb : b ∈ U) :
    ∃ z, ∀ i ∈ s, T.w i z=false := by
  apply Classical.byContradiction
  intro no
  have some (z) : ∃ i ∈ s, T.w i z=true := Classical.byContradiction fun low =>
    no ⟨z,fun i hi => Bool.eq_false_iff.mpr (fun h => low ⟨i,hi,h⟩)⟩
  obtain ⟨i,hi,xi⟩ := some x
  obtain ⟨j,hj,aj⟩ := some a
  obtain ⟨l,hl,bl⟩ := some b
  obtain ⟨p,hp,P,F⟩ := R.names hx hi xi hj (e.blocked aj)
  obtain ⟨q,hq,Q,H⟩ := R.names ha hj aj hl (e.rotate.blocked bl)
  obtain ⟨r,hr,A,K⟩ := R.names hb hl bl hi (e.rotate.rotate.blocked xi)
  have nq := separate e hi xi hj aj hl bl P Q
  have nr := separate e.flip hi xi hl bl hj aj P A
  obtain ⟨f,hf,g,y,w0,w⟩ := R.locate hx (B:=[]) (by simp)
    ⟨_,Space.diff hi hj T,by simp [Forest.Zero],by
      unfold axpy row bit
      rw [xi,e.blocked aj]
      grind⟩ D (List.Subset.refl _) (by simp)
  have same : f=p := by
    apply Classical.byContradiction
    intro ne
    exact w0 (F _ y (w _ hp (Ne.symm ne)))
  subst f
  have hh := H _ y (w _ hq (Ne.symm nq))
  have kk := K _ y (w _ hr (Ne.symm nr))
  have neg := w0
  have := y.sum e
  grind

theorem Cube.literal (R : Cube T s U D) (hs : Sparse T s) (hi : i ∈ s)
    (e : Spot T i x y) (hx : x ∈ U) : ∃ p ∈ D, TagAt T s i x p := by
  have on := (e i).mpr rfl
  have h : ∃ j ∈ s, T.w j x=false := by
    apply Classical.byContradiction
    intro no
    have z := hs.bit y [i] (by simp) (by
      intro j hj h
      apply Bool.eq_false_iff.mpr
      intro b
      have a : T.w j x=true := by
        cases eq : T.w j x
        · exact False.elim (no ⟨j,hj,eq⟩)
        rfl
      exact h (List.mem_singleton.mpr ((e _).mp ⟨a,b⟩))) i hi
    grind
  obtain ⟨j,hj,h⟩ := h
  obtain ⟨p,hp,f,_⟩ := R.names hx hi on.1 hj h
  exact ⟨p,hp,f⟩
end Erasure.Star
#print axioms Erasure.Star.Cube.literal
