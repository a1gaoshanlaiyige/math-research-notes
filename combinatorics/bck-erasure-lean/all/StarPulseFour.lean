import StarPulseThree

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


variable {x y a b p q : Fin n}

variable {i j : Fin t}

def TagPair (T : Table n t m) (s : List (Fin t)) (i : Fin t) (p q : Fin n) : Prop :=
  ∃ x y, Spot T i x y ∧ TagAt T s i x p ∧ TagAt T s i y q

theorem TagPair.swap (h : TagPair T s i p q) : TagPair T s i q p :=
  let ⟨x,y,e,a,b⟩ := h
  ⟨y,x,e.flip,b,a⟩

theorem TagPair.ne (h : TagPair T s i p q) (hs : Sparse T s) (hi : i ∈ s) :
    p ≠ q := by
  intro eq
  subst q
  obtain ⟨x,y,e,a,b⟩ := h
  have bad := hs.bit x [i] (by simp) (by
    intro j hj off
    apply Bool.eq_false_iff.mpr
    intro xj
    exact off (List.mem_singleton.mpr ((e _).mp ⟨xj,(b _ hj).mpr ((a _ hj).mp xj)⟩))) _ hi
  rw [((e _).mpr rfl).1] at bad
  contradiction

private theorem diff_name (h : TagPair T s i p q) (h' : TagPair T s j p q)
    (hs : Sparse T s) (hi : i ∈ s) (_hj : j ∈ s) (ne : i ≠ j) : T.w i p ≠ T.w j p := by
  intro eq
  obtain ⟨x,y,e,a,b⟩ := h
  obtain ⟨u,v,l,c,d⟩ := h'
  have qi : T.w i q ≠ T.w j q :=
    fun w => ne ((l i).mp ⟨(c i hi).mpr eq,(d i hi).mpr w⟩)
  have bad := hs.bit x [i,j] (by simp) (by
    intro r hr off
    apply Bool.eq_false_iff.mpr
    intro on
    by_cases o : T.w r q=T.w i q
    · exact off (List.mem_cons.mpr (.inl ((e r).mp ⟨on,(b r hr).mpr o⟩)))
    have op := ((a r hr).mp on).trans eq
    have oq := bool_fork _ _ _ (Ne.symm qi) o
    exact off (List.mem_cons.mpr (.inr (List.mem_singleton.mpr
      ((l r).mp ⟨(c _ hr).mpr op,(d _ hr).mpr oq⟩))))) _ hi
  rw [((e _).mpr rfl).1] at bad
  contradiction

private theorem corner : ∀ a b p q x y : Bool, x ≠ a → y ≠ b →
    ¬(p=a ∧ q=b) → ¬(p=x ∧ q=y) → ∀ r s : Bool,
    (r=true ↔ p=a) → (s=true ↔ q=b) → one false r s := by unfold one;decide

theorem TagPair.only (h : TagPair T s i p q) (h' : TagPair T s j p q)
    (hs : Sparse T s) (hi : i ∈ s) (hj : j ∈ s)
    (zero : ∀ i ∈ s, T.w i z=false) : i=j := by
  apply Classical.byContradiction
  intro ne
  have np := diff_name h' h hs hj hi (Ne.symm ne)
  have nq := diff_name h'.swap h.swap hs hj hi (Ne.symm ne)
  obtain ⟨x,y,e,a,b⟩ := h
  obtain ⟨u,v,l,c,d⟩ := h'
  have bad := hs.line z x y [i,j] (by simp) (by
    intro r hr off
    rw [zero _ hr]
    exact corner _ _ _ _ _ _ np nq
      (fun g => off (List.mem_cons.mpr (.inl ((e r).mp ⟨(a _ hr).mpr g.1,(b _ hr).mpr g.2⟩))))
      (fun g => off (List.mem_cons.mpr (.inr (List.mem_singleton.mpr
        ((l r).mp ⟨(c _ hr).mpr g.1,(d _ hr).mpr g.2⟩)))))
      _ _ (a _ hr) (b _ hr)) _ hi
  have on := (e i).mpr rfl
  simp [one,on.1,on.2,zero i hi] at bad

/-- Every sparse residual set saves at least one monomial. -/
theorem Sparse.strict_chart (hs : Sparse T s) (u : Reps T U) (nd : s.Nodup)
    (chart : ChartOn T s U D) : s.length ≤ Anchor.bin (D.length+1) := by
  apply Nat.le_of_not_lt
  intro high
  have R : Cube T s U D := ⟨u,nd,chart,high⟩
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (show 0<s.length by omega)
  obtain ⟨e⟩ := hs.grid u hi
  obtain ⟨z,hz⟩ := R.silent e.top e.memX e.memA e.memR
  have pay := PairCharge.count s nd D (TagPair T s) (fun _ _ _ h => h.swap)
    (by
      intro i hi
      obtain ⟨g⟩ := hs.grid u hi
      obtain ⟨p,hp,a⟩ := R.literal hs hi g.spot g.memR
      obtain ⟨q,hq,b⟩ := R.literal hs hi g.spot.flip g.memU
      have h : TagPair T s i p q := ⟨_,_,g.spot,a,b⟩
      exact ⟨p,hp,q,hq,h.ne hs hi,h⟩)
    (fun _ hi _ hj _ _ h h' => h.only h' hs hi hj hz)
  exact Nat.not_le.mpr high (Nat.le_trans pay (Anchor.bin_mono (Nat.le_succ _)))
end Erasure.Star
#print axioms Erasure.Star.Sparse.strict_chart
