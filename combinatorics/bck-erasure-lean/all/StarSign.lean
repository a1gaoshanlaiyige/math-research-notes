import StarHolesTwo
namespace Erasure.Star
open Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

private theorem hit_other (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (cl : ∃ u, N.hit j l u) (ne : a ≠ c) : T.w q (F.endp j b) = true := by
  obtain ⟨u,hu⟩ := cl
  obtain ⟨hr,g⟩ := ticket hu
  have ep : u ≠ p := fun h => diff hl (apart (flip hj) (h ▸ hu))
  exact F.on_conflict hs e f hr g ep ne

/-- Three equal signs opposite a fourth would realize all four
corners of a paid pair *away* from its own paid row. -/
private theorem obstruct (hs : Sparse T s) {j' j'' : Fin k} {p' p'' : Fin t} {b' b'' : Bool}
    (he : N.hit i j p) (hf : N.hit i l q) (hg : N.hit i j' p') (hh : N.hit i j'' p'')
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (g : Spot T p' (F.endp i a) (F.endp j' b'))
    (h : Spot T p'' (F.endp i a) (F.endp j'' b''))
    (el : ∃ u, N.hit j l u) (gl : ∃ u, N.hit j' l u)
    (eg : ∃ u, N.hit j j' u) (hj : j'' ≠ j) (hj' : j'' ≠ j') (ne : a ≠ c) : False := by
  have ee := hit_other hs he hf e f el ne
  have gg := hit_other hs hg hf g f gl ne
  obtain ⟨u,hu⟩ := eg
  have noti (x) (hx : N.hit i x u) : False :=
    (identify hx hu).elim (diff he) (diff hg)
  obtain ⟨_,b₁,b₂,m⟩ := ticket hu
  have read (j : Fin k) (x y : Bool) (w : Fin t) (off : T.w w F.z = false)
      (v : T.w w (F.endp j x) = decide (x=y)) : T.w w (F.endp j y) = true := by
    by_cases h : x=y
    · subst y; simpa using v
    have ye : (!x) = y := by cases x <;> cases y <;> simp_all
    rw [←ye]
    exact (F.line_at j x).other off (by simpa [h] using v)
  have e0 := (e p).mpr rfl
  have g0 := (g p').mpr rfl
  have h0 := (h p'').mpr rfl
  have ej : j ≠ j' := diff hu
  have eg0 : T.w p (F.endp j' b') = false := Bool.eq_false_iff.mpr fun x =>
    ej (apart he (by rw [(g p).mp ⟨e0.1,x⟩]; exact hg))
  have ge0 : T.w p' (F.endp j b) = false := Bool.eq_false_iff.mpr fun x =>
    ej.symm (apart hg (by rw [(e p').mp ⟨g0.1,x⟩]; exact he))
  have ee0 : T.w p'' (F.endp j b) = false := Bool.eq_false_iff.mpr fun x =>
    hj (apart hh (by rw [(e p'').mp ⟨h0.1,x⟩]; exact he))
  have gg0 : T.w p'' (F.endp j' b') = false := Bool.eq_false_iff.mpr fun x =>
    hj' (apart hh (by rw [(g p'').mp ⟨h0.1,x⟩]; exact hg))
  have stop {x : Fin k} {v : Fin t} (hv : N.hit i x v) (z : T.w v F.z = false)
      (one : T.w v (F.endp j b) = decide (b=b₁))
      (two : T.w v (F.endp j' b') = decide (b'=b₂)) : False :=
    noti x (by rw [←(m v).mp ⟨read _ _ _ _ z one,read _ _ _ _ z two⟩]; exact hv)
  by_cases r₁ : b=b₁
  · by_cases r₂ : b'=b₂
    · exact stop hf ((F.line_at j b).blocked ee) (by simpa [r₁] using ee)
        (by simpa [r₂] using gg)
    exact stop he ((F.line_at i a).blocked e0.1) (by simpa [r₁] using e0.2) (by simpa [r₂] using eg0)
  by_cases r₂ : b'=b₂
  · exact stop hg ((F.line_at i a).blocked g0.1) (by simpa [r₁] using ge0) (by simpa [r₂] using g0.2)
  exact stop hh ((F.line_at i a).blocked h0.1) (by simpa [r₁] using ee0) (by simpa [r₂] using gg0)


theorem sig_ex (N : Packing F s) (i j) :
    ∃ a : Bool, N.link i j → ∃ r b, N.hit i j r ∧
      Spot T r (F.endp i a) (F.endp j b) := by
  by_cases e : N.link i j
  · obtain ⟨r,p⟩ := e
    obtain ⟨_,a,b,h⟩ := ticket p
    exact ⟨a,fun _ => ⟨r,b,p,h⟩⟩
  exact ⟨false,fun h => False.elim (e h)⟩

noncomputable def sig (N : Packing F s) (i j : Fin k) : Bool := Classical.choose (N.sig_ex i j)

theorem read_sig (g : N.link i j) : ∃ r b, N.hit i j r ∧
    Spot T r (F.endp i (N.sig i j)) (F.endp j b) :=
  Classical.choose_spec (N.sig_ex i j) g

theorem exact_sig (hs : Sparse T s) (h : N.hit i j r)
    (e : Spot T r (F.endp i a) (F.endp j b)) :
    a = N.sig i j := by
  obtain ⟨u,v,g,f⟩ := read_sig (N:=N) (i:=i) (j:=j) ⟨r,h⟩
  have eq := F.unique hs (ticket h).1 ⟨a,b,e⟩ ⟨_,_,f⟩
  subst u
  by_cases same : a=N.sig i j
  · exact same
  have neg : (!a) = N.sig i j := by cases a <;> cases g : N.sig i j <;> simp_all
  have on := (f r).mpr rfl
  rw [←neg] at on
  exact False.elim (Bool.false_ne_true (((F.line_at i a).rotate.blocked on.1).symm.trans
    ((e r).mpr rfl).1))

theorem stand (hs : Sparse T s) (p₀ : N.hit i j r) :
    Spot T r (F.endp i (N.sig i j)) (F.endp j (N.sig j i)) := by
  obtain ⟨_,a,b,h⟩ := ticket p₀
  rw [←exact_sig hs p₀ h,←exact_sig hs (flip p₀) h.flip]
  exact h

theorem same_sign {L : List (Fin k)} (nd : L.Nodup)
    (hs : Sparse T s) (scope : ∀ j ∈ L, N.link i j)
    (size : L.length = 7 ∨ L.length = 6 ∧ N.onlyOne)
    {H : List (Fin k × Fin k)} (bd : H.length ≤ 2*L.length - 6)
    (missing : ∀ i ∈ L, ∀ j ∈ L, i ≠ j → ¬N.link i j → (i,j)∈H) :
    ∃ a, ∀ j ∈ L, N.sig i j = a := by
  classical
  have majority : ∃ a, (without L (keep L fun j => N.sig i j=a)).length ≤
      (keep L fun j => N.sig i j=a).length := by
    let A := keep L fun j => N.sig i j=true
    let B := keep L fun j => N.sig i j=false
    rcases Nat.le_total A.length B.length with le|le
    · refine ⟨false,Nat.le_trans (size_of_subset (omit_nd B nd) (show without L B ⊆ A from ?_)) le⟩
      intro j hj
      obtain ⟨u,v⟩ := omitted.mp hj
      exact kept.mpr ⟨u,(Bool.not_eq_false _).mp (fun h => v (kept.mpr ⟨u,h⟩))⟩
    refine ⟨true,Nat.le_trans (size_of_subset (omit_nd A nd) (show without L A ⊆ B from ?_)) le⟩
    intro j hj
    obtain ⟨u,v⟩ := omitted.mp hj
    exact kept.mpr ⟨u,Bool.eq_false_iff.mpr (fun h => v (kept.mpr ⟨u,h⟩))⟩
  obtain ⟨a,ord⟩ := majority
  let A := keep L fun j => N.sig i j=a
  let B := without L A
  have na : A.Nodup := List.filter_sublist.nodup nd
  have sub : A ⊆ L := List.filter_sublist.subset
  have eq : A.length+B.length=L.length := omit_len nd na sub
  change B.length ≤ A.length at ord
  refine ⟨a,?_⟩
  intro j hj
  apply Classical.byContradiction
  intro wrong
  have pos := List.length_pos_of_mem (show j∈B from omitted.mpr ⟨hj,fun h => wrong (kept.mp h).2⟩)
  apply no_partition (N:=N) na (omit_nd A nd) (fun _ u h => (omitted.mp h).2 u)
    pos ord (H:=H) (by change H.length ≤ 2*(A.length+B.length) - 6;rw [eq];exact bd) (by
      intro i j hi hj ne no
      exact missing _ (hi.elim (fun h => sub h) (fun h => (omitted.mp h).1)) _
        (hj.elim (fun h => sub h) (fun h => (omitted.mp h).1)) ne no)
    (by rw [eq];exact size)
  intro x hx y hy v hv h g pair
  have ne₀ : y≠v := diff (Classical.choose_spec pair)
  have more : ∃ z ∈ A, z ≠ y ∧ z ≠ v := by
    apply Classical.byContradiction
    intro no
    have incl : A ⊆ [y,v] := by
      intro z hz
      by_cases a : z=y
      · simp [a]
      have b := Classical.byContradiction (p:=z=v) (fun e => no ⟨z,hz,a,e⟩)
      simp [b]
    have := size_of_subset na incl
    simp only [List.length_cons,List.length_nil] at this
    omega
  obtain ⟨z,hz,zy,zv⟩ := more
  obtain ⟨p,hp⟩ := scope y (sub hy)
  obtain ⟨q,hq⟩ := scope x (omitted.mp hx).1
  obtain ⟨r,hr⟩ := scope v (sub hv)
  obtain ⟨w,hw⟩ := scope z (sub hz)
  have u := stand hs hp
  have r₀ := stand hs hr
  have w₀ := stand hs hw
  rw [(kept.mp hy).2] at u
  rw [(kept.mp hv).2] at r₀
  rw [(kept.mp hz).2] at w₀
  exact obstruct hs hp hq hr hw u (stand hs hq) r₀ w₀
    (symmetry h) (symmetry g) pair zy zv
    (fun e => (omitted.mp hx).2 (kept.mpr ⟨(omitted.mp hx).1,e.symm⟩))

end Packing
end Erasure.Star
#print axioms Erasure.Star.Packing.same_sign
