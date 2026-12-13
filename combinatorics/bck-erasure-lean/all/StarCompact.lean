import StarDense

/-!
# Sparse affine failures and coherent private products

No rank assumption occurs in this step. The retained rows only need
two elementary consequences of affine sparsity: a bit and a violation
of an exact-one equation cannot be supported on one or two rows.
A "spot" is a product that is one on exactly the specified witness.
-/

namespace Erasure.Star
open Latin

variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {i j r : Fin t} {x y z a b : Fin n}

structure Compact (F : Fan T k) (s : List (Fin t)) where
  hit : Fin k → Fin k → Fin t → Prop
  flip : ∀ {i j r}, hit i j r → hit j i r
  diff : ∀ {i j r}, hit i j r → i ≠ j
  apart : ∀ {i j l r}, hit i j r → hit i l r → j = l
  edge : ∀ {i j r}, hit i j r → r ∈ s ∧ F.Edge i j r
  identify : ∀ {i j x y r}, hit i j r → hit x y r → i=x ∨ i=y
  wide : 6 ≤ k
  fallback : ∀ i, 7 ≤ k ∨ (∃ L : List (Fin k), L.Nodup ∧ 5 ≤ L.length ∧ ∀ j ∈ L, ∃ r, hit i j r)
  near : ∀ S : List (Fin k), S.length ≤ 4 →
    ∃ L : List (Fin k), L.Nodup ∧ 5 ≤ S.length+L.length ∧
      ∀ j ∈ L, j ∉ S ∧ ∀ i ∈ S, ∃ r, hit i j r


  rich : ∀ i : Fin k, (∃ L : List (Fin k), L.Nodup ∧ 5 ≤ L.length ∧ ∀ j ∈ L, ∃ r, hit i j r) ∨
    ∀ {j l}, j ≠ i → l ≠ i → j ≠ l → ∃ r, hit j l r

namespace Compact
variable {F : Fan T k} (N : Compact F s)


def Hub (i : Fin k) := ∃ L : List (Fin k), L.Nodup ∧ 5 ≤ L.length ∧ ∀ j ∈ L, ∃ r, N.hit i j r
def CompleteAway (i : Fin k) := ∀ {j l}, j ≠ i → l ≠ i → j ≠ l → ∃ r, N.hit j l r

theorem plenty (i j : Fin k) (g : N.CompleteAway i) (ne : j ≠ i) : N.Hub j := by
  classical
  by_cases cap : ¬7 ≤ k
  · exact (N.fallback j).resolve_left cap
  let L := (List.finRange k).filter fun x => decide (x ≠ i ∧ x ≠ j)
  refine ⟨L,List.filter_sublist.nodup (P1.Ordered.indices k),?_,?_⟩
  · have sub : List.finRange k ⊆ i::j::L := by
      intro x hx
      by_cases a : x=i
      · simp [a]
      by_cases b : x=j
      · simp [b]
      exact List.mem_cons_of_mem _ (List.mem_cons_of_mem _ (List.mem_filter.mpr ⟨hx,by simp [a,b]⟩))
    have h := size_of_subset (P1.Ordered.indices k) sub
    have := N.wide
    simp only [List.length_finRange,List.length_cons] at h
    omega
  intro x hx
  obtain ⟨u,v⟩ := of_decide_eq_true (List.mem_filter.mp hx).2
  exact g ne u v.symm

theorem pivot (S : List (Fin k)) (bd : S.length ≤ 4) :
    ∃ j, j ∉ S ∧ ∀ i ∈ S, ∃ r, N.hit i j r := by
  obtain ⟨L,_,lb,adj⟩ := N.near S bd
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos (show 0 < L.length by omega)
  exact ⟨_,adj _ hj⟩

variable {N : Compact F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

private theorem hit_other (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (cl : ∃ u, N.hit j l u) (ne : a ≠ c) : T.w q (F.endp j b) = true := by
  obtain ⟨u,hu⟩ := cl
  obtain ⟨hr,g⟩ := N.edge hu
  have ep : u ≠ p := fun h => N.diff hl (N.apart (N.flip hj) (h ▸ hu))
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
    (N.identify hx hu).elim (N.diff he) (N.diff hg)
  obtain ⟨_,b₁,b₂,m⟩ := N.edge hu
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
  have ej : j ≠ j' := N.diff hu
  have eg0 : T.w p (F.endp j' b') = false := Bool.eq_false_iff.mpr fun x =>
    ej (N.apart he (by rw [(g p).mp ⟨e0.1,x⟩]; exact hg))
  have ge0 : T.w p' (F.endp j b) = false := Bool.eq_false_iff.mpr fun x =>
    ej.symm (N.apart hg (by rw [(e p').mp ⟨g0.1,x⟩]; exact he))
  have ee0 : T.w p'' (F.endp j b) = false := Bool.eq_false_iff.mpr fun x =>
    hj (N.apart hh (by rw [(e p'').mp ⟨h0.1,x⟩]; exact he))
  have gg0 : T.w p'' (F.endp j' b') = false := Bool.eq_false_iff.mpr fun x =>
    hj' (N.apart hh (by rw [(g p'').mp ⟨h0.1,x⟩]; exact hg))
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

private theorem two_signs : ∀ a c x y z : Bool, a ≠ c →
    (x=a ∧ y=a) ∨ (x=a ∧ z=a) ∨ (y=a ∧ z=a) ∨
    (x=c ∧ y=c) ∨ (x=c ∧ z=c) ∨ (y=c ∧ z=c) := by decide

theorem to_pivot (big : N.Hub i) (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (cl : ∃ u, N.hit j l u) : a = c := by
  apply Classical.byContradiction
  intro ne
  obtain ⟨x,xn,xc⟩ := N.pivot [i,j,l] (by simp)
  obtain ⟨y,yn,yc⟩ := N.pivot [i,j,l,x] (by simp)

  obtain ⟨L,nd,len,all⟩ := big
  obtain ⟨z,hz,zn⟩ : ∃ z ∈ L, z ∉ [j,l,x,y] := by
    apply Classical.byContradiction
    intro no
    have sub : L ⊆ [j,l,x,y] := fun z h => Classical.byContradiction fun g => no ⟨z,h,g⟩
    have := size_of_subset nd sub
    simp only [List.length_cons,List.length_nil] at this
    omega
  simp only [List.mem_cons,not_or] at xn yn zn
  obtain ⟨rx,hx⟩ := xc _ List.mem_cons_self
  obtain ⟨ry,hy⟩ := yc _ List.mem_cons_self
  obtain ⟨rz,hz⟩ := all z hz
  obtain ⟨_,u,u',sx⟩ := N.edge hx
  obtain ⟨_,v,v',sy⟩ := N.edge hy
  obtain ⟨_,w,w',sz⟩ := N.edge hz
  have inv {x y} (h : ∃ r, N.hit x y r) : ∃ r, N.hit y x r := h.imp fun _ => N.flip
  have xl := xc l (by simp)
  have xj := xc j (by simp)
  have yl := yc l (by simp)
  have yj := yc j (by simp)
  rcases two_signs a c u v w ne with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩
  · exact obstruct hs hj hl hx hy e f sx sy cl (inv xl) xj (by grind) (by grind) ne
  · exact obstruct hs hj hl hx hz e f sx sz cl (inv xl) xj (by grind) (by grind) ne
  · exact obstruct hs hj hl hy hz e f sy sz cl (inv yl) yj (by grind) (by grind) ne
  · exact obstruct hs hl hj hx hy f e sx sy (inv cl) (inv xj) xl (by grind) (by grind) (Ne.symm ne)
  · exact obstruct hs hl hj hx hz f e sx sz (inv cl) (inv xj) xl (by grind) (by grind) (Ne.symm ne)
  · exact obstruct hs hl hj hy hz f e sy sz (inv cl) (inv yj) yl (by grind) (by grind) (Ne.symm ne)

theorem hub_sign (big : N.Hub i) (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d)) : a = c := by
  obtain ⟨v,_,links⟩ := N.pivot [i,j,l] (by simp)
  obtain ⟨r,hr⟩ := links i (by simp)
  obtain ⟨_,u,w,g⟩ := N.edge hr
  exact (to_pivot big hs hj hr e g (links j (by simp))).trans (to_pivot big hs hl hr f g (links l (by simp))).symm


private theorem wedge_conflict {x : Fin k} {w : Fin t} {g : Bool}
    (hs : Sparse T s) (miss : N.CompleteAway i)
    (hj : N.hit i j p) (hl : N.hit i l q) (hx : N.hit i x w)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (u : Spot T w (F.endp i a) (F.endp x g))
    (xj : x ≠ j) (xl : x ≠ l) (ne : a ≠ c) : False := by
  have J := (N.diff hj).symm
  have L := (N.diff hl).symm
  have X := (N.diff hx).symm
  have jl : j ≠ l := by
    intro same
    subst l
    have h := F.unique hs (N.edge hj).1 ⟨_,_,e⟩ ⟨_,_,f⟩
    subst q
    have o := (f p).mpr rfl
    have b : (!a)=c := by cases a <;> cases c <;> simp_all
    rw [←b] at o
    exact Bool.false_ne_true (((F.line_at i a).rotate.blocked o.1).symm.trans ((e p).mpr rfl).1)
  have ej := hit_other hs hj hl e f (miss J L jl) ne
  have ux := hit_other hs hx hl u f (miss X L xl) ne
  obtain ⟨r,hr⟩ := miss J X xj.symm
  obtain ⟨_,b₁,g₁,jx⟩ := N.edge hr
  have s₁ := hub_sign (N.plenty i j miss J) hs (N.flip hj) hr e.flip jx
  have s₂ := hub_sign (N.plenty i x miss X) hs (N.flip hx) (N.flip hr) u.flip jx.flip
  subst b₁ g₁
  have eq := (jx q).mp ⟨ej,ux⟩
  subst r
  exact (N.identify hl hr).elim (N.diff hj) (N.diff hx)

theorem consistent (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d)) : a = c := by
  rcases N.rich i with big|miss
  · exact hub_sign big hs hj hl e f
  apply Classical.byContradiction
  intro ne
  obtain ⟨x,xn,xc⟩ := N.pivot [i,j,l] (by simp)
  obtain ⟨w,hw⟩ := xc i (by simp)
  obtain ⟨_,v,g,u⟩ := N.edge hw
  have xj : x ≠ j := fun h => xn (by simp [h])
  have xl : x ≠ l := fun h => xn (by simp [h])
  rcases (show v=a ∨ v=c by cases v <;> cases a <;> cases c <;> simp_all) with h|h
  · subst v
    exact wedge_conflict hs miss hj hl hw e f u xj xl ne
  subst v
  exact wedge_conflict hs miss hl hj hw f e u xl xj (Ne.symm ne)

variable (N : Compact F s)

theorem labelled (i : Fin k) : ∃ a j r b,
    N.hit i j r ∧ Spot T r (F.endp i a) (F.endp j b) := by
  obtain ⟨j,_,links⟩ := N.pivot [i] (by simp)
  obtain ⟨r,hr⟩ := links i (by simp)
  obtain ⟨_,a,b,h⟩ := N.edge hr
  exact ⟨a,j,r,b,hr,h⟩

noncomputable def sign (i : Fin k) : Bool := Classical.choose (N.labelled i)

theorem agrees (hs : Sparse T s) (hj : N.hit i j p)
    (e : Spot T p (F.endp i a) (F.endp j b)) : a = N.sign i := by
  obtain ⟨_,_,_,h,f⟩ := Classical.choose_spec (N.labelled i)
  exact consistent hs hj h e f

noncomputable def oriented (i : Fin k) := F.endp i (N.sign i)

theorem oriented_spot (hs : Sparse T s) (e : N.hit i j r) :
    Spot T r (N.oriented i) (N.oriented j) := by
  obtain ⟨_,a,b,g⟩ := N.edge e
  have h := N.agrees hs e g
  have h' := N.agrees hs (N.flip e) g.flip
  subst a b
  exact g

noncomputable def flags (r : Fin t) : Bits k := fun i => T.w r (N.oriented i)

open P1.Spread

/-- A fresh partner for a singleton (or the origin) need only be
adjacent to the at most four specified arms and the chosen index.
All rows used here are certified against isolated failures of lines. -/
theorem local_reveal (hs : Sparse T s) (b : Bits k) (base : b = origin ∨ ∃ i, b = single i)
    (arms : List (Fin k)) (ha : arms.length ≤ 4)
    (ban : List (Fin t)) (hb : ban.length+arms.length ≤ 4) :
    ∃ r ∈ s, r ∉ ban ∧ T.w r F.z = false ∧ ∀ x ∈ arms, N.flags r x = b x := by
  by_cases active : ∃ i ∈ arms, b = single i
  · obtain ⟨i,ih,rfl⟩ := active
    obtain ⟨L,nd,lo,good⟩ := N.near arms (by omega)
    apply Classical.byContradiction
    intro bad
    have lift : ∀ j ∈ L, ∃ r ∈ ban, N.hit i j r := by
      intro j hj
      obtain ⟨_,links⟩ := good _ hj
      obtain ⟨r,hr⟩ := links i ih
      have on := (N.oriented_spot hs hr r).mpr rfl
      refine ⟨r,?_,hr⟩
      apply Classical.byContradiction
      intro notin
      refine bad ⟨_,(N.edge hr).1,notin,(F.line_at i _).blocked on.1,?_⟩
      intro x hx
      by_cases eq : x = i
      · subst x; simpa [flags,single] using on.1
      have off : T.w r (N.oriented x) = false := by
        apply Bool.not_eq_true _ |>.mp
        intro g
        obtain ⟨u,hu⟩ := links x hx
        have e := (N.oriented_spot hs hu r).mp ⟨g,on.2⟩
        subst u
        exact eq (N.apart (N.flip hu) (N.flip hr))
      simp [flags,single,eq,off]
    have := disjoint_charge L ban (N.hit i) nd lift (fun _ _ _ _ _ => N.apart)
    omega
  have vanish (x) (hx : x ∈ arms) : b x = false := by
    rcases base with rfl|⟨i,rfl⟩
    · rfl
    have ne : x≠i := by rintro rfl;exact active ⟨x,hx,rfl⟩
    simp [single,ne]

  obtain ⟨i,io,cl⟩ := N.pivot arms ha
  obtain ⟨j,jo,hub,links⟩ : ∃ j, j ∉ arms ∧ N.Hub j ∧ ∀ x ∈ arms, ∃ r, N.hit x j r := by
    rcases N.rich i with g|g
    · exact ⟨i,io,g,cl⟩
    obtain ⟨j,jh⟩ : ∃ j : Fin k, j ∉ i::arms := by
      apply Classical.byContradiction
      intro no
      have sub : List.finRange k ⊆ i::arms := fun z _ => Classical.byContradiction fun h => no ⟨z,h⟩
      have := size_of_subset (P1.Ordered.indices k) sub
      have cap := N.wide
      simp only [List.length_finRange,List.length_cons] at this
      omega
    have a := not_or.mp (mt List.mem_cons.mpr jh)
    exact ⟨j,a.2,N.plenty i j g a.1,fun x hx => g (fun e => io (e ▸ hx)) a.1 (fun e => a.2 (e ▸ hx))⟩
  obtain ⟨L,nd,lo,good⟩ := hub
  let W := L.filter (fun x => decide (x ∉ arms))
  have size : 5 ≤ W.length + arms.length := by
    have sub : L ⊆ W ++ arms := by
      intro x hx
      by_cases a : x ∈ arms
      · exact List.mem_append_right _ a
      exact List.mem_append_left _ (List.mem_filter.mpr ⟨hx,decide_eq_true a⟩)
    have := size_of_subset nd sub
    rw [List.length_append] at this; omega
  apply Classical.byContradiction
  intro bad
  have lift : ∀ i ∈ W, ∃ r ∈ ban, N.hit j i r := by
    intro i hi
    obtain ⟨h,g⟩ := List.mem_filter.mp hi
    have io := of_decide_eq_true g
    obtain ⟨p,hp⟩ := good _ h
    have on := (N.oriented_spot hs hp p).mpr rfl
    refine ⟨_,?_,hp⟩
    apply Classical.byContradiction
    intro fresh
    refine bad ⟨_,(N.edge hp).1,fresh,(F.line_at j _).blocked on.1,?_⟩
    intro x hx
    rw [vanish x hx]
    apply Bool.not_eq_true _ |>.mp
    intro h
    obtain ⟨u,hu⟩ := links _ hx
    have e := (N.oriented_spot hs hu p).mp ⟨h,on.1⟩
    subst u
    exact io ((N.apart (N.flip hu) hp) ▸ hx)
  have := disjoint_charge W ban (N.hit j) (List.filter_sublist.nodup nd) lift (fun _ _ _ _ _ => N.apart)
  omega

end Compact
end Erasure.Star

#print axioms Erasure.Star.Compact.consistent
#print axioms Erasure.Star.Compact.local_reveal
