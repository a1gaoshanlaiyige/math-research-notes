import StarFrame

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

/-- A line on the original (untrimmed) table. -/
def Triple (T : Table n t m) (z a b : Fin n) :=
  ∀ i, one (T.w i z) (T.w i a) (T.w i b)

/-- Isolating a witness on the *whole* private table. -/
def Spot (T : Table n t m) (i : Fin t) (x y : Fin n) :=
  ∀ j, T.w j x = true ∧ T.w j y = true ↔ j = i

theorem Spot.flip (e : Spot T i x y) : Spot T i y x := by
  intro r
  rw [and_comm]
  exact e r

theorem Spot.only (e : Spot T i x y) (f : Spot T j x y) : i = j :=
  (f _).mp ((e _).mpr rfl)

theorem Triple.flip (e : Triple T z a b) : Triple T z b a := by
  intro i
  have h := e i
  unfold one at *
  omega

theorem Triple.rotate (e : Triple T z a b) : Triple T a b z := by
  intro i
  have h := e i
  unfold one at *
  omega

theorem Triple.blocked (e : Triple T z a b) (f : T.w i a = true) : T.w i z = false := by
  have h := e i
  rw [f] at h
  cases hv : T.w i z <;> simp [hv,one] at h ⊢ <;> omega

theorem Triple.other (e : Triple T z a b)
    (hz : T.w i z = false) (ha : T.w i a = false) : T.w i b = true := by
  have q := e i
  cases hb : T.w i b <;> simp [hz,ha,hb,one] at q ⊢

structure Sparse (T : Table n t m) (s : List (Fin t)) : Prop where
  bit : ∀ (x : Fin n) (ban : List (Fin t)), ban.length ≤ 2 →
    (∀ i ∈ s, i ∉ ban → T.w i x = false) → ∀ i ∈ s, T.w i x = false
  line : ∀ (z a b : Fin n) (ban : List (Fin t)), ban.length ≤ 2 →
    (∀ i ∈ s, i ∉ ban → one (T.w i z) (T.w i a) (T.w i b)) →
      ∀ i ∈ s, one (T.w i z) (T.w i a) (T.w i b)

private theorem reduce_pair : ∀ z x x' y y' : Bool,
    one z x x' → one z y y' → ¬(x = true ∧ y = true) →
      (¬(x = true ∧ y' = true) → x = false) ∧
      (¬(x' = true ∧ y = true) → y = false) ∧
      (¬(x' = true ∧ y' = true) → one z x y) := by
  unfold one
  decide

/-- If an occupied pair is read with either sign on each of its two
    arms, it cannot vanish outside one row *other than* its witness. -/
theorem Sparse.force (hs : Sparse T s) (hi : i ∈ s) (sp : Spot T i x y)
    (l : Triple T z x a) (q : Triple T z y b)
    {c d : Fin n} (hc : c = x ∨ c = a) (hd : d = y ∨ d = b)
    {ban : List (Fin t)} (short : ban.length ≤ 1)
    (few : ∀ j ∈ s, j ∉ ban → ¬(T.w j c = true ∧ T.w j d = true)) :
    i ∈ ban := by
  have on := (sp i).mpr rfl
  have hlen : (i::ban).length ≤ 2 := by rw [List.length_cons]; omega
  have data (j) (hj : j ∈ s) (off : j ∉ i::ban) := by
    have f : ¬(T.w j x = true ∧ T.w j y = true) :=
      fun e => off (List.mem_cons.mpr (.inl ((sp j).mp e)))
    exact And.intro (reduce_pair _ _ _ _ _ (l j) (q j) f)
      (few j hj (fun e => off (List.mem_cons_of_mem _ e)))
  rcases hc with rfl|rfl <;> rcases hd with rfl|rfl
  · exact Classical.byContradiction fun e => few _ hi e on
  · have g := hs.bit c _ hlen (fun j hj off =>
      (data j hj off).1.1 (data j hj off).2) _ hi
    simp [g] at on
  · have g := hs.bit d _ hlen (fun j hj off =>
      (data j hj off).1.2.1 (data j hj off).2) _ hi
    simp [g] at on
  · have g := hs.line z x y _ hlen (fun j hj off =>
      (data j hj off).1.2.2 (data j hj off).2) _ hi
    simp [one,on.1,on.2] at g

/-- At a fixed centre z, order and orient the labels of each arm
    arbitrarily. Signs here merely select one end of each arm. -/
structure Fan (T : Table n t m) (k : Nat) where
  z : Fin n
  endp : Fin k → Bool → Fin n
  line : ∀ i, Triple T z (endp i false) (endp i true)

namespace Fan
variable (F : Fan T k)

theorem line_at (i : Fin k) (a : Bool) :
    Triple T F.z (F.endp i a) (F.endp i (!a)) := by
  cases a
  · exact F.line _
  exact (F.line _).flip

def Edge (F : Fan T k) (i j : Fin k) (r : Fin t) :=
  ∃ a b, Spot T r (F.endp i a) (F.endp j b)

theorem either (i : Fin k) (a b : Bool) :
    F.endp i b = F.endp i a ∨ F.endp i b = F.endp i (!a) := by
  cases a <;> cases b <;> simp

theorem unique (hs : Sparse T s) {i j : Fin k}
    (hi : r ∈ s) (e : F.Edge i j r) {q : Fin t} (f : F.Edge i j q) : r = q := by
  obtain ⟨a,b,p⟩ := e
  obtain ⟨c,d,u⟩ := f
  have h := hs.force hi p (F.line_at i a) (F.line_at j b)
    (F.either i a c) (F.either j b d) (ban := [q]) (by simp)
    (fun l _ hl pq => hl (List.mem_singleton.mpr ((u l).mp pq)))
  exact List.mem_singleton.mp h

/-- If the signs on one arm disagree, the opposite witness must
carry the near endpoint as well. This uses only a two-row trim. -/
theorem on_conflict (hs : Sparse T s) {i j l : Fin k} {p q r : Fin t}
    {a b c d : Bool} (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (hr : r ∈ s) (g : F.Edge j l r) (neq : r ≠ p) (ne : a ≠ c) :
    T.w q (F.endp j b) = true := by
  have he : (!a) = c := by cases a <;> cases c <;> simp_all
  obtain ⟨u,v,w⟩ := g
  have h := hs.force hr w (F.line_at j u) (F.line_at l v)
    (F.either j u b) (F.either l v d) (ban := [p]) (by simp)
  apply Classical.byContradiction
  intro hn
  refine neq (List.mem_singleton.mp (h ?_))
  rintro m _ hm ⟨h₁,h₂⟩
  have hz := (F.line_at j b).blocked h₁
  cases yes : T.w m (F.endp i a) with
  | false =>
    have h₂' := (F.line_at i a).other hz yes
    rw [he] at h₂'
    exact hn (((f m).mp ⟨h₂',h₂⟩) ▸ h₁)
  | true =>
    exact hm (List.mem_singleton.mpr ((e m).mp ⟨yes,h₁⟩))

end Fan

/-- Distinct occupied pairs have distinct private rows. In this
    abstract lemma, no relation is required between the local signs
    selected for different pairs. -/
structure Net (F : Fan T k) (s : List (Fin t)) where
  hit : Fin k → Fin k → Fin t → Prop
  flip : ∀ {i j r}, hit i j r → hit j i r
  diff : ∀ {i j r}, hit i j r → i ≠ j
  apart : ∀ {i j l r}, hit i j r → hit i l r → j = l
  edge : ∀ {i j r}, hit i j r → r ∈ s ∧ F.Edge i j r
  identify : ∀ {i j x y r}, hit i j r → hit x y r → i=x ∨ i=y
  wide : 5 ≤ k
  near : ∀ S : List (Fin k), S.length ≤ 5 →
    ∃ L : List (Fin k), L.Nodup ∧ 6 ≤ S.length+L.length ∧
      ∀ j ∈ L, j ∉ S ∧ ∀ i ∈ S, ∃ r, hit i j r

namespace Net
variable {F : Fan T k} (N : Net F s)

theorem pivot (S : List (Fin k)) (bd : S.length ≤ 5) :
    ∃ j, j ∉ S ∧ ∀ i ∈ S, ∃ r, N.hit i j r := by
  obtain ⟨L,_,lb,adj⟩ := N.near S bd
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos (show 0 < L.length by omega)
  exact ⟨_,adj _ hj⟩

variable {N : Net F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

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

theorem to_pivot (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d))
    (cl : ∃ u, N.hit j l u) : a = c := by
  apply Classical.byContradiction
  intro ne
  obtain ⟨x,xn,xc⟩ := N.pivot [i,j,l] (by simp)
  obtain ⟨y,yn,yc⟩ := N.pivot [i,j,l,x] (by simp)
  obtain ⟨z,zn,zc⟩ := N.pivot [i,j,l,x,y] (by simp)
  simp only [List.mem_cons,not_or] at xn yn zn
  obtain ⟨rx,hx⟩ := xc _ List.mem_cons_self
  obtain ⟨ry,hy⟩ := yc _ List.mem_cons_self
  obtain ⟨rz,hz⟩ := zc _ List.mem_cons_self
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

theorem consistent (hs : Sparse T s) (hj : N.hit i j p) (hl : N.hit i l q)
    (e : Spot T p (F.endp i a) (F.endp j b))
    (f : Spot T q (F.endp i c) (F.endp l d)) : a = c := by
  obtain ⟨v,_,links⟩ := N.pivot [i,j,l] (by simp)
  obtain ⟨r,hr⟩ := links i (by simp)
  obtain ⟨_,u,w,g⟩ := N.edge hr
  exact (to_pivot hs hj hr e g (links j (by simp))).trans (to_pivot hs hl hr f g (links l (by simp))).symm

variable (N : Net F s)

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
  obtain ⟨i,io,_⟩ := N.pivot arms (by omega)
  obtain ⟨L,nd,lo,good⟩ := N.near (i::arms) (by simp;omega)
  apply Classical.byContradiction
  intro bad
  have lift : ∀ j ∈ L, ∃ r ∈ ban, N.hit i j r := by
    intro j hj
    obtain ⟨_,cl⟩ := good _ hj
    obtain ⟨p,hp⟩ := cl _ List.mem_cons_self
    have on := (N.oriented_spot hs hp p).mpr rfl
    refine ⟨_,?_,hp⟩
    apply Classical.byContradiction
    intro fresh
    refine bad ⟨_,(N.edge hp).1,fresh,(F.line_at i _).blocked on.1,?_⟩
    intro x hx
    rw [vanish x hx]
    apply Bool.not_eq_true _ |>.mp
    intro h
    obtain ⟨u,hu⟩ := cl _ (List.mem_cons_of_mem _ hx)
    have e := (N.oriented_spot hs hu p).mp ⟨h,on.2⟩
    subst u
    exact io ((N.apart (N.flip hu) (N.flip hp)) ▸ hx)
  have := disjoint_charge L ban (N.hit i) nd lift (fun _ _ _ _ _ => N.apart)
  rw [List.length_cons] at lo
  omega

end Net
end Erasure.Star

#print axioms Erasure.Star.Net.consistent
#print axioms Erasure.Star.Net.local_reveal
