import StarFront

/-!
# Radial interactions cost only a matching

Modulo the affine coordinates, incident pairs of non-central triples cost
at most one scalar per unordered pair. On the other hand the interaction
of a central and a non-central triple reduces to M(z,u). Here u must be
an uncovered vertex, and its paired uncovered endpoint determines the
same scalar up to a sign. A greedy matching therefore suffices.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace P1.Dynamic


namespace Form


def joinZero (F : Data n) (e f : Edge n) :=
  ∀ h, e h → f h → ∀ x, e x → ∀ y, f y → matrix F x y = 0

theorem corner_zero (A : ArmAt T G e z x a) (B : ArmAt T G f z y b)
    {F : Data n} (hf : Valid T s F) (jump : Zero G (diag F))
    (pay : matrix F x y = 0) : ∀ u, e u → ∀ v, f v → matrix F u v = 0 := by
  have zero (w) (hw : f w) : matrix F z w = 0 := by
    rcases (B.mark w).mp hw with rfl|rfl|rfl
    · exact jump _ B.hx
    · exact hf.disjoint B.line
    exact hf.disjoint B.line.flip
  have one (w) (hw : f w) : matrix F x w = 0 := by
    rcases (B.mark w).mp hw with rfl|rfl|rfl
    · exact (hf.sym _ _).trans (hf.disjoint A.line)
    · exact pay
    have t := (hf.col_tangent (jump _ A.ha)).sum B.line
    rw [pay,hf.sym x z,hf.disjoint A.line] at t
    exact (show _ from by simpa [Rat.zero_add] using t)
  intro u hu v hv
  rcases (A.mark u).mp hu with rfl|rfl|rfl
  · exact zero _ hv
  · exact one _ hv
  have t := (hf.col_tangent (jump _ ((show Ordinary T G f from ⟨_,_,_,B⟩).in_G hv))).sum A.line
  rw [hf.sym v z,hf.sym v x,hf.sym v u,zero v hv,one v hv] at t
  simpa [Rat.zero_add] using t

theorem one_pair (P : Pool T G E) (he : e ∈ E) (hf : f ∈ E) (s : List (Fin t)) :
    ∃ S : List (Slot n), S.length ≤ 1 ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → joinZero F e f := by
  by_cases meet : ∃ h, e h ∧ f h
  · obtain ⟨z,ez,fz⟩ := meet
    obtain ⟨x,a,A⟩ := ((P.mem _).mp he).at_vertex ez
    obtain ⟨y,b,B⟩ := ((P.mem _).mp hf).at_vertex fz
    exact ⟨[some (x,y)],by simp,fun _ v c p _ _ _ =>
      corner_zero A B v c (p _ List.mem_cons_self)⟩
  exact ⟨[],by simp,fun _ _ _ _ x a b => False.elim (meet ⟨x,a,b⟩)⟩

theorem pair_strip (P : Pool T G E) (he : e ∈ E) (sub : L ⊆ E) (s : List (Fin t)) :
    ∃ S : List (Slot n), S.length ≤ L.length ∧ ∀ F, Valid T s F → Zero G (diag F) →
      Zero S F → ∀ f ∈ L, joinZero F e f := by
  induction L with
  | nil => exact ⟨[],by simp,by simp⟩
  | cons f L ih =>
    obtain ⟨A,u,p⟩ := one_pair P he (sub List.mem_cons_self) s
    obtain ⟨B,v,q⟩ := ih (fun _ h => sub (List.mem_cons_of_mem _ h))
    refine ⟨A++B,by rw [List.length_append,List.length_cons];omega,?_⟩
    intro F h g o e mem
    obtain ⟨a,b⟩ := zero_append.mp o
    rcases List.mem_cons.mp mem with rfl|m
    · exact p _ h g a
    exact q _ h g b _ m

theorem all_pairs (P : Pool T G E) (sub : L ⊆ E) (s : List (Fin t)) :
    ∃ S : List (Slot n), S.length ≤ Anchor.bin L.length ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → ∀ e ∈ L, ∀ f ∈ L, e ≠ f → joinZero F e f := by
  induction L with
  | nil => exact ⟨[],by simp [Anchor.bin],by simp⟩
  | cons e L ih =>
    have l : L ⊆ E := fun _ h => sub (List.mem_cons_of_mem _ h)
    obtain ⟨A,u,p⟩ := pair_strip P (sub List.mem_cons_self) l s
    obtain ⟨B,v,q⟩ := ih l
    refine ⟨A++B,?_,?_⟩
    · rw [List.length_append,List.length_cons,Anchor.bin_add,show Anchor.bin 1 = 0 by decide,
        Nat.mul_one]
      omega
    intro F h g o e he f hf ne
    obtain ⟨a,b⟩ := zero_append.mp o
    rcases List.mem_cons.mp he with rfl|m
    · exact p _ h g a _ ((List.mem_cons.mp hf).resolve_left (Ne.symm ne))
    rcases List.mem_cons.mp hf with rfl|k
    · exact fun z ez fz x ex y fy => (h.sym _ _).trans (p _ h g a _ m z fz ez y fy x ex)
    exact q _ h g b _ m _ k ne

def closeRadial (T : Table n t m) (G : List (Fin n))
    (E : List (Edge n)) (z : Fin n) (F : Data n) :=
  ∀ a ∈ G, Adj E z a → ∀ x ∈ G, ∀ y ∈ G, Triple T a x y → matrix F z x = 0

theorem radial_matching (P : Pool T G E) (hz : z ∈ G) (s : List (Fin t))
    (R : List (Fin n)) (nd : R.Nodup) :
    ∃ M : List (Slot n), 2*M.length ≤ R.length ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero M F →
        (∀ v ∈ G, v ∉ R → matrix F z v = 0) → closeRadial T G E z F := by
  by_cases h : ∃ a ∈ G, Adj E z a ∧ ∃ x ∈ R, ∃ y ∈ R, Triple T a x y ∧ x ≠ y
  · obtain ⟨a,ha,l,x,hx,y,hy,m,ne⟩ := h
    let W := without R [x,y]
    have len : 2 + W.length = R.length := omit_len nd (V:=[x,y]) (by simp [ne]) (by simp [hx,hy])
    obtain ⟨M,le,cl⟩ := radial_matching P hz s W (omit_nd _ nd)
    refine ⟨some (z,x)::M,by rw [List.length_cons]; omega,?_⟩
    intro F hf jump pay free
    have v : matrix F z x = 0 := pay _ List.mem_cons_self
    have w : matrix F z y = 0 := by
      obtain ⟨_,_,line⟩ := l.line P
      have t := (hf.col_tangent (jump _ hz)).sum m
      rw [v,hf.disjoint line] at t
      simpa [Rat.zero_add] using t
    apply cl F hf jump (fun _ h => pay _ (List.mem_cons_of_mem _ h))
    intro u hu out
    by_cases hu' : u ∈ R
    · have mem : u ∈ [x,y] := Classical.byContradiction fun g => out (omitted.mpr ⟨hu',g⟩)
      simp at mem
      rcases mem with rfl|rfl
      · exact v
      exact w
    exact free _ hu hu'
  refine ⟨[],by simp,?_⟩
  intro F hf jump _ free a ha l x hx y hy m
  obtain ⟨_,_,line⟩ := l.line P
  have t := (hf.col_tangent (jump _ hz)).sum m
  rw [hf.disjoint line] at t
  by_cases p : x ∈ R
  · by_cases r : y ∈ R
    · have eq : x = y := Classical.byContradiction fun ne => h ⟨_,ha,l,_,p,_,r,m,ne⟩
      rw [eq] at t ⊢
      grind
    rw [free _ hy r] at t
    grind
  exact free _ hx p
termination_by R.length
decreasing_by
  exact strict_sub (omit_nd _ nd) (omit_sub _ _) (fun sub => (omitted.mp (sub hx)).2 (by simp))

theorem radial (P : Pool T G E) (hz : z ∈ G) (s : List (Fin t))
    (I : Indexing T G E z d) (nd : G.Nodup) :
    ∃ M : List (Slot n), 2*M.length+1+2*d ≤ G.length ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero M F → closeRadial T G E z F := by
  let R := without G (z::I.leaves)
  obtain ⟨M,le,cl⟩ := radial_matching P hz s R (omit_nd _ nd)
  have e := I.expose P hz
  have len := omit_len nd e.nd e.sub
  rw [List.length_cons,I.len] at len
  refine ⟨M,by unfold R at *; omega,?_⟩
  intro F hf jump pay
  apply cl F hf jump pay
  intro v hv no
  have g : v ∈ z::I.leaves := Classical.byContradiction fun h => no (omitted.mpr ⟨hv,h⟩)
  rcases List.mem_cons.mp g with rfl|mem
  · exact jump _ hv
  obtain ⟨_,_,line⟩ := ((I.adj P).mp mem).line P
  exact hf.disjoint line

theorem raw_slot (P : Pool T G E) {F : Data n} (hf : Valid T s F)
    (jump : Zero G (diag F)) (c : closeRadial T G E z F)
    (ne : w ≠ z) (hw : w ∈ G) (hx : x ∈ G) (ha : a ∈ G) (hy : y ∈ G)
    (hb : b ∈ G) (t₁ : Triple T w x a) (t₂ : Triple T w y b) (on : matrix F x y ≠ 0) :
    ∃ e ∈ without E (arms E z), ArmAt T G e w x a := by
  have off := hf.disjoint t₂
  have eq := (hf.col_tangent (jump _ hy)).sum t₁
  rw [hf.sym y w,hf.sym y x,hf.sym y a,off] at eq
  have wx : w ≠ x := by intro e; rw [←e] at on; exact on off
  have wa : w ≠ a := by intro e; rw [←e,off] at eq; grind
  have xa : x ≠ a := by intro e; rw [←e] at eq; grind
  have h : ArmAt T G (tri w x a) w x a := ⟨hw,hx,ha,wx,wa,xa,t₁,fun _ => Iff.rfl⟩
  have good := (P.mem _).mpr h.hits
  refine ⟨_,omitted.mpr ⟨good,?_⟩,h⟩
  intro arm
  have m := (in_arms.mp arm).2
  have d : Adj E z w := ⟨ne,_,good,m,h.here⟩
  have u := c _ hw d _ hy _ hb t₂
  rcases (h.mark z).mp m with e|e|e
  · exact ne e.symm
  · rw [e] at u; exact on u
  rw [e] at u
  grind

theorem radial_complete (P : Pool T G E) {F : Data n} (hf : Valid T s F)
    (jump : Zero G (diag F)) (c : closeRadial T G E z F) (root : wedgeZero T G F z)
    (q : ∀ e ∈ without E (arms E z), ∀ f ∈ without E (arms E z), e ≠ f → joinZero F e f) :
    ∀ w ∈ G, wedgeZero T G F w := by
  intro w hw
  by_cases wh : w = z
  · exact wh.symm ▸ root
  intro x hx a ha y hy b hb t₁ t₂
  apply Classical.byContradiction
  intro no
  obtain ⟨e,he,l⟩ := raw_slot P hf jump c wh hw hx ha hy hb t₁ t₂ no
  obtain ⟨f,hf',r⟩ := raw_slot P hf jump c wh hw hy hb hx ha t₂ t₁ (fun k => no ((hf.sym _ _).trans k))
  by_cases neq : e ≠ f
  · exact no (q _ he _ hf' neq w l.here r.here _ l.rotate.here _ r.rotate.here)
  have eq : e = f := Classical.byContradiction (fun h => neq h)
  have mem : f x := eq ▸ l.rotate.here
  rcases (r.mark x).mp mem with a|a|a
  · exact no (a.symm ▸ hf.disjoint t₂)
  · subst x
    exact no (jump _ hy)
  subst x
  exact no (hf.disjoint t₂.rotate.rotate.flip)

theorem radial_bound (hz : z ∈ G) (ng : G.Nodup) (u : Reps T U) (nd : s.Nodup) (P : Pool T G E)
    (sh : Shut T U G) (h : ChartOn T s G D) :
    s.length ≤ Anchor.bin (deg E z) + Anchor.bin (E.length-deg E z) +
      (G.length-1-2*deg E z)/2 + D.length +
      Anchor.bin ((without U G).length+1) + 1 := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨A,l₁,m⟩ := radial P hz s I ng
  obtain ⟨B,l₂,n⟩ := payAt P hz s
  obtain ⟨W,l₃,r⟩ := all_pairs P (show without E (arms E z) ⊆ E from omit_sub _ _) s
  have c := omit_len P.nd (P.arm_nd z) (show arms E z ⊆ E from List.filter_sublist.subset)
  have l₄ : (without E (arms E z)).length = E.length-deg E z := by unfold deg; omega
  rw [l₄] at l₃
  change B.length = Anchor.bin (deg E z) at l₂
  let L := A++(B++W)
  have p : L.length ≤ Anchor.bin (deg E z) + Anchor.bin (E.length-deg E z) +
      (G.length-1-2*deg E z)/2 := by
    unfold L
    rw [List.length_append,List.length_append]
    omega
  have pay (F) (hf : Valid T s F) (jump : Zero G (diag F)) (u : Zero L F) :
      ∀ v ∈ G, wedgeZero T G F v := by
    obtain ⟨y,b⟩ := zero_append.mp u
    obtain ⟨z,a⟩ := zero_append.mp b
    exact radial_complete P hf jump (m F hf jump y) (n F hf jump z) (r F hf jump a)
  let O := without U G
  apply WedgeCost.bound u _ nd
  refine ⟨(L++(D.map fun x => some (x,x)))++(slots O),?_,?_⟩
  · simp only [List.length_append,List.length_map,slots_length,O]
    omega
  intro F hf hz z
  obtain ⟨⟨c,d⟩,a⟩ := (zero_append.mp z).imp_left zero_append.mp
  have jump : Zero G (diag F) := h _ (hf.lin_tangent hz) fun x hx =>
    d _ (List.mem_map.mpr ⟨x,hx,rfl⟩)
  have outside (x) (hx : x ∈ O) (y) (hy : y ∈ O) : matrix F x y = 0 := by
    rcases slots_mem O hx hy with h|h
    · exact a _ h
    exact (hf.sym x y).trans (a _ h)
  constructor
  · intro x hx
    by_cases m : x ∈ G
    · exact jump x m
    exact outside x (omitted.mpr ⟨hx,m⟩) x (omitted.mpr ⟨hx,m⟩)
  intro i g
  by_cases m : g.r ∈ G
  · exact gridZero g sh m hf jump (pay F hf jump c)
  exact outside _ (omitted.mpr ⟨g.memR,m⟩) _
    (omitted.mpr ⟨g.memU,fun x => m ((link g _ sh).mpr x)⟩)

end Form
end Erasure.Star
#print axioms Erasure.Star.Form.radial_bound
