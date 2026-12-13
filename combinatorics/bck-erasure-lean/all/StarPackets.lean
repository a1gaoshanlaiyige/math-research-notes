import StarLight
import StarBridge

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form

def MeetsAt (e f : Edge n) (z : Fin n) := ∃ x, x ≠ z ∧ e x ∧ f x

/-- Two endpoints for every edge of a substar. -/
theorem paired (P : Pool T G E) (nd : L.Nodup) (sub : L ⊆ arms E w) :
    ∃ D : List (Fin n), D.Nodup ∧ D.length = 2*L.length ∧
      ∀ x, x ∈ D ↔ x ≠ w ∧ ∃ e ∈ L, e x := by
  induction L with
  | nil => exact ⟨[],by simp⟩
  | cons e L ih =>
    obtain ⟨he,nd⟩ := List.nodup_cons.mp nd
    have h := sub (show e ∈ e::L by simp)
    obtain ⟨a,b,A⟩ := P.arm h
    have l : L ⊆ arms E w := fun _ u => sub (List.mem_cons_of_mem _ u)
    obtain ⟨D,nd',len,iff'⟩ := ih nd l
    have out (x) (hx : e x) (q : x ∈ D) : False := by
      obtain ⟨ne,f,hf,fx⟩ := (iff' x).mp q
      have h' := l hf
      have same : f = e := P.sep.unique ((P.mem _).mp (in_arms.mp h').1)
        ((P.mem _).mp (in_arms.mp h).1) (in_arms.mp h').2 fx (in_arms.mp h).2 hx ne.symm
      exact he (same ▸ hf)
    refine ⟨a::b::D,List.nodup_cons.mpr ⟨?_,List.nodup_cons.mpr
      ⟨out _ A.flip.rotate.here,nd'⟩⟩,?_,?_⟩
    · intro m
      rcases List.mem_cons.mp m with g|g
      · exact A.ab g
      exact out _ A.rotate.here g
    · rw [List.length_cons,List.length_cons,List.length_cons,len];omega
    intro x
    constructor
    · intro h
      rcases List.mem_cons.mp h with rfl|h
      · exact ⟨A.xa.symm,e,List.mem_cons_self,A.rotate.here⟩
      rcases List.mem_cons.mp h with rfl|h
      · exact ⟨A.xb.symm,e,List.mem_cons_self,A.flip.rotate.here⟩
      obtain ⟨ne,f,hf,fx⟩ := (iff' x).mp h
      exact ⟨ne,f,List.mem_cons_of_mem _ hf,fx⟩
    rintro ⟨ne,f,hf,fx⟩
    rcases List.mem_cons.mp hf with rfl|h
    · simp only [List.mem_cons]; exact Or.imp_right Or.inl ((A.mark _).mp fx |>.resolve_left ne)
    exact List.mem_cons_of_mem _ (List.mem_cons_of_mem _ ((iff' x).mpr ⟨ne,_,h,fx⟩))

theorem corner_join (P : Pool T G E) (he : e ∈ arms E w) (hf : f ∈ arms E w)
    {M : Data n} (v : Valid T s M) (jump : Zero G (diag M))
    (ex : e x) (fx : f y) (nx : x ≠ w) (ny : y ≠ w) (mx : matrix M x y = 0) : joinZero M e f := by
  obtain ⟨le,ew⟩ := in_arms.mp he
  obtain ⟨lf,fw⟩ := in_arms.mp hf
  obtain ⟨_,A⟩ := ((P.mem _).mp le).through ew ex nx.symm
  obtain ⟨_,B⟩ := ((P.mem _).mp lf).through fw fx ny.symm
  exact fun _ _ _ => corner_zero A B v jump mx

def AtCost (T : Table n t m) (G : List (Fin n)) (L : List (Edge n)) (d : Nat)
    (cond : Data n → Prop) :=
  ∀ s : List (Fin t), ∃ S : List (Slot n), S.length ≤ d ∧
    ∀ M, Valid T s M → Zero G (diag M) → Zero S M → cond M →
       ∀ e ∈ L, ∀ f ∈ L, e ≠ f → joinZero M e f

/-- Matching a distinguished spoke against a number of others already
covered by earlier slots saves one coupon per such spoke. -/
theorem discounts (P : Pool T G E) (sub : L ⊆ E) (nd : L.Nodup)
    (he : e ∈ L) {B : List (Edge n)} (nb : B.Nodup) (sb : B ⊆ L) (no : e ∉ B)
    {C : Data n → Prop}
    (free : ∀ {s : List (Fin t)} {M}, Valid T s M → Zero G (diag M) → C M →
      ∀ f ∈ B, joinZero M e f) :
    ∃ j, j + B.length ≤ Anchor.bin L.length ∧ AtCost T G L j C := by
  let W := without L [e]
  have nw : W.Nodup := omit_nd _ nd
  have inc : W ⊆ E := fun _ h => sub (omitted.mp h).1
  have l : 1+W.length = L.length := omit_len nd (V:=[e]) (by simp) (by simp [he])
  have sb' : B ⊆ W := by
    intro f hf
    exact omitted.mpr ⟨sb hf,fun h => no ((List.mem_singleton.mp h) ▸ hf)⟩
  have k := omit_len nw nb sb'
  have eq := Anchor.bin_add 1 W.length
  rw [show Anchor.bin 1 = 0 by decide,l,Nat.one_mul] at eq
  refine ⟨Anchor.bin W.length + (without W B).length, by omega,?_⟩
  intro s
  obtain ⟨U,u,p⟩ := all_pairs P inc s
  obtain ⟨V,v,r⟩ := pair_strip P (sub he) (List.Subset.trans (omit_sub W B) inc) s
  refine ⟨U++V, by rw [List.length_append];omega,?_⟩
  intro M val diag zero c g hg f hf ne
  obtain ⟨a,b⟩ := zero_append.mp zero
  have ac (f) (hf : f ∈ L) (n : f ≠ e) : joinZero M e f := by
    by_cases ok : f ∈ B
    · exact free val diag c _ ok
    exact r _ val diag b _ (omitted.mpr ⟨omitted.mpr ⟨hf,by simpa using n⟩,ok⟩)
  by_cases ge : g = e
  · subst g; exact ac _ hf ne.symm
  by_cases fe : f = e
  · subst f
    exact fun l ez fz x ex y fy => (val.sym _ _).trans (ac _ hg ge l fz ez y fy x ex)
  exact p _ val diag a _ (omitted.mpr ⟨hg,by simpa using ge⟩) _ (omitted.mpr ⟨hf,by simpa using fe⟩) ne

theorem recover_at (P : Pool T G E) (hz : z ∈ G) {M : Data n} (hf : Valid T s M)
    (jump : Zero G (diag M))
    (paid : ∀ e ∈ arms E z, ∀ f ∈ arms E z, e ≠ f → joinZero M e f) :
    wedgeZero T G M z := by
  intro x hx a ha y hy b hb l r
  apply Classical.byContradiction
  intro no
  have get (x a y : Fin n) (hx : x ∈ G) (ha : a ∈ G) (hy : y ∈ G)
      (l : Triple T z x a) (m : Triple T z y b ∨ ∃ c, Triple T z y c)
      (off : matrix M x y ≠ 0) : ArmAt T G (tri z x a) z x a := by
    have zy : matrix M z y = 0 := by
      rcases m with u|⟨c,u⟩ <;> exact hf.disjoint u
    have t := (hf.col_tangent (jump _ hy)).sum l
    rw [hf.sym y z,hf.sym y x,hf.sym y a,zy] at t
    exact ⟨hz,hx,ha,by intro e;rw [←e] at off;contradiction,
      by intro e;rw [←e,zy] at t;grind,by intro e;rw [←e] at t;grind,l,fun _ => Iff.rfl⟩
  have A := get _ _ _ hx ha hy l (.inl r) no
  have B := get _ _ _ hy hb hx r (.inr ⟨a,l⟩) (fun h => no ((hf.sym _ _).trans h))
  by_cases ne : tri z x a ≠ tri z y b
  · exact no (paid _ (in_arms.mpr ⟨(P.mem _).mpr A.hits,A.here⟩) _
      (in_arms.mpr ⟨(P.mem _).mpr B.hits,B.here⟩) ne z A.here B.here _
      A.rotate.here _ B.rotate.here)
  have eq : tri z y b x := (Classical.byContradiction (fun h => ne h) : tri z x a = tri z y b) ▸ A.rotate.here
  rcases (B.mark x).mp eq with h|h|h
  · exact no (h.symm ▸ hf.disjoint r)
  · subst x; exact no (jump _ hy)
  subst x
  exact no (hf.disjoint r.rotate.rotate.flip)

end Form
end Erasure.Star
