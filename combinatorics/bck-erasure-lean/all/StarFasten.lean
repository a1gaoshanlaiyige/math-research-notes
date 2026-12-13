import StarNine

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

/-- At most one edge is closed by any single new vertex. -/
def UnitStep (E : List (Edge n)) (G V : List (Fin n)) :=
  ∀ c ∈ G, c ∉ V → (within E (c::V)).length ≤ (within E V).length + 1

def Fasten (T : Table n t m) (G V : List (Fin n)) (c : Fin n) (e : Edge n) :=
  Ordinary T G e ∧ e c ∧ Inside (c::V) e

theorem unit_of_unique (P : Pool T G E)
    (charge : ∀ c ∈ G, c ∉ V → ∀ e f, Fasten T G V c e → Fasten T G V c f → e=f) :
    UnitStep E G V := by
  intro c hc out
  let H := without (within E (c::V)) (within E V)
  have ok (e) (he : e ∈ H) : Fasten T G V c e := by
    obtain ⟨he,miss⟩ := omitted.mp he
    obtain ⟨mem,inside⟩ := within_mem.mp he
    refine ⟨(P.mem _).mp mem,?_,inside⟩
    apply Classical.byContradiction
    intro no
    exact miss (within_mem.mpr ⟨mem,fun u hu =>
      (List.mem_cons.mp (inside _ hu)).resolve_left (fun f => no (f ▸ hu))⟩)
  have charge : H.length ≤ [true].length := by
    apply disjoint_charge _ _ (fun _ _ => True) (omit_nd _ (within_nd P _))
    · intro e _; exact ⟨true,by simp,trivial⟩
    intro e he f hf _ _ _
    exact charge c hc out _ _ (ok e he) (ok f hf)
  have bill := size_of_subset (within_nd P (c::V)) (omit_cover (within E (c::V)) (within E V))
  rw [List.length_append] at bill
  simp only [List.length_singleton] at charge
  unfold H at charge
  omega

theorem Fasten.save (h : Fasten T G V c e) (out : c ∉ V) : Saving T G V := by
  obtain ⟨a,b,l⟩ := h.1.at_vertex h.2.1
  have va := (List.mem_cons.mp (h.2.2 _ l.rotate.here)).resolve_left l.xa.symm
  exact ⟨a,va,c,l.hx,out,b,h.2.2 _ l.rotate.rotate.here,l.line.rotate.flip⟩

theorem Fasten.place (h : Fasten T G (b::a::V) c e)
    (A : ArmAt T G f x a b) (sep : Separated T G) (na : a ∉ V) (nb : b ∉ V)
    (hx : x ∈ V) (out : c ∉ b::a::V) (no : ¬Saving T G V) :
    ∃ u ∈ V, (e a ∧ Triple T a c u) ∨ (e b ∧ Triple T b c u) := by
  have cv : c ∉ V := fun g => out (by simp [g])
  have cf : ¬ f c := fun g => out (by have := (A.mark c).mp g; simp;grind)
  have ab (y z) (hy : y=a ∨ y=b) (hz : z=a ∨ z=b) (ey : e y) (ez : e z)
      (ne : y≠z) : False := by
    have sub (w) (p : w=a ∨ w=b) : f w := (A.mark w).mpr (.inr p)
    have eq := sep.unique h.1 A.hits ey ez (sub _ hy) (sub _ hz) ne
    exact cf (eq ▸ h.2.1)
  obtain ⟨u,v,L⟩ := h.1.at_vertex h.2.1
  have fin (r s) (p : ArmAt T G e c r s) (old : s ∈ V) :
      ∃ u ∈ V, (e a ∧ Triple T a c u) ∨ (e b ∧ Triple T b c u) := by
    have rv := (List.mem_cons.mp (h.2.2 _ p.rotate.here)).resolve_left p.xa.symm
    have nr : r ∉ V := fun w => no ⟨r,w,c,p.hx,cv,s,List.mem_cons_of_mem _ old,p.line.rotate.flip⟩
    refine ⟨s,old,?_⟩
    simp only [List.mem_cons] at rv
    rcases rv with rfl|rfl|w
    · exact .inr ⟨p.rotate.here,p.line.rotate.flip⟩
    · exact .inl ⟨p.rotate.here,p.line.rotate.flip⟩
    contradiction
  by_cases vu : u ∈ V
  · exact fin _ _ L.flip vu
  by_cases vv : v ∈ V
  · exact fin _ _ L vv
  have either (w) (hw : e w) (nw : c≠w) (old : w ∉ V) : w=a ∨ w=b := by
    have h := (List.mem_cons.mp (h.2.2 _ hw)).resolve_left nw.symm
    simp only [List.mem_cons] at h
    grind
  exact False.elim (ab u v (either _ L.rotate.here L.xa vu) (either _ L.rotate.rotate.here L.xb vv)
    L.rotate.here L.rotate.rotate.here L.ab)

end Erasure.Star
