import StarLastStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
/-- The no-discount case has only pendant steps. Count ordinary lines,
not dimensions: deleting a terminal pair deletes at most one line. -/
theorem tree {V : List (Fin n)} {L : List (Edge n)} (u : Costly T G k)
    (cc : Connected T V) (sub : V ⊆ G) (nd : L.Nodup)
    (ord : ∀ e∈L, Ordinary T V e) : 2*L.length+1 ≤ V.length := by
  classical
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos cc.pos
  by_cases done : V ⊆ [x]
  · have emp : L=[] := by
      apply List.eq_nil_iff_forall_not_mem.mpr
      intro e he
      obtain ⟨a,b,c,q⟩ := ord e he
      exact q.xa ((List.mem_singleton.mp (done q.hx)).trans (List.mem_singleton.mp (done q.ha)).symm)
    rw [emp,List.length_nil]
    have := cc.pos
    omega
  obtain ⟨z,hz,a,ha,_,b,hb,l⟩ := cc.cross [x] (by simp) (by simp [hx]) (by simp) done
  have zx := List.mem_singleton.mp hz
  subst z
  have f := u.start (sub hx) (sub ha) (sub hb) l
  obtain ⟨r,hr,w,hw,c,hc,g,tip⟩ := f.terminal u sub List.mem_cons_self hx ha hb l
    (l.widen (u.live _ (sub ha)) (u.live _ (sub hb)))
  have rw' := g.distinct (u.live _ (sub hr))
  have rc := g.flip.distinct (u.live _ (sub hr))
  have wc := g.rotate.distinct (u.live _ (sub hw))
  have len := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at len
  let Q := L.erase (tri r w c)
  have stay (e) (he : e∈Q) (v) (ev : e v) : v∈without V [w,c] := by
    have ordi := ord _ (List.erase_subset he)
    obtain ⟨a,b,h⟩ := ordi.at_vertex ev
    refine omitted.mpr ⟨h.hx,?_⟩
    intro no
    have a0 := tip _ no _ h.ha _ h.hb h.line
    have b0 := tip _ no _ h.hb _ h.ha h.line.flip
    have same : e = tri r w c := by
      funext y
      apply propext
      rw [h.mark]
      simp only [List.mem_cons] at a0 b0 no
      have := h.xa
      have := h.xb
      have := h.ab
      unfold tri
      grind
    exact nd.not_mem_erase (same ▸ he)
  have rest (e) (he : e∈Q) : Ordinary T (without V [w,c]) e := by
    obtain ⟨a,b,d,h⟩ := ord e (List.erase_subset he)
    exact ⟨_,_,_,stay _ he _ h.here,stay _ he _ h.rotate.here,stay _ he _ h.rotate.rotate.here,
      h.xa,h.xb,h.ab,h.line,h.mark⟩
  have cap := tree u (tip.reduce cc hr hw hc rw' rc)
    (fun _ h => sub (omitted.mp h).1) (nd.erase (tri r w c)) rest
  have bill : L.length ≤ (L.erase (tri r w c)).length + 1 := by
    by_cases y : tri r w c ∈ L
    · rw [List.length_erase_of_mem y];omega
    rw [List.erase_of_not_mem y];omega
  omega
termination_by V.length
decreasing_by
  have aux := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at aux
  omega
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.tree
