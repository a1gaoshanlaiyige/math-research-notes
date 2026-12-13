import StarWindow

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

/-! Save the product with *each* of two old, independent neighbours. -/
open Form
theorem Form.Block.save_two (h : Form.Block T s V d) (chart : ChartOn T s V D) (hx : x ∈ V)
    (p : OpenAt T s [] x) (l : Triple T x a b)
    (r : Triple T a w c) (ac : OpenAt T s [x,a] w)
    (nf : ¬ OpenAt T s (a::V) w) :
    Form.Block T s (a::V) (d+D.length-1) := by
  obtain ⟨j,hj,drop⟩ := rotate_chart (V:=[]) (D:=D) T s p (fun f hf _ hz => chart f hf hz x hx)
  have need : ∀ f, Space T s f → Zero [x,a] f → Zero (D.erase j) f → f w = 0 := by
    intro f hf hz hc
    have v := chart _ hf (drop _ hf (by simp [Forest.Zero]) (hz x (by simp)) hc)
    exact Classical.byContradiction fun g => nf ⟨_,hf,fun y hy =>
      (List.mem_cons.mp hy).elim (fun h => h.symm ▸ hz a (by simp)) (v y),g⟩
  obtain ⟨u,hu,step⟩ := rotate_chart (V:=[x,a]) (D:=D.erase j) T s ac need
  obtain ⟨L,cap,law⟩ := h
  refine ⟨some (a,a)::(((D.erase j).erase u).map fun v => some (a,v)) ++ L,?_,?_⟩
  · simp only [List.length_append,List.length_cons,List.length_map,List.length_erase_of_mem hu,List.length_erase_of_mem hj]
    have := List.length_pos_of_mem hj
    have hu1 := List.length_pos_of_mem hu
    rw [List.length_erase_of_mem hj] at hu1
    omega
  intro F hf hz clear
  have item : Zero ((D.erase j).erase u) (matrix F a) := fun v hv => clear _ (by simp; grind)
  have old := law _ hf hz (fun v hv => clear _ (by simp; grind))
  have diagV : diag F a = 0 := clear _ (by simp)
  have eq := (hf.sym a x).trans (hf.disjoint l)
  have zero : Zero [x,a] (matrix F a) := by
    intro y hy
    simp at hy
    rcases hy with rfl|rfl
    · exact eq
    exact diagV
  have piece := step _ (hf.col_tangent diagV) zero (hf.disjoint r) item
  have axis := chart _ (hf.col_tangent diagV)
    (drop _ (hf.col_tangent diagV) (by simp [Forest.Zero]) eq piece)
  intro u hu v hv
  rcases List.mem_cons.mp hu with rfl|p <;> rcases List.mem_cons.mp hv with rfl|q
  · exact diagV
  · exact axis _ q
  · exact (hf.sym _ _).trans (axis _ p)
  exact old _ p _ q

theorem account_live (live : ∀ x ∈ G, ¬Silent T x) (cc : Connected T G)
    {V F D : List (Fin n)} {d : Nat}
    (nd : V.Nodup) (sub : V ⊆ G) (pos : 0 < V.length)
    (chart : ChartOn T (List.finRange t) V D)
    (rem : ChartOn T (List.finRange t) G (V ++ F))
    (paid : Form.Block T (List.finRange t) V d)
    (bound : d ≤ Anchor.bin D.length)
    (left : D.length + F.length ≤ k) :
    Form.Block T (List.finRange t) G (Anchor.bin k) := by
  by_cases done : G ⊆ V
  · obtain ⟨K,hK,ok⟩ := paid.relax (d':=Anchor.bin k)
      (by have := Anchor.bin_mono (show D.length ≤ k by omega); omega)
    exact ⟨K,hK,fun _ f e z _ a _ b => ok _ f e z _ (done a) _ (done b)⟩
  have short := strict_sub nd sub done
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := cc.cross _ nd sub pos done
  have step := List.nodup_cons.mpr ⟨fa,nd⟩
  have incl : a::V ⊆ G := by simp [ha,sub]
  have npos : 0 < (a::V).length := by simp
  by_cases p : OpenAt T (List.finRange t) V a
  · obtain ⟨j,hj,drop⟩ := rotate_chart (D:=F) T (List.finRange t) p
      (fun f hf hz zero => rem _ hf (fun v hv => (List.mem_append.mp hv).elim
        (hz v) (zero v)) a ha)
    have nr : ChartOn T (List.finRange t) G ((a::V) ++ F.erase j) := by
      intro f hf z
      have v : Zero V f := fun y hy => z _ (by simp; grind)
      have g := drop _ hf v (z a (by simp)) (fun y hy => z _ (by simp; grind))
      exact rem _ hf (fun y hy => (List.mem_append.mp hy).elim (v y) (g y))
    have nc : ChartOn T (List.finRange t) (a::V) (a::D) := by
      intro f hf z y hy
      rcases List.mem_cons.mp hy with rfl|h
      · exact z _ List.mem_cons_self
      exact chart _ hf (fun _ hh => z _ (List.mem_cons_of_mem _ hh)) _ h
    have nleft : (a::D).length + (F.erase j).length ≤ k := by
      rw [List.length_cons,List.length_erase_of_mem hj]
      have := List.length_pos_of_mem hj
      omega
    have bin : Anchor.bin (a::D).length = Anchor.bin D.length+D.length := by
      simp only [List.length_cons,Anchor.bin_add,show Anchor.bin 1=0 by decide,Nat.mul_one,Nat.add_zero]
    have wide : OpenAt T (List.finRange t) [] x := Classical.byContradiction fun w =>
      live _ (sub hx) (open_silent l w p)
    exact account_live live cc step incl npos nc nr (paid.save chart hx wide l)
      (by omega) nleft
  have nc : ChartOn T (List.finRange t) (a::V) D := by
    intro f hf z y hy
    have v := chart _ hf z
    rcases List.mem_cons.mp hy with rfl|h
    · exact Classical.byContradiction fun h => p ⟨_,hf,v,h⟩
    exact v _ h
  have nr : ChartOn T (List.finRange t) G ((a::V) ++ F) :=
    fun _ hf z => rem _ hf (fun _ hv => z _ (List.mem_cons_of_mem _ hv))
  exact account_live live cc step incl npos nc nr (paid.forced p) bound left
termination_by G.length - V.length
decreasing_by all_goals simp only [List.length_cons] <;> omega

end Erasure.Star
