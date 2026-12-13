import StarForked
import StarLimit

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E L R : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}

variable {u v w l o : Fin n}

/-- The first two rows and columns determine a trivalent rectangle. -/
theorem box_chart (ta : Triple T x a p) (tb : Triple T b y q)
    (tc : Triple T x b w) (td : Triple T a y v) (te : Triple T p q u)
    (cov : ∀ z ∈ V, z=x ∨ z=a ∨ z=p ∨ z=b ∨ z=y ∨ z=q ∨ z=w ∨ z=v ∨ z=u) :
    ChartOn T s V [x,a,b,y] := by
  intro g hg hz z h
  have X := hz x (by simp)
  have A := hz a (by simp)
  have B := hz b (by simp)
  have Y := hz y (by simp)
  have P := hg.sum ta
  have Q := hg.sum tb
  have W := hg.sum tc
  have V := hg.sum td
  have U := hg.sum te
  rcases cov z h with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> grind

theorem box_price (ta : Triple T x a p) (tb : Triple T b y q)
    (tc : Triple T x b w) (td : Triple T a y v) (te : Triple T p q u)
    (cov : ∀ z ∈ V, z=x ∨ z=a ∨ z=p ∨ z=b ∨ z=y ∨ z=q ∨ z=w ∨ z=v ∨ z=u) :
    Block T s V 5 := by
  let D := [x,a,b,y]
  have chart : ChartOn T s V D := box_chart ta tb tc td te cov
  refine ⟨[some (x,x),some (a,a),some (b,b),some (y,y),some (x,y)],by simp,?_⟩
  intro F hf hz z
  have X : matrix F x x=0 := z _ List.mem_cons_self
  have A : matrix F a a=0 := z _ (by simp)
  have B : matrix F b b=0 := z _ (by simp)
  have Y : matrix F y y=0 := z _ (by simp)
  have XY : matrix F x y=0 := z _ (by simp)
  have XA := hf.disjoint ta
  have XB := hf.disjoint tc
  have AY := hf.disjoint td
  have BY := hf.disjoint tb
  have PQ := hf.disjoint te
  have DP := (hf.lin_tangent hz).sum ta
  unfold diag at DP
  rw [X,A] at DP
  have PP : matrix F p p=0 := by grind
  have AB : matrix F a b=0 := by
    have e := (hf.col_tangent (x:=p) PP).sum tb
    have g := (hf.col_tangent (x:=b) B).sum ta
    have h := (hf.col_tangent (x:=y) Y).sum ta
    rw [hf.sym p b,hf.sym p y] at e
    rw [hf.sym b x,hf.sym b a] at g
    rw [hf.sym y x,hf.sym y a] at h
    grind
  have all (r) (hr : r ∈ D) (j) (hj : j ∈ D) : matrix F r j = 0 := by
    have ax := (hf.sym a x).trans XA
    have bx := (hf.sym b x).trans XB
    have yx := (hf.sym y x).trans XY
    have ba := (hf.sym b a).trans AB
    have ya := (hf.sym y a).trans AY
    have yb := (hf.sym y b).trans BY
    simp only [D,List.mem_cons,List.not_mem_nil,or_false] at hr hj
    grind
  have hd : Zero V (diag F) := chart _ (hf.lin_tangent hz) (fun r hr => all r hr r hr)
  have rows (r) (hr : r ∈ D) : Zero V (matrix F r) :=
    chart _ (hf.col_tangent (all r hr r hr)) (all r hr)
  intro r hr j hj
  exact chart _ (hf.col_tangent (hd r hr)) (fun g hg => (hf.sym r g).trans (rows g hg r hr)) j hj

/-- With no silent letter, every extension by a pair preserves a strict
   saving on the connected block, even if a new coordinate is forced. -/
theorem Connected.extend_saving {V D : List (Fin n)} {d : Nat}
    (cc : Connected T G) (live : ∀ x ∈ G, ¬Silent T x)
    (sz : G.length ≤ 2*k+1)
    (nd : V.Nodup) (sub : V ⊆ G) (pos : 0<V.length)
    (chart : ChartOn T (List.finRange t) V D)
    (paid : Block T (List.finRange t) V d)
    (saving : d < Anchor.bin D.length)
    (cost : 2*D.length+1 ≤ V.length) :
    ∃ u, Block T (List.finRange t) G u ∧ u < Anchor.bin k := by
  by_cases done : G ⊆ V
  · have := size_of_subset nd sub
    obtain ⟨L,le,g⟩ := paid
    exact ⟨d,⟨L,le,fun _ a b c _ h _ j => g _ a b c _ (done h) _ (done j)⟩,
      Nat.lt_of_lt_of_le saving (Anchor.bin_mono (by omega))⟩
  have len := strict_sub nd sub done
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := cc.cross V nd sub pos done
  have nv := List.nodup_cons.mpr ⟨fa,nd⟩
  have sg : a::V ⊆ G := by simp [ha,sub]
  by_cases p : OpenAt T (List.finRange t) V a
  · have fresh : b ∉ a::V := by
      intro h
      obtain ⟨g,hg,z,e⟩ := p
      have := hg.sum l
      have := z x hx
      rcases List.mem_cons.mp h with rfl|b'
      · grind
      have := z _ b';grind
    have openx : OpenAt T (List.finRange t) [] x := Classical.byContradiction fun h =>
      live _ (sub hx) (open_silent l h p)
    have close : ¬OpenAt T (List.finRange t) (a::V) b := by
      rintro ⟨g,hg,z,e⟩
      have := hg.sum l
      have := z x (List.mem_cons_of_mem _ hx)
      have := z a List.mem_cons_self
      grind
    have block := (paid.save chart hx openx l).forced close
    have c : ChartOn T (List.finRange t) (b::a::V) (a::D) := by
      intro g hg z j hj
      have w := chart g hg (fun u h => z _ (List.mem_cons_of_mem _ h))
      have za := z a List.mem_cons_self
      have := w x hx
      have := hg.sum l
      rcases List.mem_cons.mp hj with rfl|j
      · grind
      exact (List.mem_cons.mp j).elim (fun h => h.symm ▸ za) (w _)
    have bin : Anchor.bin (a::D).length = Anchor.bin D.length+D.length := by
      simp only [List.length_cons,Anchor.bin_add,show Anchor.bin 1=0 by decide,Nat.mul_one,Nat.add_zero]
    exact cc.extend_saving live sz (List.nodup_cons.mpr ⟨fresh,nv⟩) (by simp [hb,sg])
      (by simp) c block (by omega) (by simp;omega)
  have c : ChartOn T (List.finRange t) (a::V) D := by
    intro g hg z y h
    have w := chart g hg z
    rcases List.mem_cons.mp h with rfl|b
    · exact Classical.byContradiction fun e => p ⟨_,hg,w,e⟩
    exact w _ b
  exact cc.extend_saving live sz nv sg (by simp) c (paid.forced p) saving (by simp;omega)
termination_by G.length - V.length
decreasing_by all_goals simp only [List.length_cons] <;> omega
end Erasure.Star
#print axioms Erasure.Star.Connected.extend_saving
