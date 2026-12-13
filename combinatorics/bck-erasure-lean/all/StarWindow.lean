import StarExactFee

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace
/-! Reach inside the filled window, ignoring a possible always-true column.
A degenerate triple can only attach an always-true column to the unique
silent one; it must not be allowed to interrupt a cut argument. -/

def Mutable (T : Table n t m) (x : Fin n) := ∃ i, T.w i x = false

theorem ArmAt.mutable_col (A : ArmAt T G e x a b) (P : Pool T G E) :
    Mutable T x := by
  apply Classical.byContradiction
  intro no
  apply A.ab
  apply P.sep _ A.ha _ A.hb
  intro i
  have hx : T.w i x = true := by
    cases u : T.w i x
    · exact False.elim (no ⟨i,u⟩)
    rfl
  exact (A.line.rotate.flip.blocked hx).trans (A.line.rotate.rotate.blocked hx).symm

noncomputable def window (T : Table n t m) (V : List (Fin n)) :=
  keep V (Mutable T)

theorem in_window : x ∈ window T V ↔ x ∈ V ∧ Mutable T x := kept

theorem Active.window_cross (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) (ready : Filled E z V)
    (mz : Mutable T z) (sub : Y ⊆ window T V) (pos : 0 < Y.length) (out : z ∉ Y) :
    ∃ x ∈ Y, ∃ a ∈ window T V, a ∉ Y ∧ ∃ b ∈ window T V, Triple T x a b := by
  let X := keep G fun x => x ∈ Y ∨ (¬Mutable T x ∧ ∃ u ∈ Y, Silent T u)
  have nd : X.Nodup := List.filter_sublist.nodup cc.nd
  have g : X ⊆ G := List.filter_sublist.subset
  have y : Y ⊆ X := fun _ h => kept.mpr ⟨L.ex.sub (in_window.mp (sub h)).1,.inl h⟩
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos pos
  have nz : ¬G ⊆ X := fun h => ((kept.mp (h (L.ex.sub L.root))).2.resolve_left out).1 mz
  obtain ⟨x,hx,a,ha,na,b,hb,l⟩ := cc.cross X nd g (List.length_pos_of_mem (y hi)) nz
  have mine : x ∈ Y := by
    apply Classical.byContradiction
    intro ne
    obtain ⟨fix,u,hu,sil⟩ := (kept.mp hx).2.resolve_left ne
    have eq : a = u := by
      apply P.sep _ ha _ (g (y hu))
      intro j
      have hx' : T.w j x = true := by
        cases f : T.w j x
        · exact False.elim (fix ⟨_,f⟩)
        rfl
      exact (l.rotate.flip.blocked hx').trans (sil j).symm
    exact na (eq.symm ▸ y hu)
  obtain ⟨hv,mx⟩ := in_window.mp (sub mine)
  have nx : x ≠ z := fun h => out (h ▸ mine)
  have xa : x ≠ a := fun h => na (h ▸ hx)
  have ab : a ≠ b := by
    intro eq
    subst b
    obtain ⟨j,hj⟩ := mx
    have hh := l j
    cases h : T.w j a <;> simp [one,hj,h] at hh
  have xb : x ≠ b := by
    intro eq
    subst b
    have sil : Silent T x := by
      intro j
      have hh := l j
      cases f : T.w j x <;> cases g' : T.w j a <;> simp [one,f,g'] at hh ⊢
    apply na
    refine kept.mpr ⟨ha,.inr ⟨?_,x,mine,sil⟩⟩
    rintro ⟨j,hj⟩
    have hh := l j
    simp [one,sil j,hj] at hh
  have A : ArmAt T G (tri x a b) x a b := ⟨g hx,ha,hb,xa,xb,ab,l,fun _ => Iff.rfl⟩
  exact ⟨_,mine,a,in_window.mpr ⟨L.closeAll P ready A hv nx,A.rotate.mutable_col P⟩,
    fun h => na (y h),b,in_window.mpr ⟨L.closeAll P ready A.flip hv nx,A.rotate.rotate.mutable_col P⟩,l⟩

theorem Active.window_connected (P : Pool T G E) (cc : Connected T G)
    (L : Active T G E z V D) (ready : Filled E z V) (mz : Mutable T z) :
    Connected T (window T V) := by
  have nd : (window T V).Nodup := List.filter_sublist.nodup L.ex.nd
  have here : z ∈ window T V := in_window.mpr ⟨L.root,mz⟩
  refine ⟨nd,List.length_pos_of_mem here,?_⟩
  intro Y _ sub pos ne
  by_cases old : z ∈ Y
  · obtain ⟨i,hi,n⟩ : ∃ i ∈ window T V, i ∉ Y := Classical.byContradiction fun w =>
      ne fun j hj => Classical.byContradiction fun h => w ⟨_,hj,h⟩
    have p := List.length_pos_of_mem (omitted.mpr ⟨hi,n⟩)
    obtain ⟨x,hx,a,ha,na,b,hb,l⟩ := L.window_cross P cc ready mz (omit_sub _ _) p
      (fun h => (omitted.mp h).2 old)
    have ia : a ∈ Y := Classical.byContradiction fun g => na (omitted.mpr ⟨ha,g⟩)
    exact ⟨_,ia,x,(omitted.mp hx).1,(omitted.mp hx).2,_,hb,l.rotate.flip⟩
  exact L.window_cross P cc ready mz sub pos old


theorem Separated.pool (sep : Separated T G) : ∃ E, Pool T G E := by
  let L := G.flatMap fun x => G.flatMap fun a => G.map (tri x a)
  obtain ⟨E,nd,eq⟩ := dedup (keep L (Ordinary T G))
  refine ⟨E,sep,nd,?_⟩
  intro e
  rw [eq,kept]
  refine ⟨And.right,fun g => ⟨?_,g⟩⟩
  obtain ⟨x,a,b,h⟩ := g
  exact List.mem_flatMap.mpr ⟨x,h.hx,List.mem_flatMap.mpr
    ⟨a,h.ha,List.mem_map.mpr ⟨b,h.hb,funext (fun i => propext (h.mark i).symm)⟩⟩⟩


theorem begin_block (P : Pool T G E) (cc : Connected T G)
    (hx : x ∈ G) (u : Unused T G E L [x])
    (chart : ChartOn T (List.finRange t) G D) :
    Form.Block T (List.finRange t) G (Anchor.bin D.length+1+L.length) := by
  have h := Form.Block.one T (List.finRange t) x
  have sub : [x] ⊆ G := by simp [hx]
  by_cases p : OpenAt T (List.finRange t) [] x
  · obtain ⟨j,hj,drop⟩ := rotate_chart (D:=D) T _ p (fun _ f _ z => chart _ f z x hx)
    have rem : ChartOn T (List.finRange t) G ([x] ++ D.erase j) := by
      intro f hf hz
      exact chart _ hf (drop _ hf (by simp [Forest.Zero]) (hz _ (by simp))
        (fun w hw => hz _ (by simp; grind)))
    exact (account P cc (by simp) sub (by simp) u (D:=[x]) (fun _ _ z => z)
      rem h (by simp) (by
        rw [List.length_erase_of_mem hj]
        have := List.length_pos_of_mem hj
        simp only [List.length_singleton]
        omega))
  have c : ChartOn T (List.finRange t) [x] [] := by
    intro f hf hz y hy
    have := List.mem_singleton.mp hy
    subst y
    exact Classical.byContradiction fun h => p ⟨_,hf,hz,h⟩
  have rem : ChartOn T (List.finRange t) G ([x] ++ D) :=
    fun _ hf hz => chart _ hf (fun _ hv => hz _ (List.mem_cons_of_mem _ hv))
  exact (account P cc (by simp) sub (by simp) u c rem h (by simp) (by simp))

open Form

theorem chart_block (h : ChartOn T s G D) :
    Form.Block T s G (Anchor.bin (D.length+1)) := by
  refine ⟨slots D,by simp [Form.slots_length],?_⟩
  intro F hf hz z
  have v (x) (hx : x ∈ D) (y) (hy : y ∈ D) : matrix F x y = 0 := by
    rcases slots_mem D hx hy with hv|hv
    · exact z _ hv
    exact (hf.sym x y).trans (z _ hv)
  have hd : Zero G (diag F) := h _ (hf.lin_tangent hz) (fun x hx => v x hx x hx)
  have rows (x) (hx : x ∈ D) : Zero G (matrix F x) :=
    h _ (hf.col_tangent (v x hx x hx)) (v x hx)
  intro x hx y hy
  exact h _ (hf.col_tangent (hd x hx)) (fun a ha => (hf.sym x a).trans (rows a ha x hx)) y hy


open P1.Dynamic

theorem Form.Block.count (h : Form.Block T (List.finRange t) V d) (nd : r.Nodup)
    (charge : ∀ i ∈ r, ∃ x ∈ V, ∃ y ∈ V, Spot T i x y) :
    r.length ≤ d+1 := by
  let s := List.finRange t
  let pass := fun (i : Fin t) (F : Data n) =>
    Valid T s F ∧ ∀ x ∈ V, ∀ y ∈ V, Spot T i x y → matrix F x y = 0
  let hit := fun (i : Fin t) (F : Data n) =>
    Valid T s F ∧ ∃ x ∈ V, ∃ y ∈ V, Spot T i x y ∧ matrix F x y ≠ 0
  have h₀ := valid_closed T s
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    obtain ⟨x,hx,y,hy,p,z⟩ := hf.2
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,x,hx,y,hy,p,?_⟩
    change matrix f x y + c * matrix g x y ≠ 0
    rw [hg.2 x hx y hy p,Rat.mul_zero,Rat.add_zero]
    exact z
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,fun _ _ _ _ _ => rfl⟩,?_⟩
    intro f g c hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    intro x hx y hy p
    change matrix f x y + c * matrix g x y = 0
    rw [hg.2 _ hx _ hy p,hf.2 _ hx _ hy p,Rat.mul_zero,Rat.add_zero]
  have val (i j : Fin t) (x y) (p : Spot T i x y) :
      matrix (feature (row T j)) x y = 0 ↔ j ≠ i := by
    rw [Ne,←p j]
    cases hr : T.w j x <;> cases hu : T.w j y <;>
      simp [matrix,feature,row,bit,hr,hu] <;> grind
  have tri : Tri pass hit r (fun i => feature (row T i)) := by
    intro i hi
    obtain ⟨x,hx,y,hy,p⟩ := charge i hi
    have ok := square T (List.mem_finRange i)
    exact ⟨⟨ok,x,hx,y,hy,p,fun e => (val _ _ _ _ p).mp e rfl⟩,
      fun j _ hj => ⟨ok,fun _ _ _ _ q => (val _ _ _ _ q).mpr (by omega)⟩⟩

  obtain ⟨L,fee,kill⟩ := h
  obtain ⟨l,F,_,_,len,hf,hz⟩ := clear_tri pass hit closed add r nd _ tri (none::L)
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    obtain ⟨valid,x,hx,y,hy,_,no⟩ := (hf i hi).1
    exact no (kill _ valid (hz _ hi _ List.mem_cons_self)
      (fun j h => hz _ hi _ (List.mem_cons_of_mem _ h)) x hx y hy)
  rw [empty,List.length_nil,List.length_cons] at len
  omega
