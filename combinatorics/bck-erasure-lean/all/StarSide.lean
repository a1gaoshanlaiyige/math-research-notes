import StarScope

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

/-- A clique of projected witnesses can be counted *alongside* the
private products on all rows. The ordering matters: the extra rows
need only be detectable against each other. -/
theorem Form.Block.ordered (h : Form.Block T (List.finRange t) V d)
    (k : Nat) (a : Fin k → Fin t)
    (charge : ∀ i : Fin k, ∃ x ∈ V, ∃ y ∈ V, T.w (a i) x = true ∧ T.w (a i) y = true ∧
       ∀ j : Fin k, i < j → ¬(T.w (a j) x = true ∧ T.w (a j) y = true)) :
    k ≤ d+1 := by
  let s := List.finRange t
  let hitSpot := fun (i : Fin k) x y => T.w (a i) x = true ∧ T.w (a i) y = true ∧
       ∀ j : Fin k, i < j → ¬(T.w (a j) x = true ∧ T.w (a j) y = true)
  let pass := fun (i : Fin k) (F : Data n) =>
    Valid T s F ∧ ∀ x ∈ V, ∀ y ∈ V, hitSpot i x y → matrix F x y = 0
  let hit := fun (i : Fin k) (F : Data n) =>
    Valid T s F ∧ ∃ x ∈ V, ∃ y ∈ V, hitSpot i x y ∧ matrix F x y ≠ 0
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
  have val (i : Fin k) (x y) :
      matrix (feature (row T (a i))) x y ≠ 0 ↔ T.w (a i) x = true ∧ T.w (a i) y = true := by
    cases hr : T.w (a i) x <;> cases hu : T.w (a i) y <;>
      simp [matrix,feature,row,bit,hr,hu]
  have tri : Tri pass hit (List.finRange k) (fun i => feature (row T (a i))) := by
    intro i _
    obtain ⟨x,hx,y,hy,p⟩ := charge i
    have ok := square T (List.mem_finRange (a i))
    exact ⟨⟨ok,x,hx,y,hy,p,(val _ _ _).mpr ⟨p.1,p.2.1⟩⟩,
      fun j _ hj => ⟨ok,fun _ _ _ _ q => Classical.byContradiction (fun ne => q.2.2 i hj ((val _ _ _).mp ne))⟩⟩
  obtain ⟨L,fee,kill⟩ := h
  obtain ⟨l,F,_,_,len,hf,hz⟩ := clear_tri pass hit closed add _ (P1.Ordered.indices k) _ tri (none::L)
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    obtain ⟨valid,x,hx,y,hy,_,no⟩ := (hf i hi).1
    exact no (kill _ valid (hz _ hi _ List.mem_cons_self)
      (fun j h => hz _ hi _ (List.mem_cons_of_mem _ h)) x hx y hy)
  rw [empty,List.length_nil,List.length_cons,List.length_finRange] at len
  omega

end Erasure.Star
#print axioms Erasure.Star.Form.Block.ordered
