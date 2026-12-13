import StarSevenRows
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


/-- The inactive star has only one possible row once the last coordinate
has been recovered. This uses the original table, including column repeats. -/
theorem Indexing.cost_centre (test : Tested T) (I : Indexing T G E z d)
    (P : Pool T G E) (hz : z ∈ G) {h : Nat} (budget : n ≤ 2*d+1+h) (small : h≤1) :
    ∃ s D, s.Nodup ∧ t ≤ s.length+1+h ∧ ChartOn T s (List.finRange n) D ∧ D.length=d := by
  have e := I.expose P hz
  have len : (z::I.leaves).length = 2*d+1 := by rw [List.length_cons,I.len]
  obtain ⟨r,nr,p,F,c,_,eq⟩ := test.project e.nd e.chart
  specialize eq (by omega)
  subst F
  let X := (List.finRange d).map (fun i => I.pair i false)
  have live (i) (on : T.w i z = true) (x) (hx : x ∈ X) : T.w i x = false := by
    obtain ⟨a,_,rfl⟩ := List.mem_map.mp hx
    exact ((I.adj P).mp (I.leaf a false)).off P on
  have only (i) (hi : i ∈ r) (zi : T.w i z = true)
      (j) (hj : j ∈ r) (zj : T.w j z = true) : i=j := by
    have killed : Zero I.basis (axpy (row T i) (row T j) (-1)) := by
      intro x hx
      rcases List.mem_cons.mp hx with rfl | hx
      · simp [axpy,row,bit,zi,zj] <;> grind
      simp [axpy,row,bit,live _ zi x hx,live _ zj x hx] <;> grind
    apply T.unique
    funext x
    have f := c _ (Space.diff hi hj T) killed x (List.mem_finRange _)
    cases ix : T.w i x <;> cases jx : T.w j x <;>
      simp [axpy,row,bit,ix,jx] at f ⊢ <;> grind
  let s := keep r (fun i => T.w i z=false)
  have ns : s.Nodup := List.filter_sublist.nodup nr
  have sub : s ⊆ r := List.filter_sublist.subset
  have u : (without r s).length ≤ 1 := by
    have act (i) (hi : i ∈ without r s) : i ∈ r ∧ T.w i z=true := by
      obtain ⟨hr,off⟩ := omitted.mp hi
      exact ⟨hr,by cases v:T.w i z; exact False.elim (off (kept.mpr ⟨hr,v⟩));rfl⟩
    by_cases g : (without r s).length=0
    · omega
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (show 0 < (without r s).length by omega)
    have h := size_of_subset (omit_nd s nr) (show without r s ⊆ [i] by
      intro j hj
      exact List.mem_singleton.mpr (only j (act j hj).1 (act j hj).2 i (act i hi).1 (act i hi).2))
    simpa using h
  have size := omit_len nr ns sub
  refine ⟨s,X,ns,by omega,?_,by simp [X]⟩
  intro f hf hx
  apply c f (hf.restrict sub)
  intro x h
  rcases List.mem_cons.mp h with eq | h
  · subst x
    exact hf (fun g => g z) 0 (fun _ _ _ => rfl)
      (fun i hi => by simp [row,bit,(kept.mp (show i∈s from hi)).2])
  exact hx _ h

end Erasure.Star
#print axioms Erasure.Star.Indexing.cost_centre
