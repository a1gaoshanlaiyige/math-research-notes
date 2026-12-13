import StarSixHub
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}


/-- On a tested table, a lone exterior coordinate costs at most one
row; on what remains its tangent is determined by at most two interior
letters. Repeated occurrences of the exterior letter are permitted. -/
theorem Tested.last_two (test : Tested T) (nd : G.Nodup) (h : n ≤ G.length+1) :
    ∃ (r : List (Fin t)) (B : List (Fin n)), r.Nodup ∧ t ≤ r.length+(n-G.length) ∧ B.length ≤ 2 ∧ Independent T r B ∧
      ∀ f, Space T r f → (∀ y∈B, y ∈ G → f y=0) → ∀ x, x ∉ G → f x=0 := by
  by_cases gap : ∃ x : Fin n, x ∉ G
  · obtain ⟨x,hx⟩ := gap
    have size := size_of_subset (List.nodup_cons.mpr ⟨hx,nd⟩)
      (show x::G ⊆ List.finRange n from fun _ _ => List.mem_finRange _)
    rw [List.length_cons,List.length_finRange] at size
    have inside : ∀ y, y≠x → y∈G := by
      intro y ne
      apply Classical.byContradiction;intro no
      have b := size_of_subset (show (y::x::G).Nodup by simp [ne,no,hx,nd])
        (show y::x::G ⊆ List.finRange n from fun _ _ => List.mem_finRange _)
      rw [List.length_cons,List.length_cons,List.length_finRange] at b
      omega
    rcases test x with none|⟨a,b,i,p⟩
    · refine ⟨List.finRange t,[],P1.Ordered.indices _,by simp,by simp,by simp [Independent],?_⟩
      intro f hf _ y hy
      have eq : y=x := Classical.byContradiction fun e => hy (inside _ e)
      rw [eq]; exact fixed_tangent T none hf
    let r := (List.finRange t).erase i
    refine ⟨r,[a,b],(P1.Ordered.indices t).erase _,?_,by simp,?_,?_⟩
    · unfold r
      rw [List.length_erase_of_mem (List.mem_finRange _),List.length_finRange]
      omega
    · intro u hu v hv ne j hj both
      have diff : j ≠ i := fun e => (List.Nodup.not_mem_erase (P1.Ordered.indices _)) (e ▸ hj)
      have q := p j diff
      simp at hu hv
      rcases hu with rfl|rfl <;> rcases hv with rfl|rfl <;>
        unfold one at q <;> grind
    intro f hf hz y hy
    have eq : y=x := Classical.byContradiction fun e => hy (inside _ e)
    rw [eq]
    have line : Holds T r (total x a b) 1 := by
      intro j hj
      have ne : j ≠ i := fun e => (List.Nodup.not_mem_erase (P1.Ordered.indices _)) (e ▸ hj)
      exact (total_one x a b T j).mpr (p j ne)
    have q := hf _ _ (total_hom _ _ _) line
    unfold total at q
    have ha : a≠x → f a=0 := fun e => hz _ (by simp) (inside _ e)
    have hb : b≠x → f b=0 := fun e => hz _ (by simp) (inside _ e)
    by_cases ea : a=x <;> by_cases eb : b=x <;> grind
  exact ⟨List.finRange t,[],P1.Ordered.indices _,by simp,by simp,by simp [Independent],
    fun _ _ _ x hx => False.elim (gap ⟨x,hx⟩)⟩

theorem Indexing.base_rows (test : Tested T) (I : Indexing T G E z d)
    (P : Pool T G E) (hz : z ∈ G) {h : Nat} (budget : n ≤ 2*d+1+h) (small : h≤1) :
    ∃ (s : List (Fin t)) (D B : List (Fin n)), s.Nodup ∧ t ≤ s.length+1+h ∧ ChartOn T s (List.finRange n) D ∧ D.length=d ∧
      (∀ i∈s,T.w i z=false) ∧ B.length ≤ 2 ∧ Independent T s B ∧
      ∀ f, Space T s f → (∀ y∈B, y ∈ z::I.leaves → f y=0) → ∀ x, x ∉ z::I.leaves → f x=0 := by
  have e := I.expose P hz
  have len : (z::I.leaves).length = 2*d+1 := by rw [List.length_cons,I.len]
  obtain ⟨r,B,nr,p,sz,ind,loc⟩ := test.last_two e.nd (by omega)
  have c : ChartOn T r (List.finRange n) I.basis := by
    intro f hf h0 x hx
    have van := e.chart f (hf.restrict (fun _ _ => List.mem_finRange _)) h0
    by_cases g : x ∈ z::I.leaves
    · exact van _ g
    exact loc _ hf (fun _ _ g => van _ g) _ g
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
  refine ⟨s,X,B,ns,by omega,?_,by simp [X],fun _ hi => (kept.mp hi).2,sz,fun x hx y hy ne j hj => ind x hx y hy ne j (sub hj),fun _ hf => loc _ (hf.restrict sub)⟩
  intro f hf hx
  apply c f (hf.restrict sub)
  intro x h
  rcases List.mem_cons.mp h with eq | h
  · subst x
    exact hf (fun g => g z) 0 (fun _ _ _ => rfl)
      (fun i hi => by simp [row,bit,(kept.mp (show i∈s from hi)).2])
  exact hx _ h

end Erasure.Star
#print axioms Erasure.Star.Indexing.base_rows
