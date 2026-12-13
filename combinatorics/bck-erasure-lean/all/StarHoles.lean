import StarRateEight
import StarBarrierEight
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Packing
variable {Fan0 : Fan T d} {N : List (Fin d × Fin d)}

theorem charge_rows {α β : Type} {L : List α} (nd : L.Nodup)
    (M : List β) (p : β → α) (a : Nat)
    (cover : ∀ i ∈ L, a ≤ (keep M fun u => p u=i).length) :
    L.length*a ≤ M.length := by
  classical
  induction L generalizing M with
  | nil => simp
  | cons i L ih =>
    obtain ⟨no,nl⟩ := List.nodup_cons.mp nd
    let parts := keep M fun u => p u=i
    let rest := M.filter fun u => !decide (p u=i)
    have bd : parts.length + rest.length = M.length := filter_split _ _
    have first : a ≤ parts.length := cover i List.mem_cons_self
    have tail : L.length*a ≤ rest.length := by
      apply ih nl
      intro j hj
      have ne : j ≠ i := fun e => no (e ▸ hj)
      have same : (keep rest fun u => p u=j) = (keep M fun u => p u=j) := by
        unfold keep rest
        rw [List.filter_filter]
        congr 1
        funext u
        by_cases e : p u=j <;> simp [e,ne]
      rw [same]
      exact cover j (List.mem_cons_of_mem _ hj)
    rw [List.length_cons,Nat.add_mul,Nat.one_mul]
    omega

theorem diagonal {L : List (Fin d)} (nd : L.Nodup)
    (miss : ∀ i ∈ L, ∀ j ∈ L, i ≠ j → (i,j) ∈ N) :
    L.length*(L.length-1) ≤ N.length := by
  apply charge_rows nd N Prod.fst
  intro i hi
  rw [← List.length_erase_of_mem hi]
  apply disjoint_charge _ _ (fun j u => j = u.2) (nd.erase i)
  · intro j hj
    have ne : i ≠ j := fun e => nd.not_mem_erase (e.symm ▸ hj)
    have m := miss i hi j ((List.mem_erase_of_ne ne.symm).mp hj) ne
    exact ⟨(i,j),kept.mpr ⟨m,rfl⟩,rfl⟩
  exact fun _ _ _ _ _ a b => a.trans b.symm

theorem cluster {L : List (Fin d)} {α : Type} (nd : L.Nodup)
    (A : List α) (p : α → Fin d → Prop)
    (cover : ∀ i ∈ L, ∃ a ∈ A, p a i)
    (miss : ∀ a ∈ A, ∀ i ∈ L, ∀ j ∈ L, i ≠ j → p a i → p a j → (i,j) ∈ N) :
    4*L.length ≤ N.length+6*A.length := by
  classical
  induction A generalizing N L with
  | nil =>
    have empty : L = [] := List.eq_nil_iff_forall_not_mem.mpr (fun i hi => by
      obtain ⟨a,u,_⟩ := cover i hi
      simp at u)
    simp [empty]
  | cons a A ih =>
    let S := keep L (p a)
    let head := keep N fun u => u.1 ∈ S
    let tail := N.filter fun u => !(@decide (u.1 ∈ S) (Classical.propDecidable _))
    have split : head.length + tail.length = N.length := filter_split _ _
    have nds : S.Nodup := List.filter_sublist.nodup nd
    have le := omit_len nd nds (show S ⊆ L from List.filter_sublist.subset)
    have own : S.length*(S.length-1) ≤ head.length := by
      apply diagonal nds
      intro i x j y ne
      exact kept.mpr ⟨miss _ List.mem_cons_self _ (kept.mp x).1 _ (kept.mp y).1 ne
        (kept.mp x).2 (kept.mp y).2,x⟩
    have rhs : 4*(without L S).length ≤ tail.length+6*A.length := by
      apply ih (omit_nd S nd)
      · intro i hi
        obtain ⟨b,h,u⟩ := cover i (omitted.mp hi).1
        have b' : b ≠ a := by
          rintro rfl
          exact (omitted.mp hi).2 (kept.mpr ⟨(omitted.mp hi).1,u⟩)
        exact ⟨b,(List.mem_cons.mp h).resolve_left b',u⟩
      intro b hb i hi j hj ne u v
      exact List.mem_filter.mpr ⟨miss _ (List.mem_cons_of_mem _ hb) _ (omitted.mp hi).1 _
        (omitted.mp hj).1 ne u v,by simp [(omitted.mp hi).2]⟩
    have small : 4*S.length ≤ head.length+6 := by
      by_cases h : 5 ≤ S.length
      · have e := Nat.mul_le_mul_left S.length (show 4 ≤ S.length-1 by omega)
        rw [Nat.mul_comm _ 4] at e
        omega
      have h' : S.length=0 ∨ S.length=1 ∨ S.length=2 ∨ S.length=3 ∨ S.length=4 := by omega
      rcases h' with g|g|g|g|g <;> rw [g] at own ⊢ <;> omega
    rw [List.length_cons]
    omega

theorem holes (P : Packing Fan0 s) (hs : Sparse T s) {M : Nat}
    (near : Anchor.bin d ≤ P.rows.length+M) :
    ∃ N : List (Fin d × Fin d), N.length ≤ 2*M ∧
      ∀ i j, i ≠ j → (¬∃ r, P.hit i j r) → (i,j) ∈ N := by
  classical
  let R := List.finRange d
  let L := Anchor.box R R
  let used (a : Fin d × Fin d) := decide (∃ r, P.hit a.1 a.2 r)
  let pos := L.filter used
  let neg := L.filter (fun a => !used a)
  have total : pos.length + neg.length = d*d := by
    rw [show pos.length + neg.length = _ from filter_split L used]
    simp [L,R,Anchor.box_size]
  have pos_cost : 2 * P.rows.length ≤ pos.length := by
    let up (a : Fin d × Fin d) := decide (a.1 < a.2)
    have each (b : Bool) :
        P.rows.length ≤ (pos.filter (fun a => up a == b)).length := by
      apply disjoint_charge _ _ (fun r a => P.hit a.1 a.2 r) P.nd
      · intro r hr
        have e : P.hit (P.left r) (P.right r) r := ⟨hr,.inl ⟨rfl,rfl⟩⟩
        have point {i j} (hi : P.hit i j r) (hu : decide (i < j) = b) :
            ∃ a ∈ pos.filter (fun a => up a == b), P.hit a.1 a.2 r := by
          exact ⟨(i,j),List.mem_filter.mpr
            ⟨List.mem_filter.mpr ⟨in_square i j,decide_eq_true ⟨r,hi⟩⟩,by simp [up,hu]⟩,hi⟩
        have ne := P.ne _ hr
        by_cases h : P.left r < P.right r
        · cases b
          · exact point (flip e) (by simp [show ¬P.right r < P.left r by omega])
          exact point e (by simp [h])
        cases b
        · exact point e (by simp [h])
        exact point (flip e) (by simp [show P.right r < P.left r by omega])
      intro i _ j _ a hi hj
      exact Fan0.unique hs (ticket hi).1 (ticket hi).2 (ticket hj).2
    have a := each true
    have b := each false
    simp only [beq_true,beq_false] at a b
    change P.rows.length ≤ (pos.filter up).length at a
    have := filter_split pos up
    omega
  have nd : R.Nodup := P1.Ordered.indices d
  let same (a : Fin d × Fin d) := decide (a.1 = a.2)
  have diag : R.length ≤ (neg.filter same).length := by
    apply disjoint_charge _ _ (fun i a => i = a.2) nd
    · intro i _
      have miss : ¬∃ r, P.hit i i r := fun ⟨_,e⟩ => diff e rfl
      exact ⟨(i,i),List.mem_filter.mpr
        ⟨List.mem_filter.mpr ⟨in_square i i,by simp [used,miss]⟩,by simp [same]⟩,rfl⟩
    intro _ _ _ _ _ h₁ h₂
    exact h₁.trans h₂.symm
  let N := neg.filter (fun a => !same a)
  have eq : (neg.filter same).length + N.length = neg.length := filter_split neg same
  simp only [R,List.length_finRange] at diag
  have := bin_eq d
  refine ⟨N,by omega,?_⟩
  intro i j ne miss
  exact List.mem_filter.mpr ⟨List.mem_filter.mpr ⟨in_square i j,by simp [used,miss]⟩, by simp [same,ne]⟩

end Packing
end Erasure.Star
