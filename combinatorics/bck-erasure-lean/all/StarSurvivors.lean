import StarRecord
import StarFringe
import StarNeighborhood

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


theorem Indexing.arm_eq (I : Indexing T G E z d) (P : Pool T G E)
    {i j : Fin d} {a b : Bool} (e : I.pair i a = I.pair j b) : i=j := by
  have h (x : Fin d) (u : Bool) : I.edge x (I.pair x u) ∧ z ≠ I.pair x u := by
    cases u
    · exact ⟨(I.valid x).rotate.here,(I.valid x).xa⟩
    exact ⟨(I.valid x).rotate.rotate.here,(I.valid x).xb⟩
  have hj := (h j b).1
  rw [←e] at hj
  exact I.injective _ _ (P.sep.unique (I.valid i).hits (I.valid j).hits
    (I.valid i).here (h i a).1 (I.valid j).here hj (h i a).2)

theorem Packing.complete {F : Fan T d} (p : Packing F s) (hs : Sparse T s)
    (near : Anchor.bin d ≤ p.rows.length) (enough : 7 ≤ d) :
    ∃ N : Compact F s, ∀ i j, i ≠ j → ∃ r, N.hit i j r := by
  obtain ⟨N,eq⟩ := p.compact hs (M:=0) near (by omega) enough
  refine ⟨N,?_⟩
  intro i j ne
  rw [eq]
  obtain ⟨L,nd,len,mem,_⟩ := p.fringe hs (M:=0) near [i]
  by_cases h : j ∈ L
  · exact (mem j h).2 i (by simp)
  have no : i ∉ L := fun hi => (mem i hi).1 (by simp)
  have nr : (i::j::L).Nodup :=
    List.nodup_cons.mpr ⟨by simp [no,ne],List.nodup_cons.mpr ⟨h,nd⟩⟩
  have u := size_of_subset nr (show i::j::L ⊆ List.finRange d from fun _ _ => List.mem_finRange _)
  simp only [List.length_cons,List.length_nil,List.length_finRange] at u len
  omega

theorem Compact.star_rank {F : Fan T d} (N : Compact F s)
    (hs : Sparse T s) (full : ∀ i j, i ≠ j → ∃ r, N.hit i j r)
    (cut : Fin d) (read : ∀ i, i ≠ cut → N.oriented i ∈ K)
    (chart : ChartOn T s K D) : d ≤ D.length+1 := by
  have bits {i j : Fin d} {r} (p : N.hit i j r) (x : Fin d) :
      T.w r (N.oriented x) = true ↔ x=i ∨ x=j := by
    have on := (N.oriented_spot hs p r).mpr rfl
    constructor
    · intro h
      by_cases a : x=i
      · exact .inl a
      obtain ⟨u,q⟩ := full i x (Ne.symm a)
      have e := (N.oriented_spot hs q r).mp ⟨on.1,h⟩
      subst u
      exact .inr (N.apart q p)
    rintro (rfl|rfl)
    · exact on.1
    exact on.2
  let pass := fun (i : Fin d) (f : Fin n → Rat) => Space T s f ∧ f (N.oriented i) = 0
  let hit := fun (i : Fin d) (f : Fin n → Rat) => Space T s f ∧ f (N.oriented i) ≠ 0
  have h₀ := space_closed T s
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,rfl⟩,?_⟩
    intro f g c hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  let L := (List.finRange d).erase cut
  have off (i) (hi : i ∈ L) : i ≠ cut :=
    fun e => (List.Nodup.not_mem_erase (P1.Ordered.indices d)) (e ▸ hi)
  have pick (i : Fin d) : ∃ f, i ∈ L → hit i f ∧ ∀ j ∈ L, j < i → pass j f := by
    obtain ⟨x,nx,hx⟩ := N.pivot [i,cut] (by simp)
    obtain ⟨r,p⟩ := hx i (by simp)
    obtain ⟨u,q⟩ := hx cut (by simp)
    refine ⟨axpy (row T r) (row T u) (-1),?_⟩
    intro hi
    have a := Space.diff (N.edge p).1 (N.edge q).1 T
    refine ⟨⟨a,?_⟩,?_⟩
    · simp [axpy,row,bit,bits p,bits q,off i hi,N.diff p,Rat.add_zero]
    intro j hj ji
    refine ⟨a,?_⟩
    by_cases eq : j=x <;> simp [axpy,row,bit,bits p,bits q,off j hj,Ne.symm (show i ≠ j by omega),eq] <;> grind
  have tri : Tri pass hit L (fun i => Classical.choose (pick i)) :=
    fun i hi => Classical.choose_spec (pick i) hi
  obtain ⟨l,Y,_,sub,len,hf,hz⟩ := clear_tri pass hit closed add _
    ((P1.Ordered.indices d).erase cut) _ tri D
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    exact (hf i hi).1.2 (chart _ (hf i hi).1.1 (hz _ hi) _ (read i (off _ (sub hi))))
  rw [empty,List.length_nil,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange] at len
  omega
end Erasure.Star

#print axioms Erasure.Star.Compact.star_rank
