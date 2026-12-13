import StarUniform
namespace Erasure.Star
open P1.Dynamic Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

variable {D : List (Fin n)}
variable {L : List (Fin n)}
theorem project (y : Fin k → Fin n) (cut c : Fin k)
    (read : ∀ i, i ≠ cut → y i ∈ L) (chart : ChartOn T s L D)
    (gen : ∀ i, i ≠ cut → ∃ f, Space T s f ∧ f (y i) ≠ 0 ∧
      ∀ j, i ≠ c → j ≠ cut → j ≠ i → f (y j)=0) :
    k ≤ D.length + 1 := by
  classical
  let p : Fin k := ⟨0,Nat.lt_of_le_of_lt (Nat.zero_le _) c.isLt⟩
  let a (i : Fin k) := if i=p then c else if i=c then p else i
  have turn (i) : a (a i) = i := by unfold a;split <;> grind
  have inj {i j} (h : a i=a j) : i=j := (turn i).symm.trans ((congrArg a h).trans (turn j))
  let z (i) := y (a i)
  let pass := fun (i : Fin k) (f : Fin n → Rat) => Space T s f ∧ f (z i) = 0
  let hit := fun (i : Fin k) (f : Fin n → Rat) => Space T s f ∧ f (z i) ≠ 0
  have h₀ := space_closed T s
  have add (i f g u) (hf : hit i f) (hg : pass i g) : hit i (axpy f g u) := by
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,rfl⟩,?_⟩
    intro f g u hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  let H := (List.finRange k).erase (a cut)
  have off (i) (hi : i ∈ H) : a i ≠ cut :=
    fun e => (P1.Ordered.indices k).not_mem_erase (((turn i).symm.trans (congrArg a e)) ▸ hi)
  have pick (i : Fin k) : ∃ f, i ∈ H → hit i f ∧ ∀ j ∈ H, j < i → pass j f := by
    by_cases hi : i∈H
    · obtain ⟨f,hf,u,v⟩ := gen _ (off _ hi)
      refine ⟨f,fun _ => ⟨⟨hf,u⟩,?_⟩⟩
      intro j hj ne
      have no : a i ≠ c := by
        intro e
        have eq := inj (i:=i) (j:=p) (by simpa [show a p=c by simp [a]] using e)
        subst i
        exact Nat.not_lt_zero _ ne
      exact ⟨hf,v _ no (off _ hj) (fun h => (Fin.ne_of_lt ne) (inj h))⟩
    exact ⟨fun _ => 0,fun g => False.elim (hi g)⟩
  have tri : Tri pass hit H (fun i => Classical.choose (pick i)) :=
    fun i hi => Classical.choose_spec (pick i) hi
  obtain ⟨l,Y,_,sub,len,hf,hz⟩ := clear_tri pass hit closed add _
    ((P1.Ordered.indices k).erase (a cut)) _ tri D
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    exact (hf i hi).1.2 (chart _ (hf i hi).1.1 (hz _ hi) _ (read (a i) (off _ (sub hi))))
  rw [empty,List.length_nil,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange] at len
  omega

theorem pivot2 (N : Packing F s) (hs : Sparse T s)
    (k8 : k=8) (near : Anchor.bin k ≤ N.rows.length+4) (i j : Fin k) :
    ∃ x, N.link i x ∧ N.link j x := by
  obtain ⟨L,_,ll,m,_⟩ := N.fringe hs near [i,j]
  simp only [List.length_cons,List.length_nil] at ll
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos (show 0<L.length by omega)
  exact ⟨x,(m _ hx).2 _ (by simp),(m _ hx).2 _ (by simp)⟩

end Packing
end Erasure.Star
