import StarSixStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice

theorem plain_drop {r : List (Fin t)} {D : List (Fin n)} (nd : r.Nodup) (chart : ChartOn T r (List.finRange n) D)
    (lo : D.length + 1 < r.length) :
    ∃ s : List (Fin t), s.Nodup ∧ s ⊆ r ∧ (∀i∈s, ¬ Plain T i) ∧
      ∃ F, ChartOn T s (List.finRange n) F ∧ r.length+F.length ≤ s.length+D.length := by
  by_cases h : ∃ i ∈ r, Plain T i
  · obtain ⟨i,hi,b⟩ := h
    have non : 1 < r.length := by omega
    obtain ⟨B,p⟩ := b.toll hi (show r.erase i ⊆ r from List.erase_subset)
      nd.not_mem_erase (by rw [List.length_erase_of_mem hi];omega) nd
    obtain ⟨F,c,l⟩ := p _ _ (fun _ _ => List.mem_finRange _) chart
    have len := List.length_erase_of_mem hi
    obtain ⟨s,ns,sub,good,A,ca,ma⟩ := plain_drop (nd.erase i) c (by omega)
    exact ⟨s,ns,sub.trans List.erase_subset,good,A,ca,by omega⟩
  exact ⟨r,nd,List.Subset.refl _,fun i hi p => h ⟨_,hi,p⟩,_,chart,by omega⟩
termination_by r.length
decreasing_by rw [List.length_erase_of_mem hi];omega

theorem unplain (J : Arena T U G) (i : Fin t) (h : ¬Plain T i) :
    ∃ x∈G, ∃ y∈G, Spot T i x y ∧ Link T U x y := by
  rcases J.reps.row i with ⟨x,_,a,_,b,_,l⟩|hg
  · exact False.elim (h (.inl ⟨_,_,_,l⟩))
  obtain ⟨g⟩ := hg
  have hr := J.inside g h
  exact ⟨_,hr,_,g.link _ J.shut hr,g.spot,Form.link g⟩

theorem cover_bound (J : Arena T U G) (chart : ChartOn T s G D) (nd : s.Nodup)
    (good : ∀i∈s,¬ Plain T i) : s.length ≤ Anchor.bin (D.length+1)+1 := by
  obtain ⟨L,cap,done⟩ := charge U chart
  classical
  let v := fun i => if h : i ∈ s then
    some (Classical.choose (unplain J i (good i h)),
      Classical.choose (Classical.choose_spec (unplain J i (good i h))).2)
    else (none : Slot n)
  let pass := fun i (F : Data n) => Valid T s F ∧ F (v i) = 0
  let hit := fun i (F : Data n) => Valid T s F ∧ F (v i) ≠ 0
  have h₀ := valid_closed T s
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,rfl⟩,?_⟩
    intro f g b hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    rw [axpy,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    rw [axpy,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have read (i) (hi : i∈s) : ∃ x∈G, ∃ y∈G, Spot T i x y ∧ Link T U x y ∧ v i=some (x,y) := by
    have a := Classical.choose_spec (unplain J i (good i hi))
    have b := Classical.choose_spec a.2
    exact ⟨_,a.1,_,b.1,b.2.1,b.2.2,dif_pos hi⟩
  have sp (i) (hi : i∈s) (j) : feature (row T j) (v i)=0 ↔ j ≠ i := by
    obtain ⟨x,_,y,_,p,_,e⟩ := read i hi
    rw [e,Ne,←p j]
    cases hx : T.w j x <;> cases hy : T.w j y <;> simp [feature,row,bit,hx,hy] <;> grind
  have tri : Tri pass hit s (fun i => feature (row T i)) := by
    intro i hi
    exact ⟨⟨square T hi,fun e => ((sp i hi i).mp e) rfl⟩,
      fun j hj lt => ⟨square T hi,(sp j hj i).mpr (by omega)⟩⟩
  obtain ⟨r,F,_,_,len,hf,hz⟩ := clear_tri pass hit closed add s nd _ tri (none::L)
  have empty : r = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    have h := (hf i hi).1
    have e := hz i hi none List.mem_cons_self
    apply h.2
    by_cases live : i∈s
    · obtain ⟨x,a,y,b,_,link,p⟩ := read i live
      rw [p]
      exact done _ h.1 e (fun x hx => hz _ hi _ (List.mem_cons_of_mem none hx)) _ a _ b link
    simpa [v,live] using e
  rw [empty,List.length_nil,List.length_cons] at len
  omega

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.cover_bound
