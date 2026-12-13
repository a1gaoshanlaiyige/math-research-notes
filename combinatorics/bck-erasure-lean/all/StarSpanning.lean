import StarCircuit
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit
open scoped Classical

theorem frontier (P : Pool T G E) (cc : Connected T (window T G))
    (nv : V.Nodup) (sub : V ⊆ window T G) (pos : 0<V.length)
    (inc : L ⊆ E) (back : Back E L V) (need : ¬(window T G ⊆ V ∧ L=[])) :
    ∃ e ∈ L, ∃ x ∈ V, ∃ a b, ArmAt T G e x a b := by
  by_cases full : window T G ⊆ V
  · have p := List.length_pos_iff.mpr (show L ≠ [] from fun h => need ⟨full,h⟩)
    obtain ⟨e,he⟩ := List.exists_mem_of_length_pos p
    obtain ⟨x,a,b,A⟩ := (P.mem _).mp (inc he)
    exact ⟨_,he,_,full (in_window.mpr ⟨A.hx,A.mutable_col P⟩),_,_,A⟩
  obtain ⟨x,hx,a,ha,na,b,hb,l⟩ := cc.cross _ nv sub pos full
  obtain ⟨hx',i,ix⟩ := in_window.mp (sub hx)
  obtain ⟨ha',j,ja⟩ := in_window.mp ha
  have ne : x≠a := fun e => na (e ▸ hx)
  have xb : x≠b := by
    rintro rfl
    have g := l j
    cases h : T.w j x <;> simp [one,h,ja] at g
  have ab : a≠b := by
    rintro rfl
    have g := l i
    cases h : T.w i a <;> simp [one,h,ix] at g
  have A : ArmAt T G (tri x a b) x a b :=
    ⟨hx',ha',(in_window.mp hb).1,ne,xb,ab,l,fun _ => Iff.rfl⟩
  have e : tri x a b∈L :=
    Classical.byContradiction fun n =>
      na (back _ ((P.mem _).mpr A.hits) n _ A.rotate.here)
  exact ⟨_,e,_,hx,_,_,A⟩

theorem advance (P : Pool T G E) (A : ArmAt T G e x a b)
    (hx : x∈V) (nv : V.Nodup) (sub : V ⊆ window T G)
    (back : Back E L V) (_nl : L.Nodup) :
    ∃ W, W.Nodup ∧ W ⊆ window T G ∧ V ⊆ W ∧ Back E (L.erase e) W ∧
      W.length+(fee V e a).length+(fee V e b).length = V.length+2 := by
  classical
  have next (W) (nw : W.Nodup) (inc : V ⊆ W) (cov : ∀ v ∈ W, v∈V ∨ v=a ∨ v=b)
      (ha : a∈W) (hb : b∈W)
      (price : W.length+(fee V e a).length+(fee V e b).length = V.length+2) :
      ∃ W, W.Nodup ∧ W ⊆ window T G ∧ V ⊆ W ∧ Back E (L.erase e) W ∧
        W.length+(fee V e a).length+(fee V e b).length = V.length+2 := by
    refine ⟨W,nw,?_,inc,?_,price⟩
    · intro v hv
      rcases cov v hv with h|rfl|rfl
      · exact sub h
      · exact in_window.mpr ⟨A.ha,A.rotate.mutable_col P⟩
      exact in_window.mpr ⟨A.hb,A.rotate.rotate.mutable_col P⟩
    intro f hf absent v fv
    by_cases fe : f=e
    · subst f
      rcases (A.mark _).mp fv with rfl|rfl|rfl
      · exact inc hx
      · exact ha
      exact hb
    exact inc (back _ hf (fun h => absent ((List.mem_erase_of_ne fe).mpr h)) _ fv)
  have h := A.ab
  by_cases ha : a∈V <;> by_cases hb : b∈V
  · exact next V nv (List.Subset.refl _) (fun _ e => .inl e) ha hb (by simp [fee_size,ha,hb])
  · exact next (b::V) (by simp [hb,nv]) (by simp) (by simp;grind) (by simp [ha]) (by simp)
      (by simp [fee_size,ha,hb])
  · exact next (a::V) (by simp [ha,nv]) (by simp) (by simp;grind) (by simp) (by simp [hb])
      (by simp [fee_size,ha,hb])
  exact next (a::b::V) (by simp [ha,hb,h,nv]) (by simp) (by simp;grind) (by simp) (by simp)
    (by simp [fee_size,ha,hb])

theorem chart {V : List (Fin n)} {L : List (Edge n)} (P : Pool T G E) (cc : Connected T (window T G))
    (nv : V.Nodup) (sub : V ⊆ window T G) (pos : 0<V.length)
    (inc : L ⊆ E) (back : Back E L V) (nl : L.Nodup) :
    ∃ H, Decode E L H ∧ H.length+(window T G).length ≤ 2*L.length+V.length := by
  classical
  by_cases done : window T G ⊆ V ∧ L=[]
  · have l := size_of_subset cc.nd done.1
    rw [done.2]
    exact ⟨[],fun _ _ _ _ _ _ no => False.elim (List.not_mem_nil no),by simpa⟩
  obtain ⟨e,he,x,hx,a,b,A⟩ := frontier P cc nv sub pos inc back done
  obtain ⟨W,nw,sw,vw,h,c⟩ := advance P A hx nv sub back nl
  have w := size_of_subset nv vw
  obtain ⟨H,f,sz⟩ := chart P cc nw sw (by omega) ((List.erase_subset (a:=e)).trans inc) h (nl.erase e)
  refine ⟨_,f.forward back A,?_⟩
  rw [List.length_append,List.length_append]
  rw [List.length_erase_of_mem he] at sz
  have := List.length_pos_of_mem he
  omega
termination_by L.length
decreasing_by rw [List.length_erase_of_mem he];have := List.length_pos_of_mem he;omega

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.chart
