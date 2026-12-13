import StarPlainGrid
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Packing
variable {H : Fan T d}

theorem room_three (a b : Fin d) (nz : ∃ j ∈ s, T.w j H.z=false)
    (nd : r.Nodup) (out : ∀ i ∈ r, i ∉ s) (ev : ∀ i ∈ r, H.Edge a b i) :
    r.length ≤ 3 := by
  obtain ⟨j,hj,off⟩ := nz
  have sel (i : Fin d) : ∃ x, T.w j (H.endp i x)=true := by
    cases h : T.w j (H.endp i false)
    · exact ⟨true,(H.line i).other off h⟩
    exact ⟨false,h⟩
  obtain ⟨x,hx⟩ := sel a
  obtain ⟨y,hy⟩ := sel b
  let all := [(false,false),(false,true),(true,false),(true,true)]
  have every (a b : Bool) : (a,b) ∈ all := by cases a <;> cases b <;> decide
  have size : r.length ≤ (all.erase (x,y)).length := by
    apply disjoint_charge _ _ (fun i p => Spot T i (H.endp a p.1) (H.endp b p.2)) nd
    · intro i hi
      obtain ⟨u,v,h⟩ := ev i hi
      have ne : (u,v) ≠ (x,y) := by
        rintro eq
        obtain ⟨rfl,rfl⟩ := Prod.mk.inj eq
        exact out _ hi ((h j).mp ⟨hx,hy⟩ ▸ hj)
      exact ⟨(u,v),(List.mem_erase_of_ne ne).mpr (every u v),h⟩
    exact fun _ _ _ _ _ e f => Spot.only e f
  rw [List.length_erase_of_mem (every x y)] at size
  exact size

theorem one_hole (p : Packing H s) (hs : Sparse T s)
    (near : Anchor.bin d ≤ p.rows.length + 1) (pos : 0 < p.rows.length)
    (full : p.rows.length ≤ Anchor.bin d) (nd : r.Nodup) (out : ∀ i ∈ r, i ∉ s)
    (ev : ∀ i ∈ r, ∃ a b, a ≠ b ∧ H.Edge a b i) :
    p.rows.length + r.length ≤ Anchor.bin d + 2 := by
  -- This step receives the elementary bound from the original packing.
  by_cases no : r=[]
  · rw [no,List.length_nil];omega
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr no)
  obtain ⟨a,b,dif,hit⟩ := ev _ hi
  have fresh {i : Fin t} (hi : i∈r) {a b} (h : H.Edge a b i) :
      ¬∃ j, p.hit a b j := by
    rintro ⟨j,g⟩
    obtain ⟨sj,sp⟩ := ticket g
    exact out _ hi (H.unique hs sj sp h ▸ sj)
  have small : p.rows.length < Anchor.bin d := by
    apply Nat.lt_of_not_ge
    intro le
    obtain ⟨R,lr,q⟩ := p.holes hs (M:=0) le
    have h := List.length_pos_of_mem (q a b dif (fresh hi hit))
    omega
  obtain ⟨R,lr,q⟩ := p.holes hs (M:=1) near
  have ab := q a b dif (fresh hi hit)
  obtain ⟨x,y,pair⟩ := hit
  have ba := q b a dif.symm (fresh hi ⟨y,x,pair.flip⟩)
  have cap : R ⊆ [(a,b),(b,a)] := by
    intro t ht
    apply Classical.byContradiction
    intro ht'
    have ds : [t,(a,b),(b,a)].Nodup := List.nodup_cons.mpr ⟨ht',by simp [dif]⟩
    have m := size_of_subset ds (show [t,(a,b),(b,a)] ⊆ R by simp [ht,ab,ba])
    simp only [List.length_cons,List.length_nil] at m
    omega
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨u,v,o⟩ := p.edge j hj
  have arg : ∃ j ∈ s, T.w j H.z=false :=
    ⟨j,p.sub hj,(H.line_at _ u).blocked ((o j).mpr rfl).1⟩
  have same (j) (hj : j∈r) : H.Edge a b j := by
    obtain ⟨l,g,ne,h⟩ := ev _ hj
    have eq := cap (q l g ne (fresh hj h))
    simp only [List.mem_cons,List.not_mem_nil,or_false,Prod.mk.injEq] at eq
    rcases eq with ⟨rfl,rfl⟩|⟨rfl,rfl⟩
    · exact h
    obtain ⟨l,g,k⟩ := h
    exact ⟨g,l,k.flip⟩
  have := room_three _ _ arg nd out same
  omega
end Packing
end Erasure.Star
#print axioms Erasure.Star.Packing.one_hole
