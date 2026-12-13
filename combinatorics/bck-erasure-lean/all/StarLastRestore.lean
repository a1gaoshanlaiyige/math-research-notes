import StarLastPeel
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
variable {Q : List (Fin t)}
/-- On the boundary r=2D, packing D-1 sponsors leaves two rows.
Every further initial row can be restored while keeping a four-row,
rank-two table. In particular, the partners have to be distinct:
erasing a duplicate partner would have saved one row. -/
theorem restore (J : Arena T U G) (nd : r.Nodup) (c : ChartOn T r G D)
    (clear : ∀i∈r,¬Plain T i) (p : Fin t → Fin t) (nq : Q.Nodup) (inc : Q ⊆ r)
    (spon : ∀i∈Q, p i∉Q ∧ Sponsor T G i (p i))
    (big : 2*D.length ≤ r.length) (eq : Q.length+1=D.length) (lo : 2≤D.length) :
    ∃ s, s⊆r ∧ s.length=2 ∧ s.Nodup ∧
      ∀ x∈r, ∃ v F, v.Nodup ∧ v ⊆ r ∧ 4 ≤ v.length ∧
        ChartOn T v G F ∧ F.length≤2 ∧ s ⊆ v ∧ x∈v := by
  obtain ⟨s,F,ns,sr,l,ch,fee,keep,away⟩ := strip nd c p nq inc spon (by omega)
  have bound := Invoice.cover_bound J ch ns (fun _ h => clear _ (sr h))
  have top := Anchor.bin_mono (show F.length+1 ≤ 2 by omega)
  rw [show Anchor.bin 2=1 by decide] at top
  have plen : s.length=2 := by omega
  have inj (i) (hi:i∈Q) (j) (hj:j∈Q) (same:p j=p i) : j=i := by
    apply Classical.byContradiction
    intro ne
    have sub : r ⊆ Q ++ (Q.erase i).map p ++ s := by
      intro x hx
      by_cases a : x∈Q
      · exact List.mem_append.mpr (.inl (List.mem_append.mpr (.inl a)))
      by_cases b : x∈Q.map p
      · apply List.mem_append.mpr
        left
        apply List.mem_append.mpr
        right
        obtain ⟨k,hk,e⟩ := List.mem_map.mp b
        by_cases z : k=i
        · subst k
          exact List.mem_map.mpr ⟨_,(List.mem_erase_of_ne ne).mpr hj,same.trans e⟩
        exact List.mem_map.mpr ⟨_,(List.mem_erase_of_ne z).mpr hk,e⟩
      exact List.mem_append.mpr (.inr (keep _ hx a b))
    have v := size_of_subset nd sub
    rw [List.length_append,List.length_append,List.length_map,List.length_erase_of_mem hi] at v
    omega
  refine ⟨s,sr,plen,ns,?_⟩
  intro x hx
  obtain ⟨i,hi,yes⟩ : ∃ i∈Q,x∉Q.erase i ∧ x∉(Q.erase i).map p := by
    by_cases a : x∈Q
    · refine ⟨x,a,nq.not_mem_erase,?_⟩
      intro bad
      obtain ⟨j,hj,h⟩ := List.mem_map.mp bad
      exact (spon _ (List.erase_subset hj)).1 (h.symm ▸ a)
    by_cases b : x∈Q.map p
    · obtain ⟨i,hi,h⟩ := List.mem_map.mp b
      refine ⟨i,hi,fun e => a (List.erase_subset e),?_⟩
      intro bad
      obtain ⟨j,hj,val⟩ := List.mem_map.mp bad
      exact nq.not_mem_erase (inj i hi _ (List.erase_subset hj) (val.trans h.symm) ▸ hj)
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (show 0<Q.length by omega)
    refine ⟨i,hi,fun e => a (List.erase_subset e),?_⟩
    intro h
    obtain ⟨j,hj,e⟩ := List.mem_map.mp h
    exact b (List.mem_map.mpr ⟨_,List.erase_subset hj,e⟩)
  have el := List.length_erase_of_mem hi
  obtain ⟨v,B,nv,vr,lv,cb,lg,stay,_⟩ := strip nd c p (nq.erase i)
    (List.erase_subset.trans inc) (fun j h =>
      ⟨fun e => (spon j (List.erase_subset h)).1 (List.erase_subset e),(spon j (List.erase_subset h)).2⟩)
    (by omega)
  refine ⟨_,_,nv,vr,by omega,cb,by omega,?_,stay _ hx yes.1 yes.2⟩
  intro y hy
  apply stay y (sr hy) (fun h => (away _ hy).1 (List.erase_subset h))
  intro h
  obtain ⟨j,hj,e⟩ := List.mem_map.mp h
  exact (away _ hy).2 (List.mem_map.mpr ⟨_,List.erase_subset hj,e⟩)
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.restore
