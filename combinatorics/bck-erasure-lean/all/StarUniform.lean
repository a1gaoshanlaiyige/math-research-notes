import StarSign
namespace Erasure.Star
open Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

theorem consistent (N : Packing F s) (hs : Sparse T s)
    (k8 : k=8) (near : Anchor.bin k ≤ N.rows.length + 4)
    (i : Fin k) (own : (∀ j, i≠j → N.link i j) ∨ N.onlyOne) :
    ∃ a, ∀ j, N.link i j → N.sig i j = a := by
  classical
  obtain ⟨H,bd,miss⟩ := N.holes hs near
  let L := (List.finRange k).erase i
  have len : L.length = 7 := by
    simp only [L,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange];omega
  have nd : L.Nodup := (P1.Ordered.indices k).erase i
  have off (x) (h : x ∈ L) : i≠x := fun e => (P1.Ordered.indices k).not_mem_erase (e.symm ▸ h)
  by_cases full : ∀ j, i≠j → N.link i j
  · obtain ⟨a,u⟩ := same_sign nd hs (fun x h => full _ (off _ h)) (.inl len)
      (H:=H) (by omega) (fun x _ y _ e h => miss x y e h)
    refine ⟨a,?_⟩
    rintro j ⟨r,h⟩
    exact u _ ((List.mem_erase_of_ne (diff h).symm).mpr (List.mem_finRange _))
  have tw := own.resolve_left full
  simp only [Classical.not_forall] at full
  obtain ⟨v,ne,no⟩ := full
  have vm : v∈L := (List.mem_erase_of_ne ne.symm).mpr (List.mem_finRange _)
  let C := L.erase v
  have nc : C.Nodup := nd.erase v
  have le : C.length = 6 := by rw [show C=L.erase v from rfl,List.length_erase_of_mem vm,len]
  have off' (x) (h : x∈C) : i≠x := off _ (List.erase_subset h)
  have see (x) (h : x∈C) : N.link i x :=
    (tw i v x ne (off' x h) (fun e => nd.not_mem_erase (e.symm ▸ h))).resolve_left no
  let H' := (H.erase (i,v)).erase (v,i)
  have ndif : (v,i) ≠ (i,v) := fun h => ne (Prod.mk.inj h).2
  have shown := (List.mem_erase_of_ne ndif).mpr (miss v i ne.symm (fun g => no (symmetry g)))
  have bh : H'.length ≤ 2*C.length - 6 := by
    rw [show H'=(H.erase (i,v)).erase (v,i) from rfl,List.length_erase_of_mem shown,
      List.length_erase_of_mem (miss _ _ ne no)]
    omega
  have missing (x) (hx : x ∈ C) (y) (hy : y ∈ C) (ne : x≠y) (no : ¬N.link x y) :
      (x,y)∈H' := by
    have l : (x,y) ≠ (v,i) := fun g => off' _ hy (Prod.mk.inj g).2.symm
    have r : (x,y) ≠ (i,v) := fun g => off' _ hx (Prod.mk.inj g).1.symm
    exact (List.mem_erase_of_ne l).mpr ((List.mem_erase_of_ne r).mpr (miss _ _ ne no))
  obtain ⟨a,u⟩ := same_sign nc hs see (.inr ⟨le,tw⟩) bh missing
  refine ⟨a,?_⟩
  rintro j ⟨r,h⟩
  exact u _ ((List.mem_erase_of_ne (show j ≠ v by rintro rfl;exact no ⟨r,h⟩)).mpr
    ((List.mem_erase_of_ne (diff h).symm).mpr (List.mem_finRange _)))

end Packing

end Erasure.Star
#print axioms Erasure.Star.Packing.consistent
