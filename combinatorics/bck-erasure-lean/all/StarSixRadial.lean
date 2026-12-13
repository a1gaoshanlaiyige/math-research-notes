import StarSixUniform
namespace Erasure.Star
open Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

variable {D L : List (Fin n)}

/-- At most two missing unordered pairs touch at most four of six arms. -/
theorem hub6 (N : Packing F s) (hs : Sparse T s) (k6 : k=6)
    (near : Anchor.bin k ≤ N.rows.length+2) :
    ∃ c, ∀ j, c ≠ j → N.link c j := by
  obtain ⟨H,bd,miss⟩ := N.holes hs near
  apply Classical.byContradiction
  intro no
  have num : (List.finRange k).length ≤ H.length := by
    apply disjoint_charge _ H (fun i p => i=p.1) (P1.Ordered.indices k)
    · intro i _
      have h : ∃ j, i≠j ∧ ¬N.link i j := by
        apply Classical.byContradiction
        intro none
        exact no ⟨i,fun j ne => Classical.byContradiction fun e => none ⟨j,ne,e⟩⟩
      obtain ⟨j,ne,off⟩ := h
      exact ⟨(i,j),miss i j ne off,rfl⟩
    exact fun _ _ _ _ _ x y => x.trans y.symm
  rw [List.length_finRange] at num
  omega

theorem consistent6 (N : Packing F s) (hs : Sparse T s) (k6 : k=6)
    (near : Anchor.bin k ≤ N.rows.length+2)
    (i : Fin k) (full : ∀ j, i≠j → N.link i j) :
    ∃ a, ∀ j, N.link i j → N.sig i j = a := by
  classical
  obtain ⟨H,bd,miss⟩ := N.holes hs near
  let L := (List.finRange k).erase i
  have len : L.length = 5 := by
    simp only [L,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange];omega
  have nd : L.Nodup := (P1.Ordered.indices k).erase i
  have off (x) (h : x ∈ L) : i≠x := fun e => (P1.Ordered.indices k).not_mem_erase (e.symm ▸ h)
  obtain ⟨a,u⟩ := all_five nd hs (fun x h => full _ (off _ h)) len
    (H:=H) (by omega) (fun x _ y _ e h => miss x y e h)
  refine ⟨a,?_⟩
  rintro j ⟨r,h⟩
  exact u _ ((List.mem_erase_of_ne (diff h).symm).mpr (List.mem_finRange _))

theorem radial6 (N : Packing F s) (hs : Sparse T s)
    (k6 : k=6) (near : Anchor.bin k ≤ N.rows.length+2)
    {c : Fin k} (common : ∀ j, c≠j → N.link c j)
    (cut : Fin k) (ne : c≠cut) (read : ∀ i, i ≠ cut → ∀ b, F.endp i b ∈ L)
    (chart : ChartOn T s L D) : k ≤ D.length+1 := by
  classical
  obtain ⟨a,ag⟩ := N.consistent6 hs k6 near c common
  let g (i) := if i=c then a else N.sig i c
  let y (i) := F.endp i (g i)
  have spoke (j r) (p : N.hit c j r) : Spot T r (y c) (y j) := by
    have h := stand hs p
    rw [ag _ ⟨r,p⟩] at h
    simp only [y,g,if_neg (diff p).symm]
    exact h
  have exactbit {j r} (e : N.hit c j r) (i : Fin k) :
      T.w r (y i) = true ↔ i=c ∨ i=j := by
    have on := (spoke _ _ e r).mpr rfl
    constructor
    · intro h
      by_cases eq : i=c
      · exact .inl eq
      obtain ⟨u,v⟩ := common i (Ne.symm eq)
      have same := (spoke _ _ v r).mp ⟨on.1,h⟩
      subst u
      exact .inr (apart v e)
    rintro (rfl|rfl)
    · exact on.1
    exact on.2
  obtain ⟨q,hq⟩ := common cut ne
  have z := (ticket hq).1
  apply project y cut c (fun i u => read _ u _) chart
  intro i hi
  by_cases h : i=c
  · subst i
    have sp := spoke _ _ hq
    obtain ⟨v,hv,off⟩ : ∃ v ∈ s, T.w v (y c)=false := by
      apply Classical.byContradiction
      intro no
      have u := hs.force z sp (F.line_at c (g c)) (F.line_at cut (g cut))
        (F.either c (g c) (!(g c))) (F.either cut (g cut) (g cut))
        (ban:=[]) (by simp) (fun v hv _ x => no ⟨_,hv,(F.line_at c _).rotate.blocked x.1⟩)
      simp at u
    refine ⟨_,Space.diff z hv T,?_,fun _ u => False.elim (u rfl)⟩
    simp [axpy,row,bit,((sp q).mpr rfl).1,off,Rat.add_zero]
  obtain ⟨p,hp⟩ := common i (Ne.symm h)
  refine ⟨_,Space.diff (ticket hp).1 z T,?_,?_⟩
  · simp [axpy,row,bit,exactbit hp,exactbit hq,h,hi,Rat.add_zero]
  intro j _ a b
  by_cases e : j=c <;> simp [axpy,row,bit,exactbit hp,exactbit hq,e,a,b] <;> grind


end Packing
end Erasure.Star
#print axioms Erasure.Star.Packing.radial6
