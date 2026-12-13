import StarProject
namespace Erasure.Star
open Latin P1.Spread Forest P1.Trace Form
variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}
namespace Packing
variable {N : Packing F s} {i j l : Fin k} {p q r : Fin t} {a b c d : Bool}

variable {D L : List (Fin n)}
theorem radial (N : Packing F s) (hs : Sparse T s)
    (k8 : k=8) (near : Anchor.bin k ≤ N.rows.length+4)
    {c : Fin k} (common : ∀ j, c≠j → N.link c j)
    (cut : Fin k) (ne : c≠cut) (read : ∀ i, i ≠ cut → ∀ b, F.endp i b ∈ L)
    (chart : ChartOn T s L D) : k ≤ D.length+1 := by
  classical
  obtain ⟨a,ag⟩ := N.consistent hs k8 near c (.inl common)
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

theorem crossed (N : Packing F s) (hs : Sparse T s)
    (k8 : k=8) (near : Anchor.bin k ≤ N.rows.length+4) (tw : N.onlyOne)
    (cut : Fin k) (read : ∀ i, i ≠ cut → ∀ b, F.endp i b ∈ L)
    (chart : ChartOn T s L D) : k ≤ D.length+1 := by
  classical
  have pick (i : Fin k) := N.consistent hs k8 near i (.inr tw)
  let a (i) := Classical.choose (pick i)
  let y (i) := F.endp i (a i)
  have sigs (i j) (h : N.link i j) : N.sig i j=a i := Classical.choose_spec (pick i) _ h
  have spot {i j r} (p : N.hit i j r) : Spot T r (y i) (y j) := by
    unfold y
    rw [←sigs i j ⟨_,p⟩,←sigs j i ⟨_,flip p⟩]
    exact stand hs p
  have bits {i j : Fin k} {r} (p : N.hit i j r) (x : Fin k) :
      T.w r (y x) = true ↔ x=i ∨ x=j := by
    have on := (spot p r).mpr rfl
    constructor
    · intro h
      by_cases e : x=i
      · exact .inl e
      by_cases b : x=j
      · exact .inr b
      rcases tw x i j e b (diff p) with ⟨u,q⟩|⟨u,q⟩
      · have r' := (spot q r).mp ⟨h,on.1⟩
        subst u
        exact .inr (apart (flip q) p)
      have r' := (spot q r).mp ⟨h,on.2⟩
      subst u
      exact .inl (apart (flip q) (flip p))
    rintro (rfl|rfl)
    · exact on.1
    exact on.2
  apply project y cut cut (fun i u => read _ u _) chart
  intro i hi
  obtain ⟨x,⟨r,p⟩,⟨u,q⟩⟩ := N.pivot2 hs k8 near i cut
  refine ⟨_,Space.diff (ticket p).1 (ticket q).1 T,?_,?_⟩
  · simp [axpy,row,bit,bits p,bits q,hi,diff p,Rat.add_zero]
  intro j _ a b
  by_cases e : j=x <;> simp [axpy,row,bit,bits p,bits q,a,b,e] <;> grind

end Packing
end Erasure.Star
#print axioms Erasure.Star.Packing.radial
#print axioms Erasure.Star.Packing.crossed
