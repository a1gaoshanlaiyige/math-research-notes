import StarHarvest

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}



theorem Indexing.avoid_three (I : Indexing T G E z d) (P : Pool T G E)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Packing I.fan s}
    (d8 : d=8) (near : Anchor.bin d ≤ N.rows.length+4)
    (short : A.length ≤ 3) (c : Fin d) :
    ∃ cut, c ≠ cut ∧ ∀ B ∈ A, ∀ b, I.pair cut b ∉ B := by
  classical
  apply Classical.byContradiction
  intro bad
  obtain ⟨H,bd,mem⟩ := N.holes hs near
  have size : 4*((List.finRange d).erase c).length ≤ H.length+6*A.length := by
    apply Packing.cluster ((P1.Ordered.indices d).erase c) A
      (fun B j => ∃ b, I.pair j b ∈ B)
    · intro i hi
      have ne : c ≠ i := fun e => (P1.Ordered.indices d).not_mem_erase (e.symm ▸ hi)
      exact Classical.byContradiction (fun e => bad ⟨i,ne,fun B hb b g => e ⟨B,hb,b,g⟩⟩)
    rintro B hB i _ j _ ne ⟨a,h₁⟩ ⟨b,h₂⟩
    apply mem _ _ ne
    rintro ⟨r,p⟩
    obtain ⟨hr,u,v,sp⟩ := Packing.ticket p
    have away := his.clean B hB _ h₁ _ h₂ (fun e => ne (I.arm_eq P e))
    have := hs.force hr sp (I.fan.line_at i u) (I.fan.line_at j v)
      (I.fan.either i u a) (I.fan.either j v b) (ban:=[]) (by simp)
      (fun r hr _ => away r hr)
    simp at this
  rw [List.length_erase_of_mem (List.mem_finRange _),List.length_finRange] at size
  omega

theorem Indexing.loose_saved (I : Indexing T G E z d) (P : Pool T G E) (hz : z ∈ G)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Packing I.fan s}
    (d8 : d=8) (near : Anchor.bin d ≤ N.rows.length+4)
    (short : A.length ≤ 3) : 2*d + A.length ≤ n := by
  obtain ⟨c,pc⟩ : ∃ i : Fin d, (∀ j, i≠j → N.link i j) ∨ N.onlyOne := by
    rcases N.star_or_sparse hs d8 near with ⟨i,h⟩|h
    · exact ⟨i,.inl h⟩
    exact ⟨⟨0,by omega⟩,.inr h⟩
  obtain ⟨cut,ne,ok⟩ := I.avoid_three P his hs d8 near short c
  let K := without (List.finRange n) [I.pair cut false,I.pair cut true]
  let W := without (List.finRange n) (z::I.leaves)
  let D := (z::((List.finRange d).erase cut).map (fun i => I.pair i false)) ++ W
  have hz' := I.expose P hz
  have eq := omit_len (P1.Ordered.indices n) hz'.nd (fun _ _ => List.mem_finRange _)
  change (z::I.leaves).length + W.length = (List.finRange n).length at eq
  rw [List.length_cons,I.len,List.length_finRange] at eq
  have hd : D.length + d + 1 = n := by
    simp only [D,List.length_append,List.length_cons,List.length_map,
      List.length_erase_of_mem (List.mem_finRange _),List.length_finRange]
    omega
  have sub (B) (hB : B ∈ A) : B ⊆ K := by
    intro x hx
    refine omitted.mpr ⟨List.mem_finRange _,?_⟩
    intro h
    rcases (show x = I.pair cut false ∨ x = I.pair cut true by simpa using h) with rfl|rfl
    · exact ok B hB false hx
    exact ok B hB true hx
  have chart : ChartOn T (List.finRange t) K D := by
    intro f hf he x hx
    have hez : f z = 0 := he z (List.mem_append.mpr (.inl List.mem_cons_self))
    by_cases g : x ∈ z::I.leaves
    · rcases List.mem_cons.mp g with rfl|h
      · exact hez
      obtain ⟨i,_,h⟩ := List.mem_flatMap.mp h
      have diff : i ≠ cut := fun e => (omitted.mp hx).2 (e ▸ h)
      have fe : f (I.pair i false) = 0 := he _ (List.mem_append.mpr (.inl
        (List.mem_cons_of_mem _ (List.mem_map.mpr
          ⟨i,(List.mem_erase_of_ne diff).mpr (List.mem_finRange _),rfl⟩))))
      obtain rfl|rfl := (show x = I.pair i false ∨ x = I.pair i true by simpa using h)
      · exact fe
      have q := hf.sum (I.valid i).line
      grind
    exact he _ (List.mem_append.mpr (.inr (omitted.mpr ⟨List.mem_finRange _,g⟩)))
  obtain ⟨F,ch,price⟩ := his.drop K D sub chart
  have read (i) (off : i ≠ cut) (b) : I.fan.endp i b ∈ K := by
    refine omitted.mpr ⟨List.mem_finRange _,?_⟩
    change I.pair i b ∉ [I.pair cut false,I.pair cut true]
    simp only [List.mem_cons,List.not_mem_nil,or_false]
    exact fun e => e.elim (fun h => off (I.arm_eq P h)) (fun h => off (I.arm_eq P h))
  have rank : d ≤ F.length+1 := by
    rcases pc with a|b
    · exact N.radial hs d8 near a cut ne read ch
    exact N.crossed hs d8 near b cut read ch
  omega
end Erasure.Star
#print axioms Erasure.Star.Indexing.loose_saved
