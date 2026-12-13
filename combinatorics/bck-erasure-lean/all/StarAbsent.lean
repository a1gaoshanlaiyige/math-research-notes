import StarSurvivors

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}


theorem Indexing.avoid (I : Indexing T G E z d) (P : Pool T G E)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Compact I.fan s}
    (full : ∀ i j, i ≠ j → ∃ r, N.hit i j r)
    (short : A.length < d) : ∃ cut, ∀ B ∈ A, ∀ b, I.pair cut b ∉ B := by
  classical
  apply Classical.byContradiction
  intro bad
  have existsB (i) : ∃ B ∈ A, ∃ b, I.pair i b ∈ B := by
    apply Classical.byContradiction
    intro fail
    exact bad ⟨i,fun B hB b h => fail ⟨B,hB,b,h⟩⟩
  have size : (List.finRange d).length ≤ A.length := by
    apply disjoint_charge _ _ (fun i B => B ∈ A ∧ ∃ b, I.pair i b ∈ B) (P1.Ordered.indices d)
    · intro i _
      obtain ⟨B,hB,h⟩ := existsB i
      exact ⟨B,hB,hB,h⟩
    rintro i _ j _ B ⟨hB,a,h₁⟩ ⟨_,b,h₂⟩
    apply Classical.byContradiction
    intro ne
    obtain ⟨r,p⟩ := full i j ne
    obtain ⟨hr,u,v,sp⟩ := N.edge p
    have away := his.clean B hB _ h₁ _ h₂ (fun e => ne (I.arm_eq P e))
    have := hs.force hr sp (I.fan.line_at i u) (I.fan.line_at j v)
      (I.fan.either i u a) (I.fan.either j v b) (ban:=[]) (by simp)
      (fun r hr _ => away r hr)
    simp at this
  rw [List.length_finRange] at size
  omega

theorem Indexing.standalone (I : Indexing T G E z d) (P : Pool T G E)
    (hz : z ∈ G) : ∃ D, ChartOn T (List.finRange t) (List.finRange n) D ∧
      D.length+d=n := by
  let W := without (List.finRange n) (z::I.leaves)
  have h := I.expose P hz
  have eq := omit_len (P1.Ordered.indices n) h.nd (fun _ _ => List.mem_finRange _)
  refine ⟨I.basis ++ W,?_,?_⟩
  · intro f hf he x hx
    by_cases g : x ∈ z::I.leaves
    · exact h.chart f hf (fun _ hb => he _ (List.mem_append.mpr (.inl hb))) x g
    exact he _ (List.mem_append.mpr (.inr (omitted.mpr ⟨hx,g⟩)))
  change (z::I.leaves).length + W.length = (List.finRange n).length at eq
  simp only [List.length_cons,List.length_finRange,I.len,Indexing.basis,
    List.length_map,List.length_append] at eq ⊢
  omega

theorem Indexing.saved (I : Indexing T G E z d) (P : Pool T G E) (hz : z ∈ G)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Compact I.fan s}
    (full : ∀ i j, i ≠ j → ∃ r, N.hit i j r) (short : A.length < d) :
    2*d + A.length ≤ n := by
  obtain ⟨cut,ok⟩ := I.avoid P his hs full short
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
    have := N.wide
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
  obtain ⟨F,c,price⟩ := his.drop K D sub chart
  have read (i) (ne : i ≠ cut) : N.oriented i ∈ K := by
    refine omitted.mpr ⟨List.mem_finRange _,?_⟩
    change I.pair i (N.sign i) ∉ [I.pair cut false,I.pair cut true]
    simp only [List.mem_cons,List.not_mem_nil,or_false]
    exact fun e => e.elim (fun h => ne (I.arm_eq P h)) (fun h => ne (I.arm_eq P h))
  have rank := N.star_rank hs full cut read c
  omega
end Erasure.Star

#print axioms Erasure.Star.Indexing.saved
