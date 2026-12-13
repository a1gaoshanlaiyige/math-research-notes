import StarSixRadial
import StarSixBase
import StarSixSole
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}


namespace Indexing
variable (I : Indexing T G E z 6)

/-- Among the other five axes, at most two touch a jointly absent set,
and at most two more are needed to reconstruct the exterior bit. -/
theorem open_cut (P : Pool T G E)
    (N : Packing I.fan s) (hs : Sparse T s)
    (near : Anchor.bin 6 ≤ N.rows.length+2)
    (c : Fin 6) (sz : B.length ≤ 2) (ind : Independent T s X) :
    ∃ cut, c≠cut ∧ (∀ b, I.pair cut b ∉ B) ∧ (∀ b, I.pair cut b ∉ X) := by
  classical
  obtain ⟨L,bd,miss⟩ := N.holes hs near
  let A (W : List (Fin n)) := keep (List.finRange 6) fun i => ∃ b, I.pair i b ∈ W
  have nd (W : List (Fin n)) : (A W).Nodup := List.filter_sublist.nodup (P1.Ordered.indices 6)
  have ba : (A B).length ≤ B.length := by
    apply disjoint_charge _ _ (fun i y => ∃ b, I.pair i b = y) (nd B)
    · intro i hi
      obtain ⟨b,hb⟩ := (kept.mp hi).2
      exact ⟨_,hb,b,rfl⟩
    rintro i _ j _ _ ⟨u,rfl⟩ ⟨v,e⟩
    exact (I.arm_eq P e).symm
  have xx : (A X).length * ((A X).length-1) ≤ L.length := by
    apply Packing.diagonal (nd X)
    intro i hi j hj ne
    apply miss i j ne
    rintro ⟨r,p⟩
    obtain ⟨a,h₁⟩ := (kept.mp hi).2
    obtain ⟨b,h₂⟩ := (kept.mp hj).2
    obtain ⟨hr,u,v,sp⟩ := Packing.ticket p
    have away := ind _ h₁ _ h₂ (fun e => ne (I.arm_eq P e))
    have := hs.force hr sp (I.fan.line_at i u) (I.fan.line_at j v)
      (I.fan.either i u a) (I.fan.either j v b) (ban:=[]) (by simp)
      (fun r hr _ => away r hr)
    simp at this
  have ax : (A X).length ≤ 2 := by
    apply Nat.le_of_not_gt
    intro gt
    have := Nat.mul_le_mul (show 3≤(A X).length by omega) (show 2≤(A X).length-1 by omega)
    omega
  apply Classical.byContradiction
  intro no
  have sub : List.finRange 6 ⊆ c :: (A B ++ A X) := by
    intro i hi
    apply Classical.byContradiction
    intro miss
    simp only [List.mem_cons,List.mem_append,not_or] at miss
    exact no ⟨i,Ne.symm miss.1,fun b hb => miss.2.1 (kept.mpr ⟨hi,b,hb⟩),
      fun b hb => miss.2.2 (kept.mpr ⟨hi,b,hb⟩)⟩
  have := size_of_subset (P1.Ordered.indices 6) sub
  rw [List.length_cons,List.length_append,List.length_finRange] at this
  omega

theorem no_loss (P : Pool T G E)
    (N : Packing I.fan s) (hs : Sparse T s)
    (near : Anchor.bin 6 ≤ N.rows.length+2)
    (zero : ∀ i∈r,T.w i z=false) (sz : B.length ≤ 2)
    (loc : ∀ f, Space T r f → (∀ y∈B, y ∈ z::I.leaves → f y=0) → ∀ x, x ∉ z::I.leaves → f x=0)
    (A : List (List (Fin n))) (his : History T r s A) (one : A.length ≤ 1) :
    r.length ≤ s.length := by
  cases A with
  | nil => simpa using his.cost
  | cons X rest =>
    have nil : rest=[] := List.length_eq_zero_iff.mp (by rw [List.length_cons] at one;omega)
    subst rest
    obtain ⟨c,com⟩ := N.hub6 hs rfl near
    obtain ⟨cut,ne,bcut,xcut⟩ := I.open_cut P N hs near c sz (his.clean X (by simp))
    let K := without (List.finRange n) [I.pair cut false,I.pair cut true]
    let D := ((List.finRange 6).erase cut).map (fun i => I.pair i false)
    have dlen : D.length=5 := by
      simp only [D,List.length_map,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange]
    have stays (x : Fin n) (no : ∀ b, x ≠ I.pair cut b) : x∈K :=
      omitted.mpr ⟨List.mem_finRange _,by simp [no]⟩
    have noX : ∀ Y∈[X],Y⊆K := by
      intro Y hy v hv
      have eq := List.mem_singleton.mp hy
      subst Y
      exact stays _ (fun b e => xcut b (e ▸ hv))
    have ax : ChartOn T r K D := by
      intro f hf hd x hx
      have van : ∀ y∈K, y∈z::I.leaves → f y=0 := by
        intro y hy g
        have off : f z=0 := hf (fun g => g z) 0 (fun _ _ _ => rfl)
          (fun i hi => by simp [row,bit,zero _ hi])
        rcases List.mem_cons.mp g with eq|l
        · rw [eq]; exact off
        obtain ⟨i,_,h⟩ := List.mem_flatMap.mp l
        have diff : i ≠ cut := fun e => (omitted.mp hy).2 (e ▸ h)
        have fe : f (I.pair i false) = 0 := hd _ (List.mem_map.mpr
          ⟨i,(List.mem_erase_of_ne diff).mpr (List.mem_finRange _),rfl⟩)
        obtain rfl|rfl := (show y = I.pair i false ∨ y = I.pair i true by simpa using h)
        · exact fe
        have q := hf.sum (I.valid i).line
        grind
      by_cases g : x∈z::I.leaves
      · exact van _ hx g
      exact loc _ hf (fun y hy => van y (stays _ (fun b e => bcut b (e ▸ hy)))) x g
    obtain ⟨D',chart,low⟩ := his.drop K D noX ax
    have six := N.radial6 hs rfl near com cut ne
      (fun i h b => stays _ (fun _ e => h (I.arm_eq P e))) chart
    simp only [List.length_cons,List.length_nil] at low
    omega

end Indexing
end Erasure.Star
#print axioms Erasure.Star.Indexing.no_loss
