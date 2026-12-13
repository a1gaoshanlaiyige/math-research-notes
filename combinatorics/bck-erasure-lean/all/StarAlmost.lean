import StarAbsent
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E : List (Edge n)}



def DoubleAccess {F : Fan T d} (N : Compact F s) :=
  ∀ x i j, x ≠ i → x ≠ j → i ≠ j → (∃ r, N.hit x i r) ∨ ∃ r, N.hit x j r

theorem Packing.almost {F : Fan T d} (p : Packing F s) (hs : Sparse T s)
    (near : Anchor.bin d ≤ p.rows.length+1) (enough : 7 ≤ d) :
    ∃ N : Compact F s, DoubleAccess N ∧ ∃ x, N.CompleteAway x := by
  obtain ⟨N,eq⟩ := p.compact hs (M:=1) near (by omega) enough
  have gap {x i : Fin d} (ne : x ≠ i) (no : ¬ ∃ r, N.hit x i r) :
      N.CompleteAway x ∧ ∀ j, x ≠ j → i ≠ j → ∃ r, N.hit x j r := by
    rw [eq] at no
    obtain ⟨L,nd,len,mem,h⟩ := p.fringe hs (M:=1) near [x]
    have off : x ∉ L := fun hx => (mem x hx).1 (by simp)
    have lost : i ∉ L := fun hi => no ((mem i hi).2 x (by simp))
    have nr : (x::i::L).Nodup :=
      List.nodup_cons.mpr ⟨by simp [off,ne],List.nodup_cons.mpr ⟨lost,nd⟩⟩
    have u := size_of_subset nr (show x::i::L ⊆ List.finRange d from fun _ _ => List.mem_finRange _)
    simp only [List.length_cons,List.length_nil,List.length_finRange] at u len
    constructor
    · intro j l a b c
      rw [eq]
      exact h (by simp;omega) (by simpa) (by simpa) c
    intro j a b
    rw [eq]
    by_cases e : j ∈ L
    · exact (mem _ e).2 x (by simp)
    have nt : (j::x::i::L).Nodup := List.nodup_cons.mpr ⟨by simp [e,Ne.symm a,Ne.symm b],nr⟩
    have v := size_of_subset nt (show j::x::i::L ⊆ List.finRange d from fun _ _ => List.mem_finRange _)
    simp only [List.length_cons,List.length_finRange] at v
    omega
  refine ⟨N,fun x i j a b c => (Classical.em _).elim Or.inl (fun no => Or.inr ((gap a no).2 _ b c)),?_⟩
  by_cases q : ∃ x i, x ≠ i ∧ ¬ ∃ r, N.hit x i r
  · obtain ⟨x,i,ne,no⟩ := q
    exact ⟨x,(gap ne no).1⟩
  exact ⟨⟨0,by omega⟩,fun {_ _} _ _ ij => Classical.byContradiction fun no => q ⟨_,_,ij,no⟩⟩

theorem Compact.pair_rank {F : Fan T d} (N : Compact F s)
    (hs : Sparse T s) (tw : DoubleAccess N)
    (cut : Fin d) (read : ∀ i, i ≠ cut → N.oriented i ∈ K)
    (chart : ChartOn T s K D) : d ≤ D.length+1 := by
  have bits {i j : Fin d} {r} (p : N.hit i j r) (x : Fin d) :
      T.w r (N.oriented x) = true ↔ x=i ∨ x=j := by
    have on := (N.oriented_spot hs p r).mpr rfl
    constructor
    · intro h
      by_cases a : x=i
      · exact .inl a
      by_cases b : x=j
      · exact .inr b
      rcases tw x i j a b (N.diff p) with ⟨u,q⟩|⟨u,q⟩
      · have r' := (N.oriented_spot hs q r).mp ⟨h,on.1⟩
        subst u
        exact .inr (N.apart (N.flip q) p)
      have r' := (N.oriented_spot hs q r).mp ⟨h,on.2⟩
      subst u
      exact .inl (N.apart (N.flip q) (N.flip p))
    rintro (rfl|rfl)
    · exact on.1
    exact on.2
  let pass := fun (i : Fin d) (f : Fin n → Rat) => Space T s f ∧ f (N.oriented i) = 0
  let hit := fun (i : Fin d) (f : Fin n → Rat) => Space T s f ∧ f (N.oriented i) ≠ 0
  have h₀ := space_closed T s
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have closed (i) : Closed (pass i) := by
    refine ⟨⟨h₀.1,rfl⟩,?_⟩
    intro f g c hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    simp only [axpy,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  let L := (List.finRange d).erase cut
  have off (i) (hi : i ∈ L) : i ≠ cut :=
    fun e => (List.Nodup.not_mem_erase (P1.Ordered.indices d)) (e ▸ hi)
  have pick (i : Fin d) : ∃ f, i ∈ L → hit i f ∧ ∀ j ∈ L, j < i → pass j f := by
    obtain ⟨x,nx,hx⟩ := N.pivot [i,cut] (by simp)
    obtain ⟨r,p⟩ := hx i (by simp)
    obtain ⟨u,q⟩ := hx cut (by simp)
    refine ⟨axpy (row T r) (row T u) (-1),?_⟩
    intro hi
    have a := Space.diff (N.edge p).1 (N.edge q).1 T
    refine ⟨⟨a,?_⟩,?_⟩
    · simp [axpy,row,bit,bits p,bits q,off i hi,N.diff p,Rat.add_zero]
    intro j hj ji
    refine ⟨a,?_⟩
    by_cases eq : j=x <;> simp [axpy,row,bit,bits p,bits q,off j hj,Ne.symm (show i ≠ j by omega),eq] <;> grind
  have tri : Tri pass hit L (fun i => Classical.choose (pick i)) :=
    fun i hi => Classical.choose_spec (pick i) hi
  obtain ⟨l,Y,_,sub,len,hf,hz⟩ := clear_tri pass hit closed add _
    ((P1.Ordered.indices d).erase cut) _ tri D
  have empty : l = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    exact (hf i hi).1.2 (chart _ (hf i hi).1.1 (hz _ hi) _ (read i (off _ (sub hi))))
  rw [empty,List.length_nil,List.length_erase_of_mem (List.mem_finRange _),List.length_finRange] at len
  omega
theorem Indexing.avoid_almost (I : Indexing T G E z d) (P : Pool T G E)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Compact I.fan s}
    {x : Fin d} (full : N.CompleteAway x)
    (short : A.length+1 < d) : ∃ cut, ∀ B ∈ A, ∀ b, I.pair cut b ∉ B := by
  classical
  apply Classical.byContradiction
  intro bad
  have existsB (i) : ∃ B ∈ A, ∃ b, I.pair i b ∈ B := by
    apply Classical.byContradiction
    intro fail
    exact bad ⟨i,fun B hB b h => fail ⟨B,hB,b,h⟩⟩
  have size : ((List.finRange d).erase x).length ≤ A.length := by
    apply disjoint_charge _ _ (fun i B => B ∈ A ∧ ∃ b, I.pair i b ∈ B) ((P1.Ordered.indices d).erase x)
    · intro i _
      obtain ⟨B,hB,h⟩ := existsB i
      exact ⟨B,hB,hB,h⟩
    rintro i hi j hj B ⟨hB,a,h₁⟩ ⟨_,b,h₂⟩
    apply Classical.byContradiction
    intro ne
    obtain ⟨r,p⟩ := full (by intro h;exact (List.Nodup.not_mem_erase (P1.Ordered.indices d)) (h ▸ hi)) (by intro h;exact (List.Nodup.not_mem_erase (P1.Ordered.indices d)) (h ▸ hj)) ne
    obtain ⟨hr,u,v,sp⟩ := N.edge p
    have away := his.clean B hB _ h₁ _ h₂ (fun e => ne (I.arm_eq P e))
    have := hs.force hr sp (I.fan.line_at i u) (I.fan.line_at j v)
      (I.fan.either i u a) (I.fan.either j v b) (ban:=[]) (by simp)
      (fun r hr _ => away r hr)
    simp at this
  rw [List.length_erase_of_mem (List.mem_finRange _),List.length_finRange] at size
  omega

theorem Indexing.almost_saved (I : Indexing T G E z d) (P : Pool T G E) (hz : z ∈ G)
    {A : List (List (Fin n))} (his : History T (List.finRange t) s A)
    (hs : Sparse T s) {N : Compact I.fan s}
    (tw : DoubleAccess N) {x : Fin d} (full : N.CompleteAway x) (short : A.length+1 < d) :
    2*d + A.length ≤ n := by
  obtain ⟨cut,ok⟩ := I.avoid_almost P his hs full short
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
  have rank := N.pair_rank hs tw cut read c
  omega

end Erasure.Star
#print axioms Erasure.Star.Indexing.almost_saved
