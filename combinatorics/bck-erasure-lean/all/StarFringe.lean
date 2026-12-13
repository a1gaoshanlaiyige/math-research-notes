import StarCompact

namespace Erasure.Star
open Latin P1.Spread

variable {n t k h : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {F : Fan T k}

namespace Compact
variable (N : Compact F s)

noncomputable def label : Arm k → Fin n
  | .centre => F.z
  | .onBit i => N.oriented i
  | .offBit i => F.endp i (!(N.sign i))

theorem lookup (a : Arm k) (r : Fin t) :
    T.w r (N.label a) = a.val (T.w r F.z) (N.flags r) := by
  cases a with
  | centre => rfl
  | onBit i =>
    change T.w r (N.oriented i) = (!T.w r F.z && T.w r (N.oriented i))
    cases h : T.w r (N.oriented i)
    · simp
    have z' := (F.line_at i _).blocked h
    simp [z']
  | offBit i =>
    have h := F.line_at i (N.sign i) r
    unfold one at h
    change T.w r (F.endp i (!(N.sign i))) =
      (!T.w r F.z && !T.w r (F.endp i (N.sign i)))
    cases hz : T.w r F.z <;>
      cases hp : T.w r (F.endp i (N.sign i)) <;>
      cases hq : T.w r (F.endp i (!(N.sign i))) <;>
      simp [hp,hq,hz] at h ⊢


theorem origin_two (hs : Sparse T s) (i j : Fin k) :
    ∃ r, T.w r F.z = false ∧ N.flags r i = false ∧ N.flags r j = false := by
  obtain ⟨r,_,_,hz,eq⟩ := N.local_reveal hs origin (.inl rfl) [i,j] (by simp) [] (by simp)
  exact ⟨_,hz,eq i (by simp),eq j (by simp)⟩

theorem one_two (hs : Sparse T s) (i j : Fin k) (e : i ≠ j) :
    ∃ r, T.w r F.z = false ∧ N.flags r i = true ∧ N.flags r j = false := by
  obtain ⟨r,_,_,hz,eq⟩ := N.local_reveal hs (single i) (.inr ⟨_,rfl⟩) [i,j] (by simp) [] (by simp)
  exact ⟨_,hz,by simpa [single] using eq i (by simp),by simpa [single,Ne.symm e] using eq j (by simp)⟩

theorem injective (hs : Sparse T s) (a b : Arm k) (he : N.label a = N.label b) :
    a = b := by
  have heq (r) (hz : T.w r F.z=false) :
      a.val false (N.flags r) = b.val false (N.flags r) := by
    have h := congrArg (T.w r) he
    rw [N.lookup,N.lookup,hz] at h
    exact h
  have on (i : Fin k) : ∃ r, T.w r F.z = false ∧ N.flags r i = true := by
    obtain ⟨p,pn,_⟩ := N.pivot [i] (by simp)
    have hpi : p ≠ i := by simpa using pn
    obtain ⟨r,hz,hr,_⟩ := N.one_two hs i p (Ne.symm hpi)
    exact ⟨r,hz,hr⟩
  cases a <;> cases b
  · rfl
  · rename_i i
    obtain ⟨r,hz,hr⟩ := on i
    specialize heq r hz
    simp [Arm.val,hr] at heq
  · rename_i i
    obtain ⟨r,hz,hr,_⟩ := N.origin_two hs i i
    specialize heq r hz
    simp [Arm.val,hr] at heq
  · rename_i i
    obtain ⟨r,hz,hr⟩ := on i
    specialize heq r hz
    simp [Arm.val,hr] at heq
  · rename_i i j
    by_cases e : i = j
    · rw [e]
    obtain ⟨r,hz,hr,hj⟩ := N.one_two hs i j e
    specialize heq r hz
    simp [Arm.val,hr,hj] at heq
  · rename_i i j
    obtain ⟨r,hz,hr,hj⟩ := N.origin_two hs i j
    specialize heq r hz
    simp [Arm.val,hr,hj] at heq
  · rename_i i
    obtain ⟨r,hz,hr,_⟩ := N.origin_two hs i i
    specialize heq r hz
    simp [Arm.val,hr] at heq
  · rename_i i j
    obtain ⟨r,hz,hr,hj⟩ := N.origin_two hs i j
    specialize heq r hz
    simp [Arm.val,hr,hj] at heq
  · rename_i i j
    by_cases e : i = j
    · rw [e]
    obtain ⟨r,hz,hr,hj⟩ := N.one_two hs i j e
    specialize heq r hz
    simp [Arm.val,hr,hj] at heq
include N in
/-- At most one physical label is left once all arm labels have
    been identified. The exceptional signal is chosen independently
    of the row requesting its value. -/
theorem frame (hs : Sparse T s) (budget : n ≤ 2*k+1+h) (small : h ≤ 1) :
    Nonempty (Frame T k h) := by
  let L := (Arm.all k).map N.label
  have nd : L.Nodup := distinct_map (Arm.nd k) (N.injective hs)
  have length : L.length = 2*k+1 := by simp [L,Arm.len]
  have sub (l : List (Fin n)) : l ⊆ List.finRange n := fun x _ => List.mem_finRange x
  have extra : ∃ e : Fin t → Bool, ∀ x ∉ L, 1 ≤ h ∧ ∀ i, T.w i x = e i := by
    by_cases ex : ∃ x, x ∉ L
    · obtain ⟨x,hx⟩ := ex
      have nd' : (x::L).Nodup := List.nodup_cons.mpr ⟨hx,nd⟩
      have c := size_of_subset nd' (sub _)
      simp only [List.length_cons,length,List.length_finRange] at c
      refine ⟨fun i => T.w i x,fun y hy => ⟨by omega,?_⟩⟩
      by_cases e : y = x
      · simp [e]
      have nd'' : (y::x::L).Nodup := List.nodup_cons.mpr ⟨by simp [e,hy],nd'⟩
      have d := size_of_subset nd'' (sub _)
      simp only [List.length_cons,length,List.length_finRange] at d
      omega
    exact ⟨fun _ => false,fun x hx => False.elim (ex ⟨x,hx⟩)⟩
  obtain ⟨e,he⟩ := extra
  have tagged (x : Fin n) : ∃ tag : Tag k, (tag = none → 1 ≤ h) ∧
      ∀ i, T.w i x = project tag (T.w i F.z) (N.flags i) (e i) := by
    by_cases hx : x ∈ L
    · obtain ⟨a,_,rfl⟩ := List.mem_map.mp hx
      exact ⟨some a,by simp,N.lookup a⟩
    exact ⟨none,fun _ => (he x hx).1,(he x hx).2⟩
  exact ⟨{
    tag := fun x => Classical.choose (tagged x)
    pay := fun x => (Classical.choose_spec (tagged x)).1
    z := fun i => T.w i F.z
    bits := N.flags
    e := e
    word := fun i _ x _ => (Classical.choose_spec (tagged x)).2 i
    safe := s
    certify := fun x y z i h => hs.line x y z [i] (by simp) (fun r _ hr => h r (by simpa using hr))
    reveal := N.local_reveal hs }⟩

end Compact


namespace Packing
variable (P : Packing F s)
theorem fringe (hs : Sparse T s) {M : Nat} (near : Anchor.bin k ≤ P.rows.length + M)
    (S : List (Fin k)) :
    ∃ C : List (Fin k), C.Nodup ∧ k ≤ S.length+C.length+M ∧
      (∀ j ∈ C, j ∉ S ∧ ∀ i ∈ S, ∃ r, P.hit i j r) ∧
      (S.length+C.length+M = k → ∀ {i j}, i ∉ S → j ∉ S → i ≠ j → ∃ r, P.hit i j r) := by
  classical
  let R := List.finRange k
  let L := Anchor.box R R
  let used (a : Fin k × Fin k) := decide (∃ r, P.hit a.1 a.2 r)
  let pos := L.filter used
  let neg := L.filter (fun a => !used a)
  have total : pos.length + neg.length = k*k := by
    rw [show pos.length + neg.length = _ from filter_split L used]
    simp [L,R,Anchor.box_size]
  have pos_cost : 2 * P.rows.length ≤ pos.length := by
    let up (a : Fin k × Fin k) := decide (a.1 < a.2)
    have each (b : Bool) :
        P.rows.length ≤ (pos.filter (fun a => up a == b)).length := by
      apply disjoint_charge _ _ (fun r a => P.hit a.1 a.2 r) P.nd
      · intro r hr
        have e : P.hit (P.left r) (P.right r) r := ⟨hr,.inl ⟨rfl,rfl⟩⟩
        have point {i j} (hi : P.hit i j r) (hu : decide (i < j) = b) :
            ∃ a ∈ pos.filter (fun a => up a == b), P.hit a.1 a.2 r := by
          exact ⟨(i,j),List.mem_filter.mpr
            ⟨List.mem_filter.mpr ⟨in_square i j,decide_eq_true ⟨r,hi⟩⟩,by simp [up,hu]⟩,hi⟩
        have ne := P.ne _ hr
        by_cases h : P.left r < P.right r
        · cases b
          · exact point (flip e) (by simp [show ¬P.right r < P.left r by omega])
          exact point e (by simp [h])
        cases b
        · exact point e (by simp [h])
        exact point (flip e) (by simp [show P.right r < P.left r by omega])
      intro i _ j _ a hi hj
      exact F.unique hs (ticket hi).1 (ticket hi).2 (ticket hj).2
    have a := each true
    have b := each false
    simp only [beq_true,beq_false] at a b
    change P.rows.length ≤ (pos.filter up).length at a
    have := filter_split pos up
    omega
  let Q := R.filter (fun j => decide (j ∉ S))
  let full (j : Fin k) := ∀ i ∈ S, ∃ r, P.hit i j r
  let clean := Q.filter (fun i => decide (full i))
  let dirty := Q.filter (fun i => !decide (full i))
  have nd : R.Nodup := P1.Ordered.indices k
  have nq : Q.Nodup := List.filter_sublist.nodup nd
  have split : clean.length + dirty.length = Q.length := filter_split Q _
  have LQ : k ≤ Q.length + S.length := by
    have sub : R ⊆ Q ++ S := by
      intro x hx
      by_cases e : x ∈ S
      · exact List.mem_append.mpr (.inr e)
      exact List.mem_append.mpr (.inl (List.mem_filter.mpr ⟨hx,decide_eq_true e⟩))
    have := size_of_subset nd sub
    simpa [R] using this
  have neg_cost : k + 2*dirty.length ≤ neg.length ∧
      (∀ {i j}, i ∉ S → j ∉ S → i ≠ j → ¬(∃ r, P.hit i j r) →
        k + 2*dirty.length < neg.length) := by
    let same (a : Fin k × Fin k) := decide (a.1 = a.2)
    have diag : R.length ≤ (neg.filter same).length := by
      apply disjoint_charge _ _ (fun i a => i = a.2) nd
      · intro i _
        have miss : ¬∃ r, P.hit i i r := fun ⟨_,e⟩ => diff e rfl
        exact ⟨(i,i),List.mem_filter.mpr
          ⟨List.mem_filter.mpr ⟨in_square i i,by simp [used,miss]⟩,by simp [same]⟩,rfl⟩
      intro _ _ _ _ _ h₁ h₂
      exact h₁.trans h₂.symm
    let N := neg.filter (fun a => !same a)
    let left (a : Fin k × Fin k) := decide (a.1 ∈ S)
    have absent {j} (hj : j ∈ dirty) : j ∉ S ∧ ∃ i ∈ S, ¬ ∃ r, P.hit i j r := by
      have off : j ∉ S := of_decide_eq_true (List.mem_filter.mp (List.mem_filter.mp hj).1).2
      have no : ¬full j := by simpa using (List.mem_filter.mp hj).2
      unfold full at no
      simp only [Classical.not_forall] at no
      obtain ⟨i,hi,x⟩ := no
      exact ⟨off,i,hi,x⟩
    have dirt : dirty.length ≤ (N.filter left).length := by
      apply disjoint_charge _ _ (fun i a => i = a.2) (List.filter_sublist.nodup nq)
      · intro j hj
        obtain ⟨off,i,hi,miss⟩ := absent hj
        have ne : i ≠ j := fun e => off (e ▸ hi)
        exact ⟨(i,j),List.mem_filter.mpr ⟨List.mem_filter.mpr
          ⟨List.mem_filter.mpr ⟨in_square i j,by simp [used,miss]⟩,by simp [same,ne]⟩,
          by simp [left,hi]⟩,rfl⟩
      intro _ _ _ _ _ h₁ h₂
      exact h₁.trans h₂.symm
    have dirt' : dirty.length ≤ (N.filter (fun a => !left a)).length := by
      apply disjoint_charge _ _ (fun i a => i = a.1) (List.filter_sublist.nodup nq)
      · intro j hj
        obtain ⟨off,i,hi,miss⟩ := absent hj
        have ne : j ≠ i := fun e => off (e.symm ▸ hi)
        have other : ¬∃ r, P.hit j i r := fun ⟨_,w⟩ => miss ⟨_,flip w⟩
        exact ⟨(j,i),List.mem_filter.mpr ⟨List.mem_filter.mpr
          ⟨List.mem_filter.mpr ⟨in_square j i,by simp [used,other]⟩,by simp [same,ne]⟩,
          by simp [left,off]⟩,rfl⟩
      intro _ _ _ _ _ h₁ h₂
      exact h₁.trans h₂.symm
    have cut := filter_split N left
    have eq : (neg.filter same).length + N.length = neg.length := filter_split neg same
    simp only [R,List.length_finRange] at diag

    refine ⟨by omega,?_⟩
    intro u v uo vo uv nohit
    let B := N.filter (fun a => !left a)
    have miss : (u,v) ∈ B := List.mem_filter.mpr ⟨List.mem_filter.mpr
      ⟨List.mem_filter.mpr ⟨in_square u v,by simp [used,nohit]⟩,by simp [same,uv]⟩,by simp [left,uo]⟩
    have saved : dirty.length ≤ (B.erase (u,v)).length := by
        apply disjoint_charge _ (B.erase (u,v)) (fun i a => i = a.1) (List.filter_sublist.nodup nq)
        · intro j hj
          obtain ⟨off,i,hi,miss⟩ := absent hj
          have ne : j ≠ i := fun e => off (e.symm ▸ hi)
          have other : ¬∃ r, P.hit j i r := fun ⟨_,w⟩ => miss ⟨_,flip w⟩
          have not_eq : (j,i) ≠ (u,v) := fun eq => vo ((Prod.mk.inj eq).2 ▸ hi)
          exact ⟨(j,i),(List.mem_erase_of_ne not_eq).mpr (List.mem_filter.mpr ⟨List.mem_filter.mpr
            ⟨List.mem_filter.mpr ⟨in_square j i,by simp [used,other]⟩,by simp [same,ne]⟩,
            by simp [left,off]⟩),rfl⟩
        intro _ _ _ _ _ h₁ h₂
        exact h₁.trans h₂.symm
    rw [List.length_erase_of_mem miss] at saved
    have := List.length_pos_of_mem miss
    unfold B at this saved
    omega
  have := bin_eq k
  have bd := neg_cost.1
  refine ⟨clean,List.filter_sublist.nodup nq,by omega,?_,?_⟩
  · intro j hj
    obtain ⟨part,all⟩ := List.mem_filter.mp hj
    exact ⟨of_decide_eq_true (List.mem_filter.mp part).2,of_decide_eq_true all⟩
  intro eq i j io jo ij
  apply Classical.byContradiction
  intro nope
  have := neg_cost.2 io jo ij nope
  omega


theorem compact (hs : Sparse T s) {M : Nat} (near : Anchor.bin k ≤ P.rows.length + M)
    (hk : M+5 ≤ k) (k7 : 7 ≤ k) : ∃ N : Compact F s, N.hit = P.hit := by
  refine ⟨{ hit := P.hit
            flip := flip
            diff := diff
            apart := apart
            identify := ?_
            edge := ticket
            wide := by omega
            fallback := fun _ => .inl k7
            near := ?_
            rich := ?_ },rfl⟩
  · rintro i j x y r ⟨_,a⟩ ⟨_,b⟩; rcases a with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;>
      rcases b with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> simp
  · intro S _
    obtain ⟨L,nd,len,mem,_⟩ := P.fringe hs near S
    exact ⟨L,nd,by omega,mem⟩
  intro i
  obtain ⟨L,nd,len,mem,full⟩ := P.fringe hs near [i]
  by_cases w : 5 ≤ L.length
  · exact .inl ⟨L,nd,w,fun j hj => (mem j hj).2 i (by simp)⟩
  have eq : [i].length+L.length+M=k := by simp only [List.length_singleton] at len ⊢; omega
  exact .inr (fun {_ _} u v e => full eq (by simpa) (by simpa) e)

theorem saturated6 (hs : Sparse T s) (near : Anchor.bin k ≤ P.rows.length)
    (hk : 6 ≤ k) : ∃ N : Compact F s, N.hit = P.hit := by
  have ok : Anchor.bin k ≤ P.rows.length + 0 := near
  have all : ∀ i, ∃ L : List (Fin k), L.Nodup ∧ 5 ≤ L.length ∧ ∀ j ∈ L, ∃ r, P.hit i j r := by
    intro i
    obtain ⟨L,nd,len,mem,_⟩ := P.fringe hs ok [i]
    simp only [List.length_singleton] at len
    exact ⟨L,nd,by omega,fun j hj => (mem j hj).2 i (by simp)⟩
  refine ⟨{ hit := P.hit
            flip := flip
            diff := diff
            apart := apart
            identify := ?_
            edge := ticket
            wide := by omega
            fallback := fun i => .inr (all i)
            near := ?_
            rich := ?_ },rfl⟩
  · rintro i j x y r ⟨_,a⟩ ⟨_,b⟩; rcases a with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;>
      rcases b with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> simp
  · intro S _
    obtain ⟨L,nd,len,mem,_⟩ := P.fringe hs ok S
    exact ⟨L,nd,by omega,mem⟩
  exact fun i => .inl (all i)

theorem five_frame (hs : Sparse T s) (budget : n ≤ 2*k+1+h) (small : h ≤ 1)
    {M : Nat} (near : Anchor.bin k ≤ P.rows.length + M) (hk : M+5 ≤ k) (k7 : 7 ≤ k) :
    Nonempty (Frame T k h) := by
  obtain ⟨N,_⟩ := P.compact hs near hk k7
  exact N.frame hs budget small

end Packing
end Erasure.Star

#print axioms Erasure.Star.Packing.fringe
#print axioms Erasure.Star.Packing.compact
#print axioms Erasure.Star.Packing.five_frame
