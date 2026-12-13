import PrivateReanchor

/-!
# Deleting all surplus readings

If every duplicate reading on a board admits a linear private test,
and the number of surplus rows is as large as the number of outside
physical columns, their differences account for every outside direction.
This forces all exact-one triples onto the board and lifts every residual
parallelogram, even if several columns have the same name or value.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board P1.Trace P1.Dynamic
namespace Ten

theorem select (col : Collide T L) {a : Nat} (ht : 8 + a ≤ t) :
    ∃ r : List (Fin t), r.Nodup ∧ r.length = a ∧
      ∀ i ∈ r, ∃ j ∉ r, ∀ v ∈ L, T.w i v = T.w j v := by
  induction a with
  | zero => exact ⟨[],by simp⟩
  | succ a ih =>
    obtain ⟨r,nd,len,an⟩ := ih (by omega)
    have c := omit_len (P1.Ordered.indices t) nd (fun i _ => List.mem_finRange i)
    rw [List.length_finRange] at c
    obtain ⟨j,hj,k,hk,ne,p⟩ := col _ (omit_nd r (P1.Ordered.indices t)) (by omega)
    have jr := (omitted.mp hj).2
    have kr := (omitted.mp hk).2
    have kn : k ∉ j :: r := by simp [Ne.symm ne,kr]
    refine ⟨j :: r,List.nodup_cons.mpr ⟨jr,nd⟩,by simp [len],?_⟩
    intro i hi
    rcases List.mem_cons.mp hi with e|e
    · subst i; exact ⟨k,kn,p⟩
    obtain ⟨z,nz,eq⟩ := an i e
    by_cases h : z = j
    · subst z
      exact ⟨k,kn,fun w hw => (eq w hw).trans (p w hw)⟩
    exact ⟨z,by simp [h,nz],eq⟩

variable {r : List (Fin t)}

private theorem shortage (x : Fin n) (nx : x ∉ L)
    (nd : L.Nodup) (nr : r.Nodup) (len : L.length+r.length = n)
    (p : Fin t → (Fin n → Rat) → Rat) (lin : ∀ j, Hom (p j))
    (V : Fin t → Fin n → Rat)
    (diag : ∀ j ∈ r, ∀ i ∈ r, p i (V j) = 0 ↔ i ≠ j)
    (q : (Fin n → Rat) → Rat) (lq : Hom q)
    (ready : ∀ j ∈ r, q (V j) = 0 ∧ ∀ v ∈ L, V j v = 0)
    (det : ∀ f : Fin n → Rat, q f = 0 → (∀ v, v ≠ x → f v = 0) → f x = 0) : False := by
  let W (f : Fin n → Rat) := q f = 0 ∧ ∀ v ∈ L, f v = 0
  have wc : Closed W := by
    refine ⟨⟨lq.zero,fun _ _ => rfl⟩,?_⟩
    intro f g k hf hg
    constructor
    · rw [lq,hf.1,hg.1,Rat.mul_zero,Rat.add_zero]
    intro v hv
    simp [axpy,hf.2 _ hv,hg.2 _ hv,Rat.add_zero]
  let pass (i g) := W g ∧ p i g = 0
  let hit (i g) := W g ∧ p i g ≠ 0
  have cut (i : Fin t) : Closed (pass i) := by
    refine ⟨⟨wc.1,(lin i).zero⟩,?_⟩
    intro f g k hf hg
    refine ⟨wc.2 _ _ _ hf.1 hg.1,?_⟩
    rw [lin,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  have add (i f g k) (hf : hit i f) (hg : pass i g) : hit i (axpy f g k) := by
    refine ⟨wc.2 _ _ _ hf.1 hg.1,?_⟩
    rw [lin,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have tri : Tri pass hit r V := by
    intro j hj
    exact ⟨⟨ready _ hj,fun e => (diag _ hj _ hj).mp e rfl⟩,
      fun i hi h => ⟨ready _ hj,(diag _ hj _ hi).mpr (by omega)⟩⟩
  have size := omit_len (P1.Ordered.indices n) (List.nodup_cons.mpr ⟨nx,nd⟩)
    (fun i _ => List.mem_finRange i)
  rw [List.length_finRange,List.length_cons] at size
  obtain ⟨s,F,_,_,ls,hF,hz⟩ := clear_tri pass hit cut add r nr V tri
    (without (List.finRange n) (x :: L))
  have empty : s = [] := by
    apply List.eq_nil_iff_forall_not_mem.mpr
    intro i hi
    obtain ⟨⟨eq,base⟩,nonzero⟩ := (hF i hi).1
    have out (v) (ne : v ≠ x) : F i v = 0 := by
      by_cases hv : v ∈ L
      · exact base _ hv
      exact hz i hi v (omitted.mpr ⟨List.mem_finRange v,by simp [ne,hv]⟩)
    have all : F i = fun _ => 0 := by
      funext v
      by_cases e : v = x
      · subst v; exact det _ eq out
      exact out _ e
    apply nonzero
    rw [all]
    exact (lin i).zero
  rw [empty,List.length_nil] at ls
  omega

private theorem parDiff (T : Table n t m) (i j h k : Fin t) (x : Fin n) :
    Parallel T i j h k x ↔
    axpy (axpy (row T i) (row T j) 1) (axpy (row T h) (row T k) 1) (-1) x = 0 := by
  unfold Parallel axpy row bit
  cases T.w i x <;> cases T.w j x <;> cases T.w h x <;> cases T.w k x <;> simp <;> grind

theorem board_by_rank (u : Reps T U) (nd : L.Nodup) (nr : r.Nodup)
    (len : L.length + r.length = n) (large : 8 + r.length ≤ t)
    (an : ∀ i ∈ r, ∃ j ∉ r, ∀ v ∈ L, T.w i v = T.w j v)
    (pin : ∀ i ∈ r, Pin (row T) i) :
    Trimmed T U L (without (List.finRange t) r) := by
  classical
  let p (i : Fin t) := if e : i ∈ r then Classical.choose (pin i e) else fun _ => (0 : Rat)
  let a (i : Fin t) := if e : i ∈ r then Classical.choose (an i e) else i
  have lin (i) : Hom (p i) := by
    unfold p
    split
    next hi => exact (Classical.choose_spec (pin i hi)).1
    next => intro f g c; dsimp; grind
  have eval (i) (hi : i ∈ r) (j) : p i (row T j) = 0 ↔ j ≠ i := by
    unfold p; rw [dif_pos hi]
    exact (Classical.choose_spec (pin i hi)).2 j
  have arc (i) (hi : i ∈ r) : a i ∉ r ∧ ∀ v ∈ L, T.w i v = T.w (a i) v := by
    unfold a; rw [dif_pos hi]
    exact Classical.choose_spec (an i hi)
  let D j := axpy (row T j) (row T (a j)) (-1)
  have base (j) (hj : j ∈ r) (v) (hv : v ∈ L) : D j v = 0 := by
    unfold D axpy row
    rw [(arc j hj).2 _ hv]; grind
  have diag (j) (hj : j ∈ r) (i) (hi : i ∈ r) : p i (D j) = 0 ↔ i ≠ j := by
    have ne : a j ≠ i := by intro e; exact (arc j hj).1 (e ▸ hi)
    unfold D
    rw [lin,(eval i hi _).mpr ne,Rat.mul_zero,Rat.add_zero,eval i hi]
    exact ne_comm
  have inside {x y z} (l : Triple T x y z) : x ∈ L := by
    apply Classical.byContradiction
    intro bad
    apply shortage x bad nd nr len p lin D diag _ (total_hom x y z)
    · intro j hj
      refine ⟨?_,base j hj⟩
      unfold D
      rw [total_hom,(total_one _ _ _ _ _).mpr (l j),(total_one _ _ _ _ _).mpr (l (a j))]
      grind
    intro f e out
    unfold total at e
    by_cases hy : y = x
    · rw [hy] at e
      by_cases hz : z = x
      · rw [hz] at e; grind
      rw [out _ hz] at e; grind
    rw [out _ hy] at e
    by_cases hz : z = x
    · rw [hz] at e; grind
    rw [out _ hz] at e; grind
  let s := without (List.finRange t) r
  have lift (i) (hi : i ∈ s) (j) (hj : j ∈ s) (h) (hh : h ∈ s) (k) (hk : k ∈ s)
      (e : ∀ v ∈ L, Parallel T i j h k v) (v) : Parallel T i j h k v := by
    by_cases hv : v ∈ L
    · exact e _ hv
    let f := axpy (axpy (row T i) (row T j) 1) (axpy (row T h) (row T k) 1) (-1)
    have eq (x) (hx : x ∈ L) : f x = 0 := (parDiff _ _ _ _ _ _).mp (e _ hx)
    have zero (l) (hl : l ∈ r) : p l f = 0 := by
      have ok (z) (hz : z ∈ s) : p l (row T z) = 0 := (eval l hl _).mpr
        fun q => (omitted.mp hz).2 (q ▸ hl)
      unfold f
      rw [lin,lin,lin,ok i hi,ok j hj,ok h hh,ok k hk]
      grind
    rw [parDiff]
    change f v = 0
    apply Classical.byContradiction
    intro bad
    let E (l) := axpy (D l) f (-(D l v / f v))
    apply shortage v hv nd nr len p lin E _ (fun g => g v) (fun _ _ _ => rfl)
    · intro l hl
      refine ⟨?_,?_⟩
      · unfold E axpy
        rw [Rat.neg_mul,Rat.div_mul_cancel bad]
        grind
      intro x hx
      unfold E axpy
      rw [base l hl x hx,eq x hx,Rat.mul_zero,Rat.add_zero]
    · exact fun _ h _ => h
    intro l hl l' hl'
    unfold E
    rw [lin,zero l' hl',Rat.mul_zero,Rat.add_zero]
    exact diag l hl l' hl'
  refine ⟨omit_nd _ (P1.Ordered.indices t),?_,?_,?_,?_⟩
  · have len' := omit_len (P1.Ordered.indices t) nr (fun i _ => List.mem_finRange i)
    rw [List.length_finRange] at len'
    omega
  · intro i hi j hj eq
    apply u.track
    intro v _
    have h := lift i hi j hj j hj j hj (fun x h => by unfold Parallel; rw [eq _ h]) v
    unfold Parallel at h
    cases e1 : T.w i v <;> cases e2 : T.w j v <;> simp [e1,e2] at h ⊢
  · exact fun _ _ _ _ _ _ l => ⟨inside l,inside l.rotate,inside l.rotate.rotate⟩
  exact fun i hi j hj h hh k hk e v _ => lift i hi j hj h hh k hk e v

end Ten
end Erasure.Star

#print axioms Erasure.Star.Ten.board_by_rank
