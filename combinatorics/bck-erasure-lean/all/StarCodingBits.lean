import StarLoopFour
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit

private theorem bits {α β : Type} (p : α → β → Prop) (H : List β) (s : List α)
    (nd : s.Nodup) (inj : ∀ i∈s, ∀ j∈s, (∀ x∈H, p i x ↔ p j x) → i=j) :
    s.length ≤ 2^H.length := by
  classical
  induction H generalizing s with
  | nil =>
    have h := disjoint_charge s [true] (fun _ _ => True) nd
      (fun _ _ => ⟨true,by simp,⟨⟩⟩) (fun _ hi _ hj _ _ _ => inj _ hi _ hj (by simp))
    simpa using h
  | cons x H ih =>
    let a := keep s (fun i => p i x)
    let b := without s a
    have na : a.Nodup := List.filter_sublist.nodup nd
    have sa : a ⊆ s := List.filter_sublist.subset
    have nb : b.Nodup := omit_nd a nd
    have len : a.length + b.length = s.length := omit_len nd na sa
    have ha := ih a na (by
      intro i hi j hj e
      apply inj _ (sa hi) _ (sa hj)
      intro y hy
      rcases List.mem_cons.mp hy with rfl | u
      · exact iff_of_true (kept.mp hi).2 (kept.mp hj).2
      exact e _ u)
    have hb := ih b nb (by
      intro i hi j hj e
      obtain ⟨hi',f⟩ := omitted.mp hi
      obtain ⟨hj',g⟩ := omitted.mp hj
      apply inj _ hi' _ hj'
      intro y hy
      rcases List.mem_cons.mp hy with rfl | u
      · exact iff_of_false (fun h => f (kept.mpr ⟨hi',h⟩)) (fun h => g (kept.mpr ⟨hj',h⟩))
      exact e _ u)
    rw [List.length_cons,Nat.pow_succ]
    omega

private theorem cost {H : List (Edge n × Fin n)} (f : Decode E E H)
    (nd : s.Nodup) (enc : ∀i∈s, ∃p, Good T E i p) : s.length+1 ≤ 2^H.length := by
  classical
  let zero : Mark n := fun _ _ => False
  have empty : Loop E zero :=
    ⟨fun _ _ h => False.elim h,fun _ _ h => False.elim h,fun _ _ h => False.elim h⟩
  have opt (i : Fin t) : ∃p, i∈s → Good T E i p := by
    by_cases h : i∈s
    · obtain ⟨p,b⟩ := enc _ h;exact ⟨p,fun _ => b⟩
    exact ⟨zero,fun a => False.elim (h a)⟩
  let p (i : Fin t) := Classical.choose (opt i)
  have good (i) : i∈s → Good T E i (p i) := Classical.choose_spec (opt i)
  let w : Option (Fin t) → Mark n := fun j => j.elim zero p
  let u : List (Option (Fin t)) := none :: s.map some
  have nu : u.Nodup := List.nodup_cons.mpr ⟨by simp,nd.map some (by simp)⟩
  have lp (i) (hi : i∈u) : Loop E (w i) := by
    cases i with
    | none => exact empty
    | some i => exact (good i (by simpa [u] using hi)).1
  have h := bits (fun (i : Option (Fin t)) (j : Edge n × Fin n) => w i j.1 j.2) H u nu (by
    intro i hi j hj codes
    have le := f _ _ (lp i hi) (lp j hj) codes
    have eq (e x) : w i e x ↔ w j e x :=
      ⟨fun h => (le e ((lp i hi).on _ _ h).1 x).mp h,fun h => (le e ((lp j hj).on _ _ h).1 x).mpr h⟩
    cases i with
    | none =>
      cases j with
      | none => rfl
      | some j =>
        obtain ⟨e,x,h⟩ := (good j (by simpa [u] using hj)).2.1
        exact False.elim ((eq e x).mpr h)
    | some i =>
      have gi := good i (by simpa [u] using hi)
      cases j with
      | none =>
        obtain ⟨e,x,h⟩ := gi.2.1
        exact False.elim ((eq e x).mp h)
      | some j =>
        have gj := good j (by simpa [u] using hj)
        exact congrArg some (gi.2.2.2 j (fun e x h => gj.2.2.1 _ _ ((eq e x).mp h))))
  simpa [u] using h

theorem count (J : Giant T U G k) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (small : (without U G).length ≤ 3)
    (hs : Sparse T s) (nd : r.Nodup) (inc : r ⊆ s) (miss : ∀ i∈r, ¬ Wedge T G i) :
    r.length+1 ≤ 2^(2*E.length+1-(window T G).length) := by
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,hz,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  obtain ⟨H,F,sz⟩ := chart P cc (V:=[z]) (by simp)
    (by simp [in_window.mpr ⟨hz,mz⟩]) (by simp) (List.Subset.refl E)
    (fun _ a b => False.elim (b a)) P.nd
  have c := cost (T:=T) F nd (by
    intro i hi
    obtain ⟨g⟩ := hs.grid J.reps (inc hi)
    exact encode P J g (g.sparse_inside J small hs (inc hi)) hs (inc hi) (miss _ hi))
  rw [List.length_singleton] at sz
  exact Nat.le_trans c (Nat.pow_le_pow_right (by decide) (by omega))

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.count
