import StarScope

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form

/-- Across a whole star, an outside edge costs at most one response.
Two distinct contacts make a shortcut triangle of linearly forced values. -/
theorem one_star (P : Pool T G E) (sub : L ⊆ E) (onStar : ∀ e ∈ L, e z)
    (hf : f ∈ E) (out : ¬ f z) (s : List (Fin t)) :
    ∃ S : List (Slot n), S.length ≤ 1 ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → ∀ e ∈ L, joinZero F e f := by
  by_cases meet : ∃ e ∈ L, ∃ x, e x ∧ f x
  · obtain ⟨e,he,x,ex,fx⟩ := meet
    have zx : z ≠ x := fun eq => out (eq.symm ▸ fx)
    obtain ⟨S,u,p⟩ := one_pair P (sub he) hf s
    refine ⟨S,u,?_⟩
    intro F v g a e' he'
    by_cases same : e' = e
    · subst e'; exact p _ v g a
    intro h eh fh
    have le := (P.mem _).mp (sub he)
    have le' := (P.mem _).mp (sub he')
    have lf := (P.mem _).mp hf
    have hz : h ≠ z := fun eq => out (eq ▸ fh)
    have hx : h ≠ x := by
      intro eq; subst h
      exact same (P.sep.unique le' le (onStar _ he') eh (onStar _ he) ex zx)
    obtain ⟨a,A⟩ := le'.through eh (onStar _ he') hz
    obtain ⟨b,B⟩ := lf.through fh fx hx
    obtain ⟨c,C⟩ := le.through (onStar _ he) ex zx
    exact corner_zero A B v g (v.disjoint C.line)
  exact ⟨[],by simp,fun _ _ _ _ e he h eh fh => False.elim (meet ⟨e,he,h,eh,fh⟩)⟩

theorem across_star {R : List (Edge n)} (P : Pool T G E) (sub : L ⊆ E)
    (onStar : ∀ e ∈ L, e z) (sub' : R ⊆ E) (out : ∀ f ∈ R, ¬ f z) (s : List (Fin t)) :
    ∃ S : List (Slot n), S.length ≤ R.length ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → ∀ e ∈ L, ∀ f ∈ R, joinZero F e f := by
  induction R with
  | nil => exact ⟨[],by simp,by simp⟩
  | cons f R ih =>
    obtain ⟨A,u,p⟩ := one_star P sub onStar (sub' List.mem_cons_self) (out f List.mem_cons_self) s
    obtain ⟨B,v,q⟩ := ih (fun _ h => sub' (List.mem_cons_of_mem _ h))
      (fun _ h => out _ (List.mem_cons_of_mem _ h))
    refine ⟨A++B,by rw [List.length_append,List.length_cons];omega,?_⟩
    intro F h g o e he f hf
    obtain ⟨a,b⟩ := zero_append.mp o
    rcases List.mem_cons.mp hf with rfl|r
    · exact p _ h g a _ he
    exact q _ h g b _ he _ r

def Merged (T : Table n t m) (G : List (Fin n)) (L : List (Edge n)) (b : Nat) :=
  ∀ s : List (Fin t), ∃ S : List (Slot n), S.length ≤ b ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F → ∀ e ∈ L, ∀ f ∈ L, e ≠ f → joinZero F e f

theorem merge_star (P : Pool T G E) (sub : L ⊆ E)
    (rem : Merged T G (without L (arms L z)) d) :
    Merged T G L (Anchor.bin (deg L z) + (without L (arms L z)).length + d) := by
  let M := arms L z
  let R := without L M
  have sm : M ⊆ E := fun _ h => sub (in_arms.mp h).1
  have sr : R ⊆ E := fun _ h => sub (omitted.mp h).1
  have cut (e) (h : e ∈ L) : e ∈ M ∨ e ∈ R := by
    by_cases a : e ∈ M
    · exact .inl a
    exact .inr (omitted.mpr ⟨h,a⟩)
  intro s
  obtain ⟨A,u,p⟩ := all_pairs P sm s
  obtain ⟨B,v,q⟩ := across_star (z:=z) P sm (fun _ h => (in_arms.mp h).2) sr
    (fun _ h g => (omitted.mp h).2 (in_arms.mpr ⟨(omitted.mp h).1,g⟩)) s
  obtain ⟨C,w,r⟩ := rem s
  refine ⟨A++(B++C),?_,?_⟩
  · change (A++(B++C)).length ≤ Anchor.bin M.length + R.length + d
    rw [List.length_append,List.length_append]; omega
  intro F h g o e he f hf ne
  obtain ⟨a,b⟩ := zero_append.mp o
  obtain ⟨b,c⟩ := zero_append.mp b
  rcases cut e he with u|u <;> rcases cut f hf with v|v
  · exact p _ h g a _ u _ v ne
  · exact q _ h g b _ u _ v
  · exact fun l ez fz x ex y fy => (h.sym _ _).trans (q _ h g b _ v _ u l fz ez y fy x ex)
  exact r _ h g c _ u _ v ne

theorem deg_le {L' : List (Edge n)} (nd : L'.Nodup) (sub : L' ⊆ L) (x : Fin n) :
    deg L' x ≤ deg L x :=
  size_of_subset (List.filter_sublist.nodup nd) (show arms L' x ⊆ arms L x from
    fun _ h => in_arms.mpr ⟨sub (in_arms.mp h).1,(in_arms.mp h).2⟩)


/-- Envelope for greedily removing a largest star. We need only residual
systems with at most eleven edges here. -/
def bill (b d : Nat) :=
  let y := min b d
  if 2*y ≤ b then (b*b)/4 else Anchor.bin y + Anchor.bin (b+1-y)

set_option maxHeartbeats 2400000 in
private theorem bill_step :
    ∀ b d a : Fin 12, 2 ≤ a.val → a.val ≤ d.val → a.val ≤ b.val →
      Anchor.bin a.val + (b.val-a.val) + bill (b.val-a.val) a.val ≤ bill b.val d.val := by
  decide +kernel

theorem merge_budget (P : Pool T G E) (sub : L ⊆ E) (nd : L.Nodup)
    (pos : 0 < G.length) (b : Nat) (small : b ≤ 11) (len : L.length ≤ b)
    (cap : d ≤ 11) (mx : ∀ w ∈ G, deg L w ≤ d) : Merged T G L (bill b d) := by
  induction b using Nat.strongRecOn generalizing L d with
  | ind b ih =>
    obtain ⟨z,hz,big⟩ := maximum_of G (deg L) pos
    by_cases high : 2 ≤ deg L z
    · let R := without L (arms L z)
      have spl : deg L z + R.length = L.length :=
        omit_len nd (List.filter_sublist.nodup nd) (show arms L z ⊆ L from List.filter_sublist.subset)
      have sr : R ⊆ L := omit_sub _ _
      have nr : R.Nodup := omit_nd _ nd
      have c := mx _ hz
      have u := ih (b-deg L z) (by omega) (List.Subset.trans sr sub) nr (by omega)
        (by omega) (d:=deg L z) (by omega) (fun x h => Nat.le_trans (deg_le nr sr x) (big _ h))
      have r := bill_step ⟨b,by omega⟩ ⟨d,by omega⟩ ⟨deg L z,by omega⟩ high c (by simp;omega)
      simp only at r
      intro s
      obtain ⟨S,hs,q⟩ := merge_star P sub u s
      change S.length ≤ Anchor.bin (deg L z) + R.length + bill (b - deg L z) (deg L z) at hs
      exact ⟨S,by omega,q⟩
    intro s
    refine ⟨[],Nat.zero_le _,?_⟩
    intro F hv jump pay e he f hf ne x ex fx
    have xg := ((P.mem _).mp (sub he)).in_G ex
    have low : 2 ≤ deg L x :=
      size_of_subset (l:=[e,f]) (s:=show [e,f] ⊆ arms L x by
        simp [in_arms,he,hf,ex,fx]) (by simp [ne])
    have := big _ xg
    omega

end Form
end Erasure.Star
