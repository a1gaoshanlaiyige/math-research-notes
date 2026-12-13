import StarActual
namespace Erasure.Star
open P1.Trace Forest Form

variable {n t k : Nat} {m : Fin t → Mode} {T : Star.Table n t m}
  {s r : List (Fin t)} {U G D : List (Fin n)}


def Independent (T : Table n t m) (s : List (Fin t)) (A : List (Fin n)) : Prop :=
  ∀ x ∈ A, ∀ y ∈ A, x ≠ y → ∀ i ∈ s, ¬ (T.w i x = true ∧ T.w i y = true)

def Peels (T : Table n t m) (s r : List (Fin t)) (A : List (Fin n)) : Prop :=
  ∀ K D, A ⊆ K → ChartOn T s K D →
    ∃ F, ChartOn T r K F ∧ F.length+1 ≤ D.length

private theorem peel {A : List (Fin n)} {p : (Fin n → Rat) → Rat}
    (hp : Hom p) (loc : ∀ f, Zero A f → p f = 0)
    (loss : ∃ f, Space T s f ∧ p f ≠ 0)
    (vanish : ∀ f, Space T r f → p f = 0)
    (sub : r ⊆ s) : Peels T s r A := by
  intro U D incl h
  suffices ∃ a ∈ D, ChartOn T r U (D.erase a) by
    obtain ⟨a,ha,c⟩ := this
    exact ⟨_,c,by rw [List.length_erase_of_mem ha]; have := List.length_pos_of_mem ha;omega⟩
  apply Classical.byContradiction
  intro none
  have active (p) (hp : p ∈ D) :
      ∃ f, Space T r f ∧ f p ≠ 0 ∧ ∀ x ∈ D, x ≠ p → f x = 0 := by
    apply Classical.byContradiction
    intro hd
    apply none
    refine ⟨p,hp,?_⟩
    intro f hf hz
    apply h f (hf.restrict sub)
    have prev : ∀ x ∈ D, x ≠ p → f x = 0 :=
      fun x hx hn => hz x ((List.mem_erase_of_ne hn).mpr hx)
    intro x hx
    by_cases eq : x = p
    · subst x
      exact Classical.byContradiction (fun hn => hd ⟨f,hf,hn,prev⟩)
    exact prev x hx eq
  have step (l : List (Fin n)) (hl : l ⊆ D) :
      ∃ f, Space T s f ∧ p f ≠ 0 ∧ Zero l f := by
    induction l with
    | nil =>
      obtain ⟨f,hf,hn⟩ := loss
      exact ⟨f,hf,hn,by simp [Forest.Zero]⟩
    | cons b l ih =>
      obtain ⟨f,hf,hn,hz⟩ := ih (fun _ hx => hl (List.mem_cons_of_mem _ hx))
      obtain ⟨g,hg,hb,hg'⟩ := active b (hl List.mem_cons_self)
      refine ⟨axpy f g (-(f b/g b)), (space_closed T s).2 _ _ _ hf (hg.restrict sub),
        by rw [hp,vanish _ hg,Rat.mul_zero,Rat.add_zero];exact hn,?_⟩
      intro x hx
      by_cases hx' : x = b
      · subst x
        unfold axpy
        rw [Rat.neg_mul,Rat.div_mul_cancel hb,Rat.add_neg_cancel]
      simp only [axpy,hg' x (hl hx) hx',Rat.mul_zero,Rat.add_zero]
      exact hz _ ((List.mem_cons.mp hx).resolve_left hx')
  obtain ⟨f,hf,hn,hz⟩ := step D (List.Subset.refl _)
  exact hn (loc f (fun x hx => h f hf hz x (incl hx)))

theorem charge (U : List (Fin n)) (h : ChartOn T s G D) :
    Form.Cost T s U G (Anchor.bin (D.length+1)) := by
  refine ⟨slots D,by simp [Form.slots_length],?_⟩
  intro F hf hz z
  have v (x) (hx : x ∈ D) (y) (hy : y ∈ D) : matrix F x y = 0 := by
    rcases slots_mem D hx hy with hv|hv
    · exact z _ hv
    exact (hf.sym x y).trans (z _ hv)
  have hd : Zero G (diag F) := h _ (hf.lin_tangent hz) (fun x hx => v x hx x hx)
  have rows (x) (hx : x ∈ D) : Zero G (matrix F x) :=
    h _ (hf.col_tangent (v x hx x hx)) (v x hx)
  intro x hx y hy _
  exact h _ (hf.col_tangent (hd x hx)) (fun a ha => (hf.sym x a).trans (rows a ha x hx)) y hy

theorem record_fail (hs : s.Nodup) (big : 2 < s.length) (bad : ¬ Sparse T s) :
    ∃ r : List (Fin t), r.Nodup ∧ r ⊆ s ∧ s.length ≤ r.length + 2 ∧
      ∃ A, Independent T r A ∧ Peels T s r A := by
  apply Classical.byContradiction
  intro none
  apply bad
  have all {p : (Fin n → Rat) → Rat} {d : Rat}
      (A : List (Fin n)) (hp : Hom p) (loc : ∀ f, Zero A f → p f = 0) (ban : List (Fin t)) (short : ban.length ≤ 2)
      (hh : ∀ j ∈ s, j ∉ ban → p (row T j) = d)
      (ind : Independent T (without s ban) A) :
      ∀ i ∈ s, p (row T i) = d := by
    let r := without s ban
    have cap := size_of_subset hs (omit_cover s ban)
    rw [List.length_append] at cap
    change s.length ≤ ban.length + r.length at cap
    have in_r : Holds T r p d := fun j hj =>
      hh _ (omitted.mp hj).1 (omitted.mp hj).2
    obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos (show 0 < r.length by omega)
    intro i hi
    apply Classical.byContradiction
    intro wrong

    refine none ⟨r,omit_nd _ hs,omit_sub _ _,by omega,A,ind,peel hp loc
      ⟨_,Space.diff hi ((omitted.mp hj).1) T,?_⟩
      (fun f hf => hf p d hp in_r) (omit_sub _ _)⟩
    rw [hp,in_r j hj]
    grind
  constructor
  · intro x ban short ok i hi
    have hp : Hom (fun f : Fin n → Rat => f x) := fun _ _ _ => rfl
    have h := all (d := 0) [x] hp (fun _ z => z _ List.mem_cons_self) ban short
      (fun j hj off => by simp [row,bit,ok j hj off]) (by
        intro u hu v hv ne
        exact False.elim (ne ((List.mem_singleton.mp hu).trans (List.mem_singleton.mp hv).symm))) i hi
    cases hx : T.w i x <;> simp [row,bit,hx] at h ⊢ <;> grind
  intro x a b ban short ok i hi
  refine (total_one x a b T i).mp (all [x,a,b] (total_hom x a b) ?_ ban short
    (fun j hj off => (total_one x a b T j).mpr (ok j hj off)) ?_ _ hi)
  · intro f hz
    simp [total,hz x (by simp),hz a (by simp),hz b (by simp),Rat.add_zero]
  intro u hu v hv ne j hj both
  have hh := ok j (omitted.mp hj).1 (omitted.mp hj).2
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hu hv
  unfold Latin.one at hh
  rcases hu with rfl|rfl|rfl <;> rcases hv with rfl|rfl|rfl <;> grind

structure History (T : Table n t m) (s r : List (Fin t)) (A : List (List (Fin n))) : Prop where
  sub : r ⊆ s
  cost : s.length ≤ r.length+2*A.length
  clean : ∀ a ∈ A, Independent T r a
  drop : ∀ K D, (∀ a ∈ A, a ⊆ K) → ChartOn T s K D →
    ∃ F, ChartOn T r K F ∧ F.length + A.length ≤ D.length

theorem History.push {S : List (Fin t)} {A : List (List (Fin n))} {B : List (Fin n)}
    (h : History T S s A) (sub : r ⊆ s) (cost : s.length ≤ r.length+2)
    (ind : Independent T r B) (d : Peels T s r B) : History T S r (B::A) := by
  refine ⟨sub.trans h.sub,by rw [List.length_cons];have := h.cost;omega,?_,?_⟩
  · intro a ha
    rcases List.mem_cons.mp ha with rfl|u
    · exact ind
    exact fun x hx y hy ne i hi => h.clean a u x hx y hy ne i (sub hi)
  intro K D w chart
  obtain ⟨F,f,e⟩ := h.drop K D (fun a ha => w a (List.mem_cons_of_mem _ ha)) chart
  obtain ⟨G,g,l⟩ := d K F (w B List.mem_cons_self) f
  exact ⟨_,g,by rw [List.length_cons];omega⟩

theorem run_history (u : Reps T U) (h : ChartOn T (List.finRange t) (List.finRange n) D)
    (sz : D.length ≤ 12) (large : 38 ≤ t) {s : List (Fin t)} {A : List (List (Fin n))}
    (nd : s.Nodup) (his : History T (List.finRange t) s A) (cap : A.length ≤ 6) :
    ∃ s : List (Fin t), s.Nodup ∧ Sparse T s ∧
      ∃ B, History T (List.finRange t) s B ∧ B.length ≤ 5 := by
  have loss := his.cost
  rw [List.length_finRange] at loss
  have bound : A.length ≤ 5 := by
    apply Nat.le_of_not_gt
    intro gt
    obtain ⟨F,c,l⟩ := his.drop _ _ (fun _ _ _ _ => List.mem_finRange _) h
    have cut : ChartOn T s U F := fun f hf hz x _ => c f hf hz x (List.mem_finRange _)
    have lim := Form.Cost.bound u (charge U cut) nd
    have b := Anchor.bin_mono (show F.length+1 ≤ 7 by omega)
    rw [show Anchor.bin 7=21 by decide] at b
    omega
  by_cases good : Sparse T s
  · exact ⟨s,nd,good,A,his,bound⟩
  obtain ⟨r,nr,sub,c,B,ind,d⟩ := record_fail nd (by omega) good
  exact run_history u h sz large nr (his.push sub c ind d) (by rw [List.length_cons];omega)
termination_by 6-A.length
decreasing_by rw [List.length_cons];omega

end Erasure.Star

#print axioms Erasure.Star.run_history
