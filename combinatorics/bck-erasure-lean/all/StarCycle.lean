import StarForked
import StarLimit

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E L R : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}


section
variable {A : Type}
private theorem sum_eq (l : List A) {f g : A → Rat} (h : ∀ a ∈ l, f a = g a) :
    sum l f = sum l g :=
  Rat.le_antisymm (mono l fun a e => by rw [h a e];exact Rat.le_refl)
    (mono l fun a e => by rw [h a e];exact Rat.le_refl)

private theorem sum_isolate [DecidableEq A] (l : List A) (nd : l.Nodup)
    (a : A) (v : Rat) :
    sum l (fun x => if x=a then v else 0) = if a ∈ l then v else 0 := by
  induction l with
  | nil => simp [sum]
  | cons x l ih =>
    rw [sum,ih (List.nodup_cons.mp nd).2]
    have := (List.nodup_cons.mp nd).1
    split <;> split <;> simp_all <;> grind

private theorem sum_pos (l : List A) (f : A → Rat) (h : ∀ a ∈ l, 0≤f a)
    (a : A) (ha : a ∈ l) (hp : 0 < f a) : 0 < sum l f := by
  induction l with
  | nil => simp at ha
  | cons x l ih =>
    have g := h _ List.mem_cons_self
    have rest : ∀ a ∈ l, 0≤f a := fun a hl => h a (List.mem_cons_of_mem _ hl)
    rw [sum]
    rcases List.mem_cons.mp ha with rfl|h
    · have := nonneg _ rest;grind
    have := ih rest h; grind
end

private abbrev Inc (n : Nat) := Sum (Edge n) (Fin n) → Rat

private noncomputable def packet (e : Edge n) : Inc n := by
  classical
  exact Sum.elim (fun f => if f=e then 1 else 0) (fun x => if e x then 1 else 0)

private noncomputable def bal (T : Table n t m) (G : List (Fin n))
    (E : List (Edge n)) (F : Inc n) : Prop := by
  classical
  exact (∀ x, F (.inr x) = dot E (fun e => if e x then 1 else 0) (fun e => F (.inl e))) ∧
    ∀ g, Space T (List.finRange t) g → dot G g (fun x => F (.inr x)) = 0

private theorem bal_closed : Closed (bal T G E) := by
  classical
  constructor
  · simp [bal,dot,Rat.mul_zero,const_sum]
  intro F H u f h
  constructor
  · intro x
    change F (.inr x)+u*H (.inr x) =
      dot E _ (axpy (fun y => F (.inl y)) (fun y => H (.inl y)) u)
    rw [dot_axpy, f.1, h.1]
  intro g hg
  change dot G g (axpy (fun x => F (.inr x)) (fun x => H (.inr x)) u) = 0
  rw [dot_axpy,f.2 _ hg,h.2 _ hg,Rat.mul_zero,Rat.add_zero]

private theorem bal_packet (P : Pool T G E) (nd : G.Nodup) (he : e ∈ E) :
    bal T G E (packet e) := by
  classical
  constructor
  · intro x
    unfold dot
    rw [sum_eq E (g:=fun f => if f=e then (packet e (.inr x)) else 0) (by
      intro f _
      by_cases a : f=e <;> simp [a,packet])]
    rw [sum_isolate E P.nd e,if_pos he]
  intro g hg
  obtain ⟨x,a,b,c⟩ := (P.mem _).mp he
  unfold dot
  rw [sum_eq G (g:=fun w => (if w=x then g x else 0) +
      (if w=a then g a else 0) + (if w=b then g b else 0)) (by
    intro w _
    have := c.xa
    have := c.xb
    have := c.ab
    simp [packet,c.mark]
    grind)]
  rw [plus,plus,sum_isolate _ nd,sum_isolate _ nd,sum_isolate _ nd,
    if_pos c.hx,if_pos c.ha,if_pos c.hb]
  exact hg.sum c.line

theorem Tight.circle (Z : Tight T G k) (P : Pool T G E) (nd : G.Nodup)
    (deficit : G.length < E.length+k) :
    ∃ c : Edge n → Rat, (∃ e ∈ E, 0 < c e) ∧
      (∀ e ∈ E, 0 < c e → ∀ x, e x → ∃ f ∈ E, c f < 0 ∧ f x) ∧
      (∀ e ∈ E, c e < 0 → ∀ x, e x → ∃ f ∈ E, 0 < c f ∧ f x) := by
  classical
  have basis : ∃ D, D ⊆ G ∧ D.Nodup ∧ ChartOn T (List.finRange t) G D ∧
      ∀ x ∈ D, ∃ g, Space T (List.finRange t) g ∧ g x ≠ 0 ∧ ∀ y ∈ D, y≠x → g y=0 := by
    suffices ∀ D : List (Fin n), D ⊆ G → D.Nodup → ChartOn T (List.finRange t) G D →
        ∃ D, D ⊆ G ∧ D.Nodup ∧ ChartOn T (List.finRange t) G D ∧
          ∀ x ∈ D, ∃ g, Space T (List.finRange t) g ∧ g x ≠ 0 ∧ ∀ y ∈ D, y≠x → g y=0 from
      this G (List.Subset.refl G) nd (fun _ _ z => z)
    intro D sub dc chart
    induction D using WellFounded.induction (measure (fun l : List (Fin n) => l.length)).wf with
    | h D ih =>
      by_cases bad : ∃ x ∈ D, ChartOn T (List.finRange t) G (D.erase x)
      · obtain ⟨x,hx,c⟩ := bad
        exact ih (D.erase x) (by change (D.erase x).length < D.length
                                 rw [List.length_erase_of_mem hx];have := List.length_pos_of_mem hx;omega)
          (fun _ h => sub (List.mem_of_mem_erase h)) (dc.erase _) c
      refine ⟨D,sub,dc,chart,?_⟩
      intro x hx
      apply Classical.byContradiction
      intro none
      apply bad
      refine ⟨x,hx,?_⟩
      intro g hg hz
      have rest (y) (hy : y ∈ D) (ne : y≠x) := hz y ((List.mem_erase_of_ne ne).mpr hy)
      exact chart _ hg (fun y hy => by
        by_cases eq : y=x
        · subst y;exact Classical.byContradiction (fun h => none ⟨_,hg,h,rest⟩)
        exact rest _ hy eq)
  obtain ⟨D,sub,dc,chart,act⟩ := basis
  have len := omit_len nd dc sub
  have dk := Z _ chart
  have h : Minor E packet Sum.inl := by
    constructor
    · intro e he; simp [packet]
    intro e _ f _ ne; simp [packet,Ne.symm ne]
  obtain ⟨L,U,_,inside,cap,hp,b,z⟩ := eliminate (W:=bal T G E) bal_closed Sum.inl E P.nd
    packet (fun _ he => bal_packet P nd he) h ((without G D).map Sum.inr)
  rw [List.length_map] at cap
  obtain ⟨e,he⟩ := List.exists_mem_of_length_pos (show 0<L.length by omega)
  let F := U e
  obtain ⟨law,orth⟩ := b _ he
  have out (x) (hx : x ∈ G) (o : x ∉ D) : F (.inr x) = 0 :=
    z _ he _ (List.mem_map.mpr ⟨_,omitted.mpr ⟨hx,o⟩,rfl⟩)
  have zero (x) (hx : x ∈ G) : F (.inr x) = 0 := by
    by_cases u : x ∈ D
    · obtain ⟨g,hg,nz,r⟩ := act _ u
      have v := orth _ hg
      unfold dot at v
      rw [sum_eq G (g:=fun y => if y=x then g x*F (.inr x) else 0) (by
        intro y hy
        simp only
        by_cases eq : y=x
        · subst y;exact (if_pos rfl).symm
        rw [if_neg eq]
        by_cases dd : y ∈ D
        · rw [r y dd eq,Rat.zero_mul]
        rw [show U e (.inr y)=0 from out y hy dd,Rat.mul_zero])] at v
      rw [sum_isolate _ nd,if_pos hx] at v
      exact (Rat.mul_eq_zero.mp v).resolve_left nz
    exact out x hx u
  let c := fun f => F (.inl f)
  refine ⟨c,⟨e,inside e he,?_⟩,?_,?_⟩
  · change (0:Rat) < U e (.inl e);rw [hp.1 _ he];decide
  · intro a ha pa x ax
    apply Classical.byContradiction
    intro no
    have eq := (zero x (((P.mem _).mp ha).in_G ax)).symm.trans (law x)
    have pos := sum_pos E (fun f => (if f x then (1:Rat) else 0)*c f)
      (by
        intro f hf
        simp only
        by_cases fx : f x
        · rw [if_pos fx,Rat.one_mul];have : ¬c f<0 := fun h => no ⟨_,hf,h,fx⟩;grind
        simp [fx];exact Rat.le_refl) a ha (by simpa [ax] using pa)
    change (0:Rat) < dot E (fun f => if f x then 1 else 0) (fun f => U e (.inl f)) at pos
    rw [←eq] at pos
    grind
  intro a ha pa x ax
  apply Classical.byContradiction
  intro no
  have eq := (zero x (((P.mem _).mp ha).in_G ax)).symm.trans (law x)
  have pos := sum_pos E (fun f => -1*((if f x then (1:Rat) else 0)*c f))
    (by
      intro f hf
      simp only
      by_cases fx : f x
      · rw [if_pos fx,Rat.one_mul];have : ¬ 0 < c f := fun h => no ⟨_,hf,h,fx⟩;grind
      simp [fx];exact Rat.le_refl) a ha (by simp [ax];grind)
  rw [times] at pos
  change (0:Rat) < -1 * dot E _ (fun f => U e (.inl f)) at pos
  rw [←eq] at pos
  grind

end Erasure.Star
#print axioms Erasure.Star.Tight.circle
