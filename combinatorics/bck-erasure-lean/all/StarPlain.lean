import StarSevenCentre
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


def Plain (T : Table n t m) (i : Fin t) : Prop :=
  (∃ x a b, LinearHit T i x a b) ∨ (∃ x, ∀ j,T.w j x=true ↔ i=j)

theorem Plain.off (p : Plain T i) (hs : Sparse T s) : i ∉ s := by
  intro hi
  rcases p with ⟨x,a,b,h⟩|⟨x,h⟩
  · exact (h i).mp (hs.line x a b [i] (by simp)
      (fun j _ f => (h j).mpr (fun e => f (List.mem_singleton.mpr e))) i hi) rfl
  have f := hs.bit x [i] (by simp) (fun j _ f => Bool.eq_false_iff.mpr
    (fun e => f (List.mem_singleton.mpr ((h j).mp e).symm))) i hi
  rw [(h i).mpr rfl] at f
  contradiction

private theorem plain_peel {A : List (Fin n)} {p : (Fin n → Rat) → Rat}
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



theorem Plain.toll (p : Plain T i) (hi : i ∈ r) (hs : s ⊆ r) (ne : i ∉ s)
    (nonempty : 0 < s.length) (nd : r.Nodup) :
    ∃ B, Peels T r (r.erase i) B := by
  have incl : r.erase i ⊆ r := List.erase_subset
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos nonempty
  have neq : i ≠ j := fun e => ne (e.symm ▸ hj)
  have off {x} (h : x ∈ r.erase i) : x ≠ i :=
    fun e => nd.not_mem_erase (e ▸ h)
  rcases p with ⟨x,a,b,l⟩|⟨x,l⟩
  · have mark (v) := (total_one x a b T v).trans (l v)
    refine ⟨[x,a,b],plain_peel (total_hom _ _ _) ?_
      ⟨_,Space.diff hi (hs hj) T,?_⟩
      (fun f hf => hf _ _ (total_hom _ _ _) (fun u hu => (mark u).mpr (off hu))) incl⟩
    · intro f hz
      simp [total,hz x (by simp),hz a (by simp),hz b (by simp),Rat.add_zero]
    rw [total_hom,(mark j).mpr neq.symm]
    have h : total x a b (row T i) ≠ 1 := fun e => (mark i).mp e rfl
    grind
  have zero (u) (hu : u≠i) : T.w u x=false :=
    Bool.eq_false_iff.mpr (fun e => hu ((l u).mp e).symm)
  have hom : Hom (fun f : Fin n → Rat => f x) := fun _ _ _ => rfl
  exact ⟨[x],plain_peel hom (fun _ k => k _ List.mem_cons_self)
    ⟨_,Space.diff hi (hs hj) T,by simp [axpy,row,bit,(l i).mpr rfl,zero j neq.symm] <;> grind⟩
    (fun f hf => hf _ 0 hom (fun u hu => by simp [row,bit,zero u (off hu)])) incl⟩

theorem count_plain (u : Reps T U) (hs : Sparse T s) (ns : s.Nodup)
    (big : 11 ≤ s.length) (nd : r.Nodup) (sub : s ⊆ r)
    {Q : List (Fin t)} (nq : Q.Nodup) (qr : Q ⊆ r)
    (all : ∀ i ∈ Q, Plain T i) (chart : ChartOn T r (List.finRange n) D) :
    Q.length + 5 ≤ D.length := by
  induction Q generalizing r D with
  | nil =>
    have cut : ChartOn T s U D :=
      fun f hf hz x _ => chart f (hf.restrict sub) hz _ (List.mem_finRange x)
    have b := hs.strict_chart u ns cut
    by_cases h : D.length ≤ 4
    · have a := Anchor.bin_mono (show D.length+1 ≤ 5 by omega)
      rw [show Anchor.bin 5=10 by decide] at a
      omega
    simp only [List.length_nil]
    omega
  | cons i Q ih =>
    have a := all i List.mem_cons_self
    have off := a.off hs
    obtain ⟨B,H⟩ := a.toll (qr List.mem_cons_self) sub off (by omega) nd
    obtain ⟨F,f,l⟩ := H _ _ (fun _ _ => List.mem_finRange _) chart
    obtain ⟨absent,low⟩ := List.nodup_cons.mp nq
    have c := ih (nd.erase i)
      (fun j hj => (List.mem_erase_of_ne (show j ≠ i from fun e => off (e ▸ hj))).mpr (sub hj))
      low (fun j hj => (List.mem_erase_of_ne (show j ≠ i from fun e => absent (e ▸ hj))).mpr
        (qr (List.mem_cons_of_mem _ hj))) (fun _ h => all _ (List.mem_cons_of_mem _ h)) f
    rw [List.length_cons];omega
end Erasure.Star
#print axioms Erasure.Star.count_plain
