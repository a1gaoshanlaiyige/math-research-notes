import StarSixStart
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

def Sponsor (T : Table n t m) (G : List (Fin n)) (i j : Fin t) :=
  ∃ p : (Fin n → Rat) → Rat, ∃ b : Rat, Hom p ∧ (∀ f, Zero G f → p f = 0) ∧
    p (row T i) ≠ b ∧ ∀ v, v≠i → v≠j → p (row T v) = b

structure Loose (T : Table n t m) (G : List (Fin n)) (s : List (Fin t)) : Prop where
  clear : ∀i∈s, ¬Plain T i
  anti : ∀ i∈s, ∀ j∈s, Sponsor T G i j → Sponsor T G j i → i=j

theorem Loose.grid (h : Loose T G s) (u : Reps T U) (hi : i∈s) : Nonempty (Grid T U i) := by
  rcases u.row i with ⟨x,_,a,_,b,_,l⟩|hg
  · exact False.elim (h.clear i hi (.inl ⟨_,_,_,l⟩))
  exact hg

theorem Loose.choose (G : List (Fin n)) (nd : r.Nodup) (ok : ∀i∈r,¬ Plain T i) :
    ∃ s, s.Nodup ∧ s ⊆ r ∧ Loose T G s ∧ ∀ i∈r, i∉s → ∃ j∈s, Sponsor T G i j := by
  induction r with
  | nil => exact ⟨[],by simp,List.Subset.refl _,⟨ok,by simp⟩,by simp⟩
  | cons i r ih =>
    obtain ⟨not,nr⟩ := List.nodup_cons.mp nd
    obtain ⟨s,ns,sub,L,f⟩ := ih nr (fun _ hx => ok _ (List.mem_cons_of_mem _ hx))
    have smaller := sub.trans (List.subset_cons_of_subset i (List.Subset.refl r))
    by_cases e : ∃ j∈s, Sponsor T G i j ∧ Sponsor T G j i
    · obtain ⟨j,hj,p,_⟩ := e
      refine ⟨s,ns,smaller,L,?_⟩
      intro x hx off
      rcases List.mem_cons.mp hx with rfl|hr
      · exact ⟨_,hj,p⟩
      exact f x hr off
    have inc : i::s ⊆ i::r := List.cons_subset_cons i sub
    refine ⟨i::s,List.nodup_cons.mpr ⟨fun h => not (sub h),ns⟩,inc,⟨fun _ h => ok _ (inc h),?_⟩,?_⟩
    · intro x hx y hy p q
      rcases List.mem_cons.mp hx with rfl|hx <;> rcases List.mem_cons.mp hy with eq|hy
      · exact eq.symm
      · exact False.elim (e ⟨_,hy,p,q⟩)
      · subst y
        exact False.elim (e ⟨_,hx,q,p⟩)
      exact L.anti _ hx _ hy p q
    intro x hx hn
    have a := (List.mem_cons.mp hx).resolve_left (fun h => hn (List.mem_cons.mpr (.inl h)))
    obtain ⟨j,hj,p⟩ := f x a (fun h => hn (List.mem_cons_of_mem _ h))
    exact ⟨_,List.mem_cons_of_mem _ hj,p⟩

theorem sponsor_peel {A : List (Fin n)} {p : (Fin n → Rat) → Rat}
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




theorem Sponsor.cut (p : Sponsor T G i j) (hi : i ∈ r) (sub : s ⊆ r)
    (hi' : i∉s) (hj' : j∉s) (ne : 0<s.length) : Peels T r s G := by
  obtain ⟨v,hv⟩ := List.exists_mem_of_length_pos ne
  obtain ⟨p,b,h,loc,off,all⟩ := p
  have van : ∀v∈s, p (row T v)=b := fun _ hx =>
    all _ (fun eq => hi' (eq ▸ hx)) (fun eq => hj' (eq ▸ hx))
  refine sponsor_peel h loc ⟨_,Space.diff hi (sub hv) T,?_⟩
    (fun f hf => hf _ b h van) sub
  rw [h,van _ hv]
  grind

private theorem local_reduce : ∀ z x x' y y' : Bool,
    one z x x' → one z y y' → ¬(x = true ∧ y = true) →
      (¬(x = true ∧ y' = true) → x = false) ∧
      (¬(x' = true ∧ y = true) → y = false) ∧
      (¬(x' = true ∧ y' = true) → one z x y) := by
  unfold one
  decide


theorem Meets.sponsor (h : Meets T G i e f z) (g : Meets T G j e f z) (ne : i ≠ j) :
    Sponsor T G i j := by
  obtain ⟨x,ex,dx,y,fy,dy,q⟩ := h.spot
  obtain ⟨u,eu,du,v,fv,dv,p⟩ := g.spot
  obtain ⟨a,A⟩ := h.first.through h.ez ex (Ne.symm dx)
  obtain ⟨b,B⟩ := h.second.through h.fz fy (Ne.symm dy)
  have on := (q i).mpr rfl
  have data (l) (hi : l≠i) (hj : l≠j) := And.intro
    (local_reduce _ _ _ _ _ (A.line l) (B.line l) (fun e => hi ((q l).mp e)))
    (show ¬(T.w l u=true ∧ T.w l v=true) from fun e => hj ((p l).mp e))
  rcases ((A.mark u).mp eu).resolve_left du with rfl|rfl <;>
    rcases ((B.mark v).mp fv).resolve_left dv with rfl|rfl
  · exact False.elim (ne (q.only p))
  · exact ⟨fun f => f u,0,fun _ _ _ => rfl,fun _ k => k _ A.ha,
      by simp [row,bit,on.1],fun l hi hj => by
        simp [row,bit,(data l hi hj).1.1 (data l hi hj).2]⟩
  · exact ⟨fun f => f v,0,fun _ _ _ => rfl,fun _ k => k _ B.ha,
      by simp [row,bit,on.2],fun l hi hj => by
        simp [row,bit,(data l hi hj).1.2.1 (data l hi hj).2]⟩
  refine ⟨total z x y,1,total_hom _ _ _,?_,?_,?_⟩
  · intro g hg
    simp [total,hg z A.hx,hg x A.ha,hg y B.ha,Rat.add_zero]
  · rw [Ne,total_one]
    simp [one,on.1,on.2]
  intro l hi hj
  exact (total_one _ _ _ _ _).mpr ((data l hi hj).1.2.2 (data l hi hj).2)

theorem Meets.unique (hs : Loose T G s) (hi : i∈s) (hj : j∈s)
    (h : Meets T G i e f z) (g : Meets T G j e f z) : i=j :=
  Classical.byContradiction fun ne => ne (hs.anti _ hi _ hj (h.sponsor g ne) (g.sponsor h (Ne.symm ne)))
end Erasure.Star
