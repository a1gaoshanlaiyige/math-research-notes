import StarReclose
/-!
# Split a chart along a star

The radial tests on an arbitrary spanning chart charge only its
coordinates outside the star. If the star loses rank, the same loss
lowers its internal quadratic charge.
-/

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

theorem ChartOn.exchange (h : ChartOn T s G (V++D)) (hy : y ∈ G)
    {f} (hf : Space T s f) (hv : Zero V f) (loss : f y ≠ 0) :
    ∃ p ∈ D, ChartOn T s G ((y::V)++D.erase p) := by
  apply Classical.byContradiction
  intro no
  have active (p) (hp : p ∈ D) :
      ∃ g, Space T s g ∧ Zero V g ∧ g y = 0 ∧ g p ≠ 0 ∧ ∀ x ∈ D, x ≠ p → g x = 0 := by
    apply Classical.byContradiction
    intro hd
    apply no
    refine ⟨p,hp,?_⟩
    intro g hg hz
    obtain ⟨a,b⟩ := zero_append.mp hz
    have z : Zero V g := fun _ u => a _ (List.mem_cons_of_mem _ u)
    have prev : ∀ x ∈ D, x ≠ p → g x = 0 :=
      fun x hx hn => b x ((List.mem_erase_of_ne hn).mpr hx)
    apply h g hg
    refine zero_append.mpr ⟨z,?_⟩
    intro x hx
    by_cases eq : x = p
    · subst x
      exact Classical.byContradiction (fun hn => hd ⟨g,hg,z,a _ List.mem_cons_self,hn,prev⟩)
    exact prev x hx eq
  have step (l : List (Fin n)) (hl : l ⊆ D) :
      ∃ g, Space T s g ∧ Zero V g ∧ g y ≠ 0 ∧ Zero l g := by
    induction l with
    | nil => exact ⟨f,hf,hv,loss,by simp [Forest.Zero]⟩
    | cons p l ih =>
      obtain ⟨u,hu,vu,yn,hz⟩ := ih (fun _ hx => hl (List.mem_cons_of_mem _ hx))
      obtain ⟨g,hg,vg,ey,hp,hg'⟩ := active p (hl List.mem_cons_self)
      refine ⟨axpy u g (-(u p/g p)),(space_closed T s).2 _ _ _ hu hg,?_,?_,?_⟩
      · intro x hx
        simp only [axpy,vu x hx,vg x hx,Rat.mul_zero,Rat.add_zero]
      · simpa only [axpy,ey,Rat.mul_zero,Rat.add_zero] using yn
      intro x hx
      by_cases hx' : x = p
      · subst x
        unfold axpy
        rw [Rat.neg_mul,Rat.div_mul_cancel hp,Rat.add_neg_cancel]
      simp only [axpy,hg' x (hl hx) hx',Rat.mul_zero,Rat.add_zero]
      exact hz _ ((List.mem_cons.mp hx).resolve_left hx')
  obtain ⟨g,hg,v,y0,d⟩ := step D (List.Subset.refl _)
  exact y0 (h _ hg (zero_append.mpr ⟨v,d⟩) _ hy)

theorem ChartOn.complete {V D : List (Fin n)} (h : ChartOn T s G (V++D)) (sub : X ⊆ G) (inc : V ⊆ X) :
    ∃ C R, C ⊆ X ∧ C.length+R.length = V.length+D.length ∧
      ChartOn T s X C ∧ ChartOn T s G (C++R) := by
  by_cases good : ChartOn T s X V
  · exact ⟨V,D,inc,rfl,good,h⟩
  obtain ⟨f,hf,v,y,hy,ne⟩ :
      ∃ f, Space T s f ∧ Zero V f ∧ ∃ y ∈ X, f y ≠ 0 := by
    apply Classical.byContradiction
    intro no
    exact good (fun f hf hv y hy => Classical.byContradiction (fun b => no ⟨f,hf,hv,y,hy,b⟩))
  obtain ⟨p,hp,h'⟩ := h.exchange (sub hy) hf v ne
  have len := List.length_erase_of_mem hp
  have pos := List.length_pos_of_mem hp
  have part : y::V ⊆ X := by
    intro a ha
    rcases List.mem_cons.mp ha with rfl|u
    · exact hy
    exact inc u
  obtain ⟨C,R,ac,l,chart,c⟩ := h'.complete sub part
  rw [List.length_cons] at l
  exact ⟨C,R,ac,by omega,chart,c⟩
termination_by D.length
decreasing_by omega

namespace Form
theorem cheap_star (P : Pool T G E) (hz : z ∈ G) (I : Indexing T G E z d)
    (sub : V ⊆ z::I.leaves) (h : ChartOn T s (z::I.leaves) V)
    {M : Data n} (hf : Valid T s M) (jump : Zero G (diag M)) (paid : Zero (corners V) M) :
    ∀ e ∈ arms E z, ∀ f ∈ arms E z, e ≠ f → joinZero M e f := by
  have owned (e) (he : e ∈ arms E z) (x) (ex : e x) : x ∈ z::I.leaves := by
    by_cases eq : x = z
    · exact List.mem_cons.mpr (.inl eq)
    exact List.mem_cons_of_mem _ ((I.adj P).mpr ⟨eq,_,(in_arms.mp he).1,(in_arms.mp he).2,ex⟩)
  have inner (x) (hx : x ∈ V) : Zero (z::I.leaves) (matrix M x) := by
    apply h _ (hf.col_tangent (jump _ ((I.expose P hz).sub (sub hx))))
    intro y hy
    by_cases eq : x = y
    · subst y;exact jump _ ((I.expose P hz).sub (sub hx))
    rcases corners_mem V hx hy eq with e|e
    · exact paid _ e
    exact (hf.sym _ _).trans (paid _ e)
  intro e he f hff _ _ _ _ x ex y ey
  exact h _ (hf.col_tangent (jump _ ((I.expose P hz).sub (owned _ he _ ex))))
    (fun a ha => (hf.sym _ _).trans (inner a ha _ (owned _ he _ ex))) _ (owned f hff _ ey)

theorem radial_outside (P : Pool T G E) (hz : z ∈ G) (I : Indexing T G E z d)
    (sub : V ⊆ z::I.leaves) (h : ChartOn T s G (V++R))
    {M : Data n} (hf : Valid T s M) (jump : Zero G (diag M))
    (paid : Zero (R.map fun y => some (z,y)) M) : closeRadial T G E z M := by
  have all : Zero G (matrix M z) := by
    apply h _ (hf.col_tangent (jump _ hz))
    refine zero_append.mpr ⟨?_,fun y hy => paid _ (List.mem_map.mpr ⟨y,hy,rfl⟩)⟩
    intro x hx
    rcases List.mem_cons.mp (sub hx) with eq|m
    · rw [eq];exact jump _ hz
    obtain ⟨_,_,l⟩ := ((I.adj P).mp m).line P
    exact hf.disjoint l
  exact fun _ _ _ x hx _ _ _ => all _ hx

private theorem swing_bill {b x : Nat} (lo : 3 ≤ b) (small : x < b) :
    Anchor.bin x + 2*b ≤ Anchor.bin b + x+3 := by
  induction b with
  | zero => omega
  | succ b ih =>
    by_cases hb : 3 ≤ b
    · have e := Anchor.bin_add b 1
      rw [show Anchor.bin 1=0 by decide,Nat.mul_one] at e
      by_cases u : x < b
      · have := ih hb u;omega
      rw [show x=b by omega];omega
    rw [show b+1=3 by omega] at small ⊢
    have lim : ∀ x : Fin 3, Anchor.bin x.val + 2*3 ≤ Anchor.bin 3+x.val+3 := by decide
    exact lim ⟨x,small⟩


theorem trade (hz : z ∈ G) (u : Reps T U) (nd : s.Nodup) (P : Pool T G E)
    (sh : Shut T U G) (h : ChartOn T s G D)
    {a : Nat} (rpf : AtCost T G (arms E z) a (fun _ => True))
    (merge : AtCost T G (without E (arms E z)) d (fun M => wedgeZero T G M z))
    {b δ : Nat} (cp : d ≤ b) (lim : a+d+δ ≤ Anchor.bin (deg E z)+b)
    (dim : D.length ≤ deg E z+q) (reserve : δ+3 ≤ deg E z) :
    s.length + δ ≤ Anchor.bin (deg E z) + b + q + D.length +
      Anchor.bin ((without U G).length+1) + 1 := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨C,R,sub,len,aux,full⟩ := ChartOn.complete (V:=[]) (D:=D)
    (by exact h) (I.expose P hz).sub (by simp)
  rw [List.length_nil,Nat.zero_add] at len
  let A := R.map fun x => some (z,x)
  have m (F) (hf : Valid T s F) (jump : Zero G (diag F)) (paid : Zero A F) :=
    radial_outside P hz I sub full hf jump paid
  obtain ⟨B,l₂,n⟩ :
    ∃ S : List (Slot n), S.length + R.length + d + δ ≤ Anchor.bin (deg E z) + b + q ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero S F →
        ∀ e ∈ arms E z, ∀ f ∈ arms E z, e ≠ f → joinZero F e f := by
    by_cases big : deg E z ≤ C.length
    · obtain ⟨B,l₂,p⟩ := rpf s
      exact ⟨B,by omega,fun _ v g paid => p _ v g paid trivial⟩
    have save := swing_bill (show 3 ≤ deg E z by omega) (Nat.lt_of_not_ge big)
    exact ⟨corners C,by rw [corners_length]; omega,fun _ v g paid => cheap_star P hz I sub aux v g paid⟩
  obtain ⟨W,l₃,r⟩ := merge s
  let L := A++(B++W)
  have p : L.length + δ ≤ Anchor.bin (deg E z) + b + q := by
    unfold L A
    rw [List.length_append,List.length_append,List.length_map]
    omega
  have pay (F) (hf : Valid T s F) (jump : Zero G (diag F)) (u : Zero L F) :
      ∀ v ∈ G, wedgeZero T G F v := by
    obtain ⟨y,b⟩ := zero_append.mp u
    obtain ⟨z,a⟩ := zero_append.mp b
    have near := recover_at P hz hf jump (n F hf jump z)
    exact radial_complete P hf jump (m F hf jump y) near (r F hf jump a near)
  let O := without U G
  have claim : s.length ≤ L.length + D.length + Anchor.bin (O.length+1) + 1 := by
    apply WedgeCost.bound u _ nd
    refine ⟨L++(D.map fun x => some (x,x))++(slots O),?_,?_⟩
    · simp only [List.length_append,List.length_map,slots_length];omega
    intro F hf hz z
    obtain ⟨⟨c,d⟩,a⟩ := (zero_append.mp z).imp_left zero_append.mp
    have jump : Zero G (diag F) := h _ (hf.lin_tangent hz) fun x hx =>
      d _ (List.mem_map.mpr ⟨x,hx,rfl⟩)
    have outside (x) (hx : x ∈ O) (y) (hy : y ∈ O) : matrix F x y = 0 := by
      rcases slots_mem O hx hy with h|h
      · exact a _ h
      exact (hf.sym x y).trans (a _ h)
    constructor
    · intro x hx
      by_cases m : x ∈ G
      · exact jump x m
      exact outside x (omitted.mpr ⟨hx,m⟩) x (omitted.mpr ⟨hx,m⟩)
    intro i g
    by_cases m : g.r ∈ G
    · exact gridZero g sh m hf jump (pay F hf jump c)
    exact outside _ (omitted.mpr ⟨g.memR,m⟩) _
      (omitted.mpr ⟨g.memU,fun x => m ((link g _ sh).mpr x)⟩)

  unfold O at claim
  omega

end Form
end Erasure.Star
