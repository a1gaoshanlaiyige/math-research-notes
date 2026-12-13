import StarContacts

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

namespace Form
theorem merged_center (P : Pool T G E) (sub : L ⊆ E)
    {a : Nat} {K : Data n → Prop} (paid : AtCost T G (arms L z) a K)
    (rem : Merged T G (without L (arms L z)) d) :
    AtCost T G L (a + (without L (arms L z)).length + d) K := by
  let M := arms L z
  let R := without L M
  have sm : M ⊆ E := fun _ h => sub (in_arms.mp h).1
  have sr : R ⊆ E := fun _ h => sub (omitted.mp h).1
  have cut (e) (h : e ∈ L) : e ∈ M ∨ e ∈ R := by
    by_cases a : e ∈ M
    · exact .inl a
    exact .inr (omitted.mpr ⟨h,a⟩)
  intro s
  obtain ⟨A,u,p⟩ := paid s
  obtain ⟨B,v,q⟩ := across_star (z:=z) P sm (fun _ h => (in_arms.mp h).2) sr
    (fun _ h g => (omitted.mp h).2 (in_arms.mpr ⟨(omitted.mp h).1,g⟩)) s
  obtain ⟨C,w,r⟩ := rem s
  refine ⟨A++(B++C),?_,?_⟩
  · change (A++(B++C)).length ≤ a + R.length + d
    rw [List.length_append,List.length_append]; omega
  intro F h g o k e he f hf ne
  obtain ⟨a,b⟩ := zero_append.mp o
  obtain ⟨b,c⟩ := zero_append.mp b
  rcases cut e he with u|u <;> rcases cut f hf with v|v
  · exact p _ h g a k _ u _ v ne
  · exact q _ h g b _ u _ v
  · exact fun l ez fz x ex y fy => (h.sym _ _).trans (q _ h g b _ v _ u l fz ez y fy x ex)
  exact r _ h g c _ u _ v ne

theorem radial_discount (hz : z ∈ G) (ng : G.Nodup) (u : Reps T U) (nd : s.Nodup) (P : Pool T G E)
    (sh : Shut T U G) (h : ChartOn T s G D)
    {a : Nat} (rpf : AtCost T G (arms E z) a (fun _ => True))
    (merge : AtCost T G (without E (arms E z)) d (fun M => wedgeZero T G M z)) :
    s.length ≤ a + d +
      (G.length-1-2*deg E z)/2 + D.length +
      Anchor.bin ((without U G).length+1) + 1 := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨A,l₁,m⟩ := radial P hz s I ng
  obtain ⟨B,l₂,n⟩ := rpf s
  obtain ⟨W,l₃,r⟩ := merge s
  let L := A++(B++W)
  have p : L.length ≤ a + d +
      (G.length-1-2*deg E z)/2 := by
    unfold L
    rw [List.length_append,List.length_append]
    omega
  have pay (F) (hf : Valid T s F) (jump : Zero G (diag F)) (u : Zero L F) :
      ∀ v ∈ G, wedgeZero T G F v := by
    obtain ⟨y,b⟩ := zero_append.mp u
    obtain ⟨z,a⟩ := zero_append.mp b
    have near := recover_at P hz hf jump (n F hf jump z trivial)
    exact radial_complete P hf jump (m F hf jump y) near (r F hf jump a near)
  let O := without U G
  apply WedgeCost.bound u _ nd
  refine ⟨(L++(D.map fun x => some (x,x)))++(slots O),?_,?_⟩
  · simp only [List.length_append,List.length_map,slots_length,O]
    omega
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


end Form
end Erasure.Star
