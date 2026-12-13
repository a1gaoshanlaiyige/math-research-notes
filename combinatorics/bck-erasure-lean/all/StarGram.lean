import StarDual

/-!
# Paying only for wedges and affine coordinates

A private test r*u from a rectangle is (1-x-a)(1-b-y).
Modulo affine terms the two same-column products vanish and the two
opposite-corner products are wedges, even when entries coincide.
One arbitrary endpoint per arm suffices.  All uses of rational
linear algebra below are on the original full list of witnesses.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace P1.Dynamic


namespace Form

def WedgeCost (T : Table n t m) (s : List (Fin t)) (U : List (Fin n)) (d : Nat) :=
  ∃ L : List (Slot n), L.length ≤ d ∧ ∀ F, Valid T s F → F none = 0 →
    Zero L F → Zero U (diag F) ∧ ∀ i, ∀ g : Grid T U i, matrix F g.r g.u = 0

private def Hom' (p : Data n → Rat) := ∀ f g k, p (axpy f g k) = p f + k * p g

private theorem private_test (u : Reps T U) (i : Fin t) :
    ∃ p : Data n → Rat, Hom' p ∧ (∀ j, p (feature (row T j)) = 0 ↔ j ≠ i) ∧
      ∀ F, F none = 0 → (Zero U (diag F) ∧ ∀ i, ∀ g : Grid T U i, matrix F g.r g.u = 0) → p F = 0 := by
  rcases u.row i with ⟨x,hx,a,ha,b,hb,h⟩ | hg
  · refine ⟨fun F => total x a b (diag F) - F none,?_,?_,?_⟩
    · intro F G k
      change total x a b (axpy (diag F) (diag G) k) - (F none + k*G none) = _
      rw [total_hom]
      grind
    · intro j
      have read : diag (feature (row T j)) = row T j := by
        funext l
        cases hv : T.w j l <;> simp [diag,matrix,feature,row,bit,hv]
      dsimp only
      rw [read,← h j,←total_one x a b T j]
      change _ - (1 : Rat) = 0 ↔ _
      grind
    intro F hz hv
    have d (x) (hx : x ∈ U) : diag F x = 0 := hv.1 _ hx
    simp only [total,d _ hx,d _ ha,d _ hb,hz]
    grind
  let g := Classical.choice hg
  refine ⟨fun F => matrix F g.r g.u,fun _ _ _ => rfl,?_,fun _ _ hz =>
    hz.2 i g⟩
  intro j
  rw [Ne,←g.spot j]
  cases hr : T.w j g.r <;> cases hu : T.w j g.u <;>
    simp [matrix,feature,row,bit,hr,hu] <;> grind

theorem WedgeCost.bound (u : Reps T U) {d : Nat} (cost : WedgeCost T s U d)
    (nd : s.Nodup) : s.length ≤ d + 1 := by
  obtain ⟨L,cap,done⟩ := cost
  let v := fun i => Classical.choose (private_test u i)
  have law (i) : Hom' (v i) ∧ (∀ j, v i (feature (row T j)) = 0 ↔ j ≠ i) ∧
      ∀ F, F none = 0 → (Zero U (diag F) ∧ ∀ i, ∀ g : Grid T U i, matrix F g.r g.u = 0) → v i F = 0 :=
    Classical.choose_spec (private_test u i)
  let pass := fun i F => Valid T s F ∧ v i F = 0
  let hit := fun i F => Valid T s F ∧ v i F ≠ 0
  have h₀ := valid_closed T s
  have closed (i) : Closed (pass i) := by
    constructor
    · refine ⟨h₀.1,?_⟩
      have p := (law i).1 (fun _ => 0) (fun _ => 0) 1
      have e : axpy (fun _ => 0) (fun _ => 0) 1 = fun _ : Slot n => 0 := by
        funext x; simp [axpy] <;> grind
      rw [e] at p
      grind
    intro f g k hf hg
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    rw [(law i).1,hf.2,hg.2,Rat.mul_zero,Rat.add_zero]
  have add (i f g c) (hf : hit i f) (hg : pass i g) : hit i (axpy f g c) := by
    refine ⟨h₀.2 _ _ _ hf.1 hg.1,?_⟩
    rw [(law i).1,hg.2,Rat.mul_zero,Rat.add_zero]
    exact hf.2
  have tri : Tri pass hit s (fun i => feature (row T i)) := by
    intro i hi
    refine ⟨⟨square T hi,fun e => ((law i).2.1 i).mp e rfl⟩,
      fun j _ hj => ⟨square T hi,((law j).2.1 i).mpr (by omega)⟩⟩
  obtain ⟨r,F,_,_,len,hf,hz⟩ := clear_tri pass hit closed add s nd _ tri (none::L)
  have empty : r = [] := by
    apply Classical.byContradiction
    intro hn
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr hn)
    have h := (hf i hi).1
    have e := hz i hi none List.mem_cons_self
    exact h.2 ((law i).2.2 _ e (done _ h.1 e (fun x hx => hz _ hi _ (List.mem_cons_of_mem none hx))))
  rw [empty,List.length_nil,List.length_cons] at len
  omega

def corners : List (Fin n) → List (Slot n)
  | [] => []
  | x::l => (l.map fun y => some (x,y)) ++ corners l

theorem corners_length (l : List (Fin n)) :
    (corners l).length = Anchor.bin l.length := by
  induction l with
  | nil => simp [corners,Anchor.bin]
  | cons a r ih =>
    rw [corners,List.length_append,List.length_map,List.length_cons,ih,
      Anchor.bin_add r.length 1]
    simp [show Anchor.bin 1 = 0 by decide,Nat.add_comm]

theorem corners_mem (l : List (Fin n)) (hx : x ∈ l) (hy : a ∈ l) (ne : x ≠ a) :
    some (x,a) ∈ corners l ∨ some (a,x) ∈ corners l := by
  induction l with
  | nil => simp at hx
  | cons z l ih =>
    rw [corners]
    rcases List.mem_cons.mp hx with rfl|hx'
    · exact .inl (List.mem_append.mpr (.inl (List.mem_map.mpr
        ⟨a,(List.mem_cons.mp hy).resolve_left ne.symm,rfl⟩)))
    rcases List.mem_cons.mp hy with rfl|hy
    · exact .inr (List.mem_append.mpr (.inl (List.mem_map.mpr ⟨x,hx',rfl⟩)))
    exact (ih hx' hy).imp (fun h => List.mem_append.mpr (.inr h))
      (fun h => List.mem_append.mpr (.inr h))

variable {F : Data n}

private theorem endpoints (P : Pool T G E) (sub : L ⊆ arms E z) :
    ∃ W : List (Fin n), W.length = L.length ∧
      (∀ w ∈ W, w ∈ G ∧ ∃ a, a ∈ G ∧ Triple T z w a) ∧
      ∀ e ∈ L, ∃ w ∈ W, e w ∧ w ≠ z := by
  induction L with
  | nil => exact ⟨[],by simp⟩
  | cons e L ih =>
    obtain ⟨a,b,h⟩ := P.arm (sub List.mem_cons_self)
    obtain ⟨W,len,adj,inc⟩ := ih (fun _ he => sub (List.mem_cons_of_mem _ he))
    refine ⟨a::W,by simp [len],?_,?_⟩
    · intro w hw
      rcases List.mem_cons.mp hw with rfl|d
      · exact ⟨h.ha,b,h.hb,h.line⟩
      exact adj _ d
    intro e' he'
    rcases List.mem_cons.mp he' with rfl|d
    · exact ⟨a,List.mem_cons_self,h.rotate.here,h.xa.symm⟩
    obtain ⟨w,hw,p,q⟩ := inc _ d
    exact ⟨w,List.mem_cons_of_mem _ hw,p,q⟩


private theorem cut (hf : Valid T s F) (jump : Zero G (diag F))
    (hx : x ∈ G) (hy : y ∈ G) (hz : z ∈ G) (e : Triple T x y z) :
    matrix F x y = 0 := by
  have p := (hf.col_tangent (jump _ hx)).sum e
  have q := (hf.col_tangent (jump _ hy)).sum e
  have r := (hf.col_tangent (jump _ hz)).sum e
  rw [show matrix F x x = 0 from jump _ hx] at p
  rw [show matrix F y y = 0 from jump _ hy,hf.sym y x] at q
  rw [show matrix F z z = 0 from jump _ hz,hf.sym z x,hf.sym z y] at r
  grind

private theorem reduce (P : Pool T G E) (hf : Valid T s F) (jump : Zero G (diag F))
    (hz : z ∈ G) (hx : x ∈ G) (ha : a ∈ G) (hy : y ∈ G) (tr : Triple T z x a)
    (inc : ∀ e ∈ arms E z, ∃ w ∈ W, e w ∧ w ≠ z)
    (base : matrix F y z = 0) (off : Zero W (matrix F y)) :
    matrix F y x = 0 := by
  have h := (hf.col_tangent (jump _ hy)).sum tr
  by_cases zx : z = x
  · exact zx ▸ base
  by_cases za : z = a
  · rw [←za] at h; grind
  by_cases xa : x = a
  · rw [←xa] at h; grind
  have art : ArmAt T G (tri z x a) z x a := ⟨hz,hx,ha,zx,za,xa,tr,fun _ => Iff.rfl⟩
  obtain ⟨w,mw,edge,ne⟩ := inc (tri z x a) (in_arms.mpr ⟨(P.mem _).mpr art.hits,art.here⟩)
  rcases (art.mark w).mp edge with rfl|rfl|rfl
  · contradiction
  · exact off _ mw
  have := off _ mw
  grind

def wedgeZero (T : Table n t m) (G : List (Fin n)) (F : Data n) (z : Fin n) :=
  ∀ x ∈ G, ∀ a ∈ G, ∀ y ∈ G, ∀ b ∈ G, Triple T z x a → Triple T z y b →
    matrix F x y = 0

theorem payAt (P : Pool T G E) (hz : z ∈ G) (s : List (Fin t)) :
    ∃ L : List (Slot n), L.length = Star.price E z ∧ ∀ F, Valid T s F → Zero G (diag F) →
      Zero L F → wedgeZero T G F z := by
  obtain ⟨W,len,adj,inc⟩ := endpoints P (List.Subset.refl (arms E z))
  refine ⟨corners W,by rw [corners_length,len]; rfl,?_⟩
  intro F hf jump paid x hx a ha y hy b hb tr tr'
  exact reduce P hf jump hz hy hb hx tr' inc
    (cut hf jump hx hz ha tr.rotate.flip) (by
      intro w mw
      obtain ⟨hw,d,hd,line⟩ := adj _ mw
      rw [hf.sym x w]
      refine reduce P hf jump hz hx ha hw tr inc (cut hf jump hw hz hd line.rotate.flip) ?_
      intro u mu
      by_cases e : w = u
      · exact e ▸ (show matrix F w w = 0 from jump _ hw)
      rcases corners_mem W mw mu e with h|h
      · exact paid _ h
      exact (hf.sym _ _).trans (paid _ h))


private theorem payAll (P : Pool T G E) (sub : V ⊆ G) (s : List (Fin t)) :
    ∃ L : List (Slot n), L.length = tally V (Star.price E) ∧
      ∀ F, Valid T s F → Zero G (diag F) → Zero L F → ∀ z ∈ V, wedgeZero T G F z := by
  induction V with
  | nil => exact ⟨[],by simp [tally_nil]⟩
  | cons z V ih =>
    obtain ⟨L,p,h⟩ := payAt P (sub List.mem_cons_self) s
    obtain ⟨R,q,g⟩ := ih (fun _ h => sub (List.mem_cons_of_mem _ h))
    refine ⟨L++R,by simp [tally_cons,p,q],?_⟩
    intro F hf jump paid v mv
    obtain ⟨a,b⟩ := zero_append.mp paid
    rcases List.mem_cons.mp mv with rfl|d
    · exact h _ hf jump a
    exact g _ hf jump b _ d

theorem gridZero (g : Grid T U i) (sh : Shut T U G) (hr : g.r ∈ G)
    (hf : Valid T s F) (jump : Zero G (diag F)) (pay : ∀ z ∈ G, wedgeZero T G F z) :
    matrix F g.r g.u = 0 := by
  obtain ⟨x,a,_,b,y,u,w,v⟩ := g.inside sh hr
  have xb := cut hf jump x b w g.left
  have ay := cut hf jump a y v g.right
  have xy := pay _ a _ x _ hr _ y _ v g.top.rotate.flip g.right
  have ab := pay _ x _ a _ hr _ b _ w g.top g.left
  have h := (hf.col_tangent (jump _ u)).sum g.top
  rw [hf.sym g.u g.x,hf.sym g.u g.a,hf.sym g.u g.r] at h
  have h₁ := (hf.col_tangent (jump _ x)).sum g.bottom
  have h₂ := (hf.col_tangent (jump _ a)).sum g.bottom
  grind

theorem wedge_bound (u : Reps T U) (nd : s.Nodup) (P : Pool T G E)
    (sh : Shut T U G) (h : ChartOn T s G D) :
    s.length ≤ tally G (Star.price E) + D.length +
      Anchor.bin ((without U G).length+1) + 1 := by
  obtain ⟨L,p,pay⟩ := payAll P (List.Subset.refl G) s
  let O := without U G
  apply WedgeCost.bound u _ nd
  refine ⟨(L++(D.map fun x => some (x,x)))++(slots O),?_,?_⟩
  · simp only [List.length_append,List.length_map,p,slots_length,O,Nat.le_refl]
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
#print axioms Erasure.Star.Form.wedge_bound
