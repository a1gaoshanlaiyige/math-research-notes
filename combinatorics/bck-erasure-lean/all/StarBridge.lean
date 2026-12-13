import StarTriangle

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

theorem Tight.offDegree (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (hw : w ∈ G) :
    deg (without E (arms E z)) w ≤ q+2 := by
  let N := without E (arms E z)
  have e := C.size
  have nd : (arms N w).Nodup := List.filter_sublist.nodup (omit_nd _ P.nd)
  have sub : arms N w ⊆ arms E w := by
    intro f hf
    exact in_arms.mpr ⟨(omitted.mp (in_arms.mp hf).1).1,(in_arms.mp hf).2⟩
  have out (f) (hf : f ∈ arms N w) (fz : f z) : False :=
    (omitted.mp (in_arms.mp hf).1).2 (in_arms.mpr ⟨(in_arms.mp (sub hf)).1,fz⟩)
  by_cases same : w=z
  · have a : arms N w = [] := List.eq_nil_iff_forall_not_mem.mpr
      (fun f hf => out _ hf (same ▸ (in_arms.mp hf).2))
    change (arms N w).length ≤ _
    rw [a];simp
  by_cases adj : Adj E z w
  · obtain ⟨_,f,hf,fz,fw⟩ := adj
    have cnt : (f :: arms N w).length ≤ (arms E w).length :=
      size_of_subset (List.nodup_cons.mpr ⟨fun h => out _ h fz,nd⟩)
        (by intro v hv; rcases List.mem_cons.mp hv with rfl|h
            · exact in_arms.mpr ⟨hf,fw⟩
            exact sub h)
    have a := Z.tally_degree J P (H:=[w,z]) (by simp [same]) (by simp [hw,C.root])
    rw [tally_cons,tally_cons,tally_nil,show Anchor.bin [w,z].length = 1 by simp;decide] at a
    rw [List.length_cons] at cnt
    change deg N w + 1 ≤ deg E w at cnt
    change deg N w ≤ q+2
    omega
  have a := Z.covered J P (H:=[z]) hw (by simp [C.root]) (by simp [same])
  have b := Z.covered J P (H:=[]) C.root (by simp) (by simp)
  rw [List.length_singleton] at a
  rw [List.length_nil] at b
  have miss : w ∉ linkUnion E G [w,z] := by
    intro r
    obtain ⟨_,y,hy,c⟩ := linkUnion_at.mp r
    simp only [List.mem_cons,List.mem_nil_iff,or_false] at hy
    rcases hy with rfl|rfl
    · exact c.1 rfl
    exact adj c
  have l : (w :: linkUnion E G [w,z]).length ≤ G.length :=
    size_of_subset (List.nodup_cons.mpr ⟨miss,List.filter_sublist.nodup J.conn.nd⟩)
      (by intro v h; rcases List.mem_cons.mp h with rfl|r
          · exact hw
          exact (linkUnion_at.mp r).1)
  rw [List.length_cons] at l
  have v := J.size
  have d := Form.deg_le (omit_nd (arms E z) P.nd) (omit_sub _ _) w
  omega

namespace Form
theorem radial_refined (hz : z ∈ G) (ng : G.Nodup) (u : Reps T U) (nd : s.Nodup) (P : Pool T G E)
    (sh : Shut T U G) (h : ChartOn T s G D)
    (merge : Merged T G (without E (arms E z)) d) :
    s.length ≤ Anchor.bin (deg E z) + d +
      (G.length-1-2*deg E z)/2 + D.length +
      Anchor.bin ((without U G).length+1) + 1 := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨A,l₁,m⟩ := radial P hz s I ng
  obtain ⟨B,l₂,n⟩ := payAt P hz s
  obtain ⟨W,l₃,r⟩ := merge s
  change B.length = Anchor.bin (deg E z) at l₂
  let L := A++(B++W)
  have p : L.length ≤ Anchor.bin (deg E z) + d +
      (G.length-1-2*deg E z)/2 := by
    unfold L
    rw [List.length_append,List.length_append]
    omega
  have pay (F) (hf : Valid T s F) (jump : Zero G (diag F)) (u : Zero L F) :
      ∀ v ∈ G, wedgeZero T G F v := by
    obtain ⟨y,b⟩ := zero_append.mp u
    obtain ⟨z,a⟩ := zero_append.mp b
    exact radial_complete P hf jump (m F hf jump y) (n F hf jump z) (r F hf jump a)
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
#print axioms Erasure.Star.Form.radial_refined
