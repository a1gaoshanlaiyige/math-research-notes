import StarSevenCentre
/-!
# Two spare bits in the incidence graph

In an ordinary 3-hypergraph, a square is seen as an alternating circuit
of the incidence graph.  Explicitly expose a spanning tree. Only the two
non-parent flags of each edge are charged, and only if they revisit an
old vertex. Decoding proceeds backwards, by evenness at fresh vertices.
-/
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit
open scoped Classical
abbrev Mark (n : Nat) := Edge n → Fin n → Prop

def Pairing {α : Type} (p : α → Prop) : Prop :=
  ∀ i, p i → ∃ j, j ≠ i ∧ p j ∧ ∀ l, p l → l=i ∨ l=j

theorem Pairing.last {α : Type} {p q : α → Prop} (a : Pairing p) (b : Pairing q)
    (x : α) (rest : ∀ j, j≠x → (p j ↔ q j)) : p x ↔ q x := by
  have aux {p q : α → Prop} (a : Pairing p) (b : Pairing q)
      (rest : ∀ j, j≠x → (p j ↔ q j)) (hx : p x) : q x := by
    obtain ⟨j,nj,hj,h⟩ := a _ hx
    obtain ⟨l,nl,hl,_⟩ := b j ((rest j nj).mp hj)
    by_cases e : l=x
    · exact e ▸ hl
    exact False.elim (nl ((h _ ((rest l e).mpr hl)).resolve_left e))
  exact ⟨aux a b rest,aux b a (fun _ ne => (rest _ ne).symm)⟩

structure Loop (E : List (Edge n)) (p : Mark n) : Prop where
  on : ∀ e x, p e x → e∈E ∧ e x
  line : ∀ e, Pairing (p e)
  vertex : ∀ x, Pairing (fun e => p e x)

def Decode (E L : List (Edge n)) (H : List (Edge n × Fin n)) :=
  ∀ p q, Loop E p → Loop E q → (∀ j ∈ H, p j.1 j.2 ↔ q j.1 j.2) →
      ∀ e ∈ L, ∀ x, p e x ↔ q e x

def Back (E L : List (Edge n)) (V : List (Fin n)) :=
  ∀ e ∈ E, e ∉ L → ∀ x, e x → x ∈ V

noncomputable def fee (V : List (Fin n)) (e : Edge n) (x : Fin n) :=
  keep [(e,x)] (fun p => p.2 ∈ V)

theorem Decode.forward {H : List (Edge n × Fin n)}
    (c : Decode E (L.erase e) H) (back : Back E L V)
    (A : ArmAt T G e x a b) :
    Decode E L (H ++ (fee V e a ++ fee V e b)) := by
  intro p q l r key f hf y
  classical
  have former (f) (hf : f ∈ L) (ne : f ≠ e) := c p q l r
    (fun _ h => key _ (List.mem_append.mpr (.inl h))) f ((List.mem_erase_of_ne ne).mpr hf)
  by_cases fe : f=e
  · subst f
    have atEnd (v : Fin n) (hv : v=a ∨ v=b) : p e v ↔ q e v := by
      by_cases h : v ∈ V
      · apply key (e,v)
        apply List.mem_append.mpr
        right
        apply List.mem_append.mpr
        rcases hv with rfl|rfl
        · exact .inl (kept.mpr ⟨List.mem_singleton.mpr rfl,h⟩)
        exact .inr (kept.mpr ⟨List.mem_singleton.mpr rfl,h⟩)
      apply Pairing.last (l.vertex v) (r.vertex v)
      intro g ne
      by_cases hg : g ∈ L
      · exact former g hg ne v
      have ban (k) (z : Loop E k) (e : k g v) : False :=
        h (back _ (z.on _ _ e).1 hg _ (z.on _ _ e).2)
      exact ⟨fun e => False.elim (ban _ l e),fun e => False.elim (ban _ r e)⟩
    have aux (v) (ne : v ≠ x) : p e v ↔ q e v := by
      by_cases h : e v
      · exact atEnd _ (((A.mark v).mp h).resolve_left ne)
      exact ⟨fun z => False.elim (h (l.on _ _ z).2),fun z => False.elim (h (r.on _ _ z).2)⟩
    by_cases h : y=x
    · subst y;exact Pairing.last (l.line e) (r.line e) _ aux
    exact aux _ h
  exact former _ hf fe y

theorem fee_size (V : List (Fin n)) (e : Edge n) (x : Fin n) :
    (fee V e x).length = if x ∈ V then 1 else 0 := by
  classical
  by_cases h : x ∈ V <;> simp [fee,keep,h]

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.Decode.forward
