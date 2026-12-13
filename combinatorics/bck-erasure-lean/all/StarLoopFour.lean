import StarSpanning
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



namespace Circuit
open scoped Classical

private theorem pair {α : Type} (p : α → Prop) (a b : α) (d : a ≠ b)
    (h : ∀ x, p x ↔ x=a ∨ x=b) : Pairing p := by
  intro x hx
  rcases (h _).mp hx with rfl|rfl
  · exact ⟨_,d.symm,(h _).mpr (.inr rfl),fun y hy => (h y).mp hy⟩
  exact ⟨_,d,(h _).mpr (.inl rfl),fun y hy => ((h y).mp hy).symm⟩

def square (e f g h : Edge n) (x a b y : Fin n) : Mark n :=
  fun l v => (l=e ∧ (v=x ∨ v=a)) ∨ (l=f ∧ (v=x ∨ v=b)) ∨
    (l=g ∧ (v=b ∨ v=y)) ∨ (l=h ∧ (v=a ∨ v=y))

private theorem four (e f g h : Edge n) (x a b y : Fin n)
    (ef : e ≠ f) (eg : e ≠ g) (eh : e ≠ h) (fg : f ≠ g) (fh : f ≠ h) (gh : g ≠ h)
    (xa : x ≠ a) (xb : x ≠ b) (xy : x ≠ y) (ab : a ≠ b) (ay : a ≠ y) (by' : b ≠ y) :
    (∀ l, Pairing (square e f g h x a b y l)) ∧
    (∀ v, Pairing (fun l => square e f g h x a b y l v)) := by
  constructor
  · intro l
    by_cases a1 : l=e
    · exact pair _ _ _ xa (by unfold square;grind)
    by_cases a2 : l=f
    · exact pair _ _ _ xb (by unfold square;grind)
    by_cases a3 : l=g
    · exact pair _ _ _ by' (by unfold square;grind)
    by_cases a4 : l=h
    · exact pair _ _ _ ay (by unfold square;grind)
    intro v
    unfold square
    grind
  intro v
  by_cases a1 : v=x
  · exact pair _ _ _ ef (by unfold square;grind)
  by_cases a2 : v=a
  · exact pair _ _ _ eh (by unfold square;grind)
  by_cases a3 : v=b
  · exact pair _ _ _ fg (by unfold square;grind)
  by_cases a4 : v=y
  · exact pair _ _ _ gh (by unfold square;grind)
  intro l
  unfold square
  grind

private theorem distinct {u v : Fin n} (A : ArmAt T G e x u a)
    (B : ArmAt T G f y v b) (hu : T.w i u = true) (hv : T.w i v = true) (d : u ≠ v) :
    e ≠ f := by
  rintro rfl
  rcases (A.mark _).mp B.rotate.here with eq|eq|eq
  · exact Bool.false_ne_true ((A.line.blocked hu).symm.trans (eq ▸ hv))
  · exact d eq.symm
  exact Bool.false_ne_true ((A.line.rotate.rotate.flip.blocked hu).symm.trans (eq ▸ hv))

def Good (T : Table n t m) (E : List (Edge n)) (i : Fin t) (p : Mark n) : Prop :=
  Loop E p ∧ (∃ e x, p e x) ∧ (∀ e x, p e x → T.w i x = false) ∧
    ∀ j, (∀ e x, p e x → T.w j x = false) → i=j

theorem encode (P : Pool T G E) (J : Giant T U G k)
    (g : Grid T U i) (hr : g.r∈G) (hs : Sparse T s) (hi : i∈s) (miss : ¬ Wedge T G i) :
    ∃ p, Good T E i p := by
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.arm hs hi x r a g.top.flip
  have B := g.spot.flip.arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.arm hs hi a v y g.right.flip
  have xy : g.x ≠ g.y := fun h =>
    miss ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,h.symm ▸ g.bottom.rotate,g.spot⟩
  have ab : g.a ≠ g.b := fun h =>
    miss ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,h.symm ▸ g.bottom.flip,g.spot⟩
  obtain ⟨rw,rv,uw,uv⟩ := g.separate J hr miss
  have pairings := four _ _ _ _ _ _ _ _ (distinct R W h₁.1 h₂.1 rw)
    (distinct R B h₁.1 h₁.2 (g.spot.ne hs hi)) (distinct R V h₁.1 h₂.2 rv)
    (distinct W B h₂.1 h₁.2 uw.symm) (distinct W V h₂.1 h₂.2 (g.otherSpot.ne hs hi))
    (distinct B V h₁.2 h₂.2 uv) R.xb W.xb xy ab V.xb B.xb
  refine ⟨_,⟨?_,pairings.1,pairings.2⟩,⟨_,_,.inl ⟨rfl,.inl rfl⟩⟩,?_,?_⟩
  · rintro l p (⟨rfl,rfl|rfl⟩|⟨rfl,rfl|rfl⟩|⟨rfl,rfl|rfl⟩|⟨rfl,rfl|rfl⟩)
    · exact ⟨(P.mem _).mpr R.hits,R.here⟩
    · exact ⟨(P.mem _).mpr R.hits,R.rotate.rotate.here⟩
    · exact ⟨(P.mem _).mpr W.hits,W.here⟩
    · exact ⟨(P.mem _).mpr W.hits,W.rotate.rotate.here⟩
    · exact ⟨(P.mem _).mpr B.hits,B.here⟩
    · exact ⟨(P.mem _).mpr B.hits,B.rotate.rotate.here⟩
    · exact ⟨(P.mem _).mpr V.hits,V.here⟩
    exact ⟨(P.mem _).mpr V.hits,V.rotate.rotate.here⟩
  · have ix := g.top.flip.blocked h₁.1
    have ia := g.top.rotate.blocked h₁.1
    have ib := g.bottom.flip.blocked h₁.2
    have iy := g.bottom.rotate.blocked h₁.2
    unfold square;grind
  intro j h
  exact ((g.spot j).mp ⟨g.top.other (h _ _ (.inl ⟨rfl,.inl rfl⟩))
    (h _ _ (.inl ⟨rfl,.inr rfl⟩)),g.bottom.other (h _ _ (.inr (.inr (.inl ⟨rfl,.inl rfl⟩))))
    (h _ _ (.inr (.inr (.inl ⟨rfl,.inr rfl⟩))))⟩).symm

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.encode
