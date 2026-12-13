import PrivateRelay

/-!
# Recognizing a full square

At each private row, either active labels supply a linear or majority
test, or two disjoint pairs can each single it out on their own.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board

def Grid.labels (g : Grid T U i) := [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y]
theorem Grid.sub_labels (g : Grid T U i) : g.labels ⊆ U := by
  let L := [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y]
  have sub : L ⊆ U := by
    intro c hc
    simp only [L,List.mem_cons,List.not_mem_nil] at hc
    rcases hc with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|h
    · exact g.memR
    · exact g.memU
    · exact g.memW
    · exact g.memV
    · exact g.memX
    · exact g.memA
    · exact g.memB
    · exact g.memY
    simp at h


  exact sub

theorem Grid.either (g : Grid T U i) (u : Reps T U)
    (ru : g.r ≠ g.u) (wv : g.w ≠ g.v) (xa : g.x ≠ g.a) (by' : g.b ≠ g.y) :
    (∃ z ∈ U, ∃ a ∈ U, ∃ b ∈ U, Triple T z g.r a ∧ Triple T z g.u b) ∨
      g.labels.Nodup := by
  have make {z a b} (_hz : z ∈ U) (_ha : a ∈ U) (_hb : b ∈ U)
      (l : Triple T z g.r a) (r : Triple T z g.u b) := And.intro l r
  by_cases xb : g.x = g.b
  · exact Or.inl ⟨_,g.memX,_,g.memA,_,g.memY,make g.memX g.memA g.memY g.top.flip
      (xb.symm ▸ g.bottom.flip)⟩
  by_cases xy : g.x = g.y
  · exact Or.inl ⟨_,g.memX,_,g.memA,_,g.memB,make g.memX g.memA g.memB g.top.flip
      (xy.symm ▸ g.bottom.rotate)⟩
  by_cases ab : g.a = g.b
  · exact Or.inl ⟨_,g.memA,_,g.memX,_,g.memY,make g.memA g.memX g.memY g.top.rotate
      (ab.symm ▸ g.bottom.flip)⟩
  by_cases ay : g.a = g.y
  · exact Or.inl ⟨_,g.memA,_,g.memX,_,g.memB,make g.memA g.memX g.memB g.top.rotate
      (ay.symm ▸ g.bottom.rotate)⟩
  have wr : g.w ≠ g.r := fun e => ab (u.sep.third g.memA g.memB g.top.flip
    (e ▸ g.left.flip))
  have wu : g.w ≠ g.u := fun e => xy (u.sep.third g.memX g.memY
    (e ▸ g.left.rotate) g.bottom.flip)
  have vr : g.v ≠ g.r := fun e => xy (u.sep.third g.memX g.memY g.top.rotate
    (e ▸ g.right.flip))
  have vu : g.v ≠ g.u := fun e => ab (u.sep.third g.memA g.memB
    (e ▸ g.right.rotate) g.bottom.rotate)
  obtain ⟨tr,tu⟩ := (g.spot i).mpr rfl
  obtain ⟨tw,tv⟩ := (g.otherSpot i).mpr rfl
  have hx := g.top.flip.blocked tr
  have ha := g.top.rotate.blocked tr
  have hb := g.bottom.flip.blocked tu
  have hy := g.bottom.rotate.blocked tu
  let L := [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y]
  have nd : L.Nodup := by
    simp only [L,List.nodup_cons,List.mem_cons,List.not_mem_nil,List.nodup_nil]
    grind (splits := 45)
  exact Or.inr nd

namespace Ten
private theorem sole (hx : x ∈ U) (p : ∀ j, T.w j x = true ↔ j = i) :
    Ticket T U i := by
  refine ⟨x,hx,x,hx,x,hx,.inr ?_⟩
  intro j
  rw [←p j]
  cases T.w j x <;> decide

private theorem solo (hx : x ∈ U) (p : Spot T i x y) (l : Triple T a a y) :
    Ticket T U i := by
  apply sole hx
  intro j
  have s := l j
  have y : T.w j y = true := by
    cases f : T.w j a <;> cases h : T.w j y <;> simp [one,f,h] at s ⊢
  simp [←p j,y]


theorem active {i : Fin t} (hx : x ∈ U) (hy : y ∈ U) (hz : z ∈ U) (l : Triple T x y z) :
    x ∈ used T U :=
  kept.mpr ⟨hx,y,hy,z,hz,i,fun j _ => l j⟩

theorem row_case (u : Reps T U) (i : Fin t) :
    Ticket T (used T U) i ∨ ∃ g : Grid T U i, g.labels.Nodup := by
  rcases u.row i with ⟨x,hx,y,hy,z,hz,l⟩|hg
  · exact .inl ⟨x,kept.mpr ⟨hx,y,hy,z,hz,i,fun j hj => (l j).mpr hj⟩,
      y,kept.mpr ⟨hy,x,hx,z,hz,i,fun j hj => by have q := (l j).mpr hj; unfold one at *; omega⟩,
      z,kept.mpr ⟨hz,x,hx,y,hy,i,fun j hj => by have q := (l j).mpr hj; unfold one at *; omega⟩,
      .inl l⟩
  obtain ⟨g⟩ := hg
  have mr := active (i := i) g.memR g.memX g.memA g.top.rotate.rotate
  have mu := active (i := i) g.memU g.memB g.memY g.bottom.rotate.rotate
  have mw := active (i := i) g.memW g.memX g.memB g.left.rotate.rotate
  by_cases ru : g.r = g.u
  · exact .inl (sole mr (by intro j; simpa [ru] using g.spot j))
  by_cases wv : g.w = g.v
  · exact .inl (sole mw (by intro j; simpa [wv] using g.otherSpot j))
  by_cases xa : g.x = g.a
  · exact .inl (solo mu g.spot.flip (xa ▸ g.top : Triple T g.a g.a g.r))
  by_cases by' : g.b = g.y
  · exact .inl (solo mr g.spot (by' ▸ g.bottom : Triple T g.y g.y g.u))
  rcases g.either u ru wv xa by' with ⟨z,hz,a,ha,b,_,l,r⟩ | nd
  · refine .inl ⟨_,active (i := i) hz g.memR ha l,_,mr,_,mu,.inr ?_⟩
    intro j
    have q := l j
    have s := r j
    rw [←g.spot j]
    cases h : T.w j z <;> cases a : T.w j g.r <;> cases b : T.w j g.u <;>
      simp [one,h,a,b] at q s ⊢ <;> omega
  exact .inr ⟨g,nd⟩

private def matchings : List (Bool × Bool × Bool × Bool) :=
  [(false,false,false,false),(false,true,false,false),(false,false,true,false),
   (true,false,false,false),(false,false,false,true),(true,false,false,true),
   (false,true,true,false)]

private theorem matched (x a b y : Bool) (p : ¬(x = true ∧ a = true))
    (q : ¬(x = true ∧ b = true)) (r : ¬(y = true ∧ a = true))
    (s : ¬(y = true ∧ b = true)) : (x,a,b,y) ∈ matchings := by
  cases x <;> cases a <;> cases b <;> cases y <;> simp [matchings] at *

private theorem matching_bound (g : Grid T U i) {s : List (Fin t)} (nd : s.Nodup)
    (inj : ∀ i ∈ s, ∀ j ∈ s, (∀ v ∈ [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y], T.w i v = T.w j v) → i = j) :
    s.length ≤ 7 := by
  let read (j : Fin t) := (T.w j g.x,T.w j g.a,T.w j g.b,T.w j g.y)
  have q := disjoint_charge s matchings (fun j v => read j = v)
    nd (fun j _ => ⟨_,matched _ _ _ _
      (fun h => Bool.noConfusion (h.1.symm.trans (g.top.blocked h.2)))
      (fun h => Bool.noConfusion (h.1.symm.trans (g.left.blocked h.2)))
      (fun h => Bool.noConfusion (h.2.symm.trans (g.right.blocked h.1)))
      (fun h => Bool.noConfusion (h.2.symm.trans (g.bottom.blocked h.1))),rfl⟩)
  have e : s.length ≤ matchings.length := by
    apply q
    intro j hj k hk v a b
    have eq := a.trans b.symm
    simp only [read,Prod.mk.injEq] at eq
    obtain ⟨hx,ha,hb,hy⟩ := eq
    have hr := g.top.tail hx ha
    have hu := g.bottom.tail hb hy
    have hw := g.left.tail hx hb
    have hv := g.right.tail ha hy
    apply inj j hj k hk
    intro c p
    simp only [List.mem_cons,List.not_mem_nil] at p
    grind
  simpa [matchings] using e



theorem collide (g : Grid T U i) : Collide T g.labels := by
  intro s nd len
  apply Classical.byContradiction
  intro no
  have bad := matching_bound g nd (fun j hj k hk eq =>
    Classical.byContradiction fun ne => no ⟨j,hj,k,hk,ne,eq⟩)
  omega

end Ten
end Erasure.Star
#print axioms Erasure.Star.Ten.row_case
