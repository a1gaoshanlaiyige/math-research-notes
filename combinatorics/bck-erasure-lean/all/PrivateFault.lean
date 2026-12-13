import PrivateMask

/-!
# One deletion with at least eight remaining witnesses

A full four-cycle has just seven possible row patterns on its own
columns. This persists as a bound with a loss of at most one witness
if we let a ninth column play an unrestricted role.
-/

namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board
namespace Nine
private theorem both_avoid (u : Reps T U) (sub : U ⊆ L ++ [a])
    (p : ∀ v ∈ L, T.w h v = T.w k v) (ne : h ≠ k) :
    ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U,
    one (T.w h x) (T.w h y) (T.w h z) → one (T.w k x) (T.w k y) (T.w k z) →
    x ∈ L ∧ y ∈ L ∧ z ∈ L := by
  have bit : T.w h a ≠ T.w k a := by
    intro e
    refine ne (u.track (fun v hv => ?_))
    rcases List.mem_append.mp (sub hv) with hl | ha
    · exact p v hl
    rwa [List.mem_singleton.mp ha]
  intro x hx y hy z hz o o'
  have test (v) (hv : v ∈ U) :
      (v ∈ L ∧ (T.w h v).toNat = (T.w k v).toNat) ∨
      ((T.w h v).toNat = (T.w h a).toNat ∧ (T.w k v).toNat = (T.w k a).toNat) := by
    rcases List.mem_append.mp (sub hv) with hl|ha
    · exact .inl ⟨hl,congrArg Bool.toNat (p _ hl)⟩
    rw [List.mem_singleton.mp ha]
    exact .inr ⟨rfl,rfl⟩
  have d : (T.w h a).toNat ≠ (T.w k a).toNat := by
    cases e : T.w h a <;> cases f : T.w k a <;> simp [e,f] at bit ⊢
  have ox := test x hx
  have oy := test y hy
  have oz := test z hz
  unfold one at o o'
  rcases ox with ⟨lm,eq⟩|oᵥ <;> rcases oy with ⟨ln,en⟩|oᵥ <;> rcases oz with ⟨lo,eo⟩|oᵥ
  · exact ⟨lm,ln,lo⟩
  all_goals omega

private theorem erase_inj (u : Reps T U) (sub : U ⊆ L ++ [a])
    (p : ∀ v ∈ L, T.w i v = T.w j v) (ne : j ≠ i)
    (hi : h ≠ i) (ki : k ≠ i) (q : ∀ v ∈ L, T.w h v = T.w k v) : h = k := by
  apply Classical.byContradiction
  intro neq
  have avoid := both_avoid u sub q neq
  rcases u.row i with ⟨x,hx,y,hy,z,hz,o⟩|g
  · obtain ⟨lx,ly,lz⟩ := avoid _ hx _ hy _ hz ((o h).mpr hi) ((o k).mpr ki)
    have all := (o j).mpr ne
    rw [←p _ lx,←p _ ly,←p _ lz] at all
    exact (o i).mp all rfl
  obtain ⟨g⟩ := g
  have lr := (avoid _ g.memX _ g.memA _ g.memR (g.top h) (g.top k)).2.2
  have lu := (avoid _ g.memB _ g.memY _ g.memU (g.bottom h) (g.bottom k)).2.2
  have both := (g.spot i).mpr rfl
  rw [p _ lr,p _ lu] at both
  exact ne ((g.spot j).mp both)

theorem one_trim (u : Reps T U) (ht : 9 ≤ t)
    (sub : U ⊆ L ++ [a]) (p : ∀ v ∈ L, T.w i v = T.w j v) (ne : j ≠ i) :
    ∃ s, t ≤ s.length+1 ∧ Trimmed T U L s := by
  let s := (List.finRange t).erase i
  have avoid : ∀ v ∈ s, v ≠ i := by
    intro v hv h
    subst v
    exact (P1.Ordered.indices t).not_mem_erase hv
  have safe : ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U, Triple T x y z → x ∈ L ∧ y ∈ L ∧ z ∈ L :=
    fun x hx y hy z hz l => both_avoid u sub p (Ne.symm ne) x hx y hy z hz (l i) (l j)
  have size : t ≤ s.length + 1 := by
    unfold s
    rw [List.length_erase_of_mem (List.mem_finRange i),List.length_finRange]
    omega
  refine ⟨s,size,(P1.Ordered.indices t).erase i,?_,fun h hh k hk =>
    erase_inj u sub p ne (avoid _ hh) (avoid _ hk),safe,?_⟩
  · unfold s
    rw [List.length_erase_of_mem (List.mem_finRange i),List.length_finRange]
    omega
  intro r hr k hk c hc d hd clean v hv
  rcases List.mem_append.mp (sub hv) with f|f
  · exact clean v f
  rw [List.mem_singleton.mp f]
  rcases u.row i with ⟨x,hx,y,hy,z,hz,l⟩|hg
  · apply Classical.byContradiction
    intro fail
    have good (x) (hx : x ∈ U) : (x ∈ L ∧ Parallel T r k c d x) ∨ x = a := by
      rcases List.mem_append.mp (sub hx) with f|f
      · exact Or.inl ⟨f,clean x f⟩
      exact Or.inr (List.mem_singleton.mp f)
    have all := (l j).mpr ne
    have cr := (l r).mpr (avoid _ hr)
    have ck := (l k).mpr (avoid _ hk)
    have cc := (l c).mpr (avoid _ hc)
    have cd := (l d).mpr (avoid _ hd)
    unfold one at cr ck cc cd
    rcases good x hx with ⟨lx,rx⟩|rfl <;> rcases good y hy with ⟨ly,ry⟩|rfl <;>
      rcases good z hz with ⟨lz,rz⟩|rfl
    · rw [←p _ lx,←p _ ly,←p _ lz] at all
      exact (l i).mp all rfl
    all_goals unfold Parallel at *; omega
  obtain ⟨g⟩ := hg
  have lr := (safe _ g.memX _ g.memA _ g.memR g.top).2.2
  have lu := (safe _ g.memB _ g.memY _ g.memU g.bottom).2.2
  have both := (g.spot i).mpr rfl
  rw [p _ lr,p _ lu] at both
  exact False.elim (ne ((g.spot j).mp both))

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


theorem avoid8 (g : Grid T U i) (u : Reps T U) (ht : 10 ≤ t)
    (sub : U ⊆ [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y] ++ [a]) : False := by
  by_cases ex : ∃ i j, j ≠ i ∧
      ∀ v ∈ [g.r,g.u,g.w,g.v,g.x,g.a,g.b,g.y], T.w i v = T.w j v
  · obtain ⟨i,j,ne,p⟩ := ex
    obtain ⟨s,_,c⟩ := one_trim u (by omega) sub p ne
    have bad := matching_bound g c.nd c.inject
    exact (Nat.le_trans c.large bad : 8 ≤ 7) |> (by decide : ¬8 ≤ 7)
  have bad := matching_bound g (P1.Ordered.indices t) (fun i _ j _ eq =>
    Classical.byContradiction (fun ne => ex ⟨i,j,Ne.symm ne,eq⟩))
  simp at bad
  omega
end Nine

theorem Grid.common9 (g : Grid T U i) (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t)
    (ru : g.r ≠ g.u) (wv : g.w ≠ g.v) (xa : g.x ≠ g.a) (by' : g.b ≠ g.y) :
    ∃ z ∈ U, ∃ a ∈ U, ∃ b ∈ U, Triple T z g.r a ∧ Triple T z g.u b := by
  have make {z a b} (_hz : z ∈ U) (_ha : a ∈ U) (_hb : b ∈ U)
      (l : Triple T z g.r a) (r : Triple T z g.u b) := And.intro l r
  by_cases xb : g.x = g.b
  · exact ⟨_,g.memX,_,g.memA,_,g.memY,make g.memX g.memA g.memY g.top.flip
      (xb.symm ▸ g.bottom.flip)⟩
  by_cases xy : g.x = g.y
  · exact ⟨_,g.memX,_,g.memA,_,g.memB,make g.memX g.memA g.memB g.top.flip
      (xy.symm ▸ g.bottom.rotate)⟩
  by_cases ab : g.a = g.b
  · exact ⟨_,g.memA,_,g.memX,_,g.memY,make g.memA g.memX g.memY g.top.rotate
      (ab.symm ▸ g.bottom.flip)⟩
  by_cases ay : g.a = g.y
  · exact ⟨_,g.memA,_,g.memX,_,g.memB,make g.memA g.memX g.memB g.top.rotate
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

  have nums : 8 + (without U L).length = U.length := omit_len u.nd nd sub
  have cover := omit_cover U L
  have small := u.col_bound
  exfalso
  cases h : without U L with
  | nil =>
    rw [h,List.append_nil] at cover
    exact Nine.avoid8 (a := g.r) g u ht (fun _ hv => List.mem_append_left _ (cover hv))
  | cons a l =>
    rw [h,List.length_cons] at nums
    have emp : l = [] := List.eq_nil_of_length_eq_zero (by omega)
    rw [h,emp] at cover
    exact Nine.avoid8 g u ht cover

theorem Reps.fan9 (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t)
    (free : ¬Pin (Star.row T) i) (g : Grid T U i) : Nonempty (Twin T U i) := by
  obtain ⟨z,hz,a,ha,b,hb,l,r⟩ := g.common9 u hn ht (g.spot.unpinned free).1
    (g.otherSpot.unpinned free).1 (g.spot.apart free g.top.flip).1
    (g.spot.flip.apart free g.bottom.flip).1
  exact ⟨⟨z,g.r,a,g.u,b,hz,g.memR,ha,g.memU,hb,joint_nd u g.memR g.memU g.spot free l r,
    l,r,g.spot,free⟩⟩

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

theorem Reps.all_tickets (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t) (i : Fin t) :
    Ticket T U i := by
  rcases u.row i with ⟨x,hx,y,hy,z,hz,l⟩|hg
  · exact ⟨_,hx,_,hy,_,hz,.inl l⟩
  obtain ⟨g⟩ := hg
  by_cases ru : g.r = g.u
  · exact sole g.memR (by intro j; simpa [ru] using g.spot j)
  by_cases wv : g.w = g.v
  · exact sole g.memW (by intro j; simpa [wv] using g.otherSpot j)
  by_cases xa : g.x = g.a
  · exact solo g.memU g.spot.flip (xa ▸ g.top : Triple T g.a g.a g.r)
  by_cases by' : g.b = g.y
  · exact solo g.memR g.spot (by' ▸ g.bottom : Triple T g.y g.y g.u)
  obtain ⟨z,hz,a,_,b,_,l,r⟩ := g.common9 u hn ht ru wv xa by'
  refine ⟨_,hz,_,g.memR,_,g.memU,.inr ?_⟩
  intro j
  have q := l j
  have s := r j
  rw [←g.spot j]
  cases h : T.w j z <;> cases a : T.w j g.r <;> cases b : T.w j g.u <;>
    simp [one,h,a,b] at q s ⊢ <;> omega

end Erasure.Star

#print axioms Erasure.Star.Reps.all_tickets
#print axioms Erasure.Star.Reps.fan9
