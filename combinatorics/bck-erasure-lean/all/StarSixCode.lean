import StarSixRaw
import StarSpanning
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice
open Circuit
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

theorem encode (P : Pool T G E) (J : Arena T U G)
    (g : Grid T U i) (hr : g.r∈G) (hs : Loose T G s) (hi : i∈s) (miss : ¬ Wedge T G i) :
    ∃ p, Good T E i p := by
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have h₁ := (g.spot i).mpr rfl
  have h₂ := (g.otherSpot i).mpr rfl
  have R := g.spot.hard_arm hs hi x r a g.top.flip
  have B := g.spot.flip.hard_arm hs hi b u y g.bottom.flip
  have W := g.otherSpot.hard_arm hs hi x w b g.left.flip
  have V := g.otherSpot.flip.hard_arm hs hi a v y g.right.flip
  have xy : g.x ≠ g.y := fun h =>
    miss ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,h.symm ▸ g.bottom.rotate,g.spot⟩
  have ab : g.a ≠ g.b := fun h =>
    miss ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,h.symm ▸ g.bottom.flip,g.spot⟩
  obtain ⟨rw,rv,uw,uv⟩ := g.distinct6 J hr miss
  have pairings := four _ _ _ _ _ _ _ _ (distinct R W h₁.1 h₂.1 rw)
    (distinct R B h₁.1 h₁.2 ((g.spot.essential (hs.clear _ hi)).1)) (distinct R V h₁.1 h₂.2 rv)
    (distinct W B h₂.1 h₁.2 uw.symm) (distinct W V h₂.1 h₂.2 ((g.otherSpot.essential (hs.clear _ hi)).1))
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

private theorem bits {α β : Type} (p : α → β → Prop) (H : List β) (s : List α)
    (nd : s.Nodup) (inj : ∀ i∈s, ∀ j∈s, (∀ x∈H, p i x ↔ p j x) → i=j) :
    s.length ≤ 2^H.length := by
  classical
  induction H generalizing s with
  | nil =>
    have h := disjoint_charge s [true] (fun _ _ => True) nd
      (fun _ _ => ⟨true,by simp,⟨⟩⟩) (fun _ hi _ hj _ _ _ => inj _ hi _ hj (by simp))
    simpa using h
  | cons x H ih =>
    let a := keep s (fun i => p i x)
    let b := without s a
    have na : a.Nodup := List.filter_sublist.nodup nd
    have sa : a ⊆ s := List.filter_sublist.subset
    have nb : b.Nodup := omit_nd a nd
    have len : a.length + b.length = s.length := omit_len nd na sa
    have ha := ih a na (by
      intro i hi j hj e
      apply inj _ (sa hi) _ (sa hj)
      intro y hy
      rcases List.mem_cons.mp hy with rfl | u
      · exact iff_of_true (kept.mp hi).2 (kept.mp hj).2
      exact e _ u)
    have hb := ih b nb (by
      intro i hi j hj e
      obtain ⟨hi',f⟩ := omitted.mp hi
      obtain ⟨hj',g⟩ := omitted.mp hj
      apply inj _ hi' _ hj'
      intro y hy
      rcases List.mem_cons.mp hy with rfl | u
      · exact iff_of_false (fun h => f (kept.mpr ⟨hi',h⟩)) (fun h => g (kept.mpr ⟨hj',h⟩))
      exact e _ u)
    rw [List.length_cons,Nat.pow_succ]
    omega

private theorem cost {H : List (Edge n × Fin n)} (f : Decode E E H)
    (nd : s.Nodup) (enc : ∀i∈s, ∃p, Good T E i p) : s.length+1 ≤ 2^H.length := by
  classical
  let zero : Mark n := fun _ _ => False
  have empty : Loop E zero :=
    ⟨fun _ _ h => False.elim h,fun _ _ h => False.elim h,fun _ _ h => False.elim h⟩
  have opt (i : Fin t) : ∃p, i∈s → Good T E i p := by
    by_cases h : i∈s
    · obtain ⟨p,b⟩ := enc _ h;exact ⟨p,fun _ => b⟩
    exact ⟨zero,fun a => False.elim (h a)⟩
  let p (i : Fin t) := Classical.choose (opt i)
  have good (i) : i∈s → Good T E i (p i) := Classical.choose_spec (opt i)
  let w : Option (Fin t) → Mark n := fun j => j.elim zero p
  let u : List (Option (Fin t)) := none :: s.map some
  have nu : u.Nodup := List.nodup_cons.mpr ⟨by simp,nd.map some (by simp)⟩
  have lp (i) (hi : i∈u) : Loop E (w i) := by
    cases i with
    | none => exact empty
    | some i => exact (good i (by simpa [u] using hi)).1
  have h := bits (fun (i : Option (Fin t)) (j : Edge n × Fin n) => w i j.1 j.2) H u nu (by
    intro i hi j hj codes
    have le := f _ _ (lp i hi) (lp j hj) codes
    have eq (e x) : w i e x ↔ w j e x :=
      ⟨fun h => (le e ((lp i hi).on _ _ h).1 x).mp h,fun h => (le e ((lp j hj).on _ _ h).1 x).mpr h⟩
    cases i with
    | none =>
      cases j with
      | none => rfl
      | some j =>
        obtain ⟨e,x,h⟩ := (good j (by simpa [u] using hj)).2.1
        exact False.elim ((eq e x).mpr h)
    | some i =>
      have gi := good i (by simpa [u] using hi)
      cases j with
      | none =>
        obtain ⟨e,x,h⟩ := gi.2.1
        exact False.elim ((eq e x).mp h)
      | some j =>
        have gj := good j (by simpa [u] using hj)
        exact congrArg some (gi.2.2.2 j (fun e x h => gj.2.2.1 _ _ ((eq e x).mp h))))
  simpa [u] using h

theorem count (J : Arena T U G) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (hs : Loose T G s) (nd : r.Nodup) (inc : r ⊆ s) (miss : ∀ i∈r, ¬ Wedge T G i) :
    r.length+1 ≤ 2^(2*E.length+1-(window T G).length) := by
  have A : Active T G E z G G :=
    ⟨⟨J.conn.nd,List.Subset.refl _,J.conn.pos,List.Subset.refl _,fun _ _ v => v⟩,
      J.conn.nd,hz,fun _ h f => False.elim (f h),
      fun _ he _ _ _ _ _ hv => ((P.mem _).mp (in_arms.mp he).1).in_G hv⟩
  have ready : Active.Filled E z G := fun _ he _ _ _ _ _ hv => ((P.mem _).mp he).in_G hv
  have cc := A.window_connected P J.conn ready mz
  obtain ⟨H,F,sz⟩ := chart P cc (V:=[z]) (by simp)
    (by simp [in_window.mpr ⟨hz,mz⟩]) (by simp) (List.Subset.refl E)
    (fun _ a b => False.elim (b a)) P.nd
  have c := cost (T:=T) F nd (by
    intro i hi
    obtain ⟨g⟩ := hs.grid J.reps (inc hi)
    exact encode P J g (J.inside g (hs.clear _ (inc hi))) hs (inc hi) (miss _ hi))
  rw [List.length_singleton] at sz
  exact Nat.le_trans c (Nat.pow_le_pow_right (by decide) (by omega))

end Invoice
end Erasure.Star
