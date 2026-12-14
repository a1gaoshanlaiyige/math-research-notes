/-
A sufficient product condition for the group Ingleton inequality.
Standalone Lean 4.26.0, importing only Std.
Here counts and subgroup predicates have the same explicit meaning as in
the separate odd-order counterexample; no external files are imported.
-/
import Std

namespace IngletonProducts

set_option maxHeartbeats 1000000


structure Iso (α β : Type) where
  f : α → β
  g : β → α
  gf : ∀ x, g (f x) = x
  fg : ∀ y, f (g y) = y

variable {α β γ : Type}

def Iso.id (α : Type) : Iso α α := ⟨fun x => x, fun x => x, fun _ => rfl, fun _ => rfl⟩

def Iso.symm (a : Iso α β) : Iso β α := ⟨a.g, a.f, a.fg, a.gf⟩

def Iso.trans (a : Iso α β) (b : Iso β γ) : Iso α γ :=
  ⟨fun x => b.f (a.f x), fun z => a.g (b.g z),
    fun x => by simp [b.gf, a.gf], fun z => by simp [a.fg, b.fg]⟩

def Iso.prod {δ : Type} (a : Iso α β) (b : Iso γ δ) : Iso (α × γ) (β × δ) :=
  ⟨fun p => (a.f p.1, b.f p.2), fun p => (a.g p.1, b.g p.2),
    fun p => by simp [a.gf, b.gf], fun p => by simp [a.fg, b.fg]⟩

def pair {m n : Nat} (hm : 0 < m) : Iso (Fin m × Fin n) (Fin (n*m)) where
  f := fun (a,b) => ⟨a.val + m * b.val, by
    have h := Nat.mul_le_mul_left m b.isLt
    rw [Nat.mul_succ] at h
    rw [Nat.mul_comm n m]
    omega⟩
  g := fun i => (⟨i.val % m, Nat.mod_lt _ hm⟩,
                  ⟨i.val / m, (Nat.div_lt_iff_lt_mul hm).mpr i.isLt⟩)
  gf := by
    rintro ⟨a,b⟩
    apply Prod.ext
    · apply Fin.ext
      exact (Nat.add_mul_mod_self_left a.val m b.val).trans (Nat.mod_eq_of_lt a.isLt)
    · apply Fin.ext
      exact (Nat.add_mul_div_left a.val b.val hm).trans (by rw [Nat.div_eq_of_lt a.isLt, Nat.zero_add])
  fg := by
    intro i
    apply Fin.ext
    exact (Nat.add_comm _ _).trans (Nat.div_add_mod i.val m)

def Count (P : α → Prop) (n : Nat) : Prop := Nonempty (Iso {a : α // P a} (Fin n))

/- The group and subgroup axioms used in the theorem. -/

structure GroupLaw (mul : α → α → α) (unit : α) (inv : α → α) : Prop where
  assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  unit_left : ∀ a, mul unit a = a
  unit_right : ∀ a, mul a unit = a
  inv_left : ∀ a, mul (inv a) a = unit
  inv_right : ∀ a, mul a (inv a) = unit

structure Closed (mul : α → α → α) (unit : α) (inv : α → α) (P : α → Prop) : Prop where
  unit_mem : P unit
  mul_mem : ∀ a b, P a → P b → P (mul a b)
  inv_mem : ∀ a, P a → P (inv a)

def inter (P Q : α → Prop) (a : α) : Prop := P a ∧ Q a
infixl:70 " ⊓ₛ " => inter

/- Uniqueness of counts. Removing the value at zero yields the induction. -/

theorem shrink {m : Nat} (z v : Fin (m+1)) (h : v ≠ z) :
    (if v.val < z.val then v.val else v.val - 1) < m := by
  have hv : v.val ≠ z.val := fun e => h (Fin.ext e)
  split <;> omega

theorem pigeon {n m : Nat} (f : Fin n → Fin m) (hf : Function.Injective f) : n ≤ m := by
  induction n generalizing m with
  | zero => exact Nat.zero_le _
  | succ n ih =>
    cases m with
    | zero => exact Fin.elim0 (f 0)
    | succ m =>
      have nz : ∀ i : Fin n, f i.succ ≠ f 0 := fun i e => Fin.succ_ne_zero i (hf e)
      let g : Fin n → Fin m := fun i => ⟨_, shrink (f 0) (f i.succ) (nz i)⟩
      apply Nat.succ_le_succ
      apply ih g
      intro i j he
      have hi : (f i.succ).val ≠ (f 0).val := fun e => nz i (Fin.ext e)
      have hj : (f j.succ).val ≠ (f 0).val := fun e => nz j (Fin.ext e)
      have he' := congrArg Fin.val he
      simp only [g] at he'
      apply Fin.succ_inj.mp
      apply hf
      apply Fin.ext
      split at he' <;> split at he' <;> omega

def Ingleton (P Q R S : α → Prop) : Prop :=
  ∀ n1 n2 n12 n13 n14 n23 n24 n34 n123 n124 : Nat,
    Count P n1 → Count Q n2 → Count (P ⊓ₛ Q) n12 → Count (P ⊓ₛ R) n13 →
    Count (P ⊓ₛ S) n14 → Count (Q ⊓ₛ R) n23 → Count (Q ⊓ₛ S) n24 →
    Count (R ⊓ₛ S) n34 → Count (P ⊓ₛ Q ⊓ₛ R) n123 → Count (P ⊓ₛ Q ⊓ₛ S) n124 →
    n12*n13*n14*n23*n24 ≤ n1*n2*n34*n123*n124

/- Every use of a group identity below follows from the five laws above. -/

abbrev E (P : α → Prop) := {a : α // P a}

variable [Mul α] [One α] [Inv α]
abbrev Law (α : Type) [Mul α] [One α] [Inv α] := GroupLaw (α:=α) (· * ·) 1 Inv.inv
abbrev Sub (P : α → Prop) := Closed (· * ·) 1 Inv.inv P

variable {P Q R X Y A B C D S T : α → Prop} (g : Law α)

theorem cap (p : Sub P) (q : Sub Q) : Sub (P ⊓ₛ Q) :=
  ⟨⟨p.unit_mem,q.unit_mem⟩,fun a b h k => ⟨p.mul_mem a b h.1 k.1,q.mul_mem a b h.2 k.2⟩,
    fun a h => ⟨p.inv_mem a h.1,q.inv_mem a h.2⟩⟩

include g in
theorem cancelL (x y : α) : x⁻¹ * (x * y) = y := by
  rw [← g.assoc, g.inv_left, g.unit_left]

include g in
theorem cancelL' (x y : α) : x * (x⁻¹ * y) = y := by
  rw [← g.assoc, g.inv_right, g.unit_left]

include g in
theorem cancelR (x y : α) : (y * x) * x⁻¹ = y := by
  rw [g.assoc, g.inv_right, g.unit_right]

include g in
theorem cancelR' (x y : α) : (y * x⁻¹) * x = y := by
  rw [g.assoc, g.inv_left, g.unit_right]

include g in
theorem undo {a b c d : α} (h : a * b = c * d) : c⁻¹ * a = d * b⁻¹ := by
  have e := congrArg (fun z => c⁻¹ * (z * b⁻¹)) h
  simpa only [cancelR g, g.assoc c d b⁻¹, cancelL g] using e

/- Factorization with a fixed choice of representative over each product.
   The discrepancy is in the intersection. This keeps track of both
   multiplicities in the double counting proof. -/

def setProd (P Q : α → Prop) (z : α) : Prop :=
  ∃ a : E P × E Q, a.1.val * a.2.val = z

def out (p : E P × E Q) : E (setProd P Q) :=
  ⟨p.1.val * p.2.val, p, rfl⟩

noncomputable def rep (z : E (setProd P Q)) : E P × E Q :=
  Classical.choose z.property

omit [One α] [Inv α] in
theorem rep_ok (z : E (setProd P Q)) : (rep z).1.val * (rep z).2.val = z.val :=
  Classical.choose_spec z.property

noncomputable def err (p : Sub P) (q : Sub Q) (v : E P × E Q) : E (P ⊓ₛ Q) :=
  ⟨(rep (out v)).1.val⁻¹ * v.1.val,
    p.mul_mem _ _ (p.inv_mem _ (rep (out v)).1.property) v.1.property,
    by
      rw [undo g (rep_ok (out v)).symm]
      exact q.mul_mem _ _ (rep (out v)).2.property (q.inv_mem _ v.2.property)⟩

noncomputable def join (p : Sub P) (q : Sub Q) (z : E (setProd P Q)) (d : E (P ⊓ₛ Q)) :
    E P × E Q :=
  (⟨(rep z).1.val * d.val, p.mul_mem _ _ (rep z).1.property d.property.1⟩,
   ⟨d.val⁻¹ * (rep z).2.val, q.mul_mem _ _ (q.inv_mem _ d.property.2) (rep z).2.property⟩)

include g in
theorem join_val (p : Sub P) (q : Sub Q) (z : E (setProd P Q)) (d : E (P ⊓ₛ Q)) :
    (join p q z d).1.val * (join p q z d).2.val = z.val := by
  change ((rep z).1.val*d.val) * (d.val⁻¹ * (rep z).2.val) = z.val
  rw [g.assoc, cancelL' g, rep_ok]

theorem rejoin (p : Sub P) (q : Sub Q) (v : E P × E Q) :
    join p q (out v) (err g p q v) = v := by
  apply Prod.ext
  · apply Subtype.ext
    exact cancelL' g _ _
  · have h := join_val g p q (out v) (err g p q v)
    let a := (join p q (out v) (err g p q v)).1.val
    have ha : a = v.1.val := cancelL' g _ _
    apply Subtype.ext
    have h' : a * (join p q (out v) (err g p q v)).2.val = v.1.val * v.2.val := h
    rw [ha] at h'
    simpa only [cancelL g] using congrArg (fun z => v.1.val⁻¹ * z) h'

theorem reerr (p : Sub P) (q : Sub Q) (z : E (setProd P Q)) (d : E (P ⊓ₛ Q)) :
    err g p q (join p q z d) = d := by
  have h : out (join p q z d) = z := Subtype.ext (join_val g p q z d)
  apply Subtype.ext
  change (rep (out (join p q z d))).1.val⁻¹ * ((rep z).1.val * d.val) = d.val
  rw [h, cancelL g]

theorem separate (p : Sub P) (q : Sub Q) {a b : E P × E Q}
    (s : (out a).val = (out b).val) (t : err g p q a = err g p q b) : a = b := by
  calc
    a = join p q (out a) (err g p q a) := (rejoin g p q a).symm
    _ = join p q (out b) (err g p q b) := by rw [Subtype.ext s,t]
    _ = b := rejoin g p q b

/- Low-count side. Triple R X Y represents triples r*x*y=1:
   the redundant first component is the inverse of the product x*y. -/

def Triple (R X Y : α → Prop) := {v : E X × E Y // R (v.1.val * v.2.val)}

def rotate (r : Sub R) (x : Sub X) (v : Triple R X Y) : Triple X Y R :=
  ⟨(v.val.2, ⟨(v.val.1.val * v.val.2.val)⁻¹, r.inv_mem _ v.property⟩),
   by
     let a := v.val.1.val
     let b := v.val.2.val
     have eq : b * (a*b)⁻¹ = a⁻¹ := by
       calc
         b * (a*b)⁻¹ = a⁻¹ * (a * (b * (a*b)⁻¹)) := (cancelL g a _).symm
         _ = a⁻¹ := by rw [← g.assoc a b,g.inv_right,g.unit_right]
     change X (b * (a*b)⁻¹)
     rw [eq]
     exact x.inv_mem _ v.val.1.property⟩

theorem rotate_inj (r : Sub R) (x : Sub X) : Function.Injective (rotate g r x (Y:=Y)) := by
  intro v w he
  have h2 : v.val.2 = w.val.2 := congrArg (fun t : Triple X Y R => t.val.1) he
  have hi : (v.val.1.val * v.val.2.val)⁻¹ = (w.val.1.val * w.val.2.val)⁻¹ :=
    congrArg (fun t : Triple X Y R => t.val.2.val) he
  apply Subtype.ext
  refine Prod.ext ?_ h2
  apply Subtype.ext
  have inv_inv (a : α) : (a⁻¹)⁻¹ = a := by
    calc
      _ = (a⁻¹)⁻¹ * (a⁻¹ * a) := by rw [g.inv_left, g.unit_right]
      _ = a := cancelL g _ _
  rw [h2] at hi
  have hc := congrArg (fun z => z⁻¹ * w.val.2.val⁻¹) hi
  simpa only [inv_inv, cancelR g] using hc

/- Split x*y, pair its product with r, then transport the discrepancy
   into R ∩ (X Y). The first discrepancy supplies the lost X ∩ Y fiber. -/

noncomputable def low (r : Sub R) (x : Sub X) (y : Sub Y)
    (h : Sub (setProd X Y)) (u : E R × E X × E Y) : Triple R X Y :=
  let d := err g r h (u.1,out u.2)
  let z : E (setProd X Y) := ⟨d.val,d.property.2⟩
  let c := err g x y u.2
  ⟨join x y z c, by rw [join_val g]; exact d.property.1⟩

theorem low_eq (r : Sub R) (x : Sub X) (y : Sub Y) (h : Sub (setProd X Y))
    (u : E R × E X × E Y) :
    (low g r x y h u).val.1.val * (low g r x y h u).val.2.val =
    (err g r h (u.1,out u.2)).val := join_val g x y _ _

theorem low_back (r : Sub R) (x : Sub X) (y : Sub Y) (h : Sub (setProd X Y))
    (u : E R × E X × E Y) :
    err g x y (low g r x y h u).val = err g x y u.2 := reerr g x y _ _

def Emb (β γ : Type) : Prop := ∃ f : β → γ, Function.Injective f

include g in
theorem lower (a : Sub A) (r : Sub R) (x : Sub X) (y : Sub Y)
    (ar : ∀ t, R t → A t) (ax : ∀ t, X t → A t) (ay : ∀ t, Y t → A t)
    (h : Sub (setProd X Y)) : Emb (E R × E X × E Y) (E A × Triple R X Y) := by
  let top : E R × E X × E Y → E A := fun u =>
    ⟨u.1.val * (u.2.1.val * u.2.2.val), a.mul_mem _ _ (ar _ u.1.property)
       (a.mul_mem _ _ (ax _ u.2.1.property) (ay _ u.2.2.property))⟩
  refine ⟨fun u => (top u, low g r x y h u), ?_⟩
  intro v w he
  have e1 : top v = top w := congrArg Prod.fst he
  have e2 : low g r x y h v = low g r x y h w := congrArg Prod.snd he
  have d : err g r h (v.1,out v.2) = err g r h (w.1,out w.2) := by
    apply Subtype.ext
    rw [← low_eq g r x y h v, ← low_eq g r x y h w, e2]
  have e := separate g r h (a:=(v.1,out v.2)) (b:=(w.1,out w.2))
    (show (top v).val = (top w).val from congrArg Subtype.val e1) d
  apply Prod.ext
  · exact (Prod.mk.inj e).1
  apply separate g x y
  · exact congrArg (fun p => p.2.val) e
  rw [← low_back g r x y h v, ← low_back g r x y h w, e2]

def Good (R X Y : α → Prop) :=
  Sub (setProd X Y) ∨ Sub (setProd Y R) ∨ Sub (setProd R X)

include g in
theorem lower_any (a : Sub A) (r : Sub R) (x : Sub X) (y : Sub Y)
    (ar : ∀ t, R t → A t) (ax : ∀ t, X t → A t) (ay : ∀ t, Y t → A t)
    (h : Good R X Y) : Emb (E R × E X × E Y) (E A × Triple R X Y) := by
  rcases h with h|h|h
  · exact lower g a r x y ar ax ay h
  · obtain ⟨f,hf⟩ := lower g a x y r ax ay ar h
    let perm : E R × E X × E Y → E X × E Y × E R := fun u => (u.2.1, u.2.2, u.1)
    let rot := fun v : Triple X Y R => rotate g y r (rotate g x y v)
    refine ⟨fun u => ((f (perm u)).1,rot (f (perm u)).2), ?_⟩
    intro u v e
    have he := Prod.mk.inj e
    have hrot : Function.Injective rot :=
      (rotate_inj g y r).comp (rotate_inj g x y)
    have hp : perm u = perm v := hf (Prod.ext he.1 (hrot he.2))
    exact congrArg (fun p => (p.2.2,p.1,p.2.1)) hp
  · obtain ⟨f,hf⟩ := lower g a y r x ay ar ax h
    let perm : E R × E X × E Y → E Y × E R × E X := fun u => (u.2.2,u.1,u.2.1)
    refine ⟨fun u => ((f (perm u)).1,rotate g y r (f (perm u)).2), ?_⟩
    intro u v e
    have he := Prod.mk.inj e
    have hp : perm u = perm v := hf (Prod.ext he.1 (rotate_inj g y r he.2))
    exact congrArg (fun p => (p.2.1,p.2.2,p.1)) hp

/- High-count side. The image of (s,x,y,t) under (s*x,y*t) lies in
   C × D, with total product in B. All three fibers are made explicit. -/

abbrev Source (A B C D : α → Prop) :=
  Triple (A ⊓ₛ B) (A ⊓ₛ C) (A ⊓ₛ D) × E (B ⊓ₛ C) × E (B ⊓ₛ D)

def left (u : Source A B C D) : E (B ⊓ₛ C) × E (A ⊓ₛ C) := (u.2.1,u.1.val.1)
def right (u : Source A B C D) : E (A ⊓ₛ D) × E (B ⊓ₛ D) := (u.1.val.2,u.2.2)

def sides (c : Sub C) (d : Sub D) (u : Source A B C D) : E C × E D :=
  (⟨(out (left u)).val, c.mul_mem _ _ u.2.1.property.2 u.1.val.1.property.2⟩,
   ⟨(out (right u)).val, d.mul_mem _ _ u.1.val.2.property.2 u.2.2.property.2⟩)

def total (b : Sub B) (c : Sub C) (d : Sub D) (u : Source A B C D) : E B :=
   ⟨(out (sides c d u)).val, by
     change B ((u.2.1.val * u.1.val.1.val) * (u.1.val.2.val * u.2.2.val))
     rw [g.assoc, ← g.assoc u.1.val.1.val]
     exact b.mul_mem _ _ u.2.1.property.1
       (b.mul_mem _ _ u.1.property.2 u.2.2.property.1)⟩

abbrev Target (A B C D : α → Prop) :=
  E B × E (C ⊓ₛ D) × E ((B ⊓ₛ C) ⊓ₛ (A ⊓ₛ C)) × E ((A ⊓ₛ D) ⊓ₛ (B ⊓ₛ D))

include g in
theorem upper (a : Sub A) (b : Sub B) (c : Sub C) (d : Sub D) :
    Emb (Source A B C D) (Target A B C D) := by
  refine ⟨fun u => (total g b c d u, err g c d (sides c d u),
    err g (cap b c) (cap a c) (left u), err g (cap a d) (cap b d) (right u)), ?_⟩
  intro u v h
  have h1 := Prod.mk.inj h
  have h2 := Prod.mk.inj h1.2
  have h3 := Prod.mk.inj h2.2
  have h0 : (total g b c d u).val = (total g b c d v).val :=
    congrArg Subtype.val h1.1
  have hs : sides c d u = sides c d v := separate g c d h0 h2.1
  have hl : left u = left v :=
    separate g (cap b c) (cap a c) (congrArg (fun z : E C × E D => z.1.val) hs) h3.1
  have hr : right u = right v :=
    separate g (cap a d) (cap b d) (congrArg (fun z : E C × E D => z.2.val) hs) h3.2
  apply Prod.ext
  · apply Subtype.ext
    exact Prod.ext (Prod.mk.inj hl).2 (Prod.mk.inj hr).1
  · exact Prod.ext (Prod.mk.inj hl).1 (Prod.mk.inj hr).2

abbrev Domain (A B C D : α → Prop) :=
  E (A ⊓ₛ B) × (E (A ⊓ₛ C) × E (A ⊓ₛ D)) × E (B ⊓ₛ C) × E (B ⊓ₛ D)

include g in
theorem combined (a : Sub A) (b : Sub B) (c : Sub C) (d : Sub D)
    (h : Good (A ⊓ₛ B) (A ⊓ₛ C) (A ⊓ₛ D)) :
    Emb (Domain A B C D) (E A × Target A B C D) := by
  obtain ⟨f,hf⟩ := lower_any g a (cap a b) (cap a c) (cap a d)
    (fun _ u => u.1) (fun _ u => u.1) (fun _ u => u.1) h
  obtain ⟨k,hk⟩ := upper g a b c d
  refine ⟨fun u => ((f (u.1,u.2.1)).1,k ((f (u.1,u.2.1)).2,u.2.2)),?_⟩
  intro u v e
  have t := Prod.mk.inj e
  have m := Prod.mk.inj (hk t.2)
  have h' : (u.1,u.2.1) = (v.1,v.2.1) := hf (Prod.ext t.1 m.1)
  exact Prod.ext (Prod.mk.inj h').1 (Prod.ext (Prod.mk.inj h').2 m.2)


/- Passage to the numeric inequality. Counts are explicit bijections. -/

def Size (β : Type) (n : Nat) := Nonempty (Iso β (Fin n))

def pairAll {m n : Nat} : Iso (Fin m × Fin n) (Fin (m*n)) := by
  cases m with
  | zero =>
    rw [Nat.zero_mul]
    exact ⟨fun x => Fin.elim0 x.1, fun y => Fin.elim0 y,
      fun x => Fin.elim0 x.1, fun y => Fin.elim0 y⟩
  | succ m =>
    rw [Nat.mul_comm]
    exact pair (Nat.succ_pos _)

theorem Size.prod {m n : Nat} (hu : Size β m) (hv : Size γ n) : Size (β × γ) (m*n) := by
  obtain ⟨u⟩ := hu
  obtain ⟨v⟩ := hv
  exact ⟨(u.prod v).trans pairAll⟩

theorem size_le {m n : Nat} (he : Emb β γ) (hu : Size β m) (hv : Size γ n) : m ≤ n := by
  obtain ⟨u⟩ := hu
  obtain ⟨v⟩ := hv
  obtain ⟨f,hf⟩ := he
  exact pigeon (v.f ∘ f ∘ u.g)
    ((Function.LeftInverse.injective v.gf).comp (hf.comp (Function.LeftInverse.injective u.fg)))

include g in
theorem product_criterion (a : Sub A) (b : Sub B) (c : Sub C) (d : Sub D)
    (h : Good (A ⊓ₛ B) (A ⊓ₛ C) (A ⊓ₛ D)) : Ingleton A B C D := by
  intro n1 n2 n12 n13 n14 n23 n24 n34 n123 n124 h1 h2 h12 h13 h14 h23 h24 h34 h123 h124
  have e3 : (B ⊓ₛ C) ⊓ₛ (A ⊓ₛ C) = A ⊓ₛ B ⊓ₛ C := by
    funext z
    exact propext ⟨fun p => ⟨⟨p.2.1,p.1.1⟩,p.1.2⟩, fun p =>
      ⟨⟨p.1.2,p.2⟩,⟨p.1.1,p.2⟩⟩⟩
  have e4 : (A ⊓ₛ D) ⊓ₛ (B ⊓ₛ D) = A ⊓ₛ B ⊓ₛ D := by
    funext z
    exact propext ⟨fun p => ⟨⟨p.1.1,p.2.1⟩,p.1.2⟩, fun p =>
      ⟨⟨p.1.1,p.2⟩,⟨p.1.2,p.2⟩⟩⟩
  rw [← e3] at h123
  rw [← e4] at h124
  simpa only [Nat.mul_assoc] using
    size_le (combined g a b c d h)
      (Size.prod h12 (Size.prod (Size.prod h13 h14) (Size.prod h23 h24)))
      (Size.prod h1 (Size.prod h2 (Size.prod h34 (Size.prod h123 h124))))

omit [Mul α] [One α] [Inv α] in
theorem swap (h : Ingleton B A C D) : Ingleton A B C D := by
  intro n1 n2 n12 n13 n14 n23 n24 n34 n123 n124 h1 h2 h12 h13 h14 h23 h24 h34 h123 h124
  have e : A ⊓ₛ B = B ⊓ₛ A := by funext z; exact propext And.comm
  rw [e] at h12 h123 h124
  simpa only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using
    h _ _ _ _ _ _ _ _ _ _ h2 h1 h12 h23 h24 h13 h14 h34 h123 h124

include g in
theorem six_pair_criterion (a : Sub A) (b : Sub B) (c : Sub C) (d : Sub D)
    (h : Good (A ⊓ₛ B) (A ⊓ₛ C) (A ⊓ₛ D) ∨ Good (B ⊓ₛ A) (B ⊓ₛ C) (B ⊓ₛ D)) :
    Ingleton A B C D := by
  rcases h with h|h
  · exact product_criterion g a b c d h
  · exact swap (product_criterion g b a c d h)

def AbelianOn (A : α → Prop) := ∀ x y : α, A x → A y → x*y = y*x

include g in
theorem inv_prod (x y : α) : (x*y)⁻¹ = y⁻¹*x⁻¹ := by
  calc
    _ = (x*y)⁻¹ * ((x*y)*(y⁻¹*x⁻¹)) := by
      rw [g.assoc x y, cancelL' g, g.inv_right, g.unit_right]
    _ = _ := cancelL g _ _

include g in
theorem abelian_product (a : Sub A) (c : Sub C) (d : Sub D) (h : AbelianOn A) :
    Sub (setProd (A ⊓ₛ C) (A ⊓ₛ D)) := by
  let x := cap a c
  let y := cap a d
  constructor
  · exact ⟨(⟨1,x.unit_mem⟩,⟨1,y.unit_mem⟩),g.unit_left _⟩
  · rintro _ _ ⟨u,rfl⟩ ⟨v,rfl⟩
    refine ⟨(⟨_,x.mul_mem _ _ u.1.property v.1.property⟩,
      ⟨_,y.mul_mem _ _ u.2.property v.2.property⟩),?_⟩
    change u.1.val*v.1.val*(u.2.val*v.2.val) = (u.1.val*u.2.val)*(v.1.val*v.2.val)
    rw [g.assoc, ← g.assoc v.1.val, h _ _ v.1.property.1 u.2.property.1,
      g.assoc u.2.val, g.assoc]
  · rintro _ ⟨u,rfl⟩
    refine ⟨(⟨_,x.inv_mem _ u.1.property⟩,⟨_,y.inv_mem _ u.2.property⟩),?_⟩
    change u.1.val⁻¹*u.2.val⁻¹ = (u.1.val*u.2.val)⁻¹
    rw [h _ _ u.1.property.1 u.2.property.1, inv_prod g]

include g in
theorem abelian_exclusion (a : Sub A) (b : Sub B) (c : Sub C) (d : Sub D)
    (h : AbelianOn A ∨ AbelianOn B) : Ingleton A B C D := by
  apply six_pair_criterion g a b c d
  rcases h with h|h
  · exact .inl (.inl (abelian_product g a c d h))
  · exact .inr (.inl (abelian_product g b c d h))

#print axioms six_pair_criterion
#print axioms abelian_exclusion

end IngletonProducts
