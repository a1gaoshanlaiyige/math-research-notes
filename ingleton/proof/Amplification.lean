/-
A marked coordinate in a permutation wreath product.
A supplement to Mathematical Research Notes, manuscript 001, §4.
Lean 4.26.0. The import is the original product-criterion proof (Std only).
-/
import IngletonProducts

open IngletonProducts
namespace Amplification

set_option maxHeartbeats 1800000

/- Finite counts use bijections to Fin, as in the original files. -/
variable {α β : Type} {n m : Nat}

theorem size_unique (b : Size α n) (d : Size α m) : n = m := by
  obtain ⟨b⟩ := b
  obtain ⟨d⟩ := d
  exact Nat.le_antisymm
    (pigeon (d.f ∘ b.g)
      ((Function.LeftInverse.injective d.gf).comp (Function.LeftInverse.injective b.fg)))
    (pigeon (b.f ∘ d.g)
      ((Function.LeftInverse.injective b.gf).comp (Function.LeftInverse.injective d.fg)))

theorem transfer (e : Iso α β) (h : Size β n) : Size α n := by
  obtain ⟨h⟩ := h
  exact ⟨e.trans h⟩

theorem select_fin (P : Fin n → Prop) : ∃ k, Count P k := by
  classical
  induction n with
  | zero =>
    exact ⟨0, ⟨⟨Subtype.val, fun i => Fin.elim0 i, fun x => Fin.elim0 x.val,
      fun i => Fin.elim0 i⟩⟩⟩
  | succ n ih =>
    obtain ⟨k, ⟨e⟩⟩ := ih (fun i => P i.succ)
    by_cases hz : P 0
    · let f : E P → Fin (k+1) := fun x =>
        if h : x.val = 0 then 0 else (e.f ⟨x.val.pred h, by simpa using x.property⟩).succ
      let g : Fin (k+1) → E P := Fin.cases ⟨0,hz⟩
        (fun i => ⟨(e.g i).val.succ, (e.g i).property⟩)
      refine ⟨k+1, ⟨⟨f,g,?_,?_⟩⟩⟩
      · rintro ⟨i,h⟩
        cases i using Fin.cases with
        | zero => simp [f,g]
        | succ j => simp [f,g,Fin.succ_ne_zero,e.gf]
      · intro i
        cases i using Fin.cases with
        | zero => simp [f,g]
        | succ j => simp [f,g,Fin.succ_ne_zero,e.fg]
    · have hx (x : E P) : x.val ≠ 0 := fun h => hz (h ▸ x.property)
      let t : Iso (E P) (E fun i : Fin n => P i.succ) :=
        ⟨fun x => ⟨x.val.pred (hx x), by simpa using x.property⟩,
         fun x => ⟨x.val.succ,x.property⟩,
         fun _ => Subtype.ext (by simp), fun _ => Subtype.ext (by simp)⟩
      exact ⟨k, ⟨t.trans e⟩⟩

theorem select_size (h : Size α n) (P : α → Prop) : ∃ k, Count P k := by
  obtain ⟨e⟩ := h
  obtain ⟨k,⟨q⟩⟩ := select_fin (fun i => P (e.g i))
  let z : Iso (E P) (E fun i => P (e.g i)) :=
    ⟨fun x => ⟨e.f x.val, by simpa only [e.gf] using x.property⟩,
     fun x => ⟨e.g x.val,x.property⟩,
     fun _ => Subtype.ext (e.gf _), fun _ => Subtype.ext (e.fg _)⟩
  exact ⟨k, ⟨z.trans q⟩⟩

open Classical in
noncomputable def num (P : α → Prop) : Nat :=
  if h : ∃ k, Count P k then choose h else 0

theorem counted (h : Size α n) (P : α → Prop) : Count P (num P) := by
  have e := select_size h P
  unfold num
  rw [dif_pos e]
  exact Classical.choose_spec e

theorem num_eq {P : α → Prop} (h : Count P n) : num P = n := by
  have e : ∃ k, Count P k := ⟨n,h⟩
  unfold num
  rw [dif_pos e]
  exact size_unique (Classical.choose_spec e) h

theorem num_pos (h : Size α n) {P : α → Prop} {x : α} (hx : P x) : 0 < num P := by
  obtain ⟨e⟩ := counted h P
  exact Nat.lt_of_le_of_lt (Nat.zero_le _) (e.f ⟨x,hx⟩).isLt

theorem word_size (h : Size α n) (m : Nat) : Size (Fin m → α) (n^m) := by
  induction m with
  | zero =>
    rw [Nat.pow_zero]
    exact ⟨⟨fun _ => 0, fun _ i => Fin.elim0 i, fun _ => by funext i; exact Fin.elim0 i,
      fun _ => by omega⟩⟩
  | succ m ih =>
    rw [Nat.pow_succ, Nat.mul_comm]
    apply transfer _ (h.prod ih)
    exact ⟨fun x => (x 0,fun i => x i.succ),fun x => Fin.cases x.1 x.2,
        fun _ => by funext i; cases i using Fin.cases <;> simp,
        fun _ => by apply Prod.ext; exact rfl; funext i; simp⟩

/- A right action describes pullback of coordinates. No commutativity is assumed. -/
variable {K T : Type}

structure Action (T : Type) [Mul T] [One T] (m : Nat) where
  atIndex : T → Fin (m+1) → Fin (m+1)
  fixed : ∀ i, atIndex 1 i = i
  comp : ∀ t u i, atIndex (t*u) i = atIndex u (atIndex t i)

variable [Mul T] [One T] [Inv T] [Mul K] [One K] [Inv K]
variable (G : Law K) (L : Law T) (ρ : Action T m)

def stab (t : T) := ρ.atIndex t 0 = 0

include L in
theorem off_mark (t : T) (h : stab ρ t) (i : Fin m) : ρ.atIndex t i.succ ≠ 0 := by
  intro eq
  have e := congrArg (ρ.atIndex t⁻¹) (eq.trans h.symm)
  rw [← ρ.comp, ← ρ.comp, L.inv_right, ρ.fixed, ρ.fixed] at e
  exact Fin.succ_ne_zero _ e

structure Wr (K : Type) (ρ : Action T m) where
  shift : T
  base : Fin (m+1) → K

variable {ρ} in
omit [Inv T] [Mul K] [One K] [Inv K] in
theorem wr_ext {x y : Wr K ρ} (h : x.shift = y.shift) (e : ∀ i, x.base i = y.base i) : x = y := by
  cases x; cases y
  exact Wr.mk.injEq _ _ _ _ |>.mpr ⟨h, funext e⟩

instance : One (Wr K ρ) := ⟨⟨1,fun _ => 1⟩⟩
instance : Mul (Wr K ρ) :=
  ⟨fun x y => ⟨x.shift*y.shift,fun i => x.base i * y.base (ρ.atIndex x.shift i)⟩⟩
instance : Inv (Wr K ρ) :=
  ⟨fun x => ⟨x.shift⁻¹, fun i => (x.base (ρ.atIndex x.shift⁻¹ i))⁻¹⟩⟩

include G L in
theorem wreath_law : Law (Wr K ρ) := by
  constructor
  · intro x y z
    apply wr_ext (L.assoc _ _ _)
    intro i
    change x.base i * y.base _ * z.base (ρ.atIndex (x.shift*y.shift) i) =
      x.base i * (y.base _ * z.base _)
    rw [ρ.comp, G.assoc]
  · intro x
    apply wr_ext (L.unit_left _)
    intro i
    change 1 * x.base (ρ.atIndex 1 i) = _
    rw [ρ.fixed, G.unit_left]
  · intro x
    apply wr_ext (L.unit_right _)
    exact fun _ => G.unit_right _
  · intro x
    apply wr_ext (L.inv_left _)
    exact fun _ => G.inv_left _
  · intro x
    apply wr_ext (L.inv_right _)
    intro i
    change x.base i * (x.base (ρ.atIndex x.shift⁻¹ (ρ.atIndex x.shift i)))⁻¹ = 1
    rw [← ρ.comp, L.inv_right, ρ.fixed, G.inv_right]

omit [One K] [Inv K] [Mul K] [Inv T] in
theorem wreath_size {k t : Nat} (hk : Size K k) (ht : Size T t) :
    Size (Wr K ρ) (t*k^(m+1)) := by
  apply transfer _ (ht.prod (word_size hk (m+1)))
  exact ⟨fun x => (x.shift,x.base),fun x => ⟨x.1,x.2⟩,fun _ => rfl, fun _ => rfl⟩

def lift (P : K → Prop) (x : Wr K ρ) := ∀ i, P (x.base i)
def pulse (a : K) (i : Fin (m+1)) : K := if i = 0 then a else 1
def mark (a : K) : Wr K ρ := ⟨1, pulse a⟩

variable {P Q A B : K → Prop} {a b : K}

omit [Inv T] in
theorem mark_mem (h : Sub A) (ha : A a) : lift ρ A (mark ρ a) := by
  intro i
  change A (if i = 0 then a else 1)
  split
  · exact ha
  · exact h.unit_mem

theorem lift_sub (h : Sub P) : Sub (lift ρ P) :=
  ⟨fun _ => h.unit_mem,
   fun _ _ x y i => h.mul_mem _ _ (x i) (y _),
   fun _ x _ => h.inv_mem _ (x _)⟩

omit [Mul K] [One K] [Inv K] [Inv T] in
theorem lift_count {t k : Nat} (ht : Size T t) (h : Count P k) :
    Count (lift ρ P) (t*k^(m+1)) := by
  apply transfer _ (ht.prod (word_size (α:=E P) h (m+1)))
  exact ⟨fun x => (x.val.shift,fun i => ⟨x.val.base i,x.property i⟩),
    fun x => ⟨⟨x.1,fun i => (x.2 i).val⟩,fun i => (x.2 i).property⟩,fun _ => rfl,fun _ => rfl⟩

omit [Mul K] [One K] [Inv K] [Inv T] in
theorem lift_inter (A B : K → Prop) :
    lift ρ A ⊓ₛ lift ρ B = lift ρ (A ⊓ₛ B) := by
  funext x
  exact propext ⟨fun h i => ⟨h.1 i,h.2 i⟩,fun h => ⟨fun i => (h i).1,fun i => (h i).2⟩⟩

/- Conjugation in any group, including the entire wreath product. -/
def byElt (x : K) (P : K → Prop) (y : K) := P ((x⁻¹*y)*x)

include G in
theorem double_inv (x : K) : (x⁻¹)⁻¹ = x := by
  calc
    _ = (x⁻¹)⁻¹ * (x⁻¹*x) := by rw [G.inv_left, G.unit_right]
    _ = x := cancelL G _ _

include G in
theorem undo_conj (x y : K) : x * ((x⁻¹ * y * x) * x⁻¹) = y := by
  rw [cancelR G, cancelL' G]

include G in
theorem sub_conj (x : K) (h : Sub A) : Sub (byElt x A) := by
  constructor
  · unfold byElt
    rw [G.unit_right,G.inv_left]
    exact h.unit_mem
  · intro y z u v
    have f := h.mul_mem _ _ u v
    change A (x⁻¹*y*x * (x⁻¹*z*x)) at f
    rw [G.assoc (x⁻¹*y) x, ← G.assoc x, cancelL' G, ← G.assoc (x⁻¹*y), G.assoc x⁻¹ y z] at f
    exact f
  · intro y u
    have f := h.inv_mem _ u
    change A (x⁻¹*y*x)⁻¹ at f
    rw [inv_prod G, inv_prod G, double_inv G, ← G.assoc] at f
    exact f

include G in
theorem conj_inner (h : Sub A) (ha : A a) : byElt a A = A := by
  funext y
  apply propext
  have hb := h.inv_mem _ ha
  constructor
  · intro u
    have f := h.mul_mem _ _ ha (h.mul_mem _ _ u hb)
    change A (a * ((a⁻¹ * y * a) * a⁻¹)) at f
    rwa [undo_conj G] at f
  · exact fun hy => h.mul_mem _ _ (h.mul_mem _ _ hb hy) ha

include G in
theorem conj_count (a : K) (h : Count P n) : Count (byElt a P) n := by
  apply transfer (β:=E P) _ h
  refine ⟨fun y => ⟨a⁻¹*y.val*a,y.property⟩,
    fun z => ⟨a*(z.val*a⁻¹),?_⟩, fun y => Subtype.ext (undo_conj G a y.val),?_⟩
  · unfold byElt
    rw [cancelL G, cancelR' G]
    exact z.property
  · intro z
    apply Subtype.ext
    change a⁻¹*(a*(z.val*a⁻¹))*a = z.val
    rw [cancelL G, cancelR' G]

include G in
theorem inner_pair (h : Sub A) (ha : A a) (b : Count (A ⊓ₛ B) n) :
    Count (A ⊓ₛ byElt a B) n := by
  have e : A ⊓ₛ byElt a B = byElt a (A ⊓ₛ B) := by
    change A ⊓ₛ byElt a B = byElt a A ⊓ₛ byElt a B
    rw [conj_inner G h ha]
  rw [e]
  exact conj_count G a b

def tilted (a : K) (P : K → Prop) := byElt (mark ρ a) (lift ρ P)

include L in
theorem tilted_at (x : Wr K ρ) (a : K) (P : K → Prop) :
    tilted ρ a P x ↔
    ∀ i, P ((pulse a i)⁻¹ * x.base i * pulse a (ρ.atIndex x.shift i)) := by
  change (∀ i, P ((pulse a (ρ.atIndex (1:T)⁻¹ i))⁻¹ *
    x.base (ρ.atIndex (1:T)⁻¹ i) * pulse a (ρ.atIndex ((1:T)⁻¹*x.shift) i))) ↔ _
  have j : (1:T)⁻¹ = 1 := (L.unit_right _).symm.trans (L.inv_left _)
  simp only [j,L.unit_left,ρ.fixed]

include G L in
theorem moving (x : Wr K ρ) (e : ¬stab ρ x.shift) (h : tilted ρ a P x) :
    P (a⁻¹ * x.base 0) := by
  have f := (tilted_at L ρ x a P).mp h 0
  unfold stab at e
  simpa only [pulse, if_pos rfl, if_neg e, G.unit_right] using f

include G L in
theorem stationary (x : Wr K ρ) (e : stab ρ x.shift) :
    tilted ρ a P x ↔ byElt a P (x.base 0) ∧ ∀ i : Fin m, P (x.base i.succ) := by
  rw [tilted_at L]
  have j : (1:K)⁻¹ = 1 := (G.unit_right _).symm.trans (G.inv_left _)
  have u : pulse (m:=m) a 0 = a := if_pos rfl
  have v : ∀ i : Fin m, pulse a i.succ = (1:K) := fun i => if_neg (Fin.succ_ne_zero i)
  have w : ∀ i : Fin m, pulse a (ρ.atIndex x.shift i.succ) = (1:K) :=
    fun i => if_neg (off_mark L ρ _ e i)
  have z : ρ.atIndex x.shift 0 = 0 := e
  constructor
  · intro h
    exact ⟨by simpa only [byElt,z,u] using h 0,
      fun i => by simpa only [v,w,j,G.unit_left,G.unit_right] using h i.succ⟩
  · intro h i
    cases i using Fin.cases with
    | zero => simpa only [byElt,z,u] using h.1
    | succ i => simpa only [v,w,j,G.unit_left,G.unit_right] using h.2 i

/- The marked position sees one predicate and every other position sees
   another. Only the stabilizer of the mark occurs as a shift. -/
def slice (P Q : K → Prop) (x : Wr K ρ) :=
  stab ρ x.shift ∧ P (x.base 0) ∧ ∀ i : Fin m, Q (x.base i.succ)

omit [Inv T] [Mul K] [One K] [Inv K] in
theorem slice_count {s u v : Nat} (hs : Count (stab ρ) s) (p : Count P u) (q : Count Q v) :
    Count (slice ρ P Q) (s*(u*v^m)) := by
  let e : Iso (E (slice ρ P Q)) (E (stab ρ) × E P × (Fin m → E Q)) :=
    ⟨fun x => (⟨x.val.shift,x.property.1⟩,⟨x.val.base 0,x.property.2.1⟩,
        fun i => ⟨x.val.base i.succ,x.property.2.2 i⟩),
     fun x => ⟨⟨x.1.val,Fin.cases (motive:=fun _ : Fin (m+1) => K) x.2.1.val (fun i => (x.2.2 i).val)⟩,
       x.1.property,x.2.1.property, fun i => by simp only [Fin.cases_succ]; exact (x.2.2 i).property⟩,
     fun x => by
       apply Subtype.ext
       apply wr_ext
       · rfl
       intro i
       cases i using Fin.cases <;> simp,
     fun x => by
       apply Prod.ext
       · rfl
       apply Prod.ext
       · rfl
       funext i
       apply Subtype.ext
       simp⟩
  exact transfer e (Size.prod hs (Size.prod p (word_size q m)))

omit [Inv T] [Mul K] [One K] [Inv K] in
theorem split_plain (P : K → Prop) (x : Wr K ρ) :
    lift ρ P x ↔ P (x.base 0) ∧ ∀ i : Fin m, P (x.base i.succ) := by
  refine ⟨fun h => ⟨h 0,fun i => h i.succ⟩,?_⟩
  intro h i
  cases i using Fin.cases with
  | zero => exact h.1
  | succ j => exact h.2 j

omit [Inv T] [Mul K] [One K] [Inv K] in
theorem slice_meet (A P Q : K → Prop) :
    lift ρ A ⊓ₛ slice ρ P Q = slice ρ (A ⊓ₛ P) (A ⊓ₛ Q) := by
  funext x
  apply propext
  constructor
  · rintro ⟨f,h,a,b⟩
    exact ⟨h,⟨f 0,a⟩,fun i => ⟨f i.succ,b i⟩⟩
  · rintro ⟨h,⟨a,b⟩,f⟩
    exact ⟨(split_plain ρ A x).mpr ⟨a,fun i => (f i).1⟩,h,b,fun i => (f i).2⟩

include G L in
theorem straight_tilt (h : Sub A) (e : ¬ A b) :
    lift ρ A ⊓ₛ tilted ρ b A = slice ρ (A ⊓ₛ byElt b A) A := by
  funext x
  apply propext
  constructor
  · rintro ⟨u,v⟩
    have fix : stab ρ x.shift := by
      apply Classical.byContradiction
      intro bad
      have z := h.mul_mem _ _ (moving G L ρ x bad v) (h.inv_mem _ (u 0))
      rw [cancelR G] at z
      have t := h.inv_mem _ z
      rw [double_inv G] at t
      exact e t
    exact ⟨fix,⟨u 0,((stationary G L ρ x fix).mp v).1⟩,fun i => u i.succ⟩
  · rintro ⟨fix,⟨p,q⟩,f⟩
    exact ⟨(split_plain ρ A x).mpr ⟨p,f⟩,(stationary G L ρ x fix).mpr ⟨q,f⟩⟩

include G L in
theorem clash (ha : Sub A) (e : ¬setProd B A (a⁻¹*b)) :
    tilted ρ a B ⊓ₛ tilted ρ b A =
      slice ρ (byElt a B ⊓ₛ byElt b A) (A ⊓ₛ B) := by
  funext x
  apply propext
  constructor
  · rintro ⟨u,v⟩
    have fix : stab ρ x.shift := by
      apply Classical.byContradiction
      intro bad
      have y := moving G L ρ x bad u
      have z := moving G L ρ x bad v
      have f := ha.inv_mem _ z
      rw [inv_prod G, double_inv G] at f
      refine e ⟨(⟨_,y⟩,⟨_,f⟩),?_⟩
      change (a⁻¹*x.base 0) * ((x.base 0)⁻¹*b) = a⁻¹*b
      rw [G.assoc, cancelL' G]
    obtain ⟨p,q⟩ := (stationary G L ρ x fix).mp u
    obtain ⟨r,s⟩ := (stationary G L ρ x fix).mp v
    exact ⟨fix,⟨p,r⟩,fun i => ⟨s i,q i⟩⟩
  · rintro ⟨fix,⟨p,r⟩,f⟩
    exact ⟨(stationary G L ρ x fix).mpr ⟨p,fun i => (f i).2⟩,
           (stationary G L ρ x fix).mpr ⟨r,fun i => (f i).1⟩⟩

/- The local hypothesis is exactly that one selected element of AB misses BA. -/
omit [Mul K] [One K] [Inv K] in
theorem exchange (P Q : K → Prop) : P ⊓ₛ Q = Q ⊓ₛ P := by
  funext x; exact propext And.comm

omit [Mul K] [One K] [Inv K] in
theorem reassoc (P Q R : K → Prop) : (P ⊓ₛ Q) ⊓ₛ R = P ⊓ₛ (Q ⊓ₛ R) := by
  funext x; exact propext and_assoc

include G in
theorem separation (h : Sub A) (k : Sub B) (ha : A a) (hb : B b)
    (e : ¬setProd B A (a⁻¹*b)) : ¬A b ∧ ¬B a := by
  constructor
  · intro u
    exact e ⟨(⟨1,k.unit_mem⟩,⟨_,h.mul_mem _ _ (h.inv_mem _ ha) u⟩),G.unit_left _⟩
  · intro u
    exact e ⟨(⟨_,k.mul_mem _ _ (k.inv_mem _ u) hb⟩,⟨1,h.unit_mem⟩),G.unit_right _⟩

include G in
theorem witness (h : Sub A) (k : Sub B) (diff : setProd A B ≠ setProd B A) :
    ∃ a b, A a ∧ B b ∧ ¬setProd B A (a⁻¹*b) := by
  apply Classical.byContradiction
  intro bad
  have inc : ∀ x y, A x → B y → setProd B A (x*y) := by
    intro x y hx hy
    apply Classical.byContradiction
    exact fun f => bad ⟨x⁻¹,y,h.inv_mem _ hx,hy,by rwa [double_inv G]⟩
  apply diff
  funext z
  apply propext
  constructor
  · rintro ⟨⟨u,v⟩,rfl⟩
    exact inc _ _ u.property v.property
  · rintro ⟨⟨u,v⟩,rfl⟩
    obtain ⟨⟨w,s⟩,e⟩ := inc _ _ (h.inv_mem _ v.property) (k.inv_mem _ u.property)
    refine ⟨(⟨_,h.inv_mem _ s.property⟩,⟨_,k.inv_mem _ w.property⟩),?_⟩
    change s.val⁻¹*w.val⁻¹ = u.val*v.val
    change w.val*s.val = v.val⁻¹*u.val⁻¹ at e
    rw [← inv_prod G,e,inv_prod G,double_inv G,double_inv G]

include G L in
theorem triple_left (h : Sub B) (e : ¬B a) :
    lift ρ A ⊓ₛ lift ρ B ⊓ₛ tilted ρ a B =
      slice ρ (A ⊓ₛ B ⊓ₛ byElt a B) (A ⊓ₛ B) := by
  rw [reassoc, straight_tilt G L ρ h e, slice_meet,reassoc]

include G L in
theorem triple_right (h : Sub A) (e : ¬A b) :
    lift ρ A ⊓ₛ lift ρ B ⊓ₛ tilted ρ b A =
      slice ρ (A ⊓ₛ B ⊓ₛ byElt b A) (A ⊓ₛ B) := by
  rw [exchange (lift ρ A) (lift ρ B),triple_left G L ρ h e,exchange B A]

include G L in
theorem paired {k t : Nat} (hk : Size K k) (ht : Size T t) (h : Sub A) (ha : A a) :
    num (lift ρ A ⊓ₛ tilted ρ a B) = t*(num (A ⊓ₛ byElt a B) * num (A ⊓ₛ B)^m) := by
  have n := counted hk (A ⊓ₛ B)
  rw [num_eq (inner_pair G h ha n)]
  have p := lift_count ρ ht n
  rw [← lift_inter] at p
  have u := inner_pair (wreath_law G L ρ) (lift_sub ρ h) (mark_mem ρ h ha) p
  unfold tilted
  rw [num_eq u, Nat.pow_succ, Nat.mul_comm (num (A ⊓ₛ B)^m)]

/- Retain the ten counts. This both avoids division and exposes each
   individual intersection size to a reader of the theorem. -/
structure Orders where
  h1 : Nat
  h2 : Nat
  h12 : Nat
  h13 : Nat
  h14 : Nat
  h23 : Nat
  h24 : Nat
  h34 : Nat
  h123 : Nat
  h124 : Nat

def top (u : Orders) := u.h12*u.h13*u.h14*u.h23*u.h24
def bot (u : Orders) := u.h1*u.h2*u.h34*u.h123*u.h124

noncomputable def table (A B C D : α → Prop) : Orders :=
  ⟨num A,num B,num (A ⊓ₛ B),num (A ⊓ₛ C),num (A ⊓ₛ D),
   num (B ⊓ₛ C),num (B ⊓ₛ D),num (C ⊓ₛ D),num (A ⊓ₛ B ⊓ₛ C),num (A ⊓ₛ B ⊓ₛ D)⟩

theorem table_test {N : Nat} (h : Size α N) (U V X Y : α → Prop) :
    Ingleton U V X Y ↔ top (table U V X Y) ≤ bot (table U V X Y) := by
  constructor
  · intro r
    exact r _ _ _ _ _ _ _ _ _ _ (counted h _) (counted h _) (counted h _)
      (counted h _) (counted h _) (counted h _) (counted h _)
      (counted h _) (counted h _) (counted h _)
  · intro r d1 d2 d12 d13 d14 d23 d24 d34 d123 d124 b1 b2 b12 b13 b14 b23 b24 b34 b123 b124
    rw [← num_eq b1, ← num_eq b2, ← num_eq b12, ← num_eq b13, ← num_eq b14, ← num_eq b23,
        ← num_eq b24, ← num_eq b34, ← num_eq b123, ← num_eq b124]
    exact r

def expand (m t s : Nat) (u : Orders) : Orders :=
  ⟨t*u.h1^(m+1),t*u.h2^(m+1),t*u.h12^(m+1),t*(u.h13*u.h12^m),s*(u.h14*u.h1^m),
   s*(u.h23*u.h2^m),t*(u.h24*u.h12^m),s*(u.h34*u.h12^m),s*(u.h123*u.h12^m),s*(u.h124*u.h12^m)⟩

noncomputable def localTable (A B : K → Prop) (a b : K) :=
  table A B (byElt a B) (byElt b A)

noncomputable def wreathTable (A B : K → Prop) (a b : K) :=
  table (lift ρ A) (lift ρ B) (tilted ρ a B) (tilted ρ b A)

include G L in
theorem all_ten {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : ¬setProd B A (a⁻¹*b)) :
    wreathTable ρ A B a b = expand m t (num (stab ρ)) (localTable A B a b) := by
  obtain ⟨na,nb⟩ := separation G h l ha hb e
  have hs := counted ht (stab ρ)
  have h24 := paired (B:=A) G L ρ hk ht l hb
  rw [exchange B A] at h24
  unfold wreathTable localTable table expand
  rw [num_eq (lift_count ρ ht (counted hk A)), num_eq (lift_count ρ ht (counted hk B)),
      lift_inter ρ A B, num_eq (lift_count ρ ht (counted hk (A ⊓ₛ B))),
      paired G L ρ hk ht h ha, h24, straight_tilt G L ρ h na, straight_tilt G L ρ l nb,
      clash G L ρ h e]
  have f (P Q : K → Prop) := num_eq (slice_count ρ hs (counted hk P) (counted hk Q))
  rw [← lift_inter ρ A B, triple_left G L ρ l nb, triple_right G L ρ h na]
  simp only [f]

def common (m t s : Nat) (u : Orders) :=
  t*t*s*s*(u.h12^m)*(u.h12^m)*(u.h12^m)*(u.h1^m)*(u.h2^m)

theorem factor_orders (m t s : Nat) (u : Orders) :
    top (expand m t s u) = common m t s u * (t*top u) ∧
    bot (expand m t s u) = common m t s u * (s*bot u) := by
  constructor <;> simp only [top, bot, expand, common, Nat.pow_succ] <;> ac_rfl

theorem common_pos {u : Orders} {t s : Nat} (ht : 0 < t) (hs : 0 < s)
    (h1 : 0 < u.h1) (h2 : 0 < u.h2) (h12 : 0 < u.h12) : 0 < common m t s u := by
  unfold common
  repeat' first | apply Nat.mul_pos | apply Nat.pow_pos | assumption

/- Cross-multiplying the two ratios gives amplification by the index
of the mark stabilizer, even if the action is not transitive. -/
include G L in
theorem amplification {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : ¬setProd B A (a⁻¹*b)) :
    let u := localTable A B a b
    let v := wreathTable ρ A B a b
    num (stab ρ)*top v*bot u = t*top u*bot v := by
  dsimp only
  rw [all_ten G L ρ hk ht h l ha hb e, (factor_orders ..).1, (factor_orders ..).2]
  ac_rfl

include G L in
theorem expanded_test {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : ¬setProd B A (a⁻¹*b)) :
    Ingleton (lift ρ A) (lift ρ B) (tilted ρ a B) (tilted ρ b A) ↔
      t * top (localTable A B a b) ≤ num (stab ρ) * bot (localTable A B a b) := by
  let u := localTable A B a b
  have pt : 0 < t := by
    obtain ⟨v⟩ := ht
    exact Nat.lt_of_le_of_lt (Nat.zero_le _) (v.f 1).isLt
  have ps : 0 < num (stab ρ) := num_pos ht (P:=stab ρ) (x:=1) (ρ.fixed 0)
  have pos : 0 < common m t (num (stab ρ)) u := common_pos pt ps
    (num_pos hk (P:=A) h.unit_mem) (num_pos hk (P:=B) l.unit_mem)
    (num_pos hk (P:=A ⊓ₛ B) (cap h l).unit_mem)
  rw [table_test (wreath_size ρ hk ht)]
  change top (wreathTable ρ A B a b) ≤ bot (wreathTable ρ A B a b) ↔ _
  rw [all_ten G L ρ hk ht h l ha hb e, (factor_orders ..).1, (factor_orders ..).2]
  exact ⟨fun f => Nat.le_of_mul_le_mul_left f pos,Nat.mul_le_mul_left _⟩

/- Specialization to translations of Fin (m+1). -/
structure Cyclic (m : Nat) where
  pos : Fin (m+1)

instance : Mul (Cyclic m) := ⟨fun x y => ⟨x.pos+y.pos⟩⟩
instance : One (Cyclic m) := ⟨⟨0⟩⟩
instance : Inv (Cyclic m) := ⟨fun x => ⟨-x.pos⟩⟩

theorem cyclic_law : Law (Cyclic m) := by
  constructor
  · intro x y z
    exact congrArg Cyclic.mk (show x.pos+y.pos+z.pos = x.pos+(y.pos+z.pos) by grind)
  · intro x
    exact congrArg Cyclic.mk (show 0+x.pos = x.pos by grind)
  · intro x
    exact congrArg Cyclic.mk (show x.pos+0 = x.pos by grind)
  · intro x
    exact congrArg Cyclic.mk (show -x.pos+x.pos = 0 by grind)
  · intro x
    exact congrArg Cyclic.mk (show x.pos+ -x.pos = 0 by grind)

def shift (m : Nat) : Action (Cyclic m) m where
  atIndex t i := i - t.pos
  fixed i := by change i - 0 = i; grind
  comp t u i := by change i - (t.pos+u.pos) = i - t.pos - u.pos; grind

theorem cyclic_size : Size (Cyclic m) (m+1) :=
  ⟨⟨Cyclic.pos,Cyclic.mk,fun _ => rfl,fun _ => rfl⟩⟩

theorem trivial_stab (m : Nat) : num (stab (shift m)) = 1 := by
  apply num_eq
  refine ⟨⟨fun _ => 0,fun _ => ⟨1,(shift m).fixed 0⟩,?_,?_⟩⟩
  · rintro ⟨⟨j⟩,hj⟩
    apply Subtype.ext
    change (0 : Fin (m+1)) - j = 0 at hj
    exact congrArg Cyclic.mk (show 0 = j by grind)
  · intro i
    exact Fin.ext (by omega)

include G in
theorem cyclic_amplification {k : Nat} (m : Nat) (hk : Size K k)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : ¬setProd B A (a⁻¹*b)) :
    let u := localTable A B a b
    let v := wreathTable (shift m) A B a b
    top v * bot u = (m+1) * top u * bot v := by
  have z := amplification G cyclic_law (shift m) hk cyclic_size h l ha hb e
  simpa only [trivial_stab, Nat.one_mul] using z

include G in
theorem cyclic_test {k : Nat} (m : Nat) (hk : Size K k)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : ¬setProd B A (a⁻¹*b)) :
    Ingleton (lift (shift m) A) (lift (shift m) B) (tilted (shift m) a B) (tilted (shift m) b A) ↔
      (m+1)*top (localTable A B a b) ≤ bot (localTable A B a b) := by
  rw [expanded_test G cyclic_law (shift m) hk cyclic_size h l ha hb e,
      trivial_stab, Nat.one_mul]

omit [Mul K] [One K] [Inv K] in
theorem top_pos {k : Nat} {C D : K → Prop} (hk : Size K k) (x : K)
    (h : A x) (l : B x) (p : C x) (q : D x) : 0 < top (table A B C D) := by
  exact Nat.mul_pos (Nat.mul_pos (Nat.mul_pos (Nat.mul_pos
    (num_pos hk (P:=A ⊓ₛ B) (x:=x) ⟨h,l⟩) (num_pos hk (P:=A ⊓ₛ C) (x:=x) ⟨h,p⟩))
    (num_pos hk (P:=A ⊓ₛ D) (x:=x) ⟨h,q⟩)) (num_pos hk (P:=B ⊓ₛ C) (x:=x) ⟨l,p⟩))
    (num_pos hk (P:=B ⊓ₛ D) (x:=x) ⟨l,q⟩)

/- One pair of marks works for all sufficiently large cyclic orders.
   The threshold uses the unscaled local denominator, so is only sufficient. -/
include G in
theorem arbitrarily_large {k : Nat} (hk : Size K k) (h : Sub A) (l : Sub B)
    (diff : setProd A B ≠ setProd B A) :
    ∃ a b, A a ∧ B b ∧ ¬setProd B A (a⁻¹*b) ∧
    ∀ m : Nat, bot (localTable A B a b) < m+1 →
      Law (Wr K (shift m)) ∧ Size (Wr K (shift m)) ((m+1)*k^(m+1)) ∧
      IngletonProducts.Sub (lift (shift m) A) ∧ IngletonProducts.Sub (lift (shift m) B) ∧
      IngletonProducts.Sub (tilted (shift m) a B) ∧ IngletonProducts.Sub (tilted (shift m) b A) ∧
      ¬Ingleton (lift (shift m) A) (lift (shift m) B) (tilted (shift m) a B) (tilted (shift m) b A) := by
  obtain ⟨a,b,ha,hb,e⟩ := witness G h l diff
  refine ⟨a,b,ha,hb,e,?_⟩
  intro m big
  have gg := wreath_law G cyclic_law (shift m)
  have u := lift_sub (shift m) h
  have v := lift_sub (shift m) l
  refine ⟨gg,wreath_size (shift m) hk cyclic_size,u,v,
    sub_conj gg (mark (shift m) a) v,sub_conj gg (mark (shift m) b) u,?_⟩
  rw [cyclic_test G m hk h l ha hb e]
  have p : 0 < top (localTable A B a b) := top_pos hk 1 h.unit_mem l.unit_mem
    (sub_conj G a l).unit_mem (sub_conj G b h).unit_mem
  exact Nat.not_le.mpr (Nat.lt_of_lt_of_le big (Nat.le_mul_of_pos_right _ p))

/- Intersecting cosets give a common conjugator.  First isolate a
   counting bound that requires no assumption about the action. -/
include G in
theorem cap_pair_bound {k : Nat} {R : K → Prop} (hk : Size K k)
    (p : Sub P) (q : Sub Q) (r : Sub R) (u : ∀ x, P x → R x) (v : ∀ x, Q x → R x) :
    num P * num Q ≤ num R * num (P ⊓ₛ Q) := by
  have em : Emb (E P × E Q) (E R × E (P ⊓ₛ Q)) := by
    refine ⟨fun z => (⟨z.1.val*z.2.val,r.mul_mem _ _ (u _ z.1.property) (v _ z.2.property)⟩,
             err G p q z),?_⟩
    intro x y eq
    exact separate G p q (congrArg (fun z : E R × E (P ⊓ₛ Q) => z.1.val) eq)
      (congrArg Prod.snd eq)
  exact size_le em (Size.prod (counted hk P) (counted hk Q))
    (Size.prod (counted hk R) (counted hk (P ⊓ₛ Q)))

include G in
theorem byElt_mul (x y : K) (P : K → Prop) :
    byElt (x*y) P = byElt x (byElt y P) := by
  funext z
  simp only [byElt,inv_prod G,G.assoc]

include G L in
theorem mark_mul (x y : K) : mark ρ (x*y) = mark ρ x * mark ρ y := by
  apply wr_ext
  · exact (L.unit_left 1).symm
  intro i
  change pulse (x*y) i = pulse x i * pulse y (ρ.atIndex 1 i)
  rw [ρ.fixed]
  by_cases hi : i = 0 <;> simp [pulse,hi,G.unit_left]

include G in
theorem equal_pairs_safe {k : Nat} {C D : K → Prop} (hk : Size K k)
    (h : Sub A) (l : Sub B) (c : Sub C) (d : Sub D)
    (p : num (A ⊓ₛ C) = num (A ⊓ₛ B)) (q : num (B ⊓ₛ D) = num (A ⊓ₛ B))
    (w : num (C ⊓ₛ D) = num (A ⊓ₛ B)) : Ingleton A B C D := by
  have x := cap_pair_bound G hk (cap h l) (cap h d) h
    (fun _ u => u.1) (fun _ u => u.1)
  have y := cap_pair_bound G hk (cap h l) (cap l c) l
    (fun _ u => u.2) (fun _ u => u.1)
  have e₁ : (A ⊓ₛ B) ⊓ₛ (A ⊓ₛ D) = (A ⊓ₛ B) ⊓ₛ D := by
    funext z
    exact propext ⟨fun u => ⟨u.1,u.2.2⟩,fun u => ⟨u.1,u.1.1,u.2⟩⟩
  have e₂ : (A ⊓ₛ B) ⊓ₛ (B ⊓ₛ C) = (A ⊓ₛ B) ⊓ₛ C := by
    funext z
    exact propext ⟨fun u => ⟨u.1,u.2.2⟩,fun u => ⟨u.1,u.1.2,u.2⟩⟩
  rw [e₁] at x
  rw [e₂] at y
  rw [table_test hk]
  simp only [top,bot,table,p,q,w]
  let r := num (A ⊓ₛ B)
  calc
    _ = (r*num (A ⊓ₛ D)) * (r*num (B ⊓ₛ C)) * r := by dsimp [r]; ac_rfl
    _ ≤ (num A * num (A ⊓ₛ B ⊓ₛ D)) * (num B * num (A ⊓ₛ B ⊓ₛ C)) * r :=
      Nat.mul_le_mul_right r (Nat.mul_le_mul x y)
    _ = _ := by dsimp [r]; ac_rfl

include G in
theorem common_conjugator {k : Nat} (hk : Size K k) (h : Sub A) (l : Sub B)
    (ha : A a) (hb : B b) {z : K}
    (u : byElt a B = byElt z B) (v : byElt b A = byElt z A) :
    Ingleton A B (byElt a B) (byElt b A) := by
  have n := counted hk (A ⊓ₛ B)
  apply equal_pairs_safe G hk h l (sub_conj G a l) (sub_conj G b h)
  · exact num_eq (inner_pair G h ha n)
  · have n' : Count (B ⊓ₛ A) (num (A ⊓ₛ B)) := by rw [exchange B A]; exact n
    exact num_eq (inner_pair G l hb n')
  · rw [u,v,exchange]
    exact num_eq (conj_count G z n)

include G in
theorem shared (h : Sub A) (l : Sub B) (e : setProd B A (a⁻¹*b)) :
    ∃ z : K, byElt a B = byElt z B ∧ byElt b A = byElt z A := by
  obtain ⟨⟨f,g⟩,p⟩ := e
  change f.val*g.val = a⁻¹*b at p
  have eq : a*f.val = b*g.val⁻¹ := by
    calc
      _ = (a*(f.val*g.val))*g.val⁻¹ := by rw [← G.assoc a, cancelR G]
      _ = _ := by rw [p,cancelL' G]
  refine ⟨a*f.val,?_,?_⟩
  · rw [byElt_mul G, conj_inner G l f.property]
  · rw [eq,byElt_mul G,conj_inner G h (h.inv_mem _ g.property)]

include G in
theorem overlap_safe {k : Nat} (hk : Size K k) (h : Sub A) (l : Sub B)
    (ha : A a) (hb : B b) (e : setProd B A (a⁻¹*b)) :
    Ingleton A B (byElt a B) (byElt b A) := by
  obtain ⟨z,u,v⟩ := shared G h l e
  exact common_conjugator G hk h l ha hb u v

include G L in
theorem lifted_overlap (h : Sub A) (l : Sub B) (e : setProd B A (a⁻¹*b)) :
    setProd (lift ρ B) (lift ρ A) ((mark ρ a)⁻¹ * mark ρ b) := by
  have H := wreath_law G L ρ
  obtain ⟨⟨f,g⟩,p⟩ := e
  change f.val*g.val = a⁻¹*b at p
  refine ⟨(⟨_,mark_mem ρ l f.property⟩,⟨_,mark_mem ρ h g.property⟩),?_⟩
  change mark ρ f.val * mark ρ g.val = (mark ρ a)⁻¹ * mark ρ b
  rw [← mark_mul G L,p,mark_mul G L]
  have e₁ : mark ρ (1 : K) = 1 := by
    apply wr_ext
    · rfl
    intro i
    change pulse 1 i = (1 : K)
    simp [pulse]
  have e₂ : mark ρ a⁻¹ = (mark ρ a)⁻¹ := by
    calc
      _ = (mark ρ a)⁻¹ * (mark ρ a * mark ρ a⁻¹) := (cancelL H _ _).symm
      _ = _ := by rw [← mark_mul G L, G.inv_right,e₁,H.unit_right]
  rw [e₂]

include G L in
theorem no_gain {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : setProd B A (a⁻¹*b)) :
    Ingleton (lift ρ A) (lift ρ B) (tilted ρ a B) (tilted ρ b A) := by
  have H := wreath_law G L ρ
  apply overlap_safe H (wreath_size ρ hk ht) (lift_sub ρ h) (lift_sub ρ l)
    (mark_mem ρ h ha) (mark_mem ρ l hb)
  exact lifted_overlap G L ρ h l e

/- The marked construction is a violation exactly in the disjoint
   case above threshold.  No faithfulness or transitivity is required. -/
include G L in
theorem violation_iff {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) :
    ¬Ingleton (lift ρ A) (lift ρ B) (tilted ρ a B) (tilted ρ b A) ↔
      ¬setProd B A (a⁻¹*b) ∧ num (stab ρ) * bot (localTable A B a b) <
      t * top (localTable A B a b) := by
  constructor
  · intro fail
    have e : ¬setProd B A (a⁻¹*b) := fun u => fail (no_gain G L ρ hk ht h l ha hb u)
    exact ⟨e,Nat.lt_of_not_ge (fun f => fail ((expanded_test G L ρ hk ht h l ha hb e).mpr f))⟩
  · rintro ⟨e,big⟩ yes
    exact Nat.not_le.mpr big ((expanded_test G L ρ hk ht h l ha hb e).mp yes)

include G in
theorem exists_violation_iff {k : Nat} (hk : Size K k) (h : Sub A) (l : Sub B) :
    setProd A B ≠ setProd B A ↔ ∃ (m : Nat) (a b : K), A a ∧ B b ∧
      ¬Ingleton (lift (shift m) A) (lift (shift m) B)
        (tilted (shift m) a B) (tilted (shift m) b A) := by
  constructor
  · intro diff
    obtain ⟨a,b,ha,hb,_,big⟩ := arbitrarily_large G hk h l diff
    let d := bot (localTable A B a b)
    obtain ⟨_,_,_,_,_,_,fail⟩ := big d (Nat.lt_succ_self d)
    exact ⟨d,a,b,ha,hb,fail⟩
  · rintro ⟨m,a,b,ha,hb,fail⟩ eq
    apply fail
    apply no_gain G cyclic_law (shift m) hk cyclic_size h l ha hb
    rw [← eq]
    exact ⟨(⟨a⁻¹,h.inv_mem _ ha⟩,⟨b,hb⟩),rfl⟩

/- In fact in the overlap case the ratio is unchanged.  The index
   multiplying each of the two straight pairs also multiplies the
   corresponding triple. -/
open Classical in
noncomputable def allowance (t s : Nat) (p : Prop) : Nat := if p then t else s

theorem meet_absorb (X Y : α → Prop) : X ⊓ₛ Y ⊓ₛ Y = X ⊓ₛ Y := by
  funext z
  exact propext ⟨fun h => h.1,fun h => ⟨h,h.2⟩⟩

theorem meet_idem (X : α → Prop) : X ⊓ₛ X = X := by
  funext z
  exact propext ⟨fun h => h.1,fun h => ⟨h,h⟩⟩

include G L in
theorem pair_triple {k t : Nat} (hk : Size K k) (ht : Size T t)
    (A : K → Prop) (l : Sub B) (a : K) :
    let d := allowance t (num (stab ρ)) (B a)
    num (lift ρ B ⊓ₛ tilted ρ a B) = d * (num (B ⊓ₛ byElt a B) * num B^m) ∧
    num (lift ρ A ⊓ₛ lift ρ B ⊓ₛ tilted ρ a B) =
      d * (num (A ⊓ₛ B ⊓ₛ byElt a B) * num (A ⊓ₛ B)^m) := by
  dsimp only
  by_cases e : B a
  · have u : tilted ρ a B = lift ρ B :=
      conj_inner (wreath_law G L ρ) (lift_sub ρ l) (mark_mem ρ l e)
    rw [u,conj_inner G l e,meet_absorb,meet_absorb,meet_idem,meet_idem,
        lift_inter, num_eq (lift_count ρ ht (counted hk B)),
        num_eq (lift_count ρ ht (counted hk (A ⊓ₛ B)))]
    simp only [allowance,if_pos e,Nat.pow_succ,Nat.mul_comm (num B^m),
      Nat.mul_comm (num (A ⊓ₛ B)^m),and_self]
  · rw [triple_left G L ρ l e,straight_tilt G L ρ l e]
    have f (U V : K → Prop) :=
      num_eq (slice_count ρ (counted ht (stab ρ)) (counted hk U) (counted hk V))
    simp only [f,allowance,if_neg e,and_self]

include G in
theorem joint_size {k : Nat} (hk : Size K k) (h : Sub A) (l : Sub B)
    (a b : K) (e : setProd B A (a⁻¹*b)) :
    num (byElt a B ⊓ₛ byElt b A) = num (A ⊓ₛ B) := by
  obtain ⟨z,u,v⟩ := shared G h l e
  rw [u,v,exchange]
  exact num_eq (conj_count G z (counted hk (A ⊓ₛ B)))

include G L in
theorem tilted_pair {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (a b : K) :
    num (tilted ρ a B ⊓ₛ tilted ρ b A) =
      allowance t (num (stab ρ)) (setProd B A (a⁻¹*b)) *
        (num (byElt a B ⊓ₛ byElt b A) * num (A ⊓ₛ B)^m) := by
  by_cases e : setProd B A (a⁻¹*b)
  · have w := joint_size (wreath_law G L ρ) (wreath_size ρ hk ht) (lift_sub ρ h)
      (lift_sub ρ l) _ _ (lifted_overlap G L ρ h l e)
    unfold tilted
    rw [w, joint_size G hk h l a b e,lift_inter, num_eq (lift_count ρ ht (counted hk (A ⊓ₛ B)))]
    simp only [allowance,if_pos e,Nat.pow_succ,Nat.mul_comm (num (A ⊓ₛ B)^m)]
  · rw [clash G L ρ h e, num_eq (slice_count ρ (counted ht (stab ρ)) (counted hk _) (counted hk _))]
    simp only [allowance,if_neg e]

def expandAll (m t d₁ d₂ d₃ : Nat) (u : Orders) : Orders :=
  ⟨t*u.h1^(m+1),t*u.h2^(m+1),t*u.h12^(m+1),t*(u.h13*u.h12^m),d₁*(u.h14*u.h1^m),
   d₂*(u.h23*u.h2^m),t*(u.h24*u.h12^m),d₃*(u.h34*u.h12^m),d₂*(u.h123*u.h12^m),
   d₁*(u.h124*u.h12^m)⟩

include G L in
theorem all_cases {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) :
    let d := allowance t (num (stab ρ))
    wreathTable ρ A B a b =
      expandAll m t (d (A b)) (d (B a)) (d (setProd B A (a⁻¹*b))) (localTable A B a b) := by
  have h24 := paired (B:=A) G L ρ hk ht l hb
  rw [exchange B A] at h24
  have x := pair_triple G L ρ hk ht B h b
  have y := pair_triple G L ρ hk ht A l a
  dsimp only at x y ⊢
  rw [exchange (lift ρ B) (lift ρ A),exchange B A] at x
  unfold wreathTable localTable table expandAll
  rw [x.1,x.2,y.1,y.2,h24,paired G L ρ hk ht h ha,tilted_pair G L ρ hk ht h l,
      num_eq (lift_count ρ ht (counted hk A)),num_eq (lift_count ρ ht (counted hk B)),
      lift_inter, num_eq (lift_count ρ ht (counted hk (A ⊓ₛ B)))]

theorem cancel_overlap (m t x y : Nat) (u : Orders) :
    top (expandAll m t x y t u) * bot u = top u * bot (expandAll m t x y t u) := by
  simp only [top,bot,expandAll,Nat.pow_succ]
  ac_rfl

include G L in
theorem unchanged {k t : Nat} (hk : Size K k) (ht : Size T t)
    (h : Sub A) (l : Sub B) (ha : A a) (hb : B b) (e : setProd B A (a⁻¹*b)) :
    let u := localTable A B a b
    let v := wreathTable ρ A B a b
    top v * bot u = top u * bot v := by
  dsimp only
  rw [all_cases G L ρ hk ht h l ha hb]
  have d : allowance t (num (stab ρ)) (setProd B A (a⁻¹*b)) = t := by
    simp only [allowance,if_pos e]
  rw [d,cancel_overlap]

end Amplification

#print axioms Amplification.all_ten
#print axioms Amplification.amplification
#print axioms Amplification.expanded_test
#print axioms Amplification.cyclic_amplification
#print axioms Amplification.cyclic_test
#print axioms Amplification.arbitrarily_large
#print axioms Amplification.common_conjugator
#print axioms Amplification.overlap_safe
#print axioms Amplification.no_gain
#print axioms Amplification.violation_iff
#print axioms Amplification.exists_violation_iff
#print axioms Amplification.all_cases
#print axioms Amplification.unchanged
