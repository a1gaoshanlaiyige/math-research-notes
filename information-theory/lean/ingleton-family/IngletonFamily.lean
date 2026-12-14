/-
Cyclic wreath products violating the group Ingleton inequality.
Standalone Lean 4.26.0; Std only.

The base is UT_3(Z/qZ) for any integer q >= 2, not necessarily prime.
The number n of copies is arbitrary and positive. A violation occurs for
the displayed subgroups exactly when n > q^2. Taking n = q^3 gives a
group of order q^(3*q^3+3), in particular a p-group when q is prime.
-/
import Std

namespace IngletonFamily

set_option maxHeartbeats 1000000

/- Explicit cardinality witnesses. -/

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

def one : Iso Unit (Fin 1) :=
  ⟨fun _ => 0, fun _ => (), fun _ => rfl, fun y => by omega⟩

def split {n : Nat} : Iso (Fin (n+1) → α) (α × (Fin n → α)) where
  f := fun w => (w 0, fun i => w i.succ)
  g := fun p i => Fin.cases p.1 p.2 i
  gf := by
    intro w
    funext i
    cases i using Fin.cases <;> simp
  fg := by
    intro p
    apply Prod.ext
    · rfl
    · funext i; simp

def words (m : Nat) (hm : 0 < m) : (n : Nat) → Iso (Fin n → Fin m) (Fin (m ^ n))
  | 0 => ⟨fun _ => ⟨0, by simp⟩, fun _ i => Fin.elim0 i,
            fun _ => by funext i; exact Fin.elim0 i,
            fun x => by apply Fin.ext; have := x.isLt; simp at this; simp⟩
  | n+1 => by
    rw [Nat.pow_succ]
    exact split.trans (((Iso.id _).prod (words m hm n)).trans (pair hm))

def Count (P : α → Prop) (n : Nat) : Prop := Nonempty (Iso {a : α // P a} (Fin n))

theorem countWith {n : Nat} {P : α → Prop} (size : Iso β (Fin n))
    (f : β → α) (g : α → β) (valid : ∀ y, P (f y))
    (gf : ∀ y, g (f y) = y) (fg : ∀ x, P x → f (g x) = x) : Count P n := by
  let e : Iso {x : α // P x} β :=
    ⟨fun x => g x.val, fun y => ⟨f y, valid y⟩,
      fun x => Subtype.ext (fg x.val x.property), gf⟩
  exact ⟨e.trans size⟩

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

/- We write q = s+2 and n = m+1 so the positivity hypotheses
   are available uniformly throughout the construction. -/

variable {s m : Nat}

local notation "F" => Fin (s+2)
local notation "T" => Fin (m+1)
local notation "Word" => T → F

structure Matrix (q : Nat) where
  x : Fin (q+2)
  y : Fin (q+2)
  z : Fin (q+2)

local notation "K" => Matrix s

def km (a b : K) : K := ⟨a.x+b.x,a.y+b.y,a.z+b.z+a.x*b.y⟩
def ke : K := ⟨0,0,0⟩
def ki (a : K) : K := ⟨-a.x,-a.y,-a.z+a.x*a.y⟩

theorem kas (a b c : K) : km (km a b) c = km a (km b c) := by
  simp only [km, Matrix.mk.injEq]
  grind

theorem kg : GroupLaw (km (s:=s)) ke ki := by
  refine ⟨kas, ?_, ?_, ?_, ?_⟩
  all_goals
    rintro ⟨x,y,z⟩
    simp only [km, ke, ki, Matrix.mk.injEq]
    grind

theorem ta (i j k : T) : i + j + k = i + (j+k) := by grind
theorem ts (i j k : T) : i - j - k = i - (j+k) := by grind
theorem tz (i : T) : i - 0 = i := by grind
theorem t0 (i : T) : 0 + i = i := by grind
theorem t1 (i : T) : i + 0 = i := by grind
theorem t2 (i : T) : -i + i = 0 := by grind
theorem t3 (i : T) : i + -i = 0 := by grind

structure Wreath (q n : Nat) where
  k : Fin (n+1)
  w : Fin (n+1) → Matrix q

local notation "G" => Wreath s m

theorem gext {a b : G} (hk : a.k = b.k) (hw : ∀ i, a.w i = b.w i) : a = b := by
  cases a; cases b
  exact Wreath.mk.injEq _ _ _ _ |>.mpr ⟨hk,funext hw⟩

def gm (a b : G) : G := ⟨a.k + b.k, fun i => km (a.w i) (b.w (i-a.k))⟩
def ge : G := ⟨0, fun _ => ke⟩
def gi (a : G) : G := ⟨-a.k, fun i => ki (a.w (i - -a.k))⟩

theorem gg : GroupLaw (gm (s:=s) (m:=m)) ge gi := by
  constructor
  · intro a b c
    apply gext (ta _ _ _)
    intro i
    simp only [gm, kas, ts]
  · intro a
    apply gext (t0 _)
    intro i
    simp only [gm, ge, tz, (kg (s:=s)).unit_left]
  · intro a
    apply gext (t1 _)
    intro i
    simp only [gm, ge, (kg (s:=s)).unit_right]
  · intro a
    apply gext (t2 _)
    intro i
    exact (kg (s:=s)).inv_left _
  · intro a
    apply gext (t3 _)
    intro i
    simp only [gm, ge, gi, ts, t3, tz, (kg (s:=s)).inv_right]

def kequiv : Iso K (F × (F × F)) := ⟨fun a => (a.x,a.y,a.z),
    fun (x,y,z) => ⟨x,y,z⟩, fun _ => rfl, fun _ => rfl⟩

def gequiv : Iso G (T × (T → K)) := ⟨fun g => (g.k,g.w), fun (k,w) => ⟨k,w⟩,
    fun _ => rfl, fun _ => rfl⟩

def Iso.pi {ι : Type} (e : Iso α β) : Iso (ι → α) (ι → β) :=
  ⟨fun w i => e.f (w i), fun w i => e.g (w i),
    fun w => funext fun i => e.gf (w i), fun w => funext fun i => e.fg (w i)⟩

def kCount : Iso K (Fin ((s+2)^3)) := by
  rw [Nat.pow_succ, Nat.pow_two]
  exact kequiv.trans (((Iso.id F).prod (((Iso.id F).prod (Iso.id F)).trans
    (pair (by omega)))).trans (pair (by omega)))

def gCount : Iso G (Fin ((s+2)^(3*(m+1))*(m+1))) := by
  rw [Nat.pow_mul]
  exact gequiv.trans (((Iso.id T).prod (kCount.pi.trans
    (words ((s+2)^3) (Nat.pow_pos (by omega)) (m+1)))).trans (pair (by omega)))

/- Subgroup predicates. Marked coordinate 0 and its translate are kept
   separate, since their disagreement enforces the key intersection. -/

def mark (i : T) : F := if i = 0 then 1 else 0
local notation "d" => mark (s:=s) (m:=m)
def step (k i : T) : F := d i - d (i-k)
local notation "delta" => step (s:=s) (m:=m)

def A (g : G) : Prop := ∀ i, (g.w i).y = 0 ∧ (g.w i).z = 0
def B (g : G) : Prop := ∀ i, (g.w i).x = 0 ∧ (g.w i).z = 0
def C (g : G) : Prop := ∀ i, (g.w i).x = delta g.k i ∧ (g.w i).z = d i * (g.w i).y
def D (g : G) : Prop := ∀ i, (g.w i).y = delta g.k i ∧ (g.w i).z = -(d (i-g.k) * (g.w i).x)

abbrev Sub (P : G → Prop) := Closed gm ge gi P

theorem cA : Sub (s:=s) (m:=m) A := by
  constructor
  · intro i; exact ⟨rfl,rfl⟩
  · intro a b ha hb i
    simp only [gm, km, (ha i).1, (ha i).2, (hb _).1, (hb _).2]
    exact (show ∀ x : F, (0:F)+0=0 ∧ (0:F)+0+x*0=0 by grind) _
  · intro a ha i
    simp only [gi, ki, (ha _).1, (ha _).2]
    exact (show ∀ x : F, -(0:F)=0 ∧ -(0:F)+x*0=0 by grind) _

theorem cB : Sub (s:=s) (m:=m) B := by
  constructor
  · intro i; exact ⟨rfl,rfl⟩
  · intro a b ha hb i
    simp only [gm, km, (ha i).1, (ha i).2, (hb _).1, (hb _).2]
    exact (show ∀ x : F, (0:F)+0=0 ∧ (0:F)+0+0*x=0 by grind) _
  · intro a ha i
    simp only [gi, ki, (ha _).1, (ha _).2]
    exact (show ∀ x : F, -(0:F)=0 ∧ -(0:F)+0*x=0 by grind) _

theorem zeroDelta (i : T) : delta 0 i = 0 := by
  rw [step, tz]
  exact (show ∀ x : F, x-x=0 by grind) _

theorem cC : Sub (s:=s) (m:=m) C := by
  constructor
  · intro i
    simp only [ge, ke, zeroDelta]
    exact ⟨True.intro, (show ∀ x : F, 0 = x*0 by grind) _⟩
  · intro a b ha hb i
    simp only [gm, km, (ha i).1, (ha i).2, (hb (i-a.k)).1, (hb (i-a.k)).2,
       step, ← ts]
    exact ⟨(show ∀ x y z : F, (x-y)+(y-z)=x-z by grind) _ _ _,
       (show ∀ x y z w : F, x*z + y*w + (x-y)*w = x*(z+w) by grind) _ _ _ _⟩
  · intro a ha i
    simp only [gi,ki,(ha (i - -a.k)).1, (ha (i - -a.k)).2, step,ts,t2,tz]
    exact ⟨(show ∀ x y : F, -(x-y)=y-x by grind) _ _,
       (show ∀ x y z : F, -(x*z)+(x-y)*z=y*(-z) by grind) _ _ _⟩

theorem cD : Sub (s:=s) (m:=m) D := by
  constructor
  · intro i
    simp only [ge, ke, zeroDelta, tz]
    exact ⟨True.intro, (show ∀ x : F, 0 = -(x*0) by grind) _⟩
  · intro a b ha hb i
    simp only [gm, km, (ha i).1, (ha i).2, (hb (i-a.k)).1, (hb (i-a.k)).2,
       step, ← ts]
    exact ⟨(show ∀ x y z : F, (x-y)+(y-z)=x-z by grind) _ _ _,
      (show ∀ x y z w : F, -(y*x) + -(z*w) + x*(y-z) = -(z*(x+w)) by grind) _ _ _ _⟩
  · intro a ha i
    simp only [gi,ki,(ha (i - -a.k)).1, (ha (i - -a.k)).2, step,ts,t2,tz]
    exact ⟨(show ∀ x y : F, -(x-y)=y-x by grind) _ _,
       (show ∀ x y z : F, -(-(y*z))+z*(x-y)=-(x*(-z)) by grind) _ _ _⟩

/- Cardinality witnesses for the four individual subgroups. -/

def px (g : G) : Word := fun i => (g.w i).x
def py (g : G) : Word := fun i => (g.w i).y

def wa (k : T) (x : Word) : G := ⟨k, fun i => ⟨x i,0,0⟩⟩
def wb (k : T) (y : Word) : G := ⟨k, fun i => ⟨0,y i,0⟩⟩
def wc (k : T) (y : Word) : G := ⟨k, fun i => ⟨delta k i,y i,d i*y i⟩⟩
def wd (k : T) (x : Word) : G := ⟨k, fun i => ⟨x i,delta k i,-(d (i-k)*x i)⟩⟩

theorem kext {a b : K} (hx : a.x=b.x) (hy : a.y=b.y) (hz : a.z=b.z) : a=b := by
  cases a; cases b
  exact (Matrix.mk.injEq _ _ _ _ _ _).mpr ⟨hx,hy,hz⟩

theorem a_onto {g : G} (h : A g) : wa g.k (px g) = g :=
  gext rfl (fun i => kext rfl (h i).1.symm (h i).2.symm)

theorem b_onto {g : G} (h : B g) : wb g.k (py g) = g :=
  gext rfl (fun i => kext (h i).1.symm rfl (h i).2.symm)

def wCount : Iso (T × Word) (Fin ((s+2)^(m+1)*(m+1))) :=
  ((Iso.id T).prod (words (s+2) (by omega) (m+1))).trans (pair (by omega))

theorem nA : Count (α:=G) A ((s+2)^(m+1)*(m+1)) :=
  countWith wCount (fun (k,x) => wa k x) (fun g => (g.k,px g))
    (fun _ _ => ⟨rfl,rfl⟩) (fun _ => rfl) (fun _ h => a_onto h)

theorem nB : Count (α:=G) B ((s+2)^(m+1)*(m+1)) :=
  countWith wCount (fun (k,y) => wb k y) (fun g => (g.k,py g))
    (fun _ _ => ⟨rfl,rfl⟩) (fun _ => rfl) (fun _ h => b_onto h)

theorem nC : Count (α:=G) C ((s+2)^(m+1)*(m+1)) :=
  countWith wCount (fun (k,y) => wc k y) (fun g => (g.k,py g))
    (fun _ _ => ⟨rfl,rfl⟩) (fun _ => rfl)
    (fun _ h => gext rfl (fun i => kext (h i).1.symm rfl (h i).2.symm))

theorem nD : Count (α:=G) D ((s+2)^(m+1)*(m+1)) :=
  countWith wCount (fun (k,x) => wd k x) (fun g => (g.k,px g))
    (fun _ _ => ⟨rfl,rfl⟩) (fun _ => rfl)
    (fun _ h => gext rfl (fun i => kext rfl (h i).1.symm (h i).2.symm))

/- The three intersections bijective with the shift group. -/

def inter (P Q : α → Prop) (a : α) : Prop := P a ∧ Q a
infixl:70 " ⊓ₛ " => inter

theorem f0 : ∀ x : F, x*0=0 := by grind
theorem f1 : ∀ x : F, 1*x=x := by grind
theorem fn : ∀ x : F, -x=0 → x=0 := by grind
theorem f2 : ∀ x : F, 0*x=0 := by grind
theorem f3 : ∀ x : F, -(x*0)=0 := by grind

theorem nAB : Count (α:=G) (A ⊓ₛ B) (m+1) :=
  countWith (Iso.id T) (fun k => ⟨k,fun _ => ke⟩) Wreath.k
    (fun _ => ⟨fun _ => ⟨rfl,rfl⟩,fun _ => ⟨rfl,rfl⟩⟩) (fun _ => rfl)
    (fun _ h => gext rfl (fun i => kext (h.2 i).1.symm (h.1 i).1.symm (h.1 i).2.symm))

theorem nAC : Count (α:=G) (A ⊓ₛ C) (m+1) := by
  apply countWith (Iso.id T) (fun k => wa k (delta k)) Wreath.k
  · intro k
    exact ⟨fun _ => ⟨rfl,rfl⟩, fun i => ⟨rfl,(f0 (d i)).symm⟩⟩
  · exact fun _ => rfl
  · intro g h
    exact gext rfl (fun i => kext (h.2 i).1.symm (h.1 i).1.symm (h.1 i).2.symm)

theorem nBD : Count (α:=G) (B ⊓ₛ D) (m+1) := by
  apply countWith (Iso.id T) (fun k => wb k (delta k)) Wreath.k
  · intro k
    exact ⟨fun _ => ⟨rfl,rfl⟩, fun i => ⟨rfl,(f3 (d (i-k))).symm⟩⟩
  · exact fun _ => rfl
  · intro g h
    exact gext rfl (fun i => kext (h.1 i).1.symm (h.2 i).1.symm (h.1 i).2.symm)

/- A nonzero shift is detected by the marked coordinate. -/

theorem markNZ (k : T) (h : k ≠ 0) : d (0-k) = 0 := by
  rw [mark, if_neg (by grind)]
theorem mark0 : d 0 = 1 := by simp [mark]
theorem deltaNZ (k : T) (h : k ≠ 0) : delta k 0 = 1 := by
  rw [step,mark0,markNZ k h]; grind
theorem oneNZ : (1:F) ≠ 0 := by
  intro h
  have e := congrArg Fin.val h
  rw [Fin.val_one, Fin.val_zero] at e
  contradiction

theorem dk {k : T} (h : delta k 0 = 0) : k=0 := by
  by_cases hh : k = 0
  · exact hh
  · exact False.elim ((oneNZ (s:=s)) ((deltaNZ k hh).symm.trans h))

theorem kaD {g : G} (a : A g) (b : D g) : g.k = 0 :=
  dk (((b 0).1).symm.trans (a 0).1)

theorem kbC {g : G} (a : B g) (b : C g) : g.k = 0 :=
  dk (((b 0).1).symm.trans (a 0).1)

theorem kcD {g : G} (c : C g) (b : D g) : g.k = 0 := by
  by_cases h : g.k = 0
  · exact h
  · have h1 := (c 0).2
    have h2 := (b 0).2
    rw [(b 0).1, deltaNZ g.k h] at h1
    rw [markNZ g.k h, f2] at h2
    rw [mark0, f1] at h1
    have hh := h1.symm.trans h2
    exact False.elim (oneNZ (s:=s) (by grind))

/- The three trivial intersections. -/

theorem just_e {P : G → Prop} (he : P ge) (only : ∀ g, P g → ge = g) :
    Count P 1 := countWith one (fun _ => ge) (fun _ => ()) (fun _ => he)
      (fun _ => rfl) only

theorem eq_e {g : G} (a : A g) (b : B g) (k : g.k=0) : ge=g :=
  gext k.symm (fun i => kext (b i).1.symm (a i).1.symm (a i).2.symm)

theorem nABC : Count (α:=G) (A ⊓ₛ B ⊓ₛ C) 1 :=
  just_e ⟨⟨cA.unit_mem,cB.unit_mem⟩,cC.unit_mem⟩
    (fun _ h => eq_e h.1.1 h.1.2 (kbC h.1.2 h.2))

theorem nABD : Count (α:=G) (A ⊓ₛ B ⊓ₛ D) 1 :=
  just_e ⟨⟨cA.unit_mem,cB.unit_mem⟩,cD.unit_mem⟩
    (fun _ h => eq_e h.1.1 h.1.2 (kaD h.1.1 h.2))

theorem nCD : Count (α:=G) (C ⊓ₛ D) 1 := by
  apply just_e ⟨cC.unit_mem,cD.unit_mem⟩
  intro g h
  have hk := kcD h.1 h.2
  apply gext hk.symm
  intro i
  apply kext
  · exact (((h.1 i).1.trans (by rw [hk,zeroDelta])) : (g.w i).x = 0).symm
  · exact (((h.2 i).1.trans (by rw [hk,zeroDelta])) : (g.w i).y = 0).symm
  · show 0 = (g.w i).z
    rw [(h.1 i).2,(h.2 i).1,hk,zeroDelta,f0]

/- The two intersections with precisely m freely chosen coordinates. -/

local notation "Short" => Fin m → F

def pad (x : Short) (i : T) : F := Fin.cases 0 x i
def drop (x : Word) (i : Fin m) : F := x i.succ

theorem pad0 (x : Short) : pad x 0 = 0 := rfl
theorem drop_pad (x : Short) : drop (pad x) = x := by
  funext i; simp only [drop,pad,Fin.cases_succ]

theorem pad_drop {x : Word} (h : x 0 = 0) : pad (drop x) = x := by
  funext i
  cases i using Fin.cases
  · exact h.symm
  · simp only [pad,drop,Fin.cases_succ]

theorem inactive (x : Short) (i : T) : d i * pad x i = 0 := by
  by_cases h : i = 0
  · rw [h, pad0, f0]
  · rw [mark,if_neg h,f2]

theorem nAD : Count (α:=G) (A ⊓ₛ D) ((s+2)^m) := by
  apply countWith (words (s+2) (by omega) m) (fun x => wa 0 (pad x)) (fun g => drop (px g))
  · intro x
    refine ⟨fun _ => ⟨rfl,rfl⟩, ?_⟩
    intro i
    change 0 = delta 0 i ∧ 0 = -(d (i-0)*pad x i)
    rw [zeroDelta,tz,inactive]
    grind
  · exact drop_pad
  · intro g h
    have hk := kaD h.1 h.2
    have hzero : px g 0 = 0 := by
      have eq := (h.2 0).2
      rw [(h.1 0).2,hk,tz,show d 0 = 1 by rfl,f1] at eq
      exact fn _ eq.symm
    rw [pad_drop hzero, ← hk]
    exact a_onto h.1

theorem nBC : Count (α:=G) (B ⊓ₛ C) ((s+2)^m) := by
  apply countWith (words (s+2) (by omega) m) (fun y => wb 0 (pad y)) (fun g => drop (py g))
  · intro y
    exact ⟨fun _ => ⟨rfl,rfl⟩,fun i => ⟨(zeroDelta i).symm,(inactive y i).symm⟩⟩
  · exact drop_pad
  · intro g h
    have hk := kbC h.1 h.2
    have hzero : py g 0 = 0 := by
      have eq := (h.2 0).2
      rw [(h.1 0).2,show d 0 = 1 by rfl,f1] at eq
      exact eq.symm
    rw [pad_drop hzero, ← hk]
    exact b_onto h.1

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

theorem Iso.sizeEq {m n : Nat} (a : Iso α (Fin m)) (b : Iso α (Fin n)) : m = n :=
  let e := a.symm.trans b
  Nat.le_antisymm (pigeon e.f (Function.LeftInverse.injective e.gf))
    (pigeon e.g (Function.LeftInverse.injective e.fg))

theorem count_unique {P : α → Prop} {m n : Nat} (a : Count P m) (b : Count P n) : m = n := by
  obtain ⟨u⟩ := a
  obtain ⟨v⟩ := b
  exact u.sizeEq v

def Ingleton (P Q R S : α → Prop) : Prop :=
  ∀ n1 n2 n12 n13 n14 n23 n24 n34 n123 n124 : Nat,
    Count P n1 → Count Q n2 → Count (P ⊓ₛ Q) n12 → Count (P ⊓ₛ R) n13 →
    Count (P ⊓ₛ S) n14 → Count (Q ⊓ₛ R) n23 → Count (Q ⊓ₛ S) n24 →
    Count (R ⊓ₛ S) n34 → Count (P ⊓ₛ Q ⊓ₛ R) n123 → Count (P ⊓ₛ Q ⊓ₛ S) n124 →
    n12*n13*n14*n23*n24 ≤ n1*n2*n34*n123*n124

/- Arithmetic of the two sides, including the exact threshold. -/

theorem arith (q m : Nat) (hq : 0 < q) :
    (m+1)*(m+1)*q^m*q^m*(m+1) ≤
        (q^(m+1)*(m+1))*(q^(m+1)*(m+1))*1*1*1 ↔ m+1 ≤ q^2 := by
  let u := (m+1)*(m+1)*q^m*q^m
  have pos : 0 < u :=
    Nat.mul_pos (Nat.mul_pos (Nat.mul_pos (Nat.succ_pos _) (Nat.succ_pos _))
      (Nat.pow_pos hq)) (Nat.pow_pos hq)
  have eq : (q^(m+1)*(m+1))*(q^(m+1)*(m+1))*1*1*1 = u*q^2 := by
    simp only [Nat.mul_one, Nat.pow_succ q m, Nat.pow_two, u]
    ac_rfl
  rw [eq]
  exact ⟨fun h => Nat.le_of_mul_le_mul_left h pos, Nat.mul_le_mul_left u⟩

theorem threshold : Ingleton (α:=G) A B C D ↔ m+1 ≤ (s+2)^2 := by
  rw [← arith (s+2) m (by omega)]
  constructor
  · intro h
    exact h _ _ _ _ _ _ _ _ _ _ nA nB nAB nAC nAD nBC nBD nCD nABC nABD
  · intro h n1 n2 n12 n13 n14 n23 n24 n34 n123 n124
      h1 h2 h12 h13 h14 h23 h24 h34 h123 h124
    rw [count_unique h1 nA, count_unique h2 nB, count_unique h12 nAB,
        count_unique h13 nAC, count_unique h14 nAD, count_unique h23 nBC,
        count_unique h24 nBD, count_unique h34 nCD, count_unique h123 nABC,
        count_unique h124 nABD]
    exact h

def Diagram (q n : Nat) : Prop :=
  ∃ (β : Type) (mul : β → β → β) (unit : β) (inv : β → β),
    GroupLaw mul unit inv ∧ Nonempty (Iso β (Fin (q^(3*n)*n))) ∧
    ∃ P Q R S : β → Prop, Closed mul unit inv P ∧ Closed mul unit inv Q ∧
    Closed mul unit inv R ∧ Closed mul unit inv S ∧
    Count P (q^n*n) ∧ Count Q (q^n*n) ∧ Count R (q^n*n) ∧ Count S (q^n*n) ∧
    Count (P ⊓ₛ Q) n ∧ Count (P ⊓ₛ R) n ∧ Count (P ⊓ₛ S) (q^(n-1)) ∧
    Count (Q ⊓ₛ R) (q^(n-1)) ∧ Count (Q ⊓ₛ S) n ∧ Count (R ⊓ₛ S) 1 ∧
    Count (P ⊓ₛ Q ⊓ₛ R) 1 ∧ Count (P ⊓ₛ Q ⊓ₛ S) 1 ∧
    (Ingleton P Q R S ↔ n ≤ q^2)

theorem full_family (q n : Nat) (hq : 1 < q) (hn : 0 < n) : Diagram q n := by
  obtain ⟨s,rfl⟩ : ∃ s, q = s+2 := ⟨q-2,by omega⟩
  obtain ⟨m,rfl⟩ : ∃ m, n = m+1 := ⟨n-1,by omega⟩
  exact ⟨Wreath s m, gm, ge, gi, gg, ⟨gCount⟩, A, B, C, D, cA, cB, cC, cD,
    nA, nB, nC, nD, nAB, nAC, nAD, nBC, nBD, nCD, nABC, nABD, threshold⟩

def Offender (order : Nat) : Prop :=
  ∃ (β : Type) (mul : β → β → β) (unit : β) (inv : β → β),
    GroupLaw mul unit inv ∧ Nonempty (Iso β (Fin order)) ∧
    ∃ P Q R S : β → Prop, Closed mul unit inv P ∧ Closed mul unit inv Q ∧
    Closed mul unit inv R ∧ Closed mul unit inv S ∧ ¬ Ingleton P Q R S

theorem power_family (p r : Nat) (hp : 1 < p) (hr : 2 < r) :
    Offender (p^(3*p^r+r)) := by
  obtain ⟨β,mul,unit,inv,law,size,P,Q,R,S,a,b,c,e,
    _,_,_,_,_,_,_,_,_,_,_,_,iff⟩ :=
    full_family p (p^r) hp (Nat.pow_pos (by omega))
  rw [Nat.pow_add]
  refine ⟨β,mul,unit,inv,law,size,P,Q,R,S,a,b,c,e,?_⟩
  exact fun h => Nat.not_le_of_gt (Nat.pow_lt_pow_right hp hr) (iff.mp h)

theorem power_order_offenders (p : Nat) (hp : 1 < p) : Offender (p^(3*p^3+3)) :=
  power_family p 3 hp (by decide)

#print axioms full_family
#print axioms power_family
#print axioms power_order_offenders
#print axioms count_unique

end IngletonFamily
