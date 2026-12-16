/-
  Arithmetic certificate for "One valuation and a product table".
  Independent reconstruction from Sections 1–3, Lean 4.26.0 + Std.
  Check with: lean --trust=0 -DwarningAsError=true ArithmeticCertificate.lean
-/
import Std

namespace OneValuation

/-! Arithmetic of the one-valuation test. -/

/-- Positive-input valuation, stated via the greatest exponent. -/
def Val (B Z P : Nat) : Prop :=
  0 < Z ∧ ∃ h : Nat, P = B^h ∧ P ∣ Z ∧ ∀ k : Nat, B^k ∣ Z → k ≤ h

theorem val_of_quotient {B W h : Nat} (hb : 2 ≤ B) (hw : 0 < W)
    (hnd : ¬ B ∣ W) : Val B (W * B^h) (B^h) := by
  have hp : 0 < B^h := Nat.pow_pos (by omega)
  refine ⟨Nat.mul_pos hw hp, h, rfl, Nat.dvd_mul_left _ _, ?_⟩
  intro k hk
  by_cases hlt : k ≤ h
  · exact hlt
  have hd := Nat.dvd_trans (Nat.pow_dvd_pow B (show h+1 ≤ k by omega)) hk
  rw [Nat.pow_succ, Nat.mul_comm (B^h) B] at hd
  exact False.elim (hnd ((Nat.mul_dvd_mul_iff_right hp).mp hd))

/-- Equation (5). The arithmetic here is interpreted by actual syntax below. -/
def Witness (B L X W H P Z t u : Nat) : Prop :=
  P = 1 + L*X + L^2*t ∧ Z = W + L*H + L^2*u ∧ Z < L*P ∧ Val B Z P

theorem binomial (L j : Nat) : ∃ t : Nat, (1+L)^j = 1 + L*j + L^2*t := by
  induction j with
  | zero => exact ⟨0, by simp⟩
  | succ j ih =>
    obtain ⟨t, ht⟩ := ih
    refine ⟨t+j+t*L, ?_⟩
    rw [Nat.pow_succ, ht]
    grind

private theorem low_digits {a b L v w : Nat} (ha : a < L) (hb : b < L)
    (he : a + L*v = b + L*w) : a = b := by
  have h := congrArg (fun n : Nat => n % L) he
  simpa only [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] using h

private theorem linearize (L X W t : Nat) :
    W * (1 + L*X + L^2*t) = W + L*(X*W + L*(t*W)) := by grind

private theorem regroup (L X W t : Nat) :
    W + L*X + L^2*t = W + L*(X + L*t) := by grind

/-- Recover the quotient and then the packed product, using one valuation. -/
theorem read_witness {B L X W H P Z t u : Nat}
    (hw : W < L) (hh : H < L) (hxw : X*W < L)
    (e : Witness B L X W H P Z t u) : Z = W*P ∧ H = X*W := by
  obtain ⟨hp, hz, hlt, _, _, _, ⟨q, hq⟩, _⟩ := e
  rw [Nat.mul_comm P q] at hq
  have hql : q < L := Nat.lt_of_mul_lt_mul_right (hq ▸ hlt)
  have hqw : W + L*(H + L*u) = q + L*(X*q + L*(t*q)) := by
    rw [← regroup, ← hz, hq, hp, linearize]
  have he := low_digits hw hql hqw
  subst q
  have hl : 0 < L := by omega
  exact ⟨hq, low_digits hh hxw (Nat.eq_of_mul_eq_mul_left hl (Nat.add_left_cancel hqw))⟩

/-- A power congruent to 1 modulo L has exponent divisible by n, if B^n = 1+L. -/
private theorem period {B L n h r : Nat} (hb : 2 ≤ B) (hn : 0 < n)
    (hk : B^n = 1+L) (hp : B^h = 1 + L*r) : ∃ j : Nat, h = n*j := by
  let i := h % n
  let j := h / n
  have hij : i + n*j = h := Nat.mod_add_div h n
  have hi : i < n := Nat.mod_lt h hn
  have hsmall := Nat.pow_lt_pow_right hb hi
  rw [hk] at hsmall
  have hpos : 0 < B^i := Nat.pow_pos (by omega)
  obtain ⟨t, ht⟩ := binomial L j
  have hprod : B^i + L*(j*B^i + L*(t*B^i)) = 1 + L*r := by
    rw [← linearize, ← ht, ← hk, ← Nat.pow_mul, ← Nat.pow_add, hij, hp]
  have he : (B^i - 1) + L*(j*B^i + L*(t*B^i)) = 0 + L*r := by omega
  have hone := low_digits (show B^i - 1 < L by omega) (show 0 < L by omega) he
  have hi0 : i = 0 := by
    by_cases hnz : i = 0
    · exact hnz
    have := Nat.le_self_pow hnz B
    omega
  exact ⟨j, by omega⟩

/-- Equation (8), independently of the matrix representation. -/
theorem exponent_iff {B L n X h : Nat} (hb : 2 ≤ B) (hn : 0 < n)
    (hk : B^n = 1+L) (hx : X < L) :
    (∃ t : Nat, B^h = 1 + L*X + L^2*t) ↔ ∃ v : Nat, h = n*(X+L*v) := by
  constructor
  · rintro ⟨t, ht⟩
    rw [regroup] at ht
    obtain ⟨j, hj⟩ := period hb hn hk ht
    obtain ⟨w, hw⟩ := binomial L j
    rw [hj, Nat.pow_mul, hk, hw, regroup] at ht
    have he := Nat.eq_of_mul_eq_mul_left (show 0 < L by omega) (Nat.add_left_cancel ht)
    have hm := congrArg (fun z : Nat => z % L) he
    change (j + L*w) % L = (X + L*t) % L at hm
    rw [Nat.add_mul_mod_self_left, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hx] at hm
    have hj' := Nat.mod_add_div j L
    rw [hm] at hj'
    exact ⟨j / L, by rw [hj', hj]⟩
  · rintro ⟨v, rfl⟩
    obtain ⟨w, hw⟩ := binomial L (X+L*v)
    refine ⟨v+w, ?_⟩
    rw [Nat.pow_mul, hk, hw]
    grind

theorem witness_spectrum {B L n X W H h : Nat}
    (hb : 2 ≤ B) (hn : 0 < n) (hk : B^n = 1+L)
    (hx : X < L) (hw : W < L) (hh : H < L) (hxw : X*W < L)
    (hwp : 0 < W) (hnd : ¬ B ∣ W) :
    (∃ Z t u : Nat, Witness B L X W H (B^h) Z t u) ↔
    H = X*W ∧ ∃ v : Nat, h = n*(X+L*v) := by
  constructor
  · rintro ⟨Z, t, u, e⟩
    exact ⟨(read_witness hw hh hxw e).2, (exponent_iff hb hn hk hx).mp ⟨t, e.1⟩⟩
  · rintro ⟨he, hv⟩
    obtain ⟨t, ht⟩ := (exponent_iff hb hn hk hx).mpr hv
    refine ⟨W*B^h, t, t*W, ht, ?_, Nat.mul_lt_mul_of_pos_right hw
      (Nat.pow_pos (by omega)), val_of_quotient hb hwp hnd⟩
    rw [ht, linearize, he, regroup]

/-! Radix packing. Only indices below the indicated size are read. -/

abbrev VectorN := Nat → Nat
abbrev MatrixN := Nat → Nat → Nat

def Small (n A : Nat) (f : VectorN) : Prop := ∀ i, i < n → f i < A

def SmallMatrix (s Q : Nat) (r : MatrixN) : Prop :=
  ∀ j, j < s → Small s Q (fun i => r i j)

def Correct (s : Nat) (x y : VectorN) (r : MatrixN) : Prop :=
  ∀ i, i < s → ∀ j, j < s → r i j = x i * y j

def pack (q : Nat) (f : VectorN) : Nat → Nat
  | 0 => 0
  | n+1 => pack q f n + q^n * f n

def packMatrix (s Q : Nat) (r : MatrixN) : Nat :=
  pack (Q^s) (fun j => pack Q (fun i => r i j) s) s

private theorem pack_lt {q n : Nat} {f : VectorN} (hf : Small n q f) :
    pack q f n < q^n := by
  induction n with
  | zero => simp [pack]
  | succ n ih =>
    have hl := ih (fun i hi => hf i (by omega))
    have hh := Nat.mul_le_mul_left (q^n) (show f n + 1 ≤ q from hf n (by omega))
    rw [Nat.mul_add, Nat.mul_one] at hh
    rw [pack, Nat.pow_succ]
    omega

private theorem pack_inj {q n : Nat} {f g : VectorN} (hf : Small n q f) (hg : Small n q g)
    (he : pack q f n = pack q g n) : ∀ i, i < n → f i = g i := by
  induction n with
  | zero => intro i hi; omega
  | succ n ih =>
    have hf' : Small n q f := fun i hi => hf i (by omega)
    have hg' : Small n q g := fun i hi => hg i (by omega)
    rw [pack, pack] at he
    have hl := low_digits (pack_lt hf') (pack_lt hg') he
    rw [hl] at he
    intro i hi
    by_cases hin : i = n
    · subst i
      exact Nat.eq_of_mul_eq_mul_left (Nat.zero_lt_of_lt (pack_lt hf'))
        (Nat.add_left_cancel he)
    · exact ih hf' hg' hl i (by omega)

private theorem pack_congr {q n : Nat} {f g : VectorN} (h : ∀ i, i < n → f i = g i) :
    pack q f n = pack q g n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [pack, pack, ih (fun i hi => h i (by omega)), h n (by omega)]

private theorem pack_scale (q n c : Nat) (f : VectorN) :
    pack q (fun i => f i * c) n = pack q f n * c := by
  induction n with
  | zero => simp [pack]
  | succ n ih => rw [pack, pack, ih, Nat.add_mul, Nat.mul_assoc]

private theorem packed_product (s Q : Nat) (x y : VectorN) :
    packMatrix s Q (fun i j => x i * y j) = pack Q x s * pack (Q^s) y s := by
  unfold packMatrix
  simp only [pack_scale]
  rw [Nat.mul_comm, ← pack_scale]
  exact pack_congr (fun _ _ => Nat.mul_comm _ _)

private theorem small_products {s A : Nat} {x y : VectorN} (ha : 2 ≤ A)
    (hx : Small s A x) (hy : Small s A y) :
    SmallMatrix s (A^2) (fun i j => x i * y j) := by
  intro j hj i hi
  rw [Nat.pow_two]
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_right _ (Nat.le_of_lt (hx i hi)))
    (Nat.mul_lt_mul_of_pos_left (hy j hj) (by omega))

private theorem pack_matrix_lt {s Q : Nat} {r : MatrixN} (hr : SmallMatrix s Q r) :
    packMatrix s Q r < (Q^s)^s :=
  pack_lt (fun j hj => pack_lt (hr j hj))

private theorem table_iff {s A : Nat} {x y : VectorN} {r : MatrixN}
    (ha : 2 ≤ A) (hx : Small s A x) (hy : Small s A y) :
    (SmallMatrix s (A^2) r ∧
      packMatrix s (A^2) r = pack (A^2) x s * pack ((A^2)^s) y s) ↔
    Correct s x y r := by
  rw [← packed_product]
  have hp := small_products ha hx hy
  constructor
  · rintro ⟨hr, he⟩ i hi j hj
    have h1 := pack_inj (fun j' hj' => pack_lt (hr j' hj'))
      (fun j' hj' => pack_lt (hp j' hj')) he j hj
    exact pack_inj (hr j hj) (hp j hj) h1 i hi
  · intro hc
    refine ⟨?_, pack_congr (fun j hj => pack_congr (fun i hi => hc i hi j hj))⟩
    intro j hj i hi
    change r i j < A ^ 2
    rw [hc i hi j hj]
    exact hp j hj i hi

def width (s a : Nat) := a * (2*s^2+2)

def modulus (B s a : Nat) := B^width s a - 1

private theorem width_pos {a : Nat} (ha : 1 ≤ a) (s : Nat) : 0 < width s a :=
  Nat.mul_pos ha (by omega)

private theorem pow_modulus {B : Nat} (hb : 2 ≤ B) (s a : Nat) :
    B^width s a = 1 + modulus B s a := by
  have : 0 < B^width s a := Nat.pow_pos (by omega)
  unfold modulus
  omega

private theorem headroom {A U X R L : Nat} (ha : 2 ≤ A)
    (hl : A^2*U = 1+L) (hx : X ≤ U) (hr : R < U) : X + A*R < L := by
  have h1 := Nat.mul_le_mul_left A (show R+1 ≤ U from hr)
  rw [Nat.mul_add, Nat.mul_one] at h1
  have h2 := Nat.mul_le_mul_right (A*U) ha
  rw [← Nat.mul_assoc A A, ← Nat.pow_two, hl] at h2
  have h3 := Nat.le_mul_of_pos_left U (show 0 < A by omega)
  omega

private theorem size_eq (B s a : Nat) (hb : 2 ≤ B) :
    (B^a)^2 * (((B^a)^2)^s)^s = 1 + modulus B s a := by
  rw [← pow_modulus hb, width, Nat.pow_mul, Nat.pow_add, Nat.pow_mul, Nat.pow_two s,
    Nat.pow_mul, Nat.mul_comm]

private theorem radix_unit {B a : Nat} (hb : 2 ≤ B) (ha : 1 ≤ a) (Y : Nat) :
    ¬ B ∣ 1 + B^a * Y := by
  have h : B ∣ B^a := by simpa using Nat.pow_dvd_pow B ha
  intro he
  have h1 := (Nat.dvd_add_iff_left (Nat.dvd_trans h (Nat.dvd_mul_right _ Y))).mpr he
  have := Nat.eq_one_of_dvd_one h1
  omega

/-- A semantic form of the generated arithmetic test, before syntax is introduced. -/
def Check (B s a : Nat) (x y : VectorN) (r : MatrixN) (P Z t u : Nat) : Prop :=
  let A := B^a
  let Q := A^2
  let X := pack Q x s
  let Y := pack (Q^s) y s
  let R := packMatrix s Q r
  Small s A x ∧ Small s A y ∧ SmallMatrix s Q r ∧
  Witness B (modulus B s a) X (1+A*Y) (X+A*R) P Z t u

private theorem check_spectrum {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) (h : Nat) :
    (∃ Z t u : Nat, Check B s a x y r (B^h) Z t u) ↔
    Small s (B^a) x ∧ Small s (B^a) y ∧ Correct s x y r ∧
    ∃ v : Nat, h = width s a * (pack ((B^a)^2) x s + modulus B s a * v) := by
  let A := B^a
  let Q := A^2
  let U := (Q^s)^s
  let L := modulus B s a
  let X := pack Q x s
  let Y := pack (Q^s) y s
  let R := packMatrix s Q r
  have hA : 2 ≤ A := Nat.le_trans hb (Nat.le_self_pow (by omega) B)
  have hQ : A ≤ Q := Nat.le_self_pow (by decide) A
  have hQs : A ≤ Q^s := Nat.le_trans hQ (Nat.le_self_pow (by omega) Q)
  have hk : A^2*U = 1+L := size_eq B s a hb
  have core (hx : Small s A x) (hy : Small s A y) (hr : SmallMatrix s Q r) :
      (∃ Z t u : Nat, Witness B L X (1+A*Y) (X+A*R) (B^h) Z t u) ↔
      R = X*Y ∧ ∃ v : Nat, h = width s a * (X + L*v) := by
    have hX : X < U := Nat.lt_of_lt_of_le
      (pack_lt (q := Q) (f := x) (n := s) (fun i hi => Nat.lt_of_lt_of_le (hx i hi) hQ))
      (Nat.le_self_pow (by omega) (Q^s))
    have hY : Y < U := pack_lt (fun i hi => Nat.lt_of_lt_of_le (hy i hi) hQs)
    have hR : R < U := pack_matrix_lt hr
    have hXY : X * Y < U := by
      have := pack_matrix_lt (small_products hA hx hy)
      rw [packed_product] at this
      exact this
    have hW := headroom hA hk (show 1 ≤ U by omega) hY
    have hH := headroom hA hk (Nat.le_of_lt hX) hR
    have hxw : X*(1+A*Y) < L := by
      rw [show X*(1+A*Y) = X+A*(X*Y) by grind]
      exact headroom hA hk (Nat.le_of_lt hX) hXY
    rw [witness_spectrum hb (width_pos ha s) (pow_modulus hb s a)
      (show X < L by omega) hW hH hxw (by omega) (radix_unit hb ha Y)]
    rw [show X*(1+A*Y) = X+A*(X*Y) by grind]
    exact and_congr_left' (show X + A*R = X + A*(X*Y) ↔ R = X*Y from
      ⟨fun e => Nat.eq_of_mul_eq_mul_left (by omega) (Nat.add_left_cancel e),
       fun e => by rw [e]⟩)
  constructor
  · rintro ⟨Z, t, u, hx, hy, hr, e⟩
    obtain ⟨he, hv⟩ := (core hx hy hr).mp ⟨Z, t, u, e⟩
    exact ⟨hx, hy, (table_iff hA hx hy).mp ⟨hr, he⟩, hv⟩
  · rintro ⟨hx, hy, hc, hv⟩
    obtain ⟨hr, he⟩ := (table_iff hA hx hy).mpr hc
    obtain ⟨Z, t, u, e⟩ := (core hx hy hr).mpr ⟨he, hv⟩
    exact ⟨Z, t, u, hx, hy, hr, e⟩

/-! Syntax. Parameters s and a choose a finite tree, independently of B.
The free coordinates are x, y and r. Only indices < s occur.
The four final slots are bound by the acceptance interface. -/

inductive Slot where
  | x (i : Nat)
  | y (j : Nat)
  | r (i j : Nat)
  | P | Z | t | u

def assign (x y : VectorN) (r : MatrixN) (P Z t u : Nat) : Slot → Nat
  | .x i => x i
  | .y j => y j
  | .r i j => r i j
  | .P => P
  | .Z => Z
  | .t => t
  | .u => u

inductive Term where
  | var (name : Slot)
  | zero | one
  | plus (left right : Term)
  | radix (arg : Term)

def Term.eval (B : Nat) (ρ : Slot → Nat) : Term → Nat
  | .var v => ρ v
  | .zero => 0
  | .one => 1
  | .plus l r => l.eval B ρ + r.eval B ρ
  | .radix v => B * v.eval B ρ

inductive Formula where
  | eq (l r : Term)
  | lt (l r : Term)
  | val (z p : Term)
  | both (f g : Formula)

def Formula.holds (B : Nat) (ρ : Slot → Nat) : Formula → Prop
  | .eq l r => l.eval B ρ = r.eval B ρ
  | .lt l r => l.eval B ρ < r.eval B ρ
  | .val z p => Val B (z.eval B ρ) (p.eval B ρ)
  | .both f g => f.holds B ρ ∧ g.holds B ρ

def Formula.countV : Formula → Nat
  | .eq _ _ | .lt _ _ => 0
  | .val _ _ => 1
  | .both f g => f.countV + g.countV

def shift : Nat → Term → Term
  | 0, v => v
  | n+1, v => .radix (shift n v)

def digits (k : Nat) (f : Nat → Term) : Nat → Term
  | 0 => .zero
  | n+1 => .plus (digits k f n) (shift (k*n) (f n))

def block (f : Nat → Formula) : Nat → Formula
  | 0 => .eq .zero .zero
  | n+1 => .both (block f n) (f n)

private theorem eval_shift (B : Nat) (ρ : Slot → Nat) (k : Nat) (v : Term) :
    (shift k v).eval B ρ = B^k * v.eval B ρ := by
  induction k with
  | zero => simp [shift]
  | succ k ih =>
    rw [shift, Term.eval, ih, Nat.pow_succ, Nat.mul_comm (B^k) B, Nat.mul_assoc]

private theorem eval_digits (B : Nat) (ρ : Slot → Nat) (k : Nat) (f : Nat → Term) (n : Nat) :
    (digits k f n).eval B ρ = pack (B^k) (fun i => (f i).eval B ρ) n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [digits, Term.eval, ih, eval_shift, Nat.pow_mul, pack]

private theorem holds_block (B : Nat) (ρ : Slot → Nat) (f : Nat → Formula) (n : Nat) :
    (block f n).holds B ρ ↔ ∀ i, i < n → (f i).holds B ρ := by
  induction n with
  | zero => simp [block, Formula.holds]
  | succ n ih =>
    rw [block, Formula.holds, ih]
    constructor
    · rintro ⟨ha, hb⟩ i hi
      by_cases e : i = n
      · exact e ▸ hb
      · exact ha i (by omega)
    · intro h
      exact ⟨fun i hi => h i (by omega), h n (by omega)⟩

private theorem count_block (f : Nat → Formula) (n : Nat) (hf : ∀ i, (f i).countV = 0) :
    (block f n).countV = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => rw [block, Formula.countV, ih, hf]

/-- Compare v+x+2Kt with w+Kx+K²t+t, using K = B^k. -/
def remainderEq (k : Nat) (v w x t : Term) : Formula :=
  let kt := shift k t
  .eq (.plus (.plus v x) (.plus kt kt)) (.plus (.plus w (shift k x)) (.plus (shift k kt) t))

private theorem remainder_iff (B : Nat) (ρ : Slot → Nat) (k L : Nat) (hk : B^k = 1+L)
    (v w x t : Term) :
    (remainderEq k v w x t).holds B ρ ↔
    v.eval B ρ = w.eval B ρ + L*x.eval B ρ + L^2*t.eval B ρ := by
  simp only [remainderEq, Formula.holds, Term.eval, eval_shift, hk]
  generalize v.eval B ρ = V
  generalize w.eval B ρ = W
  generalize x.eval B ρ = X
  generalize t.eval B ρ = T
  rw [show W + (1+L)*X + ((1+L)*((1+L)*T)+T) =
      W + L*X + L^2*T + X + ((1+L)*T+(1+L)*T) by grind]
  exact ⟨fun e => Nat.add_right_cancel (Nat.add_right_cancel e), fun e => by rw [e]⟩

/-- The matrix formula. All shifts are built from unary radix nodes. -/
def matrix (s a : Nat) : Formula :=
  let k := width s a
  let q := a*2
  let bound := shift a .one
  let boundR := shift q .one
  let X := digits q (fun i => .var (.x i)) s
  let Y := digits (q*s) (fun j => .var (.y j)) s
  let R := digits (q*s) (fun j => digits q (fun i => .var (.r i j)) s) s
  let W := Term.plus .one (shift a Y)
  let H := Term.plus X (shift a R)
  let P := Term.var .P
  let Z := Term.var .Z
  .both (block (fun i => .lt (.var (.x i)) bound) s)
  (.both (block (fun j => .lt (.var (.y j)) bound) s)
  (.both (block (fun j => block (fun i => .lt (.var (.r i j)) boundR) s) s)
  (.both (remainderEq k P .one X (.var .t))
  (.both (remainderEq k Z W H (.var .u))
  (.both (.lt (.plus Z P) (shift k P)) (.val Z P))))))

theorem one_val (s a : Nat) : (matrix s a).countV = 1 := by
  simp only [matrix, Formula.countV, remainderEq]
  rw [count_block _ _ (fun _ => rfl), count_block _ _ (fun _ => rfl),
    count_block _ _ (fun _ => count_block _ _ (fun _ => rfl))]

private theorem strict_bound (Z P K L : Nat) (hk : K = 1+L) :
    Z + P < K*P ↔ Z < L*P := by
  rw [hk, Nat.add_mul, Nat.one_mul]
  omega

theorem matrix_check {B : Nat} (hb : 2 ≤ B) (s a : Nat)
    (x y : VectorN) (r : MatrixN) (P Z t u : Nat) :
    (matrix s a).holds B (assign x y r P Z t u) ↔ Check B s a x y r P Z t u := by
  have hk := pow_modulus hb s a
  unfold matrix
  dsimp only
  rw [Formula.holds, Formula.holds, Formula.holds, Formula.holds, Formula.holds,
    Formula.holds, remainder_iff _ _ _ _ hk, remainder_iff _ _ _ _ hk]
  simp only [holds_block, Formula.holds, Term.eval, eval_digits, eval_shift, assign,
    Nat.mul_one, Nat.pow_mul, Check, Small, SmallMatrix, packMatrix, Witness,
    strict_bound Z P _ _ hk]

/-- The four existential variables in (5). -/
def Accepts (B s a : Nat) (x y : VectorN) (r : MatrixN) : Prop :=
  ∃ P Z t u : Nat, (matrix s a).holds B (assign x y r P Z t u)

/-- Observe an exponent externally by fixing the value of P. -/
def Observed (B s a : Nat) (x y : VectorN) (r : MatrixN) (h : Nat) : Prop :=
  ∃ Z t u : Nat, (matrix s a).holds B (assign x y r (B^h) Z t u)

theorem accepts_iff_observed {B : Nat} (hb : 2 ≤ B) (s a : Nat)
    (x y : VectorN) (r : MatrixN) :
    Accepts B s a x y r ↔ ∃ h : Nat, Observed B s a x y r h := by
  constructor
  · rintro ⟨P, Z, t, u, he⟩
    obtain ⟨_, _, _, _, _, _, _, h, hp, _, _⟩ := (matrix_check hb s a x y r P Z t u).mp he
    exact ⟨h, Z, t, u, hp ▸ he⟩
  · rintro ⟨h, Z, t, u, he⟩
    exact ⟨B^h, Z, t, u, he⟩

/-- Equation (8), in both directions for the actual formula. -/
theorem matrix_spectrum {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) (h : Nat) :
    Observed B s a x y r h ↔
    Small s (B^a) x ∧ Small s (B^a) y ∧ Correct s x y r ∧
    ∃ v : Nat, h = width s a * (pack ((B^a)^2) x s + modulus B s a * v) := by
  rw [← check_spectrum hb hs ha]
  simp only [Observed, matrix_check hb]

/-- Theorem 1. The tested table is arbitrary, including out-of-range candidates. -/
theorem matrix_iff {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) :
    Accepts B s a x y r ↔
    (∀ i, i < s → x i < B^a) ∧ (∀ j, j < s → y j < B^a) ∧
    ∀ i, i < s → ∀ j, j < s → r i j = x i * y j := by
  rw [accepts_iff_observed hb]
  constructor
  · rintro ⟨h, he⟩
    obtain ⟨hx, hy, hr, _⟩ := (matrix_spectrum hb hs ha x y r h).mp he
    exact ⟨hx, hy, hr⟩
  · rintro ⟨hx, hy, hr⟩
    refine ⟨width s a * pack ((B^a)^2) x s, (matrix_spectrum hb hs ha x y r _).mpr ?_⟩
    exact ⟨hx, hy, hr, 0, by simp⟩

/-- The least observed exponent of every accepted instance. -/
theorem least_exponent {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) (he : Accepts B s a x y r) :
    let h₀ := width s a * pack ((B^a)^2) x s
    Observed B s a x y r h₀ ∧ ∀ h, Observed B s a x y r h → h₀ ≤ h := by
  obtain ⟨hx, hy, hr⟩ := (matrix_iff hb hs ha x y r).mp he
  constructor
  · exact (matrix_spectrum hb hs ha x y r _).mpr ⟨hx, hy, hr, 0, by simp⟩
  · intro h eh
    obtain ⟨_, _, _, v, hv⟩ := (matrix_spectrum hb hs ha x y r h).mp eh
    rw [hv]
    exact Nat.mul_le_mul_left _ (Nat.le_add_right _ _)

#print axioms one_val
#print axioms matrix_iff
#print axioms matrix_spectrum
#print axioms least_exponent

end OneValuation

namespace OneValuation.Flat

/-! Flatten composite terms and strict inequalities into the variable-only
atoms of Section 1. A finite sum of singleton sets indexes auxiliary variables,
so a PP formula has one existential block and a list of atoms. -/

inductive Atom (α : Type) where
  | zero (x : α)
  | one (x : α)
  | eq (x y : α)
  | add (x y z : α)
  | radix (x y : α)
  | val (z p : α)

variable {α β : Type}

def Atom.holds (B : Nat) (ρ : α → Nat) : Atom α → Prop
  | .zero x => ρ x = 0
  | .one x => ρ x = 1
  | .eq x y => ρ x = ρ y
  | .add x y z => ρ x + ρ y = ρ z
  | .radix x y => B * ρ x = ρ y
  | .val z p => Val B (ρ z) (ρ p)

def Atom.isV : Atom α → Bool
  | .val _ _ => true
  | _ => false

def Atom.rename (f : α → β) : Atom α → Atom β
  | .zero x => .zero (f x)
  | .one x => .one (f x)
  | .eq x y => .eq (f x) (f y)
  | .add x y z => .add (f x) (f y) (f z)
  | .radix x y => .radix (f x) (f y)
  | .val z p => .val (f z) (f p)

inductive Shape where
  | empty
  | single
  | join (left right : Shape)

def Shape.Vars : Shape → Type
  | .empty => Empty
  | .single => Unit
  | .join l r => l.Vars ⊕ r.Vars

structure PP (α : Type) where
  aux : Shape
  body : List (Atom (α ⊕ aux.Vars))

def run (B : Nat) (ρ : α → Nat) (xs : List (Atom α)) : Prop := ∀ a ∈ xs, a.holds B ρ

def PP.holds (B : Nat) (ρ : α → Nat) (p : PP α) : Prop :=
  ∃ σ : p.aux.Vars → Nat, run B (Sum.elim ρ σ) p.body

def PP.countV (p : PP α) : Nat := p.body.countP Atom.isV

def atom (a : Atom α) : PP α := ⟨.empty, [a.rename Sum.inl]⟩

def both (p q : PP α) : PP α :=
  ⟨.join p.aux q.aux, p.body.map (Atom.rename (Sum.map id Sum.inl)) ++
    q.body.map (Atom.rename (Sum.map id Sum.inr))⟩

def extend (ρ : α → Nat) (n : Nat) : Option α → Nat
  | none => n
  | some x => ρ x

private def bindName : (Option α ⊕ β) → (α ⊕ Unit ⊕ β)
  | .inl none => .inr (.inl ())
  | .inl (some x) => .inl x
  | .inr x => .inr (.inr x)

def bind (p : PP (Option α)) : PP α :=
  ⟨.join .single p.aux, p.body.map (Atom.rename bindName)⟩

private theorem run_rename (B : Nat) (ρ : β → Nat) (f : α → β) (xs : List (Atom α)) :
    run B ρ (xs.map (Atom.rename f)) ↔ run B (ρ ∘ f) xs := by
  have h (a : Atom α) : (a.rename f).holds B ρ = a.holds B (ρ ∘ f) := by cases a <;> rfl
  simp only [run, List.forall_mem_map, h]

private theorem count_rename (f : α → β) (xs : List (Atom α)) :
    (xs.map (Atom.rename f)).countP Atom.isV = xs.countP Atom.isV := by
  rw [List.countP_map]
  have he : Atom.isV ∘ Atom.rename f = Atom.isV := by funext a; cases a <;> rfl
  rw [he]

theorem holds_atom (B : Nat) (ρ : α → Nat) (a : Atom α) :
    (atom a).holds B ρ ↔ a.holds B ρ := by
  have h (σ : Empty → Nat) :
      (a.rename Sum.inl).holds B (Sum.elim ρ σ) ↔ a.holds B ρ := by cases a <;> rfl
  change (∃ σ : Empty → Nat, run B (Sum.elim ρ σ) [a.rename Sum.inl]) ↔ _
  simp only [run, List.forall_mem_singleton, h]
  exact ⟨fun ⟨_, he⟩ => he, fun he => ⟨Empty.elim, he⟩⟩

theorem holds_both (B : Nat) (ρ : α → Nat) (p q : PP α) :
    (both p q).holds B ρ ↔ p.holds B ρ ∧ q.holds B ρ := by
  have h (σ : (p.aux.Vars ⊕ q.aux.Vars) → Nat) :
      run B (Sum.elim ρ σ) (both p q).body ↔
      run B (Sum.elim ρ (σ ∘ Sum.inl)) p.body ∧ run B (Sum.elim ρ (σ ∘ Sum.inr)) q.body := by
    have happ (xs ys : List (Atom (α ⊕ p.aux.Vars ⊕ q.aux.Vars))) :
        run B (Sum.elim ρ σ) (xs ++ ys) ↔
        run B (Sum.elim ρ σ) xs ∧ run B (Sum.elim ρ σ) ys := List.forall_mem_append
    simp only [both, happ, run_rename]
    have l : Sum.elim ρ σ ∘ Sum.map id Sum.inl = Sum.elim ρ (σ ∘ Sum.inl) := by
      funext z; cases z <;> rfl
    have r : Sum.elim ρ σ ∘ Sum.map id Sum.inr = Sum.elim ρ (σ ∘ Sum.inr) := by
      funext z; cases z <;> rfl
    rw [l, r]
  constructor
  · rintro ⟨σ, he⟩
    obtain ⟨hl, hr⟩ := (h σ).mp he
    exact ⟨⟨_, hl⟩, ⟨_, hr⟩⟩
  · rintro ⟨⟨σ, hl⟩, ⟨τ, hr⟩⟩
    exact ⟨Sum.elim σ τ, (h _).mpr ⟨hl, hr⟩⟩

theorem holds_bind (B : Nat) (ρ : α → Nat) (p : PP (Option α)) :
    (bind p).holds B ρ ↔ ∃ n : Nat, p.holds B (extend ρ n) := by
  have h (σ : (Unit ⊕ p.aux.Vars) → Nat) :
      run B (Sum.elim ρ σ) (bind p).body ↔
      run B (Sum.elim (extend ρ (σ (.inl ()))) (σ ∘ Sum.inr)) p.body := by
    have he : Sum.elim ρ σ ∘ bindName = Sum.elim (extend ρ (σ (.inl ()))) (σ ∘ Sum.inr) := by
      funext z
      cases z with
      | inl x => cases x <;> rfl
      | inr => rfl
    simp only [bind, run_rename, he]
  constructor
  · rintro ⟨σ, he⟩
    exact ⟨_, _, (h σ).mp he⟩
  · rintro ⟨n, σ, he⟩
    exact ⟨Sum.elim (fun _ => n) σ, (h _).mpr he⟩

theorem count_both (p q : PP α) : (both p q).countV = p.countV + q.countV := by
  simp only [PP.countV, both, List.countP_append, count_rename]

theorem count_bind (p : PP (Option α)) : (bind p).countV = p.countV := by
  simp only [PP.countV, bind, count_rename]

/-- Compile a term with output name d. Each bind allocates a fresh slot. -/
def term : Term → {α : Type} → (Slot → α) → α → PP α
  | .var x, _, ι, d => atom (.eq (ι x) d)
  | .zero, _, _, d => atom (.zero d)
  | .one, _, _, d => atom (.one d)
  | .radix x, _, ι, d =>
      bind (both (term x (some ∘ ι) none) (atom (.radix none (some d))))
  | .plus x y, _, ι, d =>
      bind (bind (both (term x (some ∘ some ∘ ι) (some none))
        (both (term y (some ∘ some ∘ ι) none) (atom (.add (some none) none (some (some d)))))))

private theorem holds_term (B : Nat) (ρ : α → Nat) (t : Term) (ι : Slot → α) (d : α) :
    (term t ι d).holds B ρ ↔ t.eval B (ρ ∘ ι) = ρ d := by
  induction t generalizing α with
  | var | zero | one => simp [term, holds_atom, Atom.holds, Term.eval, eq_comm]
  | radix x ih =>
    simp only [term, holds_bind, holds_both, ih, holds_atom, Atom.holds, Term.eval]
    change (∃ n, x.eval B (ρ ∘ ι) = n ∧ B*n = ρ d) ↔ _
    simp
  | plus x y ihx ihy =>
    simp only [term, holds_bind, holds_both, ihx, ihy, holds_atom, Atom.holds, Term.eval]
    change (∃ n m, x.eval B (ρ ∘ ι) = n ∧ y.eval B (ρ ∘ ι) = m ∧ n+m = ρ d) ↔ _
    simp

private theorem count_term (t : Term) (ι : Slot → α) (d : α) : (term t ι d).countV = 0 := by
  induction t generalizing α with
  | var | zero | one => rfl
  | radix x ih => rw [term, count_bind, count_both, ih]; rfl
  | plus x y ihx ihy =>
    rw [term, count_bind, count_bind, count_both, count_both, ihx, ihy]; rfl

/-- x < y via x + one = next and next + slack = y. -/
def less (x y : α) : PP α :=
  let old := fun z : α => some (some (some z))
  let one := some (some (none : Option α))
  let next := some (none : Option (Option α))
  let slack := (none : Option (Option (Option α)))
  bind (bind (bind (both (atom (.one one))
    (both (atom (.add (old x) one next)) (atom (.add next slack (old y)))))))

private theorem holds_less (B : Nat) (ρ : α → Nat) (x y : α) :
    (less x y).holds B ρ ↔ ρ x < ρ y := by
  simp only [less, holds_bind, holds_both, holds_atom, Atom.holds, extend]
  constructor
  · rintro ⟨_, _, _, _, _, _⟩
    omega
  · intro h
    exact ⟨1, ρ x + 1, ρ y - (ρ x + 1), rfl, rfl, by omega⟩

private theorem count_less (x y : α) : (less x y).countV = 0 := by
  simp only [less, count_bind, count_both]
  rfl

def test (x y : Term) (p : PP (Option (Option Slot))) : PP Slot :=
  bind (bind (both (term x (some ∘ some) (some none))
    (both (term y (some ∘ some) none) p)))

private theorem holds_test (B : Nat) (ρ : Slot → Nat) (x y : Term)
    (p : PP (Option (Option Slot))) :
    (test x y p).holds B ρ ↔ p.holds B (extend (extend ρ (x.eval B ρ)) (y.eval B ρ)) := by
  simp only [test, holds_bind, holds_both, holds_term]
  change (∃ n m, x.eval B ρ = n ∧ y.eval B ρ = m ∧ p.holds B (extend (extend ρ n) m)) ↔ _
  simp

private theorem count_test (x y : Term) (p : PP (Option (Option Slot))) :
    (test x y p).countV = p.countV := by
  simp only [test, count_bind, count_both, count_term, Nat.zero_add]

def compile : Formula → PP Slot
  | .eq x y => test x y (atom (.eq (some none) none))
  | .lt x y => test x y (less (some none) none)
  | .val z p => test z p (atom (.val (some none) none))
  | .both f g => both (compile f) (compile g)

theorem holds_compile (B : Nat) (ρ : Slot → Nat) (f : Formula) :
    (compile f).holds B ρ ↔ f.holds B ρ := by
  induction f with
  | eq | lt | val =>
    simp only [compile, holds_test, holds_less, holds_atom, Atom.holds, extend, Formula.holds]
  | both f g ihf ihg => rw [compile, holds_both, ihf, ihg, Formula.holds]

theorem count_compile (f : Formula) : (compile f).countV = f.countV := by
  induction f with
  | eq | val => rw [compile, count_test]; rfl
  | lt => rw [compile, count_test, count_less]; rfl
  | both f g ihf ihg => rw [compile, count_both, ihf, ihg, Formula.countV]

/-- P, Z, t, u and the auxiliary names are all in the initial existential block. -/
def accepts (p : PP Slot) (B : Nat) (x y : VectorN) (r : MatrixN) : Prop :=
  ∃ P Z t u : Nat, p.holds B (assign x y r P Z t u)

theorem one_val (s a : Nat) : (compile (matrix s a)).countV = 1 := by
  rw [count_compile, OneValuation.one_val]

theorem matrix_iff {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) :
    accepts (compile (matrix s a)) B x y r ↔
    (∀ i, i < s → x i < B^a) ∧ (∀ j, j < s → y j < B^a) ∧
    ∀ i, i < s → ∀ j, j < s → r i j = x i * y j := by
  rw [← OneValuation.matrix_iff hb hs ha]
  simp only [accepts, Accepts, holds_compile]

/-- Uniformity: the finite list of atoms is chosen before the base and all data. -/
theorem theorem_one {s a : Nat} (hs : 1 ≤ s) (ha : 1 ≤ a) :
    ∃ p : PP Slot, p.countV = 1 ∧ ∀ B, 2 ≤ B → ∀ x y r, accepts p B x y r ↔
      (∀ i, i < s → x i < B^a) ∧ (∀ j, j < s → y j < B^a) ∧
      ∀ i, i < s → ∀ j, j < s → r i j = x i * y j :=
  ⟨compile (matrix s a), one_val s a, fun _ hb => matrix_iff hb hs ha⟩

theorem matrix_spectrum {B s a : Nat} (hb : 2 ≤ B) (hs : 1 ≤ s) (ha : 1 ≤ a)
    (x y : VectorN) (r : MatrixN) (h : Nat) :
    (∃ Z t u : Nat, (compile (matrix s a)).holds B (assign x y r (B^h) Z t u)) ↔
    Small s (B^a) x ∧ Small s (B^a) y ∧ Correct s x y r ∧
    ∃ v : Nat, h = width s a * (pack ((B^a)^2) x s + modulus B s a * v) := by
  rw [← OneValuation.matrix_spectrum hb hs ha]
  simp only [Observed, holds_compile]

#print axioms one_val
#print axioms theorem_one
#print axioms matrix_spectrum

end OneValuation.Flat
