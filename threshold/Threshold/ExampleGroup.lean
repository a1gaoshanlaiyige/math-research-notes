/-
The binary compressed example. Arrays have eight entries and augmentation zero.
The last four base coordinates record the scalar and the three first moments.
-/
import Threshold.Basic

namespace Threshold.Binary

abbrev F := ZMod 2
abbrev P := F × F × F
abbrev V := F × P
abbrev R := P → F

@[simp] theorem twiceF (a : F) : a + a = 0 := CharTwo.add_self_eq_zero a

@[simp] theorem twiceP (a : P) : a + a = 0 := by
  ext <;> simp

@[simp] theorem twiceV (a : V) : a + a = 0 := by
  ext <;> simp

@[simp] theorem twiceR (a : R) : a + a = 0 := by
  funext i
  simp

def scale (a : F) (i : P) : P := (a*i.1, a*i.2.1, a*i.2.2)

@[simp] theorem scale_zero (i : P) : scale 0 i = 0 := by
  ext <;> simp [scale]

@[simp] theorem scale_one (i : P) : scale 1 i = i := by
  ext <;> simp [scale]

@[simp] theorem scale_origin (a : F) : scale a 0 = 0 := by
  ext <;> simp [scale]

theorem scale_add (a b : F) (i : P) : scale (a+b) i = scale a i + scale b i := by
  ext <;> simp [scale, add_mul]

theorem scale_sum (a : F) (i j : P) : scale a (i+j) = scale a i + scale a j := by
  ext <;> simp [scale, mul_add]

def shear (k : P) : V →+ V :=
  AddMonoidHom.mk' (fun z => (z.1, z.2 + scale z.1 k)) (by
    intro x y
    apply Prod.ext
    · rfl
    · simp only [Prod.snd_add, Prod.fst_add, scale_add]
      abel)

@[simp] theorem shear_fst (k : P) (z : V) : (shear k z).1 = z.1 := rfl

@[simp] theorem shear_zero (z : V) : shear 0 z = z := by
  change (z.1, z.2 + scale z.1 0) = z
  simp

theorem shear_shear (k l : P) (z : V) : shear k (shear l z) = shear (k+l) z := by
  change (z.1, z.2 + scale z.1 l + scale z.1 k) = (z.1, z.2 + scale z.1 (k+l))
  rw [scale_sum, add_assoc, add_comm (scale z.1 l)]

theorem shear_fixed {z : V} (h : z.1 = 0) (k : P) : shear k z = z := by
  change (z.1, z.2 + scale z.1 k) = z
  rw [h, scale_zero, add_zero, ← h]

def tr (k : P) (x : R) : R := fun i => x (i+k)

@[simp] theorem tr_origin (x : R) : tr 0 x = x := by
  funext i
  simp [tr]

@[simp] theorem tr_zero (k : P) : tr k 0 = 0 := rfl

theorem tr_tr (k l : P) (x : R) : tr k (tr l x) = tr (k+l) x := by
  funext i
  simp [tr, add_assoc]

theorem tr_add (k : P) (x y : R) : tr k (x+y) = tr k x + tr k y := rfl

def aug : R →+ F :=
  AddMonoidHom.mk' (fun x => ∑ i, x i) (by simp [Finset.sum_add_distrib])

@[simp] theorem aug_tr (k : P) (x : R) : aug (tr k x) = aug x :=
  Equiv.sum_comp (Equiv.addRight k) x

def line (i : P) (a : F) : V := (a, scale a i)

@[simp] theorem line_zero (i : P) : line i 0 = 0 := by simp [line]

theorem line_add (i : P) (a b : F) : line i (a+b) = line i a + line i b := by
  apply Prod.ext
  · rfl
  · exact scale_add _ _ _

theorem shear_line (k i : P) (a : F) : shear k (line i a) = line (i+k) a := by
  apply Prod.ext
  · rfl
  · exact (scale_sum _ _ _).symm

def beta (x y : R) : V := ∑ i, line i (x i * y i)

@[simp] theorem beta_zero (y : R) : beta 0 y = 0 := by simp [beta]

@[simp] theorem beta_zero' (x : R) : beta x 0 = 0 := by simp [beta]

theorem beta_swap (x y : R) : beta x y = beta y x := by
  simp only [beta, mul_comm]

theorem beta_add (x y z : R) : beta (x+y) z = beta x z + beta y z := by
  simp only [beta, Pi.add_apply, add_mul, line_add, Finset.sum_add_distrib]

theorem beta_add' (x y z : R) : beta x (y+z) = beta x y + beta x z := by
  simp only [beta, Pi.add_apply, mul_add, line_add, Finset.sum_add_distrib]

theorem beta_tr (k : P) (x y : R) : beta (tr k x) (tr k y) = shear k (beta x y) := by
  simp only [beta, map_sum, shear_line]
  apply Fintype.sum_equiv (Equiv.addRight k)
  intro i
  simp [tr, add_assoc]

def mark (j : P) : R := fun i => if i = j then 1 else 0

@[simp] theorem aug_mark (j : P) : aug (mark j) = 1 := by
  change ∑ i, mark j i = (1 : F)
  simp [mark]

@[simp] theorem mark_self (i : P) : mark i i = 1 := by simp [mark]

theorem tr_mark (k i : P) : tr k (mark i) = mark (i+k) := by
  funext j
  have h : j+k = i ↔ j = i+k := by
    constructor
    · intro h; simp [← h, add_assoc]
    · intro h; simp [h, add_assoc]
  simp [tr, mark, h]

theorem beta_mark (j : P) (y : R) : beta (mark j) y = line j (y j) := by
  rw [beta, Fintype.sum_eq_single j]
  · simp
  · intro i hi
    simp [mark, hi]


@[ext] structure G where
  x : R
  y : R
  z : V
  k : P
  hx : aug x = 0
  hy : aug y = 0

instance : One G := ⟨⟨0, 0, 0, 0, map_zero _, map_zero _⟩⟩

instance : Mul G := ⟨fun a b =>
  ⟨a.x + tr a.k b.x, a.y + tr a.k b.y, a.z + shear a.k b.z + beta a.x (tr a.k b.y),
   a.k + b.k, by simp [a.hx, b.hx], by simp [a.hy, b.hy]⟩⟩

instance : Inv G := ⟨fun a =>
  ⟨tr a.k a.x, tr a.k a.y, shear a.k (a.z + beta a.x a.y), a.k,
    by simp [a.hx], by simp [a.hy]⟩⟩

@[simp] theorem one_x : (1 : G).x = 0 := rfl
@[simp] theorem one_y : (1 : G).y = 0 := rfl
@[simp] theorem one_z : (1 : G).z = 0 := rfl
@[simp] theorem one_k : (1 : G).k = 0 := rfl
@[simp] theorem mul_x (a b : G) : (a*b).x = a.x + tr a.k b.x := rfl
@[simp] theorem mul_y (a b : G) : (a*b).y = a.y + tr a.k b.y := rfl
@[simp] theorem mul_z (a b : G) :
    (a*b).z = a.z + shear a.k b.z + beta a.x (tr a.k b.y) := rfl
@[simp] theorem mul_k (a b : G) : (a*b).k = a.k + b.k := rfl
@[simp] theorem inv_x (a : G) : (a⁻¹).x = tr a.k a.x := rfl
@[simp] theorem inv_y (a : G) : (a⁻¹).y = tr a.k a.y := rfl
@[simp] theorem inv_z (a : G) : (a⁻¹).z = shear a.k (a.z + beta a.x a.y) := rfl
@[simp] theorem inv_k (a : G) : (a⁻¹).k = a.k := rfl

theorem cancelV (a b : V) : a + b + a = b := by
  rw [add_right_comm, twiceV, zero_add]

instance : Group G where
  mul_assoc a b c := by
    apply G.ext
    · simp [tr_add, tr_tr, add_assoc]
    · simp [tr_add, tr_tr, add_assoc]
    · simp only [mul_z, mul_x, mul_y, mul_k, map_add, shear_shear, tr_add, tr_tr,
        beta_add, beta_add']
      rw [← tr_tr a.k b.k c.y, beta_tr]
      abel
    · simp [add_assoc]
  one_mul a := by apply G.ext <;> simp
  mul_one a := by apply G.ext <;> simp
  inv_mul_cancel a := by
    apply G.ext <;> simp [beta_tr, cancelV]

def coords : G ≃ aug.ker × aug.ker × V × P where
  toFun a := (⟨a.x,a.hx⟩, ⟨a.y,a.hy⟩, a.z, a.k)
  invFun b := ⟨b.1, b.2.1, b.2.2.1, b.2.2.2, b.1.property, b.2.1.property⟩
  left_inv _ := rfl
  right_inv _ := rfl

instance : Finite G := Finite.of_equiv _ coords.symm

theorem cardF : Nat.card F = 2 := Nat.card_zmod _
theorem cardP : Nat.card P = 8 := by simp [P]
theorem cardV : Nat.card V = 16 := by rw [Nat.card_prod, cardP, cardF]

theorem card_ker {L : Type} [AddGroup L] (f : L →+ F) (h : Function.Surjective f) :
    Nat.card L = 2 * Nat.card f.ker := by
  rw [AddSubgroup.card_eq_card_quotient_mul_card_addSubgroup f.ker,
    Nat.card_congr (QuotientAddGroup.quotientKerEquivOfSurjective f h).toEquiv, cardF]

theorem binary (a : F) : a = 0 ∨ a = 1 :=
  (by decide : ∀ t : ZMod 2, t = 0 ∨ t = 1) a

theorem cardJ : Nat.card aug.ker = 128 := by
  have h : Function.Surjective aug := by
    intro a
    rcases binary a with rfl | rfl
    · exact ⟨0, map_zero _⟩
    · exact ⟨mark 0, aug_mark _⟩
  have he := card_ker aug h
  rw [Nat.card_fun, cardF, cardP] at he
  omega

theorem cardG : Nat.card G = 2^21 := by
  rw [Nat.card_congr coords, Nat.card_prod, Nat.card_prod, Nat.card_prod, cardJ, cardP, cardV]
  decide

end Threshold.Binary
