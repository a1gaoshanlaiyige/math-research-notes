import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Fin
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
A parity obstruction for a three-way array with constant line sums.

Each axis has one neutral cell and two classes of equal size. The table is
stored as integer numerators with common denominator d. This file concerns
the array in Section 4 of "When is a cyclotomic coordinator polynomial
palindromic?". It does not assume a vertex enumeration or normality.
-/
namespace ParityFace
open Finset

abbrev Mark := Option Bool
abbrev Axis (a : ℕ) := Option (Bool × Fin a)
abbrev Table (a b c : ℕ) := Axis a → Axis b → Axis c → ℤ

def mark {a : ℕ} : Axis a → Mark
  | none => none
  | some (s, _) => some s

def forbidden : Mark → Mark → Mark → Prop
  | none, none, none => True
  | none, some t, some u => t = u
  | some s, none, some u => s = u
  | some s, some t, none => s = t
  | _, _, _ => False

/-- No sign or bound condition on the numerators is needed for the parity result. -/
structure Face {a b c : ℕ} (d : ℤ) (w : Table a b c) : Prop where
  lineX : ∀ y z, ∑ x, w x y z = (2 * (a : ℤ) + 1) * d
  lineY : ∀ x z, ∑ y, w x y z = (2 * (b : ℤ) + 1) * d
  lineZ : ∀ x y, ∑ z, w x y z = (2 * (c : ℤ) + 1) * d
  zero : ∀ x y z, forbidden (mark x) (mark y) (mark z) → w x y z = 0

theorem axisSize (a : ℕ) : Fintype.card (Axis a) = 2*a+1 := by
  simp [Axis]

private theorem aggregate (a : ℕ) (f : Mark → ℤ) :
    ∑ x : Axis a, f (mark x) =
      f none + (a : ℤ) * f (some true) + (a : ℤ) * f (some false) := by
  rw [Fintype.sum_option, Fintype.sum_prod_type, Fintype.sum_bool]
  simp [mark, add_assoc]

/-- A directed pair is counted if its first mark is neutral, or if its
    two marks are opposite nonzero signs. -/
def edge : Mark → Mark → ℤ
  | none, _ => 1
  | some s, some t => if s = t then 0 else 1
  | _, _ => 0

private theorem localParity (i j k : Mark) (u : ℤ) (hz : forbidden i j k → u = 0) :
    2 ∣ (edge i j + edge j k + edge k i) * u := by
  rcases i with _ | (_ | _) <;> rcases j with _ | (_ | _) <;>
    rcases k with _ | (_ | _) <;> simp [edge, forbidden] at hz ⊢ <;> omega

private theorem edgeCount (a b : ℕ) :
    ∑ x : Axis a, ∑ y : Axis b, edge (mark x) (mark y) =
      2 * (b + a*b : ℤ) + 1 := by
  rw [aggregate a (fun i => ∑ y : Axis b, edge i (mark y))]
  simp_rw [aggregate]
  simp [edge]
  ring

private theorem pairOdd {a b c : ℕ} {d : ℤ} (w : Table a b c) (hd : Odd d)
    (h : ∀ x y, ∑ z, w x y z = (2 * (c : ℤ) + 1) * d) :
    Odd (∑ x, ∑ y, ∑ z, edge (mark x) (mark y) * w x y z) := by
  simp_rw [← Finset.mul_sum, h, ← Finset.sum_mul, edgeCount]
  exact Odd.mul ⟨_, rfl⟩ (Odd.mul ⟨_, rfl⟩ hd)

private theorem rotate {X Y Z : Type} [Fintype X] [Fintype Y] [Fintype Z]
    (f : X → Y → Z → ℤ) :
    (∑ x, ∑ y, ∑ z, f x y z) = ∑ y, ∑ z, ∑ x, f x y z := by
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)

/-- The three directed pair sums must all be odd if d is odd. Their total
    is even because their coefficient at each allowed cell is even. -/
theorem denominator_even {a b c : ℕ} {d : ℤ} {w : Table a b c} (h : Face d w) :
    2 ∣ d := by
  by_contra hn
  have hd : Odd d := Int.not_even_iff_odd.mp (fun he => hn (even_iff_two_dvd.mp he))
  have evenTotal : 2 ∣ ∑ x, ∑ y, ∑ z,
      (edge (mark x) (mark y) + edge (mark y) (mark z) +
       edge (mark z) (mark x)) * w x y z := by
    exact dvd_sum (fun x _ => dvd_sum (fun y _ => dvd_sum (fun z _ =>
      localParity _ _ _ _ (h.zero x y z))))
  simp only [add_mul, sum_add_distrib] at evenTotal
  have u := pairOdd w hd h.lineZ
  have v := pairOdd (fun y z x => w x y z) hd h.lineX
  have t := pairOdd (fun z x y => w x y z) hd (fun z x => h.lineY x z)
  rw [← rotate (fun x y z => edge (mark y) (mark z) * w x y z)] at v
  rw [rotate (fun z x y => edge (mark z) (mark x) * w x y z)] at t
  obtain ⟨_, hu⟩ := u
  obtain ⟨_, hv⟩ := v
  obtain ⟨_, ht⟩ := t
  omega

/-- Numerators for a feasible rational point. The half-sizes are a,b,c
    and the common denominator is 4abc. The cases are arranged by the
    number of neutral marks and, on the last line, the minority sign. -/
def cell (a b c : ℤ) : Mark → Mark → Mark → ℤ
  | none, none, none => 0
  | some _, none, none => 2*b*c*(2*a+1)
  | none, some _, none => 2*a*c*(2*b+1)
  | none, none, some _ => 2*a*b*(2*c+1)
  | none, some t, some u => if t = u then 0 else 2*a*(4*b*c-1)
  | some s, none, some u => if s = u then 0 else 2*b*(4*a*c-1)
  | some s, some t, none => if s = t then 0 else 2*c*(4*a*b-1)
  | some s, some t, some u =>
      if s = t then
        if t = u then 4*a*b*c + 2*(a*b+a*c+b*c) - 1
        else 4*a*b*c + 2*(a*b-a*c-b*c) + 1
      else if s = u then 4*a*b*c + 2*(a*c-a*b-b*c) + 1
      else 4*a*b*c + 2*(b*c-a*b-a*c) + 1

def witness (a b c : ℕ) : Table a b c :=
  fun x y z => cell a b c (mark x) (mark y) (mark z)

private theorem balances (a b c : ℤ) (i j : Mark) :
    (cell a b c none i j + a * cell a b c (some true) i j +
      a * cell a b c (some false) i j = (2*a+1)*(4*a*b*c)) ∧
    (cell a b c i none j + b * cell a b c i (some true) j +
      b * cell a b c i (some false) j = (2*b+1)*(4*a*b*c)) ∧
    (cell a b c i j none + c * cell a b c i j (some true) +
      c * cell a b c i j (some false) = (2*c+1)*(4*a*b*c)) := by
  rcases i with _ | (_ | _) <;> rcases j with _ | (_ | _) <;>
    simp [cell] <;> constructor <;> try constructor
  all_goals ring

private theorem vanishes (a b c : ℤ) (i j k : Mark) :
    forbidden i j k → cell a b c i j k = 0 := by
  rcases i with _ | (_ | _) <;> rcases j with _ | (_ | _) <;>
    rcases k with _ | (_ | _) <;> simp [forbidden, cell]

theorem witness_lines (a b c : ℕ) :
    Face (4*(a : ℤ)*b*c) (witness a b c) := by
  constructor
  · intro y z
    unfold witness
    rw [aggregate a (fun i => cell a b c i (mark y) (mark z))]
    exact (balances a b c _ _).1
  · intro x z
    unfold witness
    rw [aggregate b (fun j => cell a b c (mark x) j (mark z))]
    exact (balances a b c _ _).2.1
  · intro x y
    unfold witness
    rw [aggregate c (fun k => cell a b c (mark x) (mark y) k)]
    exact (balances a b c _ _).2.2
  · intro x y z
    exact vanishes _ _ _ _ _ _

/-- Substitute a=A+1, b=B+2, c=C+3. All coefficients in both inequalities
    are then nonnegative, for each of the 27 mark triples. -/
private theorem ranges (A B C : ℤ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hC : 0 ≤ C)
    (i j k : Mark) :
    let u := cell (A+1) (B+2) (C+3) i j k
    0 ≤ u ∧ u ≤ 2 * (4*(A+1)*(B+2)*(C+3)) := by
  have hab := mul_nonneg hA hB
  have hac := mul_nonneg hA hC
  have hbc := mul_nonneg hB hC
  have habc := mul_nonneg hab hC
  rcases i with _ | (_ | _) <;> rcases j with _ | (_ | _) <;>
    rcases k with _ | (_ | _) <;> simp [cell]
  all_goals split_ands <;> linarith only [hA, hB, hC, hab, hac, hbc, habc]

/-- A rational point with every coordinate in [0,2], and the even-denominator
    obstruction for *all* integer scalings on the same face. No primality
    assumption is needed for this array theorem. -/
theorem obstruction (a b c : ℕ) (ha : 1 ≤ a) (hb : 2 ≤ b) (hc : 3 ≤ c) :
    (∃ (d : ℤ) (w : Table a b c), 0 < d ∧ Face d w ∧
        ∀ x y z, 0 ≤ w x y z ∧ w x y z ≤ 2*d) ∧
    (∀ (d : ℤ) (w : Table a b c), Face d w → 2 ∣ d) := by
  refine ⟨⟨4*(a : ℤ)*b*c, witness a b c, ?_, witness_lines a b c, ?_⟩,
          fun _ _ h => denominator_even h⟩
  · exact mul_pos (mul_pos (mul_pos (by decide) (by omega)) (by omega)) (by omega)
  · intro x y z
    have p := ranges ((a : ℤ)-1) ((b : ℤ)-2) ((c : ℤ)-3)
      (by omega) (by omega) (by omega) (mark x) (mark y) (mark z)
    simpa only [sub_add_cancel, witness] using p

theorem size_3_5_7 :
    (∃ w : Table 1 2 3, Face 24 w ∧ ∀ x y z, 0 ≤ w x y z ∧ w x y z ≤ 46) ∧
    (∀ d : ℤ, ∀ w : Table 1 2 3, Face d w → 2 ∣ d) := by
  refine ⟨⟨witness 1 2 3, witness_lines 1 2 3, ?_⟩, fun _ _ h => denominator_even h⟩
  intro x y z
  unfold witness
  generalize mark x = i
  generalize mark y = j
  generalize mark z = k
  rcases i with _ | (_ | _) <;> rcases j with _ | (_ | _) <;>
    rcases k with _ | (_ | _) <;> decide

end ParityFace
#print axioms ParityFace.axisSize
#print axioms ParityFace.denominator_even
#print axioms ParityFace.witness_lines
#print axioms ParityFace.obstruction
#print axioms ParityFace.size_3_5_7
