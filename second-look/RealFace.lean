import ParityFace
import Mathlib.Analysis.Convex.KreinMilman
import Mathlib.Topology.Order.Compact
import Mathlib.Tactic.FunProp
import Mathlib.Topology.Instances.Real.Lemmas

/-!
The nonnegative array polytope with constant line sums. A compact face has
an extreme point. Its integral scalings satisfy the parity obstruction in
ParityFace. No finite precision vertex enumeration enters this argument.
-/
noncomputable section
namespace ParityFace
open Finset

abbrev Grid (a b c : ℕ) := Axis a → Axis b → Axis c → ℝ

def poly (a b c : ℕ) : Set (Grid a b c) :=
  {w | (∀ x y z, 0 ≤ w x y z) ∧
       (∀ y z, ∑ x, w x y z = 2 * (a : ℝ) + 1) ∧
       (∀ x z, ∑ y, w x y z = 2 * (b : ℝ) + 1) ∧
       (∀ x y, ∑ z, w x y z = 2 * (c : ℝ) + 1)}

def zeroFace (a b c : ℕ) : Set (Grid a b c) :=
  {w | w ∈ poly a b c ∧
       ∀ x y z, forbidden (mark x) (mark y) (mark z) → w x y z = 0}

variable {a b c : ℕ}

theorem zeroFace_nonempty (ha : 1 ≤ a) (hb : 2 ≤ b) (hc : 3 ≤ c) :
    (zeroFace a b c).Nonempty := by
  obtain ⟨d, v, hd, hv, hr⟩ := (obstruction a b c ha hb hc).1
  have hd' : 0 < (d : ℝ) := by exact_mod_cast hd
  refine ⟨fun x y z => (v x y z : ℝ) / d, ⟨?_, ?_, ?_, ?_⟩, ?_⟩
  · intro x y z
    exact div_nonneg (by exact_mod_cast (hr x y z).1) hd'.le
  · intro y z
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul]
    rw [← div_eq_mul_inv, div_eq_iff hd'.ne']
    exact_mod_cast hv.lineX y z
  · intro x z
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul]
    rw [← div_eq_mul_inv, div_eq_iff hd'.ne']
    exact_mod_cast hv.lineY x z
  · intro x y
    simp_rw [div_eq_mul_inv, ← Finset.sum_mul]
    rw [← div_eq_mul_inv, div_eq_iff hd'.ne']
    exact_mod_cast hv.lineZ x y
  · intro x y z h
    simp [hv.zero x y z h]

theorem zeroFace_compact (a b c : ℕ) : IsCompact (zeroFace a b c) := by
  have closed : IsClosed (zeroFace a b c) := by
    simp only [zeroFace, poly, Set.setOf_and, Set.setOf_forall]
    repeat' first | apply IsClosed.inter | apply isClosed_iInter; intro
    · exact isClosed_le continuous_const (by fun_prop)
    all_goals exact isClosed_eq (by fun_prop) continuous_const
  refine (isCompact_Icc (a := (0 : Grid a b c))
    (b := fun _ _ _ => 2 * (a : ℝ) + 1)).of_isClosed_subset closed ?_
  intro w hw
  refine ⟨hw.1.1, ?_⟩
  intro x y z
  change w x y z ≤ 2 * (a : ℝ) + 1
  rw [← hw.1.2.1 y z]
  exact Finset.single_le_sum (f := fun i => w i y z)
    (fun i _ => hw.1.1 i y z) (Finset.mem_univ x)

theorem zeroFace_extreme (a b c : ℕ) : IsExtreme ℝ (poly a b c) (zeroFace a b c) := by
  refine ⟨fun _ h => h.1, ?_⟩
  rintro u hu v hv w hw ⟨s,t,hs,ht,_,rfl⟩
  refine ⟨hu, ?_⟩
  intro x y z h
  have he : s * u x y z + t * v x y z = 0 := hw.2 x y z h
  refine le_antisymm ?_ (hu.1 x y z)
  apply le_of_mul_le_mul_left _ hs
  rw [mul_zero]
  linarith only [he, mul_nonneg ht.le (hv.1 x y z)]

theorem scaling_even {p : Grid a b c} (hp : p ∈ zeroFace a b c)
    (d : ℤ) (hin : ∀ x y z, ∃ n : ℤ, (n : ℝ) = d * p x y z) :
    2 ∣ d := by
  choose w hw using hin
  apply denominator_even (w := w)
  constructor
  · intro y z
    apply Int.cast_injective (α := ℝ)
    push_cast
    simp_rw [hw, ← Finset.mul_sum, hp.1.2.1 y z]
    ring
  · intro x z
    apply Int.cast_injective (α := ℝ)
    push_cast
    simp_rw [hw, ← Finset.mul_sum, hp.1.2.2.1 x z]
    ring
  · intro x y
    apply Int.cast_injective (α := ℝ)
    push_cast
    simp_rw [hw, ← Finset.mul_sum, hp.1.2.2.2 x y]
    ring
  · intro x y z h
    apply Int.cast_injective (α := ℝ)
    simp [hw, hp.2 x y z h]

theorem obstructed_vertex (ha : 1 ≤ a) (hb : 2 ≤ b) (hc : 3 ≤ c) :
    ∃ p ∈ (poly a b c).extremePoints ℝ, p ∈ zeroFace a b c ∧
      ∀ d : ℤ, (∀ x y z, ∃ n : ℤ, (n : ℝ) = d * p x y z) → 2 ∣ d := by
  obtain ⟨p,hp⟩ := (zeroFace_compact a b c).extremePoints_nonempty
    (zeroFace_nonempty ha hb hc)
  exact ⟨p, (zeroFace_extreme a b c).extremePoints_subset_extremePoints hp,
    hp.1, scaling_even hp.1⟩

end ParityFace
#print axioms ParityFace.zeroFace_compact
#print axioms ParityFace.zeroFace_extreme
#print axioms ParityFace.obstructed_vertex
