/-
Main theorems. Mathlib indexes the lower central series from zero.
-/
import Threshold.Universal
import Threshold.Example

namespace Threshold

/-- Every four subgroups of a finite nilpotent group of class at most three
satisfy the group Ingleton inequality. -/
theorem class_bound {G : Type} [Group G] [Finite G] [Group.IsNilpotent G]
    (h : Group.nilpotencyClass G ≤ 3) (A B C D : Subgroup G) : Holds A B C D :=
  class_three_ingleton (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mpr h) A B C D

theorem binary_nilpotent : Group.IsNilpotent Binary.G :=
  nilpotent_iff_lowerCentralSeries.mpr ⟨4, Binary.class_le⟩

attribute [local instance] binary_nilpotent

theorem binary_class : Group.nilpotencyClass Binary.G = 4 := by
  have u : Group.nilpotencyClass Binary.G ≤ 4 :=
    lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mp Binary.class_le
  have l : ¬Group.nilpotencyClass Binary.G ≤ 3 :=
    fun h => Binary.class_gt (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mpr h)
  omega

/-- All numerical claims in the subgroup count, for the same witness. -/
theorem exact_witness :
    Nat.card Binary.G = 2^21 ∧ Group.nilpotencyClass Binary.G = 4 ∧
    ∃ A B C D : Subgroup Binary.G, Nat.card A = 2^10 ∧ Nat.card B = 2^10 ∧
      Nat.card C = 2^10 ∧ Nat.card D = 2^10 ∧
      Nat.card ↥(A ⊓ B) * Nat.card ↥(A ⊓ C) * Nat.card ↥(A ⊓ D) *
        Nat.card ↥(B ⊓ C) * Nat.card ↥(B ⊓ D) = 2^21 ∧
      Nat.card A * Nat.card B * Nat.card ↥(C ⊓ D) *
        Nat.card ↥(A ⊓ B ⊓ C) * Nat.card ↥(A ⊓ B ⊓ D) = 2^20 ∧
      ¬ Holds A B C D := by
  refine ⟨Binary.cardG, binary_class, Binary.A, Binary.B, Binary.C, Binary.D,
    Binary.cardA, Binary.cardB, Binary.cardC, Binary.cardD, ?_, ?_, Binary.violates⟩
  · rw [Binary.cardAB, Binary.cardAC, Binary.cardAD, Binary.cardBC, Binary.cardBD]
    decide
  · rw [Binary.cardA, Binary.cardB, Binary.cardCD, Binary.cardABC, Binary.cardABD]
    decide

/-- A finite nilpotent offender of class at most n exists exactly from n = 4 on. -/
theorem threshold (n : ℕ) :
    (∃ (G : Type) (_ : Group G) (_ : Finite G) (_ : Group.IsNilpotent G),
      Group.nilpotencyClass G ≤ n ∧ ∃ A B C D : Subgroup G, ¬ Holds A B C D) ↔ 4 ≤ n := by
  constructor
  · rintro ⟨G, gg, fg, ng, hn, A, B, C, D, h⟩
    by_contra! small
    exact h (class_bound (by omega) A B C D)
  · intro big
    exact ⟨Binary.G, inferInstance, inferInstance, binary_nilpotent, binary_class.le.trans big,
      Binary.A, Binary.B, Binary.C, Binary.D, Binary.violates⟩

end Threshold
