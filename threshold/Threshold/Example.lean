/-
An explicit class-four counterexample, independent of the universal lower bound.
Binary.ratio_two gives the exact ratio for these same subgroups.
-/
import Threshold.ExampleCounts
import Threshold.ExampleClass

namespace Threshold

theorem class_four_example :
    ∃ (G : Type) (_ : Group G) (_ : Finite G),
      Nat.card G = 2^21 ∧ lowerCentralSeries G 4 = ⊥ ∧ lowerCentralSeries G 3 ≠ ⊥ ∧
      ∃ A B C D : Subgroup G, ¬ Holds A B C D :=
  ⟨Binary.G, inferInstance, inferInstance, Binary.cardG, Binary.class_le, Binary.class_gt,
    Binary.A, Binary.B, Binary.C, Binary.D, Binary.violates⟩

end Threshold
