import Threshold.Basic

namespace Threshold

/-- A largest fiber, with the bound written without division. -/
theorem largeFiber {X Y : Type} [Finite X] [Finite Y] [Nonempty Y] (f : X → Y) :
    ∃ y : Y, Nat.card X ≤ Nat.card Y * Nat.card {x : X // f x = y} := by
  classical
  letI := Fintype.ofFinite Y
  let size := fun y => Nat.card {x : X // f x = y}
  obtain ⟨y, _, hy⟩ := Finset.exists_max_image Finset.univ size Finset.univ_nonempty
  refine ⟨y, ?_⟩
  calc
    Nat.card X = ∑ z, size z := by
      rw [← Nat.card_congr (Equiv.sigmaFiberEquiv f), Nat.card_sigma]
    _ ≤ ∑ _z : Y, size y := Finset.sum_le_sum hy
    _ = Nat.card Y * size y := by simp [Nat.card_eq_fintype_card]

end Threshold
