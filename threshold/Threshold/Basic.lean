/-
Class three and the Ingleton inequality. Shared definitions for manuscript 002.
The order of the commutator is ⁅x,y⁆ = x*y*x⁻¹*y⁻¹.
-/
import Mathlib.GroupTheory.Nilpotent
import Mathlib.GroupTheory.Index
import Mathlib.GroupTheory.QuotientGroup.Finite
import Mathlib.Tactic.Group
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace Threshold

abbrev W (G : Type) [Group G] : Subgroup G := ⁅(⊤ : Subgroup G), (⊤ : Subgroup G)⁆

def Class3 (G : Type) [Group G] : Prop :=
  ∀ w : G, w ∈ W G → ∀ x : G, ⁅w,x⁆ ∈ Subgroup.center G

variable {G : Type} [Group G]

def Holds (A B C D : Subgroup G) : Prop :=
  Nat.card ↥(A ⊓ B) * Nat.card ↥(A ⊓ C) * Nat.card ↥(A ⊓ D) *
    Nat.card ↥(B ⊓ C) * Nat.card ↥(B ⊓ D) ≤
  Nat.card A * Nat.card B * Nat.card ↥(C ⊓ D) *
    Nat.card ↥(A ⊓ B ⊓ C) * Nat.card ↥(A ⊓ B ⊓ D)

def TrivialCenter (H : Subgroup G) : Prop :=
  ∀ x : G, x ∈ H → x ∈ Subgroup.center G → x = 1

structure Reduced (A B C D : Subgroup G) : Prop where
  ca : TrivialCenter A
  cb : TrivialCenter B
  cc : TrivialCenter C
  cd : TrivialCenter D
  ab : A ⊔ B = ⊤
  ac : A ⊔ C = ⊤
  ad : A ⊔ D = ⊤
  bc : B ⊔ C = ⊤
  bd : B ⊔ D = ⊤
  cdgen : C ⊔ D = ⊤

end Threshold
