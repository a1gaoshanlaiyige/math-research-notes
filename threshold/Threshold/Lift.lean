/-
Class three and the Ingleton inequality. Lifting the common fiber in §6.
-/
import Threshold.Descent

namespace Threshold

/-- Fix both lifts of the common character, paying only for the two kernels. -/
theorem fixed_fiber {L Z X Y : Type} [CommGroup L] [Finite L] [CommGroup Z] [Finite Z]
    [Group X] [Finite X] [Group Y] [Finite Y]
    (a : L → X) (b : L → Y) (φ : X →* (L →* Z)) (ψ : Y →* (L →* Z))
    (a0 : a 1 = 1) (b0 : b 1 = 1)
    (U : L → L → (L →* Z))
    (pa : ∀ f g, φ (a (f * g)) = φ (a f) * φ (a g) * U f g)
    (pb : ∀ f g, ψ (b (f * g)) = ψ (b f) * ψ (b g) * U f g)
    (cyc : ∀ f g h, U f g h * U g h f * U h f g = 1)
    (symm : ∀ f g, φ (a f) g * (ψ (b f) g)⁻¹ = φ (a g) f * (ψ (b g) f)⁻¹) :
    ∃ (S : Set L) (x : X) (y : Y),
      Nat.card L ≤ Nat.card X * Nat.card Y * Nat.card S ∧
      ∀ f ∈ S, a f = x ∧ b f = y ∧ φ x f = 1 := by
  obtain ⟨T, v, hcard, hT⟩ := descent φ.range ψ.range (fun f => φ (a f)) (fun f => ψ (b f))
    (fun f => ⟨a f, rfl⟩) (fun f => ⟨b f, rfl⟩) (by simp [a0]) (by simp [b0]) U pa pb cyc symm
  -- Translate each lift by its value at one point of T, keeping the order of factors.
  have hpos : 0 < Nat.card T := Nat.pos_of_mul_pos_left (Nat.card_pos.trans_le hcard)
  obtain ⟨p⟩ := (Nat.card_pos_iff.mp hpos).1
  let d : T → φ.ker × ψ.ker := fun f =>
    (⟨a f * (a p)⁻¹, MonoidHom.mem_ker.mpr (by
      rw [map_mul, map_inv, (hT f f.property).1, (hT p p.property).1, mul_inv_cancel])⟩,
     ⟨b f * (b p)⁻¹, MonoidHom.mem_ker.mpr (by
      rw [map_mul, map_inv, (hT f f.property).2.1, (hT p p.property).2.1, mul_inv_cancel])⟩)
  obtain ⟨k, hk⟩ := largeFiber d
  let R : Set T := {f | d f = k}
  refine ⟨Subtype.val '' R, k.1.val * a p, k.2.val * b p, ?_, ?_⟩
  · rw [Nat.card_image_of_injective Subtype.val_injective]
    rw [Nat.card_prod] at hk
    calc
      _ ≤ _ := hcard
      _ ≤ Nat.card φ.range * Nat.card ψ.range * (Nat.card φ.ker * Nat.card ψ.ker * Nat.card R) :=
        Nat.mul_le_mul_left _ hk
      _ = (Nat.card φ.range * Nat.card φ.ker) * (Nat.card ψ.range * Nat.card ψ.ker) *
          Nat.card R := by ring
      _ = _ := by rw [← Subgroup.index_ker, ← Subgroup.index_ker,
        Subgroup.index_mul_card, Subgroup.index_mul_card]
  · rintro _ ⟨f, hf, rfl⟩
    have he : d f = k := hf
    rw [← he]
    change a f = a f * (a p)⁻¹ * a p ∧ b f = b f * (b p)⁻¹ * b p ∧
      φ (a f * (a p)⁻¹ * a p) f = 1
    rw [inv_mul_cancel_right, inv_mul_cancel_right, (hT f f.property).1]
    exact ⟨rfl, rfl, (hT f f.property).2.2⟩

end Threshold
