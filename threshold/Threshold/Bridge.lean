/-
From the collected identities to a large fiber of the actual discrepancies.
The target is the whole center. No choice of coordinates on its third
lower central subgroup is needed.
-/
import Threshold.Collection
import Threshold.Lift

namespace Threshold

variable {G L : Type} [Group G] [CommGroup L] {A B C D : Subgroup G}

private theorem central_right (c : Class3 G) {w : G} (hw : w ∈ W G) (x y : G) :
    ⁅w, x * y⁆ = ⁅w, x⁆ * ⁅w,y⁆ := by
  have comm : Commute x ⁅w,y⁆ := Subgroup.mem_center_iff.mp (c w hw y) x
  calc
    _ = ⁅w,x⁆ * (x * ⁅w,y⁆ * x⁻¹) := by simp only [commutatorElement_def]; group
    _ = _ := by rw [comm.mul_inv_cancel]

private theorem central_left (c : Class3 G) {u v : G} (hv : v ∈ W G) (x : G) :
    ⁅u * v, x⁆ = ⁅u,x⁆ * ⁅v,x⁆ := by
  have comm : Commute u ⁅v,x⁆ := Subgroup.mem_center_iff.mp (c v hv x) u
  have swap : Commute ⁅u,x⁆ ⁅v,x⁆ := Subgroup.mem_center_iff.mp (c v hv x) _
  calc
    _ = u * ⁅v,x⁆ * u⁻¹ * ⁅u,x⁆ := by simp only [commutatorElement_def]; group
    _ = _ := by rw [comm.mul_inv_cancel,swap.eq]

private def centralForm (c : Class3 G) (p : L →* G) (w : G) (hw : w ∈ W G) :
    L →* Subgroup.center G where
  toFun f := ⟨⁅w,p f⁆, c w hw (p f)⟩
  map_one' := Subtype.ext (show ⁅w,p 1⁆ = 1 by rw [map_one,commutatorElement_one_right])
  map_mul' x y := Subtype.ext (show ⁅w,p (x*y)⁆ = ⁅w,p x⁆ * ⁅w,p y⁆ by
    rw [map_mul,central_right c hw])

private def pairMap (c : Class3 G) (A : Subgroup G) (p : L →* G) :
    ↥(W G ⊓ A) →* (L →* Subgroup.center G) where
  toFun w := centralForm c p w.val w.property.1
  map_one' := MonoidHom.ext fun f =>
    Subtype.ext (commutatorElement_one_left (p f))
  map_mul' x y := MonoidHom.ext fun f =>
    Subtype.ext (central_left c (u:=x.val) (v:=y.val) y.property.1 (p f))

namespace Diagram

variable (d : Diagram A B C D L)

theorem aA (f : L) : d.a f ∈ A :=
  A.mul_mem (A.mul_mem (d.mx f).1 (d.my f).1) (A.inv_mem (d.mt f).1)

theorem bB (f : L) : d.b f ∈ B :=
  B.mul_mem (B.mul_mem (d.mx f).2 (B.inv_mem (d.mz f).1)) (B.inv_mem (d.mk' f).1)

private def aLift (f : L) : ↥(W G ⊓ A) := ⟨d.a f, d.ma f, d.aA f⟩
private def bLift (f : L) : ↥(W G ⊓ B) := ⟨d.b f, d.mb f, d.bB f⟩

theorem fixed [Finite G] [Finite L] (c : Class3 G) (r : Reduced A B C D) :
    ∃ (S : Set L) (x y : G), Nat.card L ≤ Nat.card ↥(W G ⊓ A) * Nat.card ↥(W G ⊓ B) * Nat.card S ∧
      ∀ f ∈ S, d.a f = x ∧ d.b f = y ∧ Commute x (d.z f) := by
  have laws := collect c r d
  let Φ := pairMap c A d.z
  let Ψ := pairMap c B d.y
  let U := fun f g => centralForm c d.z ⁅d.x f,d.y g⁆
    (Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _))
  have a0 : d.aLift 1 = 1 := Subtype.ext (show d.a 1 = 1 by simp [a])
  have b0 : d.bLift 1 = 1 := Subtype.ext (show d.b 1 = 1 by simp [b])
  obtain ⟨S,x,y,hs,hv⟩ := fixed_fiber d.aLift d.bLift Φ Ψ a0 b0 U
    (fun f g => MonoidHom.ext fun h => Subtype.ext (laws.pa f g h))
    (fun f g => MonoidHom.ext fun h => Subtype.ext (laws.pb f g h))
    (fun f g h => Subtype.ext (laws.cyc f g h))
    (fun f g => Subtype.ext (laws.symm f g))
  refine ⟨S,x.val,y.val,hs,?_⟩
  intro f hf
  obtain ⟨ha,hb,hc⟩ := hv f hf
  exact ⟨congrArg Subtype.val ha,congrArg Subtype.val hb,
    commutatorElement_eq_one_iff_commute.mp (congrArg Subtype.val hc)⟩

end Diagram
end Threshold
