/-
The universal lower bound. The five coordinates of the solution subgroup
are kept as actual elements of G throughout the argument.
-/
import Threshold.Edges
import Threshold.Reduction

namespace Threshold
open Edges

private theorem reduced_bound {G : Type} [Group G] [Finite G] (c : Class3 G)
    (A B C D : Subgroup G) (r : Reduced A B C D) : Holds A B C D := by
  letI := solutionsComm c r
  let d : Diagram A B C D ↥(equations A B C D).ker :=
    { x := { toFun := fun f => f.val.1.val, map_one' := rfl, map_mul' := fun _ _ => rfl }
      y := { toFun := fun f => f.val.2.1.val, map_one' := rfl, map_mul' := fun _ _ => rfl }
      z := { toFun := fun f => f.val.2.2.1.val, map_one' := rfl, map_mul' := fun _ _ => rfl }
      t := { toFun := fun f => f.val.2.2.2.1.val, map_one' := rfl, map_mul' := fun _ _ => rfl }
      k := { toFun := fun f => f.val.2.2.2.2.val, map_one' := rfl, map_mul' := fun _ _ => rfl }
      mx := fun f => f.val.1.property
      my := fun f => f.val.2.1.property
      mz := fun f => f.val.2.2.1.property
      mt := fun f => f.val.2.2.2.1.property
      mk' := fun f => f.val.2.2.2.2.property
      ma := first
      mb := second }
  have sep : d.Separates := by
    intro f g x y z t k
    exact Subtype.ext (Prod.ext (Subtype.ext x) (Prod.ext (Subtype.ext y)
      (Prod.ext (Subtype.ext z) (Prod.ext (Subtype.ext t) (Subtype.ext k)))))
  obtain ⟨S,p,q,hsize,hval⟩ := d.fixed c r
  have hub := d.fiber_upper c r sep S p q hval
  exact finish A B C D (hsize.trans (Nat.mul_le_mul_left _ hub))

/-- In Mathlib, the zeroth term is the whole group. Here the third
term is trivial, i.e. the nilpotency class is at most three. -/
theorem class_three_ingleton {G : Type} [Group G] [Finite G]
    (h : lowerCentralSeries G 3 = ⊥) (A B C D : Subgroup G) : Holds A B C D :=
  by_reduction reduced_bound (class3_iff.mpr h) A B C D

end Threshold
