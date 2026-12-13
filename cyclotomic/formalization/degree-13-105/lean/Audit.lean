import Cyclo105

noncomputable section
set_option autoImplicit false
open NumberField
open scoped TensorProduct

namespace Cyclo105Audit

/-- A concrete statement without any reference to a tensor-simplex certificate,
    an outer relaxation, or a choice of coordinates for the real hull. -/
theorem concrete :
    let A := 𝓞 (CyclotomicField 105 ℚ)
    let ι : A →ₗ[ℤ] (ℝ ⊗[ℤ] A) := TensorProduct.mk ℤ ℝ A 1
    let P := convexHull ℝ (ι '' {x : A | x ^ 105 = 1})
    let D := fun (k : ℕ) (z : A) => ∃ y ∈ P, (k:ℝ) • y = ι z
    Function.Injective ι ∧
    ∃ z : A, D 13 z ∧
    (∀ a b : ℕ, 0 < a → 0 < b → a+b = 13 →
      ∀ x y : A, D a x → D b y → x+y ≠ z) ∧
    (∀ xs : List A, xs.length = 13 → (∀ x ∈ xs, D 1 x) → xs.sum ≠ z) :=
  ⟨Cyclo105.integer_embedding, Cyclo105.witness, Cyclo105.cyclotomic_degree13⟩

end Cyclo105Audit

#print axioms Tensor105.tensor105_degree13
#print axioms Cyclo105.minpoly_105
#print axioms Cyclo105.dim_105
#print axioms Cyclo105.lattice
#print axioms Cyclo105.column_roots
#print axioms Cyclo105.column_unique
#print axioms Cyclo105.integer_embedding
#print axioms Cyclo105.primitive_witness
#print axioms Cyclo105.cyclotomic_degree13
#print axioms Cyclo105.powers_injective
#print axioms Cyclo105.formula
#print axioms Cyclo105Audit.concrete
