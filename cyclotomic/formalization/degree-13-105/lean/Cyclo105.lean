import Mathlib.NumberTheory.NumberField.Cyclotomic.Basic
import Mathlib.Analysis.Convex.Combination
import Mathlib.LinearAlgebra.TensorProduct.Tower
import Tensor105

/-!
The tensor simplex, the positive 105th roots, and a primitive hole of degree 13.
The imported Tensor105 file is an unchanged copy of the finite certificate.
-/

noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 800000

open NumberField Tensor105
open scoped TensorProduct

namespace Cyclo105

/-- CRT in the exponent convention 35 a + 15 b + 21 c, not a table of roots. -/
def rawExp (j : Fin 105) : ℕ :=
  35 * (j.val / 35) + 15 * (j.val / 5 % 7) + 21 * (j.val % 5)

def index (i : Fin 105) : Fin 105 :=
  ⟨35 * (2*i.val % 3) + 5 * (i.val % 7) + i.val % 5, by omega⟩

def order : Fin 105 ≃ Fin 105 where
  toFun j := ⟨rawExp j % 105, by omega⟩
  invFun := index
  left_inv := by change ∀ j, index ⟨rawExp j % 105, _⟩ = j; decide +kernel
  right_inv := by change ∀ i, (⟨rawExp (index i) % 105, _⟩ : Fin 105) = i; decide +kernel

/-- Lexicographic coordinates on the rectangular basis. -/
def place (a : Fin 2) (b : Fin 6) (c : Fin 4) : Fin 48 :=
  ⟨24*a.val + 4*b.val + c.val, by omega⟩

theorem place_factors : ∀ (a : Fin 2) (b : Fin 6) (c : Fin 4),
    (place a b c).val / 24 = a.val ∧ (place a b c).val / 4 % 6 = b.val ∧
    (place a b c).val % 4 = c.val := by decide +kernel

section Domain

variable {R : Type*} [CommRing R] [IsDomain R]

theorem simplex_eval {n : ℕ} {z : R} (hz : IsPrimitiveRoot z (n+1))
    (hn : 0 < n) {j : ℕ} (hj : j < n+1) :
    (∑ i : Fin n, (simplex (n+1) j i.val : R) * z ^ i.val) = z ^ j := by
  by_cases h : j = n
  · subst j
    have hp : z ^ n = -∑ i ∈ Finset.range n, z ^ i :=
      hz.pow_sub_one_eq (by omega)
    rw [hp, ← Fin.sum_univ_eq_sum_range (fun i => z ^ i)]
    simp [simplex]
  · let r : Fin n := ⟨j, by omega⟩
    rw [Finset.sum_eq_single r]
    · simp [simplex, h, r]
    · intro i _ hi
      have hn' : j ≠ i.val := fun e => hi (Fin.ext e.symm)
      simp [simplex, h, hn']
    · simp

/-- The linear map uses only integer coefficients, without clearing a determinant. -/
def eval (z : R) : Vec 48 →ₗ[ℤ] R where
  toFun x := ∑ a : Fin 2, ∑ b : Fin 6, ∑ c : Fin 4,
    (x (place a b c) : R) * ((z ^ 35) ^ a.val * (z ^ 15) ^ b.val * (z ^ 21) ^ c.val)
  map_add' x y := by simp [add_mul, Finset.sum_add_distrib]
  map_smul' n x := by
    simp [zsmul_eq_mul, Finset.mul_sum, mul_assoc]

theorem eval_column {z : R} (hz : IsPrimitiveRoot z 105) (j : Fin 105) :
    eval z (col j) = z ^ (order j).val := by
  have hA : IsPrimitiveRoot (z ^ 35) 3 := hz.pow (by decide) rfl
  have hB : IsPrimitiveRoot (z ^ 15) 7 := hz.pow (by decide) rfl
  have hC : IsPrimitiveRoot (z ^ 21) 5 := hz.pow (by decide) rfl
  have hcol (a : Fin 2) (b : Fin 6) (c : Fin 4) :
      col j (place a b c) = simplex 3 (j.val / 35) a.val *
        simplex 7 (j.val / 5 % 7) b.val * simplex 5 (j.val % 5) c.val := by
    obtain ⟨ha,hb,hc⟩ := place_factors a b c
    simp only [col,ha,hb,hc]
  have hred : z ^ (order j).val = z ^ rawExp j := by
    change z ^ (rawExp j % 105) = _
    conv_rhs => rw [← Nat.mod_add_div (rawExp j) 105]
    rw [pow_add, pow_mul, hz.pow_eq_one, one_pow, mul_one]
  rw [hred]
  unfold rawExp
  rw [pow_add, pow_add, pow_mul, pow_mul z 15, pow_mul z 21,
    ← simplex_eval (n:=2) hA (by decide) (show j.val / 35 < 2+1 by omega),
    ← simplex_eval (n:=6) hB (by decide) (show j.val / 5 % 7 < 6+1 by omega),
    ← simplex_eval (n:=4) hC (by decide) (show j.val % 5 < 4+1 by omega)]
  simp only [eval, LinearMap.coe_mk, AddHom.coe_mk, hcol, Int.cast_mul, Finset.sum_mul]
  apply Finset.sum_congr rfl; intro a _
  conv_rhs => lhs; rw [Finset.mul_sum]
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl; intro b _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl; intro c _
  ring

end Domain


section Identification

variable {K : Type*} [Field K] [CharZero K] [IsCyclotomicExtension {105} ℚ K]
  {ζ : K} (hζ : IsPrimitiveRoot ζ 105)

omit [IsCyclotomicExtension {105} ℚ K] in
include hζ in
theorem minpoly_105 : Polynomial.cyclotomic 105 ℤ = minpoly ℤ ζ :=
  Polynomial.cyclotomic_eq_minpoly hζ (by decide)

theorem dim_105 : hζ.integralPowerBasis.dim = 48 :=
  hζ.integralPowerBasis_dim.trans (by decide +kernel)

/-- All powers occur by CRT. In particular the image contains an **integral**
    power basis of the full ring of integers, not just a rational basis. -/
theorem eval_onto : Function.Surjective (eval hζ.toInteger) := by
  let P := hζ.integralPowerBasis
  let φ := eval hζ.toInteger
  intro x
  change x ∈ LinearMap.range φ
  rw [← P.basis.sum_repr x]
  refine Submodule.sum_mem _ (fun i _ => Submodule.smul_mem _ _ ?_)
  have hd : P.dim = 48 := dim_105 hζ
  let u : Fin 105 := ⟨i.val, by omega⟩
  refine ⟨col (order.symm u), ?_⟩
  change eval hζ.toInteger _ = P.basis i
  rw [eval_column hζ.toInteger_isPrimitiveRoot, order.apply_symm_apply, P.basis_eq_pow]
  simp only [P, IsPrimitiveRoot.integralPowerBasis_gen, u]

theorem eval_one_to_one : Function.Injective (eval hζ.toInteger) := by
  letI : NumberField K := IsCyclotomicExtension.numberField {105} ℚ K
  let b := hζ.integralPowerBasis.basis.reindex (finCongr (dim_105 hζ))
  exact IsNoetherian.injective_of_surjective_of_injective
    b.equivFun.symm.toLinearMap _ b.equivFun.symm.injective (eval_onto hζ)

/-- The required integral change of basis. -/
def lattice : Vec 48 ≃ₗ[ℤ] 𝓞 K :=
  LinearEquiv.ofBijective (eval hζ.toInteger) ⟨eval_one_to_one hζ, eval_onto hζ⟩

theorem lattice_column (j : Fin 105) :
    lattice hζ (col j) = hζ.toInteger ^ (order j).val :=
  eval_column hζ.toInteger_isPrimitiveRoot j

theorem column_roots (x : 𝓞 K) :
    x ^ 105 = 1 ↔ ∃ j : Fin 105, lattice hζ (col j) = x := by
  constructor
  · intro hx
    obtain ⟨i,hi,h⟩ := hζ.toInteger_isPrimitiveRoot.eq_pow_of_pow_eq_one hx
    refine ⟨order.symm ⟨i,hi⟩, ?_⟩
    rw [lattice_column, order.apply_symm_apply]
    exact h
  · rintro ⟨j,rfl⟩
    rw [lattice_column, ← pow_mul, mul_comm, pow_mul, hζ.toInteger_isPrimitiveRoot.pow_eq_one,
      one_pow]

theorem column_unique : Function.Injective (fun j => lattice hζ (col j)) := by
  intro i j h
  simp only [lattice_column] at h
  exact order.injective (Fin.ext (hζ.toInteger_isPrimitiveRoot.pow_inj
    (order i).isLt (order j).isLt h))

end Identification


section RealGeometry

variable {A : Type*} [CommRing A]

/-- The canonical lattice map into scalar extension, not evaluation in a
    single complex embedding. -/
def realify (A : Type*) [CommRing A] : A →ₗ[ℤ] (ℝ ⊗[ℤ] A) :=
  TensorProduct.mk ℤ ℝ A 1

/-- Convex hull of **all** the positive roots, not just primitive ones. -/
def polytope (A : Type*) [CommRing A] : Set (ℝ ⊗[ℤ] A) :=
  convexHull ℝ ((realify A) '' {x : A | x ^ 105 = 1})

def lies (k : ℕ) (x : A) : Prop :=
  ∃ y ∈ polytope A, (k:ℝ) • y = realify A x

/-- Scalar extension of an integer cut, realized as a real linear functional. -/
def extend (g : A →+ ℤ) : (ℝ ⊗[ℤ] A) →ₗ[ℝ] ℝ :=
  (TensorProduct.AlgebraTensorModule.rid ℤ ℝ ℝ).toLinearMap.comp
    (TensorProduct.AlgebraTensorModule.map (LinearMap.id : ℝ →ₗ[ℝ] ℝ) g.toIntLinearMap)

theorem extend_apply (g : A →+ ℤ) (x : A) : extend g (realify A x) = (g x : ℝ) := by
  change TensorProduct.AlgebraTensorModule.rid ℤ ℝ ℝ ((1:ℝ) ⊗ₜ[ℤ] g x) = _
  rw [TensorProduct.AlgebraTensorModule.rid_tmul, zsmul_eq_mul, mul_one]

/-- The ambient space does not identify two different lattice points. -/
theorem realify_injective (e : Vec 48 ≃ₗ[ℤ] A) : Function.Injective (realify A) := by
  intro x y he
  apply e.symm.injective
  funext i
  let g : A →+ ℤ := {
    toFun := fun z => e.symm z i
    map_zero' := by simp
    map_add' := by intros; simp
  }
  have h := congrArg (extend g) he
  rw [extend_apply, extend_apply] at h
  exact Int.cast_injective (α := ℝ) h

theorem integer_cut (g : A →+ ℤ) (c : ℤ) (hg : ∀ x : A, x ^ 105 = 1 → g x ≤ c)
    {k : ℕ} {x : A} (hx : lies k x) : g x ≤ (k:ℤ) * c := by
  obtain ⟨y,hy,he⟩ := hx
  have hh : polytope A ⊆ {w | extend g w ≤ (c:ℝ)} := by
    refine convexHull_min ?_ (convex_halfSpace_le (extend g).isLinear _)
    rintro w ⟨z,hz,rfl⟩
    change extend g (realify A z) ≤ _
    rw [extend_apply]
    exact_mod_cast hg z hz
  have ht : extend g y ≤ (c:ℝ) := hh hy
  have hv : (g x : ℝ) ≤ (k:ℝ) * (c:ℝ) := by
    rw [← extend_apply, ← he, map_smul, smul_eq_mul]
    exact mul_le_mul_of_nonneg_left ht (Nat.cast_nonneg _)
  exact_mod_cast hv

theorem sum_marked : (∑ i : Fin 26, col (sel i)) = (2 : ℕ) • hole := by
  funext t
  have hx := halfSum t
  simp only [vsum, List.map_map, Function.comp_def] at hx
  rw [← List.sum_toFinset _ (List.nodup_finRange 26), List.toFinset_finRange] at hx
  simp only [Finset.sum_apply, Pi.smul_apply, nsmul_eq_mul]
  exact hx

/-- The average of the 26 marked vertices lies in the real convex hull. -/
theorem average (e : Vec 48 ≃ₗ[ℤ] A) (h : ∀ j, (e (col j)) ^ 105 = 1) :
    lies 13 (e hole) := by
  let w (i : Fin 26) := realify A (e (col (sel i)))
  have hw : ∑ i : Fin 26, w i = (2:ℝ) • realify A (e hole) := by
    unfold w
    rw [← map_sum, ← map_sum, sum_marked, map_nsmul, map_nsmul, two_smul ℕ, two_smul ℝ]
  refine ⟨∑ i : Fin 26, (1/26:ℝ) • w i, ?_, ?_⟩
  · apply (convex_convexHull ℝ _).sum_mem
    · intros; norm_num
    · norm_num
    · intro i _
      exact subset_convexHull ℝ _ ⟨e (col (sel i)), h (sel i), rfl⟩
  · rw [← Finset.smul_sum, hw, smul_smul, smul_smul]
    norm_num

theorem vsum_eq (xs : List (Vec 48)) : vsum xs = xs.sum := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [sumCons, ih, List.sum_cons]
    rfl

theorem transport (e : Vec 48 ≃ₗ[ℤ] A)
    (h : ∀ x, x ^ 105 = 1 ↔ ∃ j, e (col j) = x) {k : ℕ} {x : A} (hx : lies k x) :
    Outer col k (e.symm x) := by
  intro f hf c hc
  let g : A →+ ℤ := {
    toFun := fun a => f (e.symm a)
    map_zero' := by rw [map_zero]; exact zeroAdd f hf
    map_add' := fun a b => by rw [map_add]; exact hf _ _
  }
  apply integer_cut g c _ hx
  intro a ha
  obtain ⟨j,rfl⟩ := (h a).mp ha
  change f (e.symm (e (col j))) ≤ c
  rw [e.symm_apply_apply]
  exact hc j

def PrimitiveThirteen (h : A) : Prop :=
  lies 13 h ∧
  (∀ a b : ℕ, 0 < a → 0 < b → a+b = 13 →
    ∀ x y : A, lies a x → lies b y → x+y ≠ h) ∧
  (∀ xs : List A, xs.length = 13 → (∀ z ∈ xs, lies 1 z) → xs.sum ≠ h)

theorem primitive_of_equiv (e : Vec 48 ≃ₗ[ℤ] A)
    (h : ∀ x, x ^ 105 = 1 ↔ ∃ j, e (col j) = x) : PrimitiveThirteen (e hole) := by
  refine ⟨average e (fun j => (h _).mpr ⟨j,rfl⟩), ?_, ?_⟩
  · intro a b ha hb hab x y hx hy hxy
    have ht := tensor105_degree13.2.1 a b ha hb hab _ _
      (transport e h hx) (transport e h hy)
    apply ht
    change e.symm x + e.symm y = hole
    rw [← map_add, hxy, e.symm_apply_apply]
  · intro xs hl hs hsum
    apply tensor105_degree13.2.2 (xs.map e.symm) (by simpa)
    · intro z hz
      obtain ⟨x,hx,rfl⟩ := List.mem_map.mp hz
      exact transport e h (hs x hx)
    · rw [vsum_eq, ← map_list_sum, hsum, e.symm_apply_apply]

end RealGeometry


section Result

/-- Uniform over all realizations of the 105th cyclotomic extension of ℚ. -/
theorem primitive_witness {K : Type*} [Field K] [CharZero K]
    [IsCyclotomicExtension {105} ℚ K] {ζ : K} (hζ : IsPrimitiveRoot ζ 105) :
    PrimitiveThirteen (lattice hζ hole) :=
  primitive_of_equiv (lattice hζ) (column_roots hζ)

/-- An explicit formula, phrased purely in roots of unity. -/
theorem witness_double {K : Type*} [Field K] [CharZero K]
    [IsCyclotomicExtension {105} ℚ K] {ζ : K} (hζ : IsPrimitiveRoot ζ 105) :
    2 * lattice hζ hole =
      ∑ i : Fin 26, hζ.toInteger ^ (order (sel i)).val := by
  simp only [← lattice_column hζ, ← map_sum, sum_marked, map_add, two_smul, two_mul]

abbrev K105 := CyclotomicField 105 ℚ
abbrev O105 := 𝓞 K105
def root105 : K105 := IsCyclotomicExtension.zeta 105 ℚ K105
theorem root105_primitive : IsPrimitiveRoot root105 105 :=
  IsCyclotomicExtension.zeta_spec 105 ℚ K105

def witness : O105 := lattice root105_primitive hole

theorem integer_embedding : Function.Injective (realify O105) :=
  realify_injective (lattice root105_primitive)

theorem cyclotomic_degree13 : PrimitiveThirteen witness :=
  primitive_witness root105_primitive

theorem cyclotomic_formula :
    2 * witness = ∑ i : Fin 26, root105_primitive.toInteger ^ (order (sel i)).val :=
  witness_double root105_primitive

/-- Exponents of the selected vertices, with no CRT or tensor notation. -/
def powers : Vector (Fin 105) 26 :=
  #v[21, 42, 15, 30, 24, 39, 33, 48, 98, 29, 44, 80, 95, 26, 47, 41, 62, 49, 43, 58, 31, 52, 46, 67, 40, 55]

theorem power_table : ∀ i : Fin 26, order (sel i) = powers[i] := by decide +kernel

theorem powers_injective : Function.Injective (fun i : Fin 26 => powers[i]) := by
  intro i j h
  change powers[i] = powers[j] at h
  rw [← power_table i, ← power_table j] at h
  exact marked_injective (order.injective h)

theorem formula :
    2 * witness = ∑ i : Fin 26, root105_primitive.toInteger ^ powers[i].val := by
  simpa only [power_table] using cyclotomic_formula

end Result
end Cyclo105
