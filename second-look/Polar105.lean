import Cyclo105
import RealFace

/-!
The polar is defined in the real dual of the scalar extension of the full
ring of integers of the 105th cyclotomic field. Its primal polytope is
Cyclo105.polytope O105. The 3,5,7 axes below are ordered differently from
the 3,7,5 convention in the frozen integer lattice certificate.
-/
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 800000
namespace Polar105
open Cyclo105 Tensor105 ParityFace
open scoped TensorProduct

abbrev Space := ℝ ⊗[ℤ] O105
abbrev Dual := Space →ₗ[ℝ] ℝ

def polar : Set Dual := {f | ∀ u ∈ polytope O105, f u ≤ 1}

def clears (d : ℤ) (f : Dual) : Prop :=
  ∀ t : O105, ∃ n : ℤ, (n : ℝ) = d * f (realify O105 t)

def ω : O105 := root105_primitive.toInteger

theorem prim : IsPrimitiveRoot ω 105 := root105_primitive.toInteger_isPrimitiveRoot

def ex : Axis 1 ≃ Fin 3 := Fintype.equivFinOfCardEq (axisSize 1)
def ey : Axis 2 ≃ Fin 5 := Fintype.equivFinOfCardEq (axisSize 2)
def ez : Axis 3 ≃ Fin 7 := Fintype.equivFinOfCardEq (axisSize 3)

def step (i : Fin 3) (j : Fin 5) (k : Fin 7) : O105 :=
  (ω ^ 35) ^ i.val * (ω ^ 15) ^ k.val * (ω ^ 21) ^ j.val

private theorem column_step (u : Fin 105) :
    lattice root105_primitive (col u) =
    step ⟨u.val / 35, by omega⟩ ⟨u.val % 5, by omega⟩ ⟨u.val / 5 % 7, by omega⟩ := by
  rw [lattice_column]
  change ω ^ (rawExp u % 105) = _
  have h : ω ^ (rawExp u % 105) = ω ^ rawExp u := by
    conv_rhs => rw [← Nat.mod_add_div (rawExp u) 105]
    rw [pow_add, pow_mul, prim.pow_eq_one, one_pow, mul_one]
  rw [h]
  unfold rawExp step
  rw [pow_add, pow_add, pow_mul, pow_mul ω 15, pow_mul ω 21]

theorem roots (u : O105) :
    u ^ 105 = 1 ↔ ∃ i j k, step i j k = u := by
  rw [column_roots root105_primitive]
  constructor
  · rintro ⟨v, rfl⟩
    exact ⟨_, _, _, (column_step v).symm⟩
  · rintro ⟨i,j,k,rfl⟩
    let v : Fin 105 := ⟨35*i.val + 5*k.val + j.val, by omega⟩
    refine ⟨v, ?_⟩
    rw [column_step]
    congr 1 <;> apply Fin.ext <;> simp only [v] <;> omega

def coord (f : Dual) : O105 →ₗ[ℤ] ℝ :=
  (f.restrictScalars ℤ).comp (realify O105)

def grid (f : Dual) : Grid 1 2 3 :=
  fun x y z => 1 - coord f (step (ex x) (ey y) (ez z))

theorem pol_iff (f : Dual) : f ∈ polar ↔ ∀ x y z, 0 ≤ grid f x y z := by
  constructor
  · intro hf x y z
    apply sub_nonneg.mpr
    exact hf _ (subset_convexHull ℝ _
      ⟨_,(roots _).2 ⟨ex x,ey y,ez z,rfl⟩,rfl⟩)
  · intro h
    have sub : polytope O105 ⊆ {u | f u ≤ 1} := by
      refine convexHull_min ?_ (convex_halfSpace_le f.isLinear _)
      rintro _ ⟨u, hu, rfl⟩
      obtain ⟨i,j,k,rfl⟩ := (roots u).1 hu
      have hr := sub_nonneg.mp (h (ex.symm i) (ey.symm j) (ez.symm k))
      simpa only [Equiv.apply_symm_apply] using hr
    exact fun _ hu => sub hu

private theorem zero_sum {m : ℕ} {u : O105} (h : IsPrimitiveRoot u m) (hm : 1 < m) :
    ∑ i : Fin m, u ^ i.val = 0 := by
  rw [Fin.sum_univ_eq_sum_range (fun i => u ^ i), h.geom_sum_eq_zero hm]

private theorem sumX (j : Fin 5) (k : Fin 7) :
    ∑ x, step (ex x) j k = 0 := by
  have p : IsPrimitiveRoot (ω ^ 35) 3 := prim.pow (by decide) rfl
  rw [ex.sum_comp (fun i => step i j k)]
  simp only [step, ← Finset.sum_mul, zero_sum p (by decide), zero_mul]

private theorem sumY (i : Fin 3) (k : Fin 7) :
    ∑ y, step i (ey y) k = 0 := by
  have p : IsPrimitiveRoot (ω ^ 21) 5 := prim.pow (by decide) rfl
  rw [ey.sum_comp (fun j => step i j k)]
  simp only [step, ← Finset.mul_sum, zero_sum p (by decide), mul_zero]

private theorem sumZ (i : Fin 3) (j : Fin 5) :
    ∑ z, step i j (ez z) = 0 := by
  have p : IsPrimitiveRoot (ω ^ 15) 7 := prim.pow (by decide) rfl
  rw [ez.sum_comp (fun k => step i j k)]
  simp only [step, ← Finset.sum_mul, ← Finset.mul_sum, zero_sum p (by decide),
    mul_zero, zero_mul]

theorem linesX (f : Dual) (y : Axis 2) (z : Axis 3) :
    ∑ x, grid f x y z = 2 * (↑(1 : ℕ) : ℝ) + 1 := by
  simp only [grid, Finset.sum_sub_distrib, ← map_sum, sumX, map_zero, Finset.sum_const, Finset.card_univ,
    axisSize, nsmul_eq_mul, sub_zero]
  norm_num

theorem linesY (f : Dual) (x : Axis 1) (z : Axis 3) :
    ∑ y, grid f x y z = 2 * (↑(2 : ℕ) : ℝ) + 1 := by
  simp only [grid, Finset.sum_sub_distrib, ← map_sum, sumY, map_zero, Finset.sum_const, Finset.card_univ,
    axisSize, nsmul_eq_mul, sub_zero]
  norm_num

theorem linesZ (f : Dual) (x : Axis 1) (y : Axis 2) :
    ∑ z, grid f x y z = 2 * (↑(3 : ℕ) : ℝ) + 1 := by
  simp only [grid, Finset.sum_sub_distrib, ← map_sum, sumZ, map_zero, Finset.sum_const, Finset.card_univ,
    axisSize, nsmul_eq_mul, sub_zero]
  norm_num

theorem grid_mem {f : Dual} (hf : f ∈ polar) : grid f ∈ poly 1 2 3 :=
  ⟨(pol_iff f).1 hf, linesX f, linesY f, linesZ f⟩

/-- A linear functional is determined by its values on the roots. -/
theorem grid_injective : Function.Injective grid := by
  intro f g h
  have eq₁ (i : Fin 3) (j : Fin 5) (k : Fin 7) :
      coord f (step i j k) = coord g (step i j k) := by
    have hv := congrFun (congrFun (congrFun h (ex.symm i)) (ey.symm j)) (ez.symm k)
    simpa only [grid, Equiv.apply_symm_apply, sub_right_inj] using hv
  have eq₂ (t : O105) : f (realify O105 t) = g (realify O105 t) := by
    change coord f t = coord g t
    obtain ⟨v,rfl⟩ := eval_onto root105_primitive t
    have hv : eval root105_primitive.toInteger v =
        ∑ a : Fin 2, ∑ b : Fin 6, ∑ c : Fin 4,
          (v (place a b c)) • step a.castSucc c.castSucc b.castSucc := by
      simp only [zsmul_eq_mul]
      rfl
    rw [hv]
    simp only [map_sum, map_zsmul, eq₁]
  apply TensorProduct.AlgebraTensorModule.ext
  intro r t
  have hrt : (r ⊗ₜ[ℤ] t : Space) = r • realify O105 t := by
    change r ⊗ₜ[ℤ] t = r • ((1 : ℝ) ⊗ₜ[ℤ] t)
    rw [TensorProduct.smul_tmul', smul_eq_mul, mul_one]
  rw [hrt, map_smul, map_smul, eq₂]

private theorem place_eq (a i : Fin 2) (b k : Fin 6) (c j : Fin 4) :
    place a b c = place i k j ↔ a = i ∧ b = k ∧ c = j := by
  constructor
  · intro he
    obtain ⟨ha,hb,hc⟩ := place_factors a b c
    obtain ⟨hi,hk,hj⟩ := place_factors i k j
    rw [he] at ha hb hc
    exact ⟨Fin.ext (ha.symm.trans hi), Fin.ext (hb.symm.trans hk), Fin.ext (hc.symm.trans hj)⟩
  · rintro ⟨rfl,rfl,rfl⟩
    rfl

def unitVec (i : Fin 2) (j : Fin 4) (k : Fin 6) : Vec 48 :=
  fun u => if u = place i k j then 1 else 0

theorem unit_step (i : Fin 2) (j : Fin 4) (k : Fin 6) :
    lattice root105_primitive (unitVec i j k) = step i.castSucc j.castSucc k.castSucc := by
  change eval ω (unitVec i j k) = _
  have hi : i = 0 ∨ i = 1 := by omega
  rcases hi with rfl | rfl <;> simp [eval, unitVec, step, place_eq, ite_and, ite_mul]

def coeff (p : Grid 1 2 3) : Vec 48 →ₗ[ℤ] ℝ where
  toFun v := ∑ a : Fin 2, ∑ b : Fin 6, ∑ c : Fin 4,
    (v (place a b c) : ℝ) *
      (1 - p (ex.symm a.castSucc) (ey.symm c.castSucc) (ez.symm b.castSucc))
  map_add' v w := by simp [add_mul, Finset.sum_add_distrib]
  map_smul' n v := by simp [zsmul_eq_mul, Finset.mul_sum, mul_assoc]

def liftGrid (p : Grid 1 2 3) : Dual :=
  let φ := (coeff p).comp (lattice root105_primitive).symm.toLinearMap
  TensorProduct.AlgebraTensorModule.lift ((LinearMap.id : ℝ →ₗ[ℝ] ℝ).smulRight φ)

theorem lift_coord (p : Grid 1 2 3) (t : O105) :
    coord (liftGrid p) t = coeff p ((lattice root105_primitive).symm t) := by
  change liftGrid p ((1 : ℝ) ⊗ₜ[ℤ] t) = _
  simp [liftGrid]

theorem lift_on_basis (p : Grid 1 2 3) (i : Fin 2) (j : Fin 4) (k : Fin 6) :
    grid (liftGrid p) (ex.symm i.castSucc) (ey.symm j.castSucc) (ez.symm k.castSucc) =
    p (ex.symm i.castSucc) (ey.symm j.castSucc) (ez.symm k.castSucc) := by
  simp only [grid, Equiv.apply_symm_apply, ← unit_step, lift_coord, LinearEquiv.symm_apply_apply]
  have hi : i = 0 ∨ i = 1 := by omega
  rcases hi with rfl | rfl <;> simp [coeff, unitVec, place_eq, ite_and, ite_mul]

/-- Recover the last entry of a line from its sum. -/
private theorem finish_line {n : ℕ} {A : Type} [Fintype A] (e : A ≃ Fin (n+1))
    (f g : A → ℝ) (hs : ∑ i, f i = ∑ i, g i)
    (h : ∀ i : Fin n, f (e.symm i.castSucc) = g (e.symm i.castSucc)) :
    ∀ x, f x = g x := by
  rw [← e.symm.sum_comp f, ← e.symm.sum_comp g, Fin.sum_univ_castSucc,
    Fin.sum_univ_castSucc (fun i => g (e.symm i))] at hs
  simp_rw [h] at hs
  intro x
  obtain ⟨i,rfl⟩ := e.symm.surjective x
  exact Fin.lastCases (motive := fun j => f (e.symm j) = g (e.symm j))
    (add_left_cancel hs) h i

theorem grid_lift {p : Grid 1 2 3} (hp : p ∈ poly 1 2 3) : grid (liftGrid p) = p := by
  let f := liftGrid p
  funext x y z
  refine finish_line ex (fun t => grid f t y z) (fun t => p t y z)
    ((linesX f y z).trans (hp.2.1 y z).symm) ?_ x
  intro i
  let a := ex.symm i.castSucc
  refine finish_line ey (fun t => grid f a t z) (fun t => p a t z)
    ((linesY f a z).trans (hp.2.2.1 a z).symm) ?_ y
  intro j
  let b := ey.symm j.castSucc
  refine finish_line ez (fun t => grid f a b t) (fun t => p a b t)
    ((linesZ f a b).trans (hp.2.2.2 a b).symm) ?_ z
  exact lift_on_basis p i j

theorem grid_image : grid '' polar = poly 1 2 3 := by
  ext p
  constructor
  · rintro ⟨f, hf, rfl⟩
    exact grid_mem hf
  · intro hp
    exact ⟨liftGrid p, (pol_iff _).2 (by rw [grid_lift hp]; exact hp.1), grid_lift hp⟩

/-- Integral scalings agree in both directions. The converse uses surjectivity
    over the integers of the rectangular lattice basis. -/
theorem clears_iff (d : ℤ) (f : Dual) : clears d f ↔
    ∀ x y z, ∃ n : ℤ, (n : ℝ) = d * grid f x y z := by
  constructor
  · intro hd x y z
    obtain ⟨n,hn⟩ := hd (step (ex x) (ey y) (ez z))
    refine ⟨d - n, ?_⟩
    rw [Int.cast_sub, hn]
    change (d : ℝ) - d * coord f _ = d * (1 - coord f _)
    ring
  intro hs
  have hi (i : Fin 2) (j : Fin 4) (k : Fin 6) :
      ∃ m : ℤ, (m : ℝ) = d * coord f (step i.castSucc j.castSucc k.castSucc) := by
    obtain ⟨n,hn⟩ := hs (ex.symm i.castSucc) (ey.symm j.castSucc) (ez.symm k.castSucc)
    simp only [grid, Equiv.apply_symm_apply] at hn
    refine ⟨d - n, ?_⟩
    rw [Int.cast_sub, hn]
    ring
  choose m hm using hi
  intro t
  obtain ⟨v,rfl⟩ := eval_onto root105_primitive t
  have hv : eval root105_primitive.toInteger v =
      ∑ a : Fin 2, ∑ b : Fin 6, ∑ c : Fin 4,
        (v (place a b c)) • step a.castSucc c.castSucc b.castSucc := by
    simp only [zsmul_eq_mul]
    rfl
  refine ⟨∑ a : Fin 2, ∑ b : Fin 6, ∑ c : Fin 4, v (place a b c) * m a c b, ?_⟩
  change _ = d * coord f (eval root105_primitive.toInteger v)
  rw [hv]
  simp only [Int.cast_sum, Int.cast_mul, hm, map_sum, map_zsmul, Finset.mul_sum]
  simp only [zsmul_eq_mul]
  exact Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
    Finset.sum_congr rfl (fun c _ => by ring)))

private theorem preserves_segment (u v f : Dual) (h : f ∈ openSegment ℝ u v) :
    grid f ∈ openSegment ℝ (grid u) (grid v) := by
  obtain ⟨r,s,hr,hs,hrs,rfl⟩ := h
  refine ⟨r,s,hr,hs,hrs,?_⟩
  funext x y z
  let t := realify O105 (step (ex x) (ey y) (ez z))
  change r * (1 - u t) + s * (1 - v t) = 1 - (r * u t + s * v t)
  linarith only [hrs]

theorem vertex_of_grid {f : Dual} (hp : grid f ∈ (poly 1 2 3).extremePoints ℝ) :
    f ∈ polar.extremePoints ℝ := by
  refine ⟨(pol_iff f).2 hp.1.1, ?_⟩
  intro u hu v hv hseg
  apply grid_injective
  exact hp.2 (grid_mem hu) (grid_mem hv) (preserves_segment u v f hseg)

/-- A polar vertex has no odd integer clearing its values on the full lattice. -/
theorem even_vertex : ∃ f ∈ polar.extremePoints ℝ, ∀ d : ℤ, clears d f → 2 ∣ d := by
  obtain ⟨p,hp,_,he⟩ := obstructed_vertex (a:=1) (b:=2) (c:=3)
    (by decide) (by decide) (by decide)
  have hi : p ∈ grid '' polar := by rw [grid_image]; exact hp.1
  obtain ⟨f,_,rfl⟩ := hi
  exact ⟨f, vertex_of_grid hp, fun d h => he d ((clears_iff d f).1 h)⟩

/-- Nonreflexivity, stated explicitly as failure of integrality in the polar. -/
theorem nonintegral_vertex :
    ∃ f ∈ polar.extremePoints ℝ,
      ∃ t : O105, ¬ ∃ n : ℤ, (n : ℝ) = f (realify O105 t) := by
  obtain ⟨f,hf,h⟩ := even_vertex
  refine ⟨f,hf,?_⟩
  by_contra! hi
  have bad := h 1 (by simpa [clears] using hi)
  exact (by decide : ¬ (2 : ℤ) ∣ 1) bad

end Polar105
#print axioms Polar105.roots
#print axioms Polar105.grid_injective
#print axioms Polar105.grid_image
#print axioms Polar105.clears_iff
#print axioms Polar105.even_vertex
#print axioms Polar105.nonintegral_vertex
