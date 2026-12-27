/-
The exact class of the binary compressed example.
Three differences of a zero-sum array vanish by summing over a binary cube.
-/
import Threshold.ExampleGroup

namespace Threshold.Binary

def diff (k : P) (x : R) := x + tr k x

theorem diff_add (k : P) (x y : R) : diff k (x+y) = diff k x + diff k y := by
  simp only [diff, tr_add]
  abel

private def cube (a b c t : P) : P :=
  scale t.1 a + scale t.2.1 b + scale t.2.2 c

private theorem cube_add (a b c s t : P) :
    cube a b c (s+t) = cube a b c s + cube a b c t := by
  simp only [cube, Prod.fst_add, Prod.snd_add, scale_add]
  abel

-- An injective cube enumerates P. Otherwise a kernel translation pairs equal summands.
private theorem cube_sum (x : R) (hx : aug x = 0) (a b c i : P) :
    ∑ t : P, x (i + cube a b c t) = 0 := by
  by_cases hinj : Function.Injective (cube a b c)
  · let e := Equiv.ofBijective (cube a b c) ⟨hinj, Finite.surjective_of_injective hinj⟩
    exact (Equiv.sum_comp (e.trans (Equiv.addLeft i)) x).trans hx
  · simp only [Function.Injective, not_forall] at hinj
    obtain ⟨s,t,he,hn⟩ := hinj
    let d := s+t
    have hd : cube a b c d = 0 := by rw [show d = s+t from rfl,cube_add,he,twiceP]
    have nd : d ≠ 0 := by
      intro h
      exact hn (add_right_cancel (show s+t = t+t by rw [twiceP]; exact h))
    apply Finset.sum_involution (fun j _ => j+d)
    · intro j _
      simp only [cube_add, hd, add_zero, twiceF]
    · intro j _ _ hj
      exact nd (add_left_cancel (show j+d = j+0 by rw [add_zero]; exact hj))
    · intro j _
      exact Finset.mem_univ _
    · intro j _
      simp [add_assoc]

private theorem sumF (f : F → F) : ∑ i, f i = f 0 + f 1 :=
  Fin.sum_univ_two f

theorem third_diff (x : R) (hx : aug x = 0) (a b c : P) :
    diff a (diff b (diff c x)) = 0 := by
  funext i
  have h := cube_sum x hx a b c i
  simp only [Fintype.sum_prod_type, sumF, cube, scale_zero, scale_one, add_zero,
    zero_add, add_assoc] at h
  simpa only [diff, Pi.add_apply, tr, add_assoc, Pi.zero_apply] using h


private theorem bracket_mul (a b : G) : ⁅a,b⁆ * (b*a) = a*b := by
  rw [commutatorElement_def]
  group

@[simp] theorem bracket_k (a b : G) : (⁅a,b⁆ : G).k = 0 := by
  have h := congrArg G.k (bracket_mul a b)
  apply add_right_cancel (b := b.k + a.k)
  simpa only [mul_k, zero_add, add_comm a.k b.k] using h

private theorem diff_pair {x y t : R} {k l : P}
    (h : t + (y + tr l x) = x + tr k y) : t = diff l x + diff k y := by
  calc
    t = x + tr k y + (y + tr l x) := by rw [← h, add_assoc, twiceR, add_zero]
    _ = diff l x + diff k y := by unfold diff; abel

theorem bracket_x (a b : G) : (⁅a,b⁆ : G).x = diff b.k a.x + diff a.k b.x := by
  apply diff_pair
  simpa only [mul_x, bracket_k, tr_origin] using congrArg G.x (bracket_mul a b)

theorem bracket_y (a b : G) : (⁅a,b⁆ : G).y = diff b.k a.y + diff a.k b.y := by
  apply diff_pair
  simpa only [mul_y, bracket_k, tr_origin] using congrArg G.y (bracket_mul a b)

@[simp] theorem diff_zero (x : R) : diff 0 x = 0 := by simp [diff]

theorem constant_x (a b c : G) (k : P) :
    diff k (⁅⁅a,b⁆,c⁆ : G).x = 0 := by
  rw [bracket_x, bracket_k, diff_zero, add_zero, bracket_x, diff_add, diff_add,
      third_diff a.x a.hx, third_diff b.x b.hx, add_zero]

theorem constant_y (a b c : G) (k : P) :
    diff k (⁅⁅a,b⁆,c⁆ : G).y = 0 := by
  rw [bracket_y, bracket_k, diff_zero, add_zero, bracket_y, diff_add, diff_add,
      third_diff a.y a.hy, third_diff b.y b.hy, add_zero]

private theorem is_const {x : R} (hx : ∀ k, diff k x = 0) (i : P) : x i = x 0 := by
  have h := congrFun (hx i) 0
  simp only [diff, Pi.add_apply, tr, zero_add, Pi.zero_apply] at h
  exact add_left_cancel (h.trans (twiceF (x 0)).symm)

private theorem scalar_pair {x y : R} (hx : ∀ k, diff k x = 0) (hy : aug y = 0) :
    (beta x y).1 = 0 := by
  simp only [beta, Prod.fst_sum, line, is_const hx]
  rw [← Finset.mul_sum]
  change x 0 * aug y = 0
  rw [hy, mul_zero]

private theorem central {a : G} (hk : a.k = 0) (hx : a.x = 0)
    (hy : a.y = 0) (hz : a.z.1 = 0) (b : G) : ⁅a,b⁆ = 1 := by
  apply commutatorElement_eq_one_iff_mul_comm.mpr
  apply G.ext <;> simp [hk, hx, hy, shear_fixed hz, add_comm]

private theorem fourth_central (a b c : G) (d e : G) :
    ⁅⁅⁅⁅a,b⁆,c⁆,d⁆,e⁆ = 1 := by
  let t : G := ⁅⁅a,b⁆,c⁆
  have ht : t.k = 0 := bracket_k _ _
  have hx : ∀ k, diff k t.x = 0 := constant_x a b c
  have hy : ∀ k, diff k t.y = 0 := constant_y a b c
  have ux : (⁅t,d⁆ : G).x = 0 := by rw [bracket_x, ht, diff_zero, hx, add_zero]
  have uy : (⁅t,d⁆ : G).y = 0 := by rw [bracket_y, ht, diff_zero, hy, add_zero]
  apply central (bracket_k t d) ux uy
  have eq := congrArg (fun g => G.z g) (bracket_mul t d)
  have tr_y : tr d.k t.y = t.y :=
    add_left_cancel ((hy d.k).trans (twiceR t.y).symm)
  simp only [mul_z, mul_y, bracket_k, ux, beta_zero, add_zero, shear_zero, ht,
    tr_origin, tr_y, beta_swap d.x t.y] at eq
  have eq' := congrArg Prod.fst eq
  simp only [Prod.fst_add, shear_fst, scalar_pair hx d.hy, scalar_pair hy d.hx,
    add_zero] at eq'
  exact add_right_cancel (show (⁅t,d⁆ : G).z.1 + (d.z.1 + t.z.1) =
      0 + (d.z.1 + t.z.1) by rw [eq', zero_add, add_comm])

private theorem upperFour {H : Type} [Group H]
    (hh : ∀ a b c d e : H, ⁅⁅⁅⁅a,b⁆,c⁆,d⁆,e⁆ = 1) : lowerCentralSeries H 4 = ⊥ := by
  have hall : upperCentralSeries H 4 = ⊤ := by
    apply eq_top_iff.mpr
    intro a _
    exact fun b c d e => hh a b c d e
  letI : Group.IsNilpotent H := ⟨⟨4,hall⟩⟩
  exact lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mpr
    (upperCentralSeries_eq_top_iff_nilpotencyClass_le.mp hall)


theorem class_le : lowerCentralSeries G 4 = ⊥ := upperFour fourth_central

-- Two directional differences of an edge leave the constant array one.
private def u : P := (1,0,0)
private def v : P := (0,1,0)
private def w : P := (0,0,1)
private def edge := mark 0 + mark u
private theorem edge_sum : aug edge = 0 := by simp [edge]

private def horizontal : G := ⟨edge,0,0,0,edge_sum,map_zero _⟩
private def vertical : G := ⟨0,edge,0,0,map_zero _,edge_sum⟩
private def translation (k : P) : G := ⟨0,0,0,k,map_zero _,map_zero _⟩
private def third : G := ⁅⁅horizontal,translation v⁆,translation w⁆

private theorem third_one (i : P) : third.x i = 1 := by
  rw [is_const (x := third.x) (constant_x _ _ _) i]
  rw [third, bracket_x, bracket_k, diff_zero, add_zero, bracket_x,
    show horizontal.k = 0 from rfl, diff_zero, add_zero]
  change diff w (diff v edge) 0 = 1
  decide

private theorem nonzero_pair : beta third.x edge ≠ 0 := by
  rw [edge, beta_swap, beta_add, beta_mark, beta_mark, third_one, third_one]
  decide

private theorem fourth_ne : ⁅third,vertical⁆ ≠ 1 := by
  intro he
  have hz := congrArg G.z (commutatorElement_eq_one_iff_mul_comm.mp he)
  have h0 : third.k = 0 := bracket_k _ _
  rw [mul_z, mul_z, h0, show vertical.k = 0 from rfl, show vertical.x = 0 from rfl,
    show vertical.z = 0 from rfl, show vertical.y = edge from rfl] at hz
  simp only [shear_zero, tr_origin, beta_zero, add_zero, zero_add] at hz
  exact nonzero_pair (add_left_cancel (hz.trans (add_zero third.z).symm))

theorem class_gt : lowerCentralSeries G 3 ≠ ⊥ := by
  intro h
  have hm : ⁅third,vertical⁆ ∈ lowerCentralSeries G 3 :=
    Subgroup.commutator_mem_commutator
      (Subgroup.commutator_mem_commutator
        (Subgroup.commutator_mem_commutator (Subgroup.mem_top horizontal)
          (Subgroup.mem_top (translation v))) (Subgroup.mem_top (translation w)))
      (Subgroup.mem_top vertical)
  rw [h, Subgroup.mem_bot] at hm
  exact fourth_ne hm

end Threshold.Binary
