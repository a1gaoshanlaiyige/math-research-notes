/-
Centralizers in class three, §2.
-/
import Threshold.Model

namespace Threshold

variable {G : Type} [Group G] {H K : Subgroup G}

private lemma bracket_mem {x y : G} (hx : x ∈ H) (hy : y ∈ H) : ⁅x,y⁆ ∈ H := by
  rw [commutatorElement_def]
  exact H.mul_mem (H.mul_mem (H.mul_mem hx hy) (H.inv_mem hx)) (H.inv_mem hy)

private lemma mul_right_formula (x y z : G) :
    ⁅x,y * z⁆ = ⁅x,y⁆ * (y * ⁅x,z⁆ * y⁻¹) := by
  simp only [commutatorElement_def]
  group

private lemma w_mul_right (h : Class3 G) {w : G} (hw : w ∈ W G) (y z : G) :
    ⁅w,y * z⁆ = ⁅w,y⁆ * ⁅w,z⁆ := by
  have hc : Commute y ⁅w,z⁆ := Subgroup.mem_center_iff.mp (h w hw z) y
  rw [mul_right_formula, hc.mul_inv_cancel]

theorem wcomm (c : Class3 G) {w v : G} (hw : w ∈ W G) (hv : v ∈ W G) :
    Commute w v := by
  let φ : G →* G := {
    toFun := fun x => ⁅w,x⁆
    map_one' := commutatorElement_one_right _
    map_mul' := w_mul_right c hw }
  have hk : W G ≤ φ.ker := by
    apply Subgroup.commutator_le.mpr
    intro x _ y _
    rw [MonoidHom.mem_ker, map_commutatorElement]
    exact commutatorElement_eq_one_iff_mul_comm.mpr (Subgroup.mem_center_iff.mp (c w hw y) _)
  exact commutatorElement_eq_one_iff_commute.mp (hk hv)

theorem wvertex (c : Class3 G) {H : Subgroup G} (e : TrivialCenter H) {w x : G}
    (hw : w ∈ W G) (wh : w ∈ H) (hx : x ∈ H) : Commute w x :=
  commutatorElement_eq_one_iff_commute.mp (e _ (bracket_mem wh hx) (c w hw x))

theorem wcentral (c : Class3 G) (eh : TrivialCenter H) (gen : H ⊔ K = ⊤)
    {x : G} (hx : x ∈ W G) (hh : x ∈ H) (comm : ∀ y ∈ K, Commute x y) : x = 1 := by
  have hle : H ⊔ K ≤ Subgroup.centralizer ({x} : Set G) := by
    refine sup_le (fun y hy => ?_) (fun y hy => ?_)
    · exact Subgroup.mem_centralizer_singleton_iff.mpr (wvertex c eh hx hh hy).symm.eq
    · exact Subgroup.mem_centralizer_singleton_iff.mpr (comm y hy).symm.eq
  rw [gen] at hle
  exact eh _ hh (Subgroup.mem_center_iff.mpr fun y =>
    Subgroup.mem_centralizer_singleton_iff.mp (hle (Subgroup.mem_top y)))

theorem winter (c : Class3 G) {H K : Subgroup G} (eh : TrivialCenter H) (ek : TrivialCenter K)
    (gen : H ⊔ K = ⊤) {x : G} (hx : x ∈ W G) (hh : x ∈ H) (hk : x ∈ K) : x = 1 :=
  wcentral c eh gen hx hh (fun _ hy => wvertex c ek hx hk hy)

end Threshold
