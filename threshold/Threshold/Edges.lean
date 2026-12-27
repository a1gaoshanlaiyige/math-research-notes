/-
Linear constraints in the abelianization (§2). Their target is a
product of images. We use only a bound, never joint surjectivity.
-/
import Threshold.LastFiber

namespace Threshold

variable {G : Type} [Group G] {A B C D : Subgroup G}

abbrev Edges (A B C D : Subgroup G) :=
  ↥(A ⊓ B) × ↥(A ⊓ C) × ↥(B ⊓ C) × ↥(A ⊓ D) × ↥(B ⊓ D)

namespace Edges

def r₁ (f : Edges A B C D) : G := f.1.val * f.2.1.val * f.2.2.2.1.val⁻¹
def r₂ (f : Edges A B C D) : G := f.1.val * f.2.2.1.val⁻¹ * f.2.2.2.2.val⁻¹

theorem r₁mem (f : Edges A B C D) : r₁ f ∈ A :=
  A.mul_mem (A.mul_mem f.1.property.1 f.2.1.property.1) (A.inv_mem f.2.2.2.1.property.1)
theorem r₂mem (f : Edges A B C D) : r₂ f ∈ B :=
  B.mul_mem (B.mul_mem f.1.property.2 (B.inv_mem f.2.2.1.property.1)) (B.inv_mem f.2.2.2.2.property.1)

def equations (A B C D : Subgroup G) :
    Edges A B C D →* Abelianization G × Abelianization G where
  toFun f := (Abelianization.of (r₁ f), Abelianization.of (r₂ f))
  map_one' := by simp [r₁,r₂]
  map_mul' f g := by
    apply Prod.ext <;>
      simp only [r₁,r₂,Prod.fst_mul, Prod.snd_mul, Subgroup.coe_mul, map_mul,map_inv,mul_inv_rev] <;>
      ac_rfl

private theorem kernel_iff (w : G) : Abelianization.of w = 1 ↔ w ∈ W G := by
  rw [← MonoidHom.mem_ker, Abelianization.ker_of]
  rfl

theorem first (f : (equations A B C D).ker) : r₁ f.val ∈ W G :=
  (kernel_iff _).mp (congrArg Prod.fst (MonoidHom.mem_ker.mp f.property))

theorem second (f : (equations A B C D).ker) : r₂ f.val ∈ W G :=
  (kernel_iff _).mp (congrArg Prod.snd (MonoidHom.mem_ker.mp f.property))

private theorem edges_comm (c : Class3 G) {H K : Subgroup G} (h : TrivialCenter H)
    (k : TrivialCenter K) (gen : H ⊔ K = ⊤) (x y : ↥(H ⊓ K)) : x * y = y * x := by
  apply Subtype.ext
  apply commutatorElement_eq_one_iff_mul_comm.mp
  apply winter c h k gen (Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _))
  · rw [commutatorElement_def]
    exact H.mul_mem (H.mul_mem (H.mul_mem x.property.1 y.property.1)
      (H.inv_mem x.property.1)) (H.inv_mem y.property.1)
  · rw [commutatorElement_def]
    exact K.mul_mem (K.mul_mem (K.mul_mem x.property.2 y.property.2)
      (K.inv_mem x.property.2)) (K.inv_mem y.property.2)

def solutionsComm (c : Class3 G) (r : Reduced A B C D) :
    CommGroup (equations A B C D).ker :=
  { (inferInstance : Group (equations A B C D).ker) with
    mul_comm := fun f g => Subtype.ext (Prod.ext
      (edges_comm c r.ca r.cb r.ab f.val.1 g.val.1) (Prod.ext
      (edges_comm c r.ca r.cc r.ac f.val.2.1 g.val.2.1) (Prod.ext
      (edges_comm c r.cb r.cc r.bc f.val.2.2.1 g.val.2.2.1) (Prod.ext
      (edges_comm c r.ca r.cd r.ad f.val.2.2.2.1 g.val.2.2.2.1)
      (edges_comm c r.cb r.cd r.bd f.val.2.2.2.2 g.val.2.2.2.2))))) }

private theorem count_hom {X Y : Type} [Group X] [Group Y] (φ : X →* Y) :
    Nat.card X = Nat.card φ.range * Nat.card φ.ker := by
  rw [Subgroup.card_eq_card_quotient_mul_card_subgroup φ.ker,
      Nat.card_congr (QuotientGroup.quotientKerEquivRange φ).toEquiv]

private abbrev image (A : Subgroup G) :=
  (Abelianization.of.restrict A).range

theorem vertex_card (A : Subgroup G) :
    Nat.card A = Nat.card (image A) * Nat.card ↥(W G ⊓ A) := by
  let π := Abelianization.of.restrict A
  let e : ↥π.ker ≃ ↥(W G ⊓ A) :=
    { toFun := fun a => ⟨a.val.val,(kernel_iff _).mp (MonoidHom.mem_ker.mp a.property),
                          a.val.property⟩
      invFun := fun a => ⟨⟨a.val,a.property.2⟩, MonoidHom.mem_ker.mpr ((kernel_iff _).mpr a.property.1)⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }
  exact (count_hom π).trans (congrArg (Nat.card π.range * ·) (Nat.card_congr e))

private theorem range_bound [Finite G] (A B C D : Subgroup G) :
    Nat.card (equations A B C D).range ≤ Nat.card (image A) * Nat.card (image B) := by
  have le : (equations A B C D).range ≤ (image A).prod (image B) := by
    rintro _ ⟨f,rfl⟩
    exact ⟨⟨⟨r₁ f,r₁mem f⟩,rfl⟩,⟨⟨r₂ f,r₂mem f⟩,rfl⟩⟩
  letI : Finite (Abelianization G) :=
    Finite.of_surjective Abelianization.of (QuotientGroup.mk_surjective (s:=_root_.commutator G))
  have h := Subgroup.card_le_of_le le
  rwa [Nat.card_congr ((image A).prodEquiv (image B)).toEquiv,Nat.card_prod] at h

theorem finish [Finite G] (A B C D : Subgroup G)
    (h : Nat.card (equations A B C D).ker ≤ Nat.card ↥(W G ⊓ A) * Nat.card ↥(W G ⊓ B) *
        (Nat.card ↥(C ⊓ D) * Nat.card ↥(A ⊓ B ⊓ C) * Nat.card ↥(A ⊓ B ⊓ D))) :
    Holds A B C D := by
  have e := (count_hom (equations A B C D)).le.trans (Nat.mul_le_mul (range_bound A B C D) h)
  simp only [Edges,Nat.card_prod] at e
  unfold Holds
  rw [vertex_card A,vertex_card B]
  exact le_trans (le_of_eq (by ac_rfl)) (le_trans e (le_of_eq (by ac_rfl)))

end Edges
end Threshold
