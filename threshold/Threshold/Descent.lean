/-
Class three and the Ingleton inequality. Lemma 3 of manuscript 002.
-/
import Threshold.Fiber
import Mathlib.GroupTheory.FiniteAbelian.Duality

namespace Threshold

private lemma productCard {G : Type} [CommGroup G] (I M : Subgroup G) :
    Nat.card I * Nat.card M = Nat.card ↥(I ⊓ M) * Nat.card ↥(I ⊔ M) := by
  have h (A B : Subgroup G) : Nat.card ↥(A ⊓ B) * A.relIndex B = Nat.card B := by
    simpa only [Subgroup.relIndex_bot_left, bot_inf_eq] using
      (⊥ : Subgroup G).relIndex_inf_mul_relIndex A B
  have hi := h I (I ⊔ M)
  rw [inf_eq_left.mpr le_sup_left, Subgroup.relIndex_sup_left] at hi
  calc
    _ = Nat.card I * (Nat.card ↥(I ⊓ M) * I.relIndex M) := by rw [h]
    _ = Nat.card ↥(I ⊓ M) * (Nat.card I * I.relIndex M) := mul_left_comm ..
    _ = _ := by rw [hi]

private lemma rangeKerCard {G H : Type} [Group G] [Group H] (q : G →* H) :
    Nat.card q.range * Nat.card q.ker = Nat.card G := by
  rw [← Subgroup.index_ker, Subgroup.index_mul_card]

-- The finite cyclic group of order n supplies all characters needed at one step.
private lemma enoughCyclic (n : ℕ) [NeZero n] :
    HasEnoughRootsOfUnity (Multiplicative (ZMod n)) n where
  prim := by
    refine ⟨Multiplicative.ofAdd 1, IsPrimitiveRoot.iff_orderOf.mpr ?_⟩
    rw [orderOf_ofAdd_eq_addOrderOf, ZMod.addOrderOf_one]
  cyc := by
    letI : IsCyclic (Multiplicative (ZMod n))ˣ :=
      isCyclic_of_injective (Units.coeHom _) Units.val_injective
    infer_instance

variable {L Z : Type} [CommGroup L] [Finite L] [CommGroup Z]

-- Evaluate the characters in the image of q. This realizes the first index bound.
private lemma evaluationBound {F J M : Type} [CommGroup F] [Finite F]
    [CommGroup J] [Finite J] [CommMonoid M] [HasEnoughRootsOfUnity M (Monoid.exponent J)]
    (q : J →* (F →* Mˣ)) :
    Nat.card F ≤ Nat.card q.range * Nat.card q.range.subtype.flip.ker := by
  letI : Finite q.range := Finite.of_surjective _ q.rangeRestrict_surjective
  letI : HasEnoughRootsOfUnity M (Monoid.exponent q.range) :=
    HasEnoughRootsOfUnity.of_dvd M (MonoidHom.exponent_dvd q.rangeRestrict_surjective)
  obtain ⟨e⟩ := CommGroup.monoidHom_mulEquiv_of_hasEnoughRootsOfUnity q.range M
  let t := q.range.subtype.flip
  rw [← rangeKerCard t]
  exact Nat.mul_le_mul_right _ (Nat.card_le_card_of_injective
    (fun x : t.range => e x.val) (e.injective.comp t.range.subtype_injective))

private lemma characterStep {M : Type} [CommMonoid M]
    (F : Subgroup L) (J K : Subgroup (L →* Z)) [Finite J]
    [HasEnoughRootsOfUnity M (Monoid.exponent J)]
    (hK : K ≤ J) (hz : ∀ w ∈ K, ∀ f ∈ F, w f = 1)
    (α : L → (L →* Z)) (ha : ∀ f ∈ F, α f ∈ J)
    (U : L → L → (L →* Z))
    (pa : ∀ f g, α (f * g) = α f * α g * U f g)
    (cyc : ∀ f g h, U f g h * U g h f * U h f g = 1)
    (χ : Z →* Mˣ) (w : J) (f : F) (hne : χ (w.val f) ≠ 1) :
    ∃ (F' : Subgroup L) (J' : Subgroup (L →* Z)) (r : ℕ),
      F' ≤ F ∧ K ≤ J' ∧ (∀ x ∈ F', α x ∈ J') ∧ Nat.card J' < Nat.card J ∧
      Nat.card J = r * Nat.card J' ∧ Nat.card F ≤ r * (r * Nat.card F') := by
  let q : J →* (F →* Mˣ) :=
    MonoidHom.mk' (fun v : J => χ.comp (v.val.comp F.subtype)) (by
      intro v u
      apply MonoidHom.ext
      intro x
      exact map_mul χ (v.val x) (u.val x))
  let J' := q.ker.map J.subtype
  have hJ' : J' ≤ J := by
    rintro _ ⟨v, _, rfl⟩
    exact v.property
  have hlt : Nat.card J' < Nat.card J := by
    by_contra! hc
    have hw : w.val ∈ J' := (Subgroup.eq_of_le_of_card_ge hJ' hc).symm ▸ w.property
    obtain ⟨v, hv, heq⟩ := Subgroup.mem_map.mp hw
    have hvw : v = w := Subtype.ext heq
    subst v
    exact hne (DFunLike.congr_fun (MonoidHom.mem_ker.mp hv) f)
  have hK' : K ≤ J' := by
    intro u hu
    refine ⟨⟨u, hK hu⟩, MonoidHom.mem_ker.mpr ?_, rfl⟩
    apply MonoidHom.ext
    intro x
    change χ (u x) = 1
    rw [hz u hu x x.property, map_one]
  let P := q.range.subtype.flip.ker
  have hkill (x : P) (u : L →* Z) (hu : u ∈ J) : χ (u x.val) = 1 :=
    DFunLike.congr_fun (MonoidHom.mem_ker.mp x.property) (q.rangeRestrict ⟨u, hu⟩)
  have hu (x y : F) : U x y ∈ J := by
    have h := ha _ (F.mul_mem x.property y.property)
    rw [pa] at h
    exact (J.mul_mem_cancel_left (J.mul_mem (ha _ x.property) (ha _ y.property))).mp h
  -- The cyclic identity makes the second map multiplicative on P.
  let a : P →* q.range :=
    MonoidHom.mk' (fun x : P => q.rangeRestrict ⟨α x.val, ha _ x.val.property⟩) (by
      intro x y
      apply Subtype.ext
      apply MonoidHom.ext
      intro z
      change χ (α (x.val.val * y.val.val) z) = χ (α x.val z) * χ (α y.val z)
      have hc := congrArg χ (cyc x.val y.val z)
      rw [map_mul, map_mul, hkill x _ (hu y.val z), hkill y _ (hu z x.val),
        mul_one, mul_one, map_one] at hc
      rw [pa, MonoidHom.mul_apply, MonoidHom.mul_apply, map_mul, map_mul, hc, mul_one])
  let inc := F.subtype.comp P.subtype
  let F' := a.ker.map inc
  refine ⟨F', J', Nat.card q.range, ?_, hK', ?_, hlt, ?_, ?_⟩
  · rintro _ ⟨x, _, rfl⟩
    exact x.val.property
  · rintro _ ⟨x, hx, rfl⟩
    refine ⟨⟨α x.val, ha _ x.val.property⟩, MonoidHom.mem_ker.mpr ?_, rfl⟩
    exact congrArg Subtype.val (MonoidHom.mem_ker.mp hx)
  · rw [show Nat.card J' = Nat.card q.ker from
        Subgroup.card_map_of_injective J.subtype_injective, rangeKerCard]
  · letI : Finite q.range := Finite.of_surjective _ q.rangeRestrict_surjective
    refine (evaluationBound q).trans (Nat.mul_le_mul_left _ ?_)
    have hinc : Function.Injective inc := F.subtype_injective.comp P.subtype_injective
    change Nat.card P ≤ _
    rw [← rangeKerCard a, show Nat.card F' = Nat.card a.ker from
      Subgroup.card_map_of_injective hinc]
    exact Nat.mul_le_mul_right _ a.range.card_le_card_group

variable [Finite Z]

-- K is a fixed subgroup of characters already trivial on the initial F.
private lemma descentAux (F : Subgroup L) (J K : Subgroup (L →* Z))
    (hK : K ≤ J) (hz : ∀ w ∈ K, ∀ f ∈ F, w f = 1)
    (α : L → (L →* Z)) (ha : ∀ f ∈ F, α f ∈ J)
    (U : L → L → (L →* Z))
    (pa : ∀ f g, α (f * g) = α f * α g * U f g)
    (cyc : ∀ f g h, U f g h * U g h f * U h f g = 1) :
    ∃ (S : Set L) (v : L →* Z),
      Nat.card F * Nat.card K ≤ Nat.card J ^ 2 * Nat.card S ∧
      ∀ f ∈ S, f ∈ F ∧ α f = v ∧ v f = 1 := by
  classical
  letI : Finite (L →* Z) := Finite.of_injective DFunLike.coe DFunLike.coe_injective
  induction hn : Nat.card J using Nat.strong_induction_on generalizing F J with
  | h n ih =>
    subst n
    by_cases hstop : ∀ w ∈ J, ∀ f ∈ F, w f = 1
    · let a := fun x : F => (⟨α x, ha _ x.property⟩ : J)
      obtain ⟨v, hv⟩ := largeFiber a
      let T : Set F := {x | a x = v}
      refine ⟨Subtype.val '' T, v.val, ?_, ?_⟩
      · rw [Nat.card_image_of_injective Subtype.val_injective]
        calc
          _ ≤ (Nat.card J * Nat.card T) * Nat.card J :=
            Nat.mul_le_mul hv (Subgroup.card_le_of_le hK)
          _ = _ := by ring
      · rintro _ ⟨x, hx, rfl⟩
        exact ⟨x.property, congrArg Subtype.val (show a x = v from hx),
          hstop _ v.property _ x.property⟩
    push Not at hstop
    obtain ⟨w, hw, f, hf, hne⟩ := hstop
    let M := Multiplicative (ZMod (Monoid.exponent Z * Monoid.exponent J))
    letI : HasEnoughRootsOfUnity M (Monoid.exponent Z * Monoid.exponent J) :=
      enoughCyclic _
    letI : HasEnoughRootsOfUnity M (Monoid.exponent Z) :=
      HasEnoughRootsOfUnity.of_dvd M (dvd_mul_right _ (Monoid.exponent J))
    letI : HasEnoughRootsOfUnity M (Monoid.exponent J) :=
      HasEnoughRootsOfUnity.of_dvd M (dvd_mul_left _ (Monoid.exponent Z))
    obtain ⟨χ, hχ⟩ := CommGroup.exists_apply_ne_one_of_hasEnoughRootsOfUnity Z M hne
    obtain ⟨F', J', r, hF', hK', ha', hlt, hr, hcost⟩ :=
      characterStep F J K hK hz α ha U pa cyc χ ⟨w, hw⟩ ⟨f, hf⟩ hχ
    have hz' : ∀ u ∈ K, ∀ x ∈ F', u x = 1 := fun u hu x hx => hz u hu x (hF' hx)
    obtain ⟨S, v, hcard, hS⟩ := ih _ hlt F' J' hK' hz' ha' rfl
    refine ⟨S, v, ?_, fun x hx => ⟨hF' (hS x hx).1, (hS x hx).2⟩⟩
    calc
      _ ≤ r * (r * Nat.card F') * Nat.card K := Nat.mul_le_mul_right _ hcost
      _ = r ^ 2 * (Nat.card F' * Nat.card K) := by ring
      _ ≤ r ^ 2 * (Nat.card J' ^ 2 * Nat.card S) := Nat.mul_le_mul_left _ hcard
      _ = _ := by rw [hr]; ring

/-- Lemma 3. A single common value of α and β vanishes on a large fiber. -/
theorem descent (V₁ V₂ : Subgroup (L →* Z)) (α β : L → (L →* Z))
    (ha : ∀ f, α f ∈ V₁) (hb : ∀ f, β f ∈ V₂)
    (a0 : α 1 = 1) (b0 : β 1 = 1)
    (U : L → L → (L →* Z))
    (pa : ∀ f g, α (f * g) = α f * α g * U f g)
    (pb : ∀ f g, β (f * g) = β f * β g * U f g)
    (cyc : ∀ f g h, U f g h * U g h f * U h f g = 1)
    (symm : ∀ f g, α f g * (β f g)⁻¹ = α g f * (β g f)⁻¹) :
    ∃ (S : Set L) (v : L →* Z),
      Nat.card L ≤ Nat.card V₁ * Nat.card V₂ * Nat.card S ∧
      ∀ f ∈ S, α f = v ∧ β f = v ∧ v f = 1 := by
  letI : Finite (L →* Z) := Finite.of_injective DFunLike.coe DFunLike.coe_injective
  let Δ : L →* (L →* Z) :=
    { toFun := fun f => α f * (β f)⁻¹
      map_one' := by simp [a0, b0]
      map_mul' := by
        intro f g
        rw [pa, pb, mul_inv_rev, ← mul_assoc, mul_inv_cancel_right, mul_inv_rev]
        ac_rfl }
  let I := V₁ ⊓ V₂
  let K := I ⊓ Δ.range
  have heq (f : L) (hf : f ∈ Δ.ker) : α f = β f :=
    mul_inv_eq_one.mp (MonoidHom.mem_ker.mp hf)
  have hi (f : L) (hf : f ∈ Δ.ker) : α f ∈ I :=
    ⟨ha f, by rw [heq f hf]; exact hb f⟩
  -- Symmetry shows that I ∩ range Δ is already trivial on ker Δ.
  have hz : ∀ w ∈ K, ∀ f ∈ Δ.ker, w f = 1 := by
    rintro _ ⟨_, x, rfl⟩ f hf
    exact (symm x f).trans (DFunLike.congr_fun (MonoidHom.mem_ker.mp hf) x)
  obtain ⟨S, v, hcard, hS⟩ := descentAux Δ.ker I K inf_le_left hz α hi U pa cyc
  refine ⟨S, v, ?_, ?_⟩
  · have hsup : I ⊔ Δ.range ≤ V₁ ⊔ V₂ := by
      refine sup_le (inf_le_left.trans le_sup_left) ?_
      rintro _ ⟨x, rfl⟩
      have h₁ : V₁ ≤ V₁ ⊔ V₂ := le_sup_left
      have h₂ : V₂ ≤ V₁ ⊔ V₂ := le_sup_right
      exact (V₁ ⊔ V₂).mul_mem (h₁ (ha x)) (h₂ (V₂.inv_mem (hb x)))
    apply Nat.le_of_mul_le_mul_right _ (Nat.card_pos (α := K))
    calc
      _ = Nat.card Δ.range * (Nat.card Δ.ker * Nat.card K) := by
        rw [← mul_assoc, rangeKerCard]
      _ ≤ Nat.card Δ.range * (Nat.card I ^ 2 * Nat.card S) := Nat.mul_le_mul_left _ hcard
      _ = Nat.card I * (Nat.card I * Nat.card Δ.range) * Nat.card S := by ring
      _ = Nat.card I * (Nat.card K * Nat.card ↥(I ⊔ Δ.range)) * Nat.card S := by
        rw [productCard I Δ.range]
      _ ≤ Nat.card I * (Nat.card K * Nat.card ↥(V₁ ⊔ V₂)) * Nat.card S :=
        Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _
          (Subgroup.card_le_of_le hsup)))
      _ = (Nat.card I * Nat.card ↥(V₁ ⊔ V₂)) * Nat.card S * Nat.card K := by ring
      _ = _ := by rw [productCard V₁ V₂]
  · intro f hf
    obtain ⟨hker, hva, hvf⟩ := hS f hf
    exact ⟨hva, (heq f hker).symm.trans hva, hvf⟩

end Threshold
