/-
Minimal-counterexample reductions for the class-three Ingleton inequality.
The induction parameter is the order of the ambient group.
-/
import Threshold.Basic

namespace Threshold

open Subgroup

variable {G : Type} [Group G]

theorem class3_iff : Class3 G ↔ lowerCentralSeries G 3 = ⊥ := by
  constructor
  · intro h
    apply lowerCentralSeries_succ_eq_bot (n := 2)
    exact commutator_le.mpr fun w hw x _ => h w hw x
  · intro h w hw x
    apply mem_center_iff.mpr
    intro y
    apply Eq.symm
    apply commutatorElement_eq_one_iff_mul_comm.mp
    have hmem : ⁅⁅w,x⁆,y⁆ ∈ lowerCentralSeries G 3 :=
      commutator_mem_commutator (commutator_mem_commutator hw (mem_top x)) (mem_top y)
    rwa [h, mem_bot] at hmem

namespace Reduction

private theorem toSubgroup (h : Class3 G) (M : Subgroup G) : Class3 M := by
  have hl := class3_iff.mp h
  letI : Group.IsNilpotent G := nilpotent_iff_lowerCentralSeries.mpr ⟨3, hl⟩
  exact class3_iff.mpr (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mpr
    (M.nilpotencyClass_le.trans (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mp hl)))

private theorem toQuotient (h : Class3 G) (N : Subgroup G) [N.Normal] : Class3 (G ⧸ N) := by
  have hl := class3_iff.mp h
  letI : Group.IsNilpotent G := nilpotent_iff_lowerCentralSeries.mpr ⟨3, hl⟩
  exact class3_iff.mpr (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mpr
    ((nilpotencyClass_quotient_le N).trans (lowerCentralSeries_eq_bot_iff_nilpotencyClass_le.mp hl)))

private theorem card_times_index {H K : Subgroup G} (h : H ≤ K) :
    Nat.card H * H.relIndex K = Nat.card K := by
  simpa only [relIndex_bot_left] using relIndex_mul_relIndex ⊥ H K bot_le h

private theorem card_inter (H K : Subgroup G) :
    Nat.card ↥(H ⊓ K) * H.relIndex K = Nat.card K := by
  simpa only [inf_relIndex_right] using
    card_times_index (show H ⊓ K ≤ K from inf_le_right)

private theorem five (a b c d e u v x y z : ℕ) :
    a*b*c*d*e * (u*v*x*y*z) = (a*u)*(b*v)*(c*x)*(d*y)*(e*z) := by
  ac_rfl

variable [Finite G]

private theorem index_pos (H K : Subgroup G) : 0 < H.relIndex K := by
  have hp := Nat.card_pos (α := K)
  by_contra hn
  have he := card_inter H K
  rw [Nat.eq_zero_of_not_pos hn, Nat.mul_zero] at he
  exact hp.ne he

private theorem index_mono (H : Subgroup G) {K L : Subgroup G} (h : K ≤ L) :
    H.relIndex K ≤ H.relIndex L :=
  relIndex_le_of_le_right h (index_pos H L).ne'

-- For normal N, adjoining N to A has growth factor [N : N ∩ A].
private theorem sup_growth (A N : Subgroup G) [N.Normal] :
    A.relIndex (A ⊔ N) = A.relIndex N := by
  apply Nat.mul_left_cancel (Nat.card_pos (α := A))
  rw [card_times_index (show A ≤ A ⊔ N from le_sup_left),
      ← card_times_index (show N ≤ A ⊔ N from le_sup_right), relIndex_sup_right]
  calc
    Nat.card N * N.relIndex A =
        (Nat.card ↥(A ⊓ N) * A.relIndex N) * N.relIndex A := by rw [card_inter]
    _ = (Nat.card ↥(N ⊓ A) * N.relIndex A) * A.relIndex N := by rw [inf_comm]; ac_rfl
    _ = _ := by rw [card_inter]

private theorem full_growth (A N K : Subgroup G) [N.Normal] (h : N ≤ K) :
    A.relIndex ((A ⊔ N) ⊓ K) = A.relIndex (A ⊔ N) := by
  refine le_antisymm (index_mono A inf_le_left) ?_
  rw [sup_growth]
  exact index_mono A (le_inf le_sup_right h)

omit [Finite G] in
private theorem growth (A V K : Subgroup G) (h : A ≤ V) :
    Nat.card ↥(V ⊓ K) = Nat.card ↥(A ⊓ K) * A.relIndex (V ⊓ K) := by
  have e : A ⊓ (V ⊓ K) = A ⊓ K := by rw [← inf_assoc, inf_eq_left.mpr h]
  simpa only [e] using (card_inter A (V ⊓ K)).symm


variable {A B C D : Subgroup G}

omit [Finite G] in
private theorem flipAB (h : Holds B A C D) : Holds A B C D := by
  simpa only [Holds, inf_comm, inf_left_comm, inf_assoc,
    Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h

omit [Finite G] in
private theorem flipCD (h : Holds A B D C) : Holds A B C D := by
  simpa only [Holds, inf_comm, inf_left_comm, inf_assoc,
    Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h

-- When adjoining N to A, one pair grows fully. The other two pay for the triples.
private theorem shrinkA (N : Subgroup G) [N.Normal]
    (whereN : N ≤ A ∨ N ≤ B ∨ N ≤ C ∨ N ≤ D)
    (h : Holds (A ⊔ N) B C D) : Holds A B C D := by
  let V := A ⊔ N
  have ha : A ≤ V := le_sup_left
  let r := fun K : Subgroup G => A.relIndex (V ⊓ K)
  have mono : Monotone r := fun _ _ hk => index_mono A (inf_le_inf_left V hk)
  have bound : A.relIndex V * r (B ⊓ C) * r (B ⊓ D) ≤ r B * r C * r D := by
    have full : ∀ K, N ≤ K → r K = A.relIndex V := fun K => full_growth A N K
    rcases whereN with hA | hB | hC | hD
    · have allone : ∀ K, r K = 1 := fun K => relIndex_eq_one.mpr
        (le_trans inf_le_left (sup_le le_rfl hA))
      rw [relIndex_eq_one.mpr (show V ≤ A from sup_le le_rfl hA)]
      simp only [allone, le_refl]
    · rw [full B hB]
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (mono inf_le_right)) (mono inf_le_right)
    · rw [full C hC, Nat.mul_comm (r B)]
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (mono inf_le_left)) (mono inf_le_right)
    · rw [full D hD, Nat.mul_comm (r B * r C), ← Nat.mul_assoc,
        Nat.mul_right_comm (A.relIndex V) (r (B ⊓ C))]
      exact Nat.mul_le_mul (Nat.mul_le_mul_left _ (mono inf_le_left)) (mono inf_le_right)
  change Holds V B C D at h
  unfold Holds at h ⊢
  rw [inf_assoc V B C, inf_assoc V B D, growth A V B ha, growth A V C ha,
    growth A V D ha, growth A V (B ⊓ C) ha, growth A V (B ⊓ D) ha,
    ← card_times_index ha] at h
  apply Nat.le_of_mul_le_mul_right _
    (Nat.mul_pos (Nat.mul_pos (index_pos A V) (index_pos A (V ⊓ (B ⊓ C))))
      (index_pos A (V ⊓ (B ⊓ D))))
  apply le_trans (Nat.mul_le_mul_left _ bound)
  simpa only [r, inf_assoc, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h

private theorem shrinkC (N : Subgroup G) [N.Normal] (ha : N ≤ A) (hb : N ≤ B)
    (h : Holds A B (C ⊔ N) D) : Holds A B C D := by
  let V := C ⊔ N
  have hc : C ≤ V := le_sup_left
  have full (K : Subgroup G) (hk : N ≤ K) :
      Nat.card ↥(K ⊓ V) = Nat.card ↥(K ⊓ C) * C.relIndex V := by
    rw [inf_comm K V, growth C V K hc, full_growth C N K hk, inf_comm K C]
  change Holds A B V D at h
  unfold Holds at h ⊢
  rw [full A ha, full B hb, growth C V D hc, full (A ⊓ B) (le_inf ha hb)] at h
  apply Nat.le_of_mul_le_mul_right _ (Nat.mul_pos (index_pos C V) (index_pos C V))
  have bound := Nat.mul_le_mul_right (C.relIndex V)
    (index_mono C (show V ⊓ D ≤ V from inf_le_left))
  apply le_trans _ (Nat.mul_le_mul_left _ bound)
  simpa only [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using h


-- Pulling back from a quotient multiplies each of the ten orders by |ker f|.
omit [Finite G] in
private theorem pullback {Q : Type} [Group Q] (f : G →* Q) (hf : Function.Surjective f)
    {P R S T : Subgroup Q} (h : Holds P R S T) :
    Holds (P.comap f) (R.comap f) (S.comap f) (T.comap f) := by
  have scale (K : Subgroup Q) : Nat.card ↥(K.comap f) = Nat.card K * Nat.card f.ker := by
    have hker : f.ker ≤ K.comap f := by
      intro x hx
      rw [mem_comap, MonoidHom.mem_ker.mp hx]
      exact K.one_mem
    rw [← card_times_index hker, relIndex_ker, map_comap_eq_self_of_surjective hf,
      Nat.mul_comm]
  unfold Holds at h ⊢
  let k := Nat.card f.ker
  have hh := Nat.mul_le_mul_right (k*k*k*k*k) h
  rw [five, five] at hh
  simpa only [← comap_inf, scale, k] using hh

private theorem quotient_step (N : Subgroup G) [N.Normal]
    (whereN : N ≤ A ∨ N ≤ B ∨ N ≤ C ∨ N ≤ D)
    (h : ∀ P R S T : Subgroup (G ⧸ N), Holds P R S T) : Holds A B C D := by
  let f := QuotientGroup.mk' N
  have all := pullback f (QuotientGroup.mk_surjective (s := N))
    (h (A.map f) (B.map f) (C.map f) (D.map f))
  have ke : f.ker = N := QuotientGroup.ker_mk' _
  simp only [comap_map_eq, ke] at all
  apply shrinkA N whereN
  apply flipAB
  apply shrinkA N (.inr (.inl le_sup_right))
  apply flipAB
  apply shrinkC N le_sup_right le_sup_right
  apply flipCD
  apply shrinkC N le_sup_right le_sup_right
  exact flipCD all

-- Intersecting with M loses exactly the relative index M.relIndex H on H.
omit [Finite G] in
private theorem restriction (M : Subgroup G)
    (h : Holds (A.comap M.subtype) (B.comap M.subtype) (C.comap M.subtype) (D.comap M.subtype))
    (cost : M.relIndex (A ⊓ B) * M.relIndex (A ⊓ C) * M.relIndex (A ⊓ D) *
      M.relIndex (B ⊓ C) * M.relIndex (B ⊓ D) ≤
      M.relIndex A * M.relIndex B * M.relIndex (C ⊓ D) *
        M.relIndex (A ⊓ B ⊓ C) * M.relIndex (A ⊓ B ⊓ D)) : Holds A B C D := by
  have scale (K : Subgroup G) : Nat.card ↥(K.comap M.subtype) * M.relIndex K = Nat.card K := by
    rw [← card_map_of_injective M.subtype_injective, map_comap_eq, M.range_subtype]
    exact card_inter M K
  unfold Holds at h ⊢
  simp only [← comap_inf] at h
  have hh := Nat.mul_le_mul h cost
  rw [five, five] at hh
  simpa only [scale] using hh


private def HasPair (A B C D M : Subgroup G) : Prop :=
  (A ≤ M ∧ B ≤ M) ∨ (A ≤ M ∧ C ≤ M) ∨ (A ≤ M ∧ D ≤ M) ∨
  (B ≤ M ∧ C ≤ M) ∨ (B ≤ M ∧ D ≤ M) ∨ (C ≤ M ∧ D ≤ M)

private theorem subgroup_step (M : Subgroup G) (pair : HasPair A B C D M)
    (h : ∀ P R S T : Subgroup M, Holds P R S T) : Holds A B C D := by
  apply restriction M (h _ _ _ _)
  have extend (n : ℕ) (U : Subgroup G) : n ≤ n * M.relIndex U :=
    Nat.le_mul_of_pos_right n (index_pos M U)
  apply le_trans _ (extend _ _)
  apply le_trans _ (extend _ _)
  apply le_trans _ (extend _ _)
  have left {H : Subgroup G} (hH : H ≤ M) (K : Subgroup G) :
      M.relIndex (H ⊓ K) = 1 := relIndex_eq_one.mpr (inf_le_left.trans hH)
  have right {H : Subgroup G} (hH : H ≤ M) (K : Subgroup G) :
      M.relIndex (K ⊓ H) = 1 := relIndex_eq_one.mpr (inf_le_right.trans hH)
  have payA (K : Subgroup G) :
      M.relIndex (A ⊓ K) ≤ M.relIndex A * M.relIndex B :=
    (index_mono M inf_le_left).trans (extend _ _)
  have payB (K : Subgroup G) :
      M.relIndex (B ⊓ K) ≤ M.relIndex A * M.relIndex B :=
    (index_mono M inf_le_left).trans (Nat.le_mul_of_pos_left _ (index_pos M A))
  rcases pair with ⟨ha,hb⟩ | ⟨ha,hc⟩ | ⟨ha,hd⟩ | ⟨hb,hc⟩ | ⟨hb,hd⟩ | ⟨hc,hd⟩
  · simp only [left ha, left hb, one_mul]
    exact (show 1 ≤ M.relIndex A from index_pos M A).trans (extend _ _)
  · simpa only [left ha, right hc, one_mul, mul_one] using payB D
  · simpa only [left ha, right hd, one_mul, mul_one] using payB C
  · simpa only [left hb, right hb, right hc, one_mul, mul_one] using payA D
  · simpa only [left hb, right hb, right hd, one_mul, mul_one] using payA C
  · simpa only [right hc, right hd, one_mul, mul_one] using payA B


private theorem reduce
    (smaller : ∀ {L : Type} [Group L] [Finite L], Nat.card L < Nat.card G → Class3 L →
      ∀ P R S T : Subgroup L, Holds P R S T)
    (h : Class3 G) (bad : ¬ Holds A B C D) : Reduced A B C D := by
  have trivial (U : Subgroup G)
      (inc : U ≤ A ∨ U ≤ B ∨ U ≤ C ∨ U ≤ D) : TrivialCenter U := by
    intro x hx hz
    by_contra hne
    let N := U ⊓ center G
    have nbot : N ≠ ⊥ := by
      intro he
      have hmem : x ∈ N := ⟨hx,hz⟩
      exact hne (mem_bot.mp (he ▸ hmem))
    letI : N.Normal := by
      constructor
      intro n hn g
      rw [mem_center_iff.mp hn.2 g, mul_assoc, mul_inv_cancel, mul_one]
      exact hn
    have sizable : 1 < Nat.card N := by
      exact Nat.lt_of_le_of_ne Nat.card_pos (fun he => nbot (card_eq_one.mp he.symm))
    have lt : Nat.card (G ⧸ N) < Nat.card G :=
      (lt_mul_of_one_lt_right Nat.card_pos sizable).trans_eq
        (card_eq_card_quotient_mul_card_subgroup N).symm
    apply bad
    apply quotient_step N _ (smaller lt (toQuotient h N))
    rcases inc with hA | hB | hC | hD
    · exact .inl (inf_le_left.trans hA)
    · exact .inr (.inl (inf_le_left.trans hB))
    · exact .inr (.inr (.inl (inf_le_left.trans hC)))
    · exact .inr (.inr (.inr (inf_le_left.trans hD)))
  have generates (M : Subgroup G) (hp : HasPair A B C D M) : M = ⊤ := by
    by_contra hne
    have lt : Nat.card M < Nat.card G :=
      (lt_mul_of_one_lt_right Nat.card_pos (one_lt_index_of_ne_top hne)).trans_eq
        M.card_mul_index
    exact bad (subgroup_step M hp (smaller lt (toSubgroup h M)))
  exact {
    ca := trivial A (.inl le_rfl)
    cb := trivial B (.inr (.inl le_rfl))
    cc := trivial C (.inr (.inr (.inl le_rfl)))
    cd := trivial D (.inr (.inr (.inr le_rfl)))
    ab := generates _ (.inl ⟨le_sup_left,le_sup_right⟩)
    ac := generates _ (.inr (.inl ⟨le_sup_left,le_sup_right⟩))
    ad := generates _ (.inr (.inr (.inl ⟨le_sup_left,le_sup_right⟩)))
    bc := generates _ (.inr (.inr (.inr (.inl ⟨le_sup_left,le_sup_right⟩))))
    bd := generates _ (.inr (.inr (.inr (.inr (.inl ⟨le_sup_left,le_sup_right⟩)))))
    cdgen := generates _ (.inr (.inr (.inr (.inr (.inr ⟨le_sup_left,le_sup_right⟩)))))
  }

end Reduction

theorem by_reduction
    (step : ∀ {G : Type} [Group G] [Finite G], Class3 G →
      ∀ (A B C D : Subgroup G), Reduced A B C D → Holds A B C D)
    {G : Type} [Group G] [Finite G] (h : Class3 G) (A B C D : Subgroup G) :
    Holds A B C D := by
  suffices ∀ (n : ℕ) {L : Type} [Group L] [Finite L], Nat.card L = n → Class3 L →
      ∀ P R S T : Subgroup L, Holds P R S T from this _ rfl h A B C D
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro L _ _ hsize hL P R S T
    by_contra bad
    apply bad
    apply step hL
    apply Reduction.reduce _ hL bad
    intro K _ _ lt
    exact ih _ (lt.trans_eq hsize) rfl

end Threshold
