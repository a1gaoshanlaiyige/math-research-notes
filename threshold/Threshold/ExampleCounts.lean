/-
The four subgroups and all factors of the group Ingleton ratio.
-/
import Threshold.ExampleGroup

namespace Threshold.Binary

-- Positive powers suffice for inversion in a finite group.
private def subgroup (p : G → Prop) (e : p 1)
    (mul : ∀ a b, p a → p b → p (a*b)) : Subgroup G where
  carrier := p
  one_mem' := e
  mul_mem' := mul _ _
  inv_mem' := by
    intro a ha
    have hp (n : ℕ) : p (a ^ n) := by
      induction n with
      | zero => rwa [pow_zero]
      | succ n ih => rw [pow_succ]; exact mul _ _ ih ha
    have eq : a ^ (orderOf a - 1) * a = 1 := by
      rw [← pow_succ, Nat.sub_add_cancel (orderOf_pos a), pow_orderOf_eq_one]
    rw [inv_eq_of_mul_eq_one_left eq]
    exact hp _

def step (k : P) := mark 0 + tr k (mark 0)

@[simp] theorem step_zero : step 0 = 0 := by simp [step]

@[simp] theorem aug_step (k : P) : aug (step k) = 0 := by simp [step]

theorem step_add (k l : P) : step k + tr k (step l) = step (k+l) := by
  rw [step, step, step, tr_add, tr_tr, ← add_assoc, add_assoc (mark 0), twiceR, add_zero]

theorem shift_zero {k : P} (h : step k = 0) : k = 0 := by
  by_contra hn
  have e := congrFun h 0
  simp [step, tr, mark, hn] at e

def A := subgroup (fun a => a.y = 0 ∧ a.z = 0) (by simp)
  (by intro a b ha hb; simp [ha.1, ha.2, hb.1, hb.2])

def B := subgroup (fun a => a.x = 0 ∧ a.z = 0) (by simp)
  (by intro a b ha hb; simp [ha.1, ha.2, hb.1, hb.2])

-- These are the coordinate equations for the two displaced subgroups.
def C := subgroup (fun a => a.x = step a.k ∧ a.z = beta (mark 0) a.y)
  (by simp) (by
    intro a b ha hb
    constructor
    · simp only [mul_x, mul_k, ha.1, hb.1, step_add]
    · simp only [mul_z, mul_y, ha.1, ha.2, hb.2, step, beta_add, beta_add', beta_tr]
      rw [← add_assoc, add_right_comm _ (shear _ _), add_assoc, twiceV, add_zero])

def D := subgroup (fun a => a.y = step a.k ∧ a.z = beta a.x (tr a.k (mark 0)))
  (by simp) (by
    intro a b ha hb
    constructor
    · simp only [mul_y, mul_k, ha.1, hb.1, step_add]
    · simp only [mul_z, mul_x, mul_k, ha.2, hb.1, hb.2, step, tr_add, tr_tr, beta_add', beta_add]
      rw [← tr_tr a.k b.k (mark 0), beta_tr, ← add_assoc, cancelV, add_comm])

theorem memA {a : G} : a ∈ A ↔ a.y = 0 ∧ a.z = 0 := Iff.rfl
theorem memB {a : G} : a ∈ B ↔ a.x = 0 ∧ a.z = 0 := Iff.rfl
theorem memC {a : G} : a ∈ C ↔ a.x = step a.k ∧ a.z = beta (mark 0) a.y := Iff.rfl
theorem memD {a : G} : a ∈ D ↔ a.y = step a.k ∧ a.z = beta a.x (tr a.k (mark 0)) :=
  Iff.rfl

def start : aug.ker →+ F :=
  AddMonoidHom.mk' (fun x => x.val 0) (by intro _ _; rfl)

theorem cardStart : Nat.card start.ker = 64 := by
  have h : Function.Surjective start := by
    intro a
    rcases binary a with rfl | rfl
    · exact ⟨0, map_zero _⟩
    · let k : P := (1,0,0)
      refine ⟨⟨step k, aug_step k⟩, ?_⟩
      change step k 0 = 1
      simp [step, tr, mark, k]
  have he := card_ker start h
  rw [cardJ] at he
  omega

private theorem count {L : Type} (H : Subgroup G) (f : L → G)
    (p : ∀ a, f a ∈ H) (g : ↥H → L) (gf : ∀ a, g ⟨f a,p a⟩ = a)
    (fg : ∀ a, f (g a) = a.val) : Nat.card H = Nat.card L :=
  Nat.card_congr (show ↥H ≃ L from
    ⟨g, fun a => ⟨f a,p a⟩, fun a => Subtype.ext (fg a), gf⟩)

theorem cardA : Nat.card A = 1024 := by
  rw [count A (fun t : aug.ker × P => ⟨t.1,0,0,t.2,t.1.property,map_zero _⟩)
    (fun _ => ⟨rfl,rfl⟩) (fun a => (⟨a.val.x,a.val.hx⟩,a.val.k)) (fun _ => rfl)
    (fun a => G.ext rfl (memA.mp a.property).1.symm (memA.mp a.property).2.symm rfl)]
  rw [Nat.card_prod, cardJ, cardP]

theorem cardB : Nat.card B = 1024 := by
  rw [count B (fun t : aug.ker × P => ⟨0,t.1,0,t.2,map_zero _,t.1.property⟩)
    (fun _ => ⟨rfl,rfl⟩) (fun a => (⟨a.val.y,a.val.hy⟩,a.val.k)) (fun _ => rfl)
    (fun a => G.ext (memB.mp a.property).1.symm rfl (memB.mp a.property).2.symm rfl)]
  rw [Nat.card_prod, cardJ, cardP]

theorem cardC : Nat.card C = 1024 := by
  rw [count C (fun t : aug.ker × P =>
    ⟨step t.2,t.1,beta (mark 0) t.1,t.2,aug_step t.2,t.1.property⟩)
    (fun _ => ⟨rfl,rfl⟩) (fun a => (⟨a.val.y,a.val.hy⟩,a.val.k)) (fun _ => rfl)
    (fun a => G.ext (memC.mp a.property).1.symm rfl (memC.mp a.property).2.symm rfl)]
  rw [Nat.card_prod, cardJ, cardP]

theorem cardD : Nat.card D = 1024 := by
  rw [count D (fun t : aug.ker × P =>
    ⟨t.1,step t.2,beta t.1 (tr t.2 (mark 0)),t.2,t.1.property,aug_step t.2⟩)
    (fun _ => ⟨rfl,rfl⟩) (fun a => (⟨a.val.x,a.val.hx⟩,a.val.k)) (fun _ => rfl)
    (fun a => G.ext rfl (memD.mp a.property).1.symm (memD.mp a.property).2.symm rfl)]
  rw [Nat.card_prod, cardJ, cardP]

theorem cardAB : Nat.card ↥(A ⊓ B) = 8 := by
  refine (count (A ⊓ B) (fun k : P => ⟨0,0,0,k,map_zero _,map_zero _⟩)
    (fun _ => ⟨⟨rfl,rfl⟩,⟨rfl,rfl⟩⟩) (fun a => a.val.k)
    (fun _ => rfl) ?_).trans cardP
  intro a
  exact G.ext (memB.mp a.property.2).1.symm (memA.mp a.property.1).1.symm
    (memA.mp a.property.1).2.symm rfl

theorem cardAC : Nat.card ↥(A ⊓ C) = 8 := by
  refine (count (A ⊓ C) (fun k : P => ⟨step k,0,0,k,aug_step k,map_zero _⟩)
    (fun _ => ⟨⟨rfl,rfl⟩,⟨rfl,(beta_zero' _).symm⟩⟩) (fun a => a.val.k)
    (fun _ => rfl) ?_).trans cardP
  intro a
  exact G.ext (memC.mp a.property.2).1.symm (memA.mp a.property.1).1.symm
    (memA.mp a.property.1).2.symm rfl

theorem cardBD : Nat.card ↥(B ⊓ D) = 8 := by
  refine (count (B ⊓ D) (fun k : P => ⟨0,step k,0,k,map_zero _,aug_step k⟩)
    (fun _ => ⟨⟨rfl,rfl⟩,⟨rfl,(beta_zero _).symm⟩⟩) (fun a => a.val.k)
    (fun _ => rfl) ?_).trans cardP
  intro a
  exact G.ext (memB.mp a.property.1).1.symm (memD.mp a.property.2).1.symm
    (memB.mp a.property.1).2.symm rfl

private theorem ad_info {a : G} (h : a ∈ A ⊓ D) : a.k = 0 ∧ a.x 0 = 0 := by
  obtain ⟨hy,hz⟩ := memA.mp h.1
  obtain ⟨hs,he⟩ := memD.mp h.2
  have hk := shift_zero (hs.symm.trans hy)
  rw [hk, tr_origin, beta_swap, beta_mark, hz] at he
  exact ⟨hk, (congrArg Prod.fst he).symm⟩

private theorem bc_info {a : G} (h : a ∈ B ⊓ C) : a.k = 0 ∧ a.y 0 = 0 := by
  obtain ⟨hx,hz⟩ := memB.mp h.1
  obtain ⟨hs,he⟩ := memC.mp h.2
  rw [beta_mark, hz] at he
  exact ⟨shift_zero (hs.symm.trans hx), (congrArg Prod.fst he).symm⟩

theorem cardAD : Nat.card ↥(A ⊓ D) = 64 := by
  refine (count _ (fun t : start.ker => ⟨t.val.val,0,0,0,t.val.property,map_zero _⟩)
    ?_ (fun a => ⟨⟨a.val.x,a.val.hx⟩,(ad_info a.property).2⟩)
    (fun _ => rfl) ?_).trans cardStart
  · intro t
    refine ⟨⟨rfl,rfl⟩,memD.mpr ⟨step_zero.symm,?_⟩⟩
    change 0 = beta t.val.val (tr 0 (mark 0))
    rw [tr_origin, beta_swap, beta_mark, show t.val.val 0 = 0 from t.property, line_zero]
  · intro a
    exact G.ext rfl (memA.mp a.property.1).1.symm (memA.mp a.property.1).2.symm
      (ad_info a.property).1.symm

theorem cardBC : Nat.card ↥(B ⊓ C) = 64 := by
  refine (count _ (fun t : start.ker => ⟨0,t.val.val,0,0,map_zero _,t.val.property⟩)
    ?_ (fun a => ⟨⟨a.val.y,a.val.hy⟩,(bc_info a.property).2⟩)
    (fun _ => rfl) ?_).trans cardStart
  · intro t
    refine ⟨⟨rfl,rfl⟩,memC.mpr ⟨step_zero.symm,?_⟩⟩
    change 0 = beta (mark 0) t.val.val
    rw [beta_mark, show t.val.val 0 = 0 from t.property, line_zero]
  · intro a
    exact G.ext (memB.mp a.property.1).1.symm rfl (memB.mp a.property.1).2.symm
      (bc_info a.property).1.symm

theorem cardABC : Nat.card ↥(A ⊓ B ⊓ C) = 1 := by
  apply Subgroup.card_eq_one.mpr
  apply eq_bot_iff.mpr
  intro a h
  exact G.ext (memB.mp h.1.2).1 (memA.mp h.1.1).1 (memA.mp h.1.1).2
    (bc_info (a := a) ⟨h.1.2,h.2⟩).1

theorem cardABD : Nat.card ↥(A ⊓ B ⊓ D) = 1 := by
  apply Subgroup.card_eq_one.mpr
  apply eq_bot_iff.mpr
  intro a h
  exact G.ext (memB.mp h.1.2).1 (memA.mp h.1.1).1 (memA.mp h.1.1).2
    (ad_info (a := a) ⟨h.1.1,h.2⟩).1

theorem cardCD : Nat.card ↥(C ⊓ D) = 1 := by
  apply Subgroup.card_eq_one.mpr
  apply eq_bot_iff.mpr
  intro a h
  obtain ⟨hx,hc⟩ := memC.mp h.1
  obtain ⟨hy,hd⟩ := memD.mp h.2
  have hk : a.k = 0 := by
    by_contra hn
    have he := hc.symm.trans hd
    rw [hx,hy,tr_mark,zero_add,beta_swap _ (mark a.k),beta_mark,beta_mark] at he
    have h0 : step a.k 0 = 1 := by simp [step, tr, mark, hn]
    have h1 : step a.k a.k = 1 := by simp [step, tr, mark, hn]
    rw [h0,h1] at he
    exact hn (by simpa [line] using (congrArg Prod.snd he).symm)
  rw [hk,step_zero] at hx hy
  rw [hy,beta_zero'] at hc
  exact G.ext hx hy hc hk

theorem ratio_two :
    Nat.card ↥(A ⊓ B) * Nat.card ↥(A ⊓ C) * Nat.card ↥(A ⊓ D) *
      Nat.card ↥(B ⊓ C) * Nat.card ↥(B ⊓ D) =
    2 * (Nat.card A * Nat.card B * Nat.card ↥(C ⊓ D) *
      Nat.card ↥(A ⊓ B ⊓ C) * Nat.card ↥(A ⊓ B ⊓ D)) := by
  rw [cardA, cardB, cardAB, cardAC, cardAD, cardBC, cardBD, cardCD, cardABC, cardABD]

theorem violates : ¬ Holds A B C D := by
  rw [Holds, cardA, cardB, cardAB, cardAC, cardAD, cardBC, cardBD,
    cardCD, cardABC, cardABD]
  decide

end Threshold.Binary
