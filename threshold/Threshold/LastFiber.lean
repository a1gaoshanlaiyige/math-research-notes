/-
A coding of the last fiber by one pair intersection and two triple
intersections. The code uses equality in G and does not quotient by
any of the four vertex subgroups.
-/
import Threshold.Bridge

namespace Threshold.Diagram

variable {G L : Type} [Group G] [CommGroup L] {A B C D : Subgroup G}

variable (d : Diagram A B C D L)

def Separates : Prop :=
  ∀ f g, d.x f = d.x g → d.y f = d.y g → d.z f = d.z g →
    d.t f = d.t g → d.k f = d.k g → f = g

private def left (f : L) := d.z f * d.y f
private def right (f : L) := (d.k f)⁻¹ * d.t f

private theorem eq_right (c : Class3 G) (r : Reduced A B C D) {f : L} {p q : G}
    (h : d.a f = p ∧ d.b f = q ∧ Commute p (d.z f)) :
    d.right f = q * p⁻¹ * d.left f := by
  obtain ⟨hp,hq,hz⟩ := h
  subst p
  have hy := wvertex c r.ca (w:=d.a f) (d.ma f) (d.aA f) (d.my f).1
  have hc : Commute (d.a f)⁻¹ (d.left f) := (hz.mul_right hy).inv_left
  have at' : d.t f * d.a f = d.x f * d.y f := by
    rw [← (wvertex c r.ca (w:=d.a f) (d.ma f) (d.aA f) (d.mt f).1).eq]
    unfold a
    group
  have bk' : d.k f * d.b f = d.x f * (d.z f)⁻¹ := by
    rw [← (wvertex c r.cb (w:=d.b f) (d.mb f) (d.bB f) (d.mk' f).1).eq]
    unfold b
    group
  have tk : (d.k f)⁻¹ = d.b f * d.z f * (d.x f)⁻¹ := by
    have h' := congrArg (fun g => (d.k f)⁻¹ * g * d.z f * (d.x f)⁻¹) bk'
    dsimp only at h'
    group at h'
    simpa only [zpow_neg_one] using h'.symm
  have tt : d.t f = d.x f * d.y f * (d.a f)⁻¹ := by rw [← at']; group
  calc
    _ = d.b f * (d.z f * d.y f) * (d.a f)⁻¹ := by
      rw [right,tk,tt]
      group
    _ = q * d.left f * (d.a f)⁻¹ := by rw [hq]; rfl
    _ = _ := by rw [mul_assoc,← hc.eq,← mul_assoc]

private theorem eq_left {f g : L} (e : d.left f = d.left g) :
    (d.z g)⁻¹ * d.z f = d.y g * (d.y f)⁻¹ := by
  unfold left at e
  calc
    _ = (d.z g)⁻¹ * (d.z f * d.y f) * (d.y f)⁻¹ := by group
    _ = _ := by rw [e]; group

private theorem eq_right_factor {f g : L} (e : d.right f = d.right g) :
    d.k g * (d.k f)⁻¹ = d.t g * (d.t f)⁻¹ := by
  unfold right at e
  calc
    _ = d.k g * ((d.k f)⁻¹ * d.t f) * (d.t f)⁻¹ := by group
    _ = _ := by rw [e]; group

theorem fiber_upper [Finite G] (c : Class3 G) (r : Reduced A B C D) (sep : d.Separates)
    (S : Set L) (p q : G)
    (h : ∀ f ∈ S, d.a f = p ∧ d.b f = q ∧ Commute p (d.z f)) :
    Nat.card S ≤ Nat.card ↥(C ⊓ D) * Nat.card ↥(A ⊓ B ⊓ C) * Nat.card ↥(A ⊓ B ⊓ D) := by
  classical
  by_cases ne : Nonempty S
  case neg =>
    letI := not_nonempty_iff.mp ne
    simp
  let f₀ := Classical.choice ne
  have lC (f : L) : d.left f ∈ C := C.mul_mem (d.mz f).2 (d.my f).2
  have rD (f : L) : d.right f ∈ D := D.mul_mem (D.inv_mem (d.mk' f).2) (d.mt f).2
  have eq (f : S) : d.right f = q * p⁻¹ * d.left f := d.eq_right c r (h f f.property)
  let sel (w : G) : S := if j : ∃ f : S, d.left f = w then Classical.choose j else f₀
  let rep (f : S) : S := sel (d.left f)
  have ls (f : S) : d.left (rep f) = d.left f := by
    have j : ∃ g : S, d.left g = d.left f := ⟨f,rfl⟩
    simp only [rep,sel,dif_pos j]
    exact Classical.choose_spec j
  have rs (f : S) : d.right (rep f) = d.right f := by rw [eq,eq f,ls]
  let code1 (f : S) : ↥(C ⊓ D) :=
    ⟨(d.left f₀)⁻¹ * d.left f,C.mul_mem (C.inv_mem (lC f₀)) (lC f),by
      have k := D.mul_mem (D.inv_mem (rD f₀)) (rD f)
      rw [eq f₀,eq f,mul_inv_rev,mul_assoc,inv_mul_cancel_left] at k
      exact k⟩
  let code2 (f : S) : ↥(A ⊓ B ⊓ C) :=
    ⟨(d.z (rep f))⁻¹ * d.z f,⟨by
      rw [d.eq_left (ls f).symm]
      exact A.mul_mem (d.my (rep f)).1 (A.inv_mem (d.my f).1),
      B.mul_mem (B.inv_mem (d.mz (rep f)).1) (d.mz f).1⟩,
      C.mul_mem (C.inv_mem (d.mz (rep f)).2) (d.mz f).2⟩
  let code3 (f : S) : ↥(A ⊓ B ⊓ D) :=
    ⟨d.k (rep f) * (d.k f)⁻¹,⟨by
      rw [d.eq_right_factor (rs f).symm]
      exact A.mul_mem (d.mt (rep f)).1 (A.inv_mem (d.mt f).1),
      B.mul_mem (d.mk' (rep f)).1 (B.inv_mem (d.mk' f).1)⟩,
      D.mul_mem (d.mk' (rep f)).2 (D.inv_mem (d.mk' f).2)⟩
  rw [← Nat.card_prod,← Nat.card_prod]
  apply Nat.card_le_card_of_injective (fun f : S => ((code1 f,code2 f),code3 f))
  intro f g e
  have l : d.left f = d.left g :=
    mul_left_cancel (congrArg (fun z => (z.1.1 : G)) e)
  have rr : rep f = rep g := congrArg sel l
  have z : d.z f = d.z g := by
    have zz : (d.z (rep f))⁻¹ * d.z f = (d.z (rep g))⁻¹ * d.z g :=
      congrArg (fun z => (z.1.2 : G)) e
    rw [rr] at zz
    exact mul_left_cancel zz
  have k : d.k f = d.k g := by
    have kk : d.k (rep f) * (d.k f)⁻¹ = d.k (rep g) * (d.k g)⁻¹ :=
      congrArg (fun z => (z.2 : G)) e
    rw [rr] at kk
    exact inv_injective (mul_left_cancel kk)
  have y : d.y f = d.y g := by unfold left at l; rw [z] at l; exact mul_left_cancel l
  have t : d.t f = d.t g := by
    have rr' : d.right f = d.right g := by rw [eq,eq g,l]
    unfold right at rr'
    rw [k] at rr'
    exact mul_left_cancel rr'
  have x : d.x f = d.x g := by
    have ha := (h f f.property).1.trans (h g g.property).1.symm
    unfold a at ha
    rw [y,t] at ha
    exact mul_right_cancel (mul_right_cancel ha)
  exact Subtype.ext (sep _ _ x y z t k)

end Threshold.Diagram
