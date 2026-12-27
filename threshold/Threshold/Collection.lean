/-
Collection in class three, §§3–4. Commutators are written multiplicatively.
-/
import Threshold.Commuting

namespace Threshold

variable {G L : Type} [Group G] [CommGroup L] {A B C D H : Subgroup G}

namespace Collection

private def derivedGroup (h : Class3 G) : CommGroup (W G) :=
  { (inferInstance : Group (W G)) with
    mul_comm := fun a b => Subtype.ext (wcomm h a.property b.property).eq }

private def c (x y : G) : W G :=
  ⟨⁅x,y⁆, Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)⟩

private lemma c_inv (x y : G) : (c x y)⁻¹ = c y x :=
  Subtype.ext (commutatorElement_inv _ _)

private lemma c_one {x y : G} (hc : Commute x y) : c x y = 1 :=
  Subtype.ext hc.commutator_eq

private lemma c_mul_l (x y z : G) :
    c (x * y) z = c x (c y z : G) * c y z * c x z := by
  apply Subtype.ext
  change ⁅x * y,z⁆ = ⁅x,⁅y,z⁆⁆ * ⁅y,z⁆ * ⁅x,z⁆
  simp only [commutatorElement_def]
  group

private lemma c_mul_r (x y z : G) :
    c x (y * z) = c x y * (c y (c x z : G) * c x z) := by
  apply Subtype.ext
  change ⁅x,y * z⁆ = ⁅x,y⁆ * (⁅y,⁅x,z⁆⁆ * ⁅x,z⁆)
  simp only [commutatorElement_def]
  group

private lemma c_mem {x y : G} (hx : x ∈ H) (hy : y ∈ H) : (c x y : G) ∈ H := by
  change ⁅x,y⁆ ∈ H
  rw [commutatorElement_def]
  exact H.mul_mem (H.mul_mem (H.mul_mem hx hy) (H.inv_mem hx)) (H.inv_mem hy)

private lemma c_mul_left {x y z : G} (hc : Commute x (c y z : G)) :
    c (x * y) z = c y z * c x z := by
  rw [c_mul_l, c_one hc, one_mul]

private lemma c_mul_right {x y z : G} (hc : Commute y (c x z : G)) :
    c x (y * z) = c x y * c x z := by
  rw [c_mul_r, c_one hc, one_mul]

private lemma c_inv_right {x y : G} (hc : Commute y (c x y : G)) :
    c x y⁻¹ = (c x y)⁻¹ := by
  apply eq_inv_of_mul_eq_one_left
  rw [← c_mul_right hc.inv_left, inv_mul_cancel]
  exact Subtype.ext (commutatorElement_one_right _)

variable (h : Class3 G)
include h

private lemma central (w : W G) (x y : G) : Commute y (c (w : G) x : G) :=
  Subgroup.mem_center_iff.mp (h _ w.property x) y

private lemma c_wmul (w : W G) (x y : G) :
    c (w : G) (x * y) = c (w : G) x * c (w : G) y :=
  c_mul_right (central h w y x)

private lemma c_winv (w : W G) (x : G) : c (w : G) x⁻¹ = (c (w : G) x)⁻¹ :=
  c_inv_right (central h w x x)

private lemma c_mulw (w v : W G) (x : G) :
    c (↑(w * v) : G) x = c (w : G) x * c (v : G) x := by
  letI := derivedGroup h
  rw [Subgroup.coe_mul, c_mul_left (wcomm h w.property (c (v : G) x).property), mul_comm]

private lemma c_invw (w : W G) (x : G) : c (↑(w⁻¹) : G) x = (c (w : G) x)⁻¹ := by
  apply eq_inv_of_mul_eq_one_left
  rw [← c_mulw h, inv_mul_cancel, Subgroup.coe_one]
  exact Subtype.ext (commutatorElement_one_left _)

private lemma c_central (w : W G) (x y : G) : c (c (w : G) x : G) y = 1 :=
  c_one (central h w x y).symm

-- Compare the two expansions of [xy,z] using xy = [x,y]yx.
private lemma jacobi (x y z : G) :
    c (c x y : G) z * c (c y z : G) x * c (c z x : G) y = 1 := by
  letI := derivedGroup h
  have s : x * y = (c x y : G) * (y * x) := by
    change x * y = ⁅x,y⁆ * (y * x)
    rw [commutatorElement_def]
    group
  have e : (c (c y z : G) x)⁻¹ = c (c x y : G) z * c (c z x : G) y := by
    apply mul_right_cancel (b := c y z * c x z)
    calc
      _ = c (x * y) z := by rw [c_mul_l, c_inv, mul_assoc]
      _ = c ((c x y : G) * (y * x)) z := congrArg (fun t => c t z) s
      _ = _ := by
        rw [c_mul_left (wcomm h (c x y).property (c (y * x) z).property), c_mul_l,
          ← c_inv x z, c_invw h, c_inv]
        simp only [mul_assoc, mul_left_comm, mul_comm]
  rw [mul_right_comm, ← e, inv_mul_cancel]

-- One vertex identity proves both polarizations by reversing f and g.
private lemma vertex_product (e : TrivialCenter H) (x y t : L →* G) (a : L → W G)
    (mx : ∀ f, x f ∈ H) (my : ∀ f, y f ∈ H) (mt : ∀ f, t f ∈ H)
    (eq : ∀ f, x f * y f = (a f : G) * t f) (f g : L) :
    a (f * g) = a f * a g * c (x g) (y f) := by
  letI := derivedGroup h
  have ma : (a g : G) ∈ H := (H.mul_mem_cancel_right (mt g)).mp
    ((eq g) ▸ H.mul_mem (mx g) (my g))
  have hc := (wvertex h e (c (x g) (y f)).property (c_mem (mx g) (my f)) (mx f)).symm
  have ht := (wvertex h e (a g).property ma (mt f)).symm
  have s : x g * y f = (c (x g) (y f) : G) * (y f * x g) := by
    change x g * y f = ⁅x g,y f⁆ * (y f * x g)
    rw [commutatorElement_def]
    group
  rw [mul_comm (a f * a g)]
  apply Subtype.ext
  apply mul_right_cancel (b := t (f * g))
  rw [← eq (f * g), map_mul, map_mul, map_mul, Subgroup.coe_mul, Subgroup.coe_mul]
  calc
    _ = x f * (x g * y f) * y g := by simp only [mul_assoc]
    _ = (c (x g) (y f) : G) * (x f * y f * (x g * y g)) := by
      rw [s, hc.left_comm]
      simp only [mul_assoc]
    _ = _ := by rw [eq f, eq g, mul_assoc (a f : G), ht.left_comm]; simp only [mul_assoc]

omit h

variable (d : Diagram A B C D L)

private def a (f : L) : W G := ⟨d.a f, d.ma f⟩
private def b (f : L) : W G := ⟨d.b f, d.mb f⟩
private def p (f g : L) := c (d.x f) (d.y g)
private def q (f g : L) := c (d.x f) (d.z g)
private def m (f g : L) := c (d.y f) (d.z g)
private def n (f g : L) := c (d.t f) (d.k g)
private def alpha (f g : L) := c (a d f : G) (d.z g)
private def beta (f g : L) := c (b d f : G) (d.y g)
private def u (f g j : L) := c (p d f g : G) (d.z j)
private def v (f g j : L) := c (m d f g : G) (d.x j)
private def zinv : L →* G where
  toFun f := (d.z f)⁻¹
  map_one' := by rw [map_one, inv_one]
  map_mul' f g := by rw [mul_comm f g, map_mul, mul_inv_rev]

private lemma xy (f : L) : d.x f * d.y f = (a d f : G) * d.t f :=
  (inv_mul_cancel_right _ _).symm

private lemma xz (f : L) : d.x f * (d.z f)⁻¹ = (b d f : G) * d.k f :=
  (inv_mul_cancel_right _ _).symm

private lemma a_mem (f : L) : (a d f : G) ∈ A :=
  A.mul_mem (A.mul_mem (d.mx f).1 (d.my f).1) (A.inv_mem (d.mt f).1)

private lemma b_mem (f : L) : (b d f : G) ∈ B :=
  B.mul_mem (B.mul_mem (d.mx f).2 (B.inv_mem (d.mz f).1)) (B.inv_mem (d.mk' f).1)

private lemma p_mem (f g : L) : (p d f g : G) ∈ A := c_mem (d.mx f).1 (d.my g).1
private lemma q_mem (f g : L) : (q d f g : G) ∈ B := c_mem (d.mx f).2 (d.mz g).1
private lemma m_mem (f g : L) : (m d f g : G) ∈ C := c_mem (d.my f).2 (d.mz g).2
private lemma n_mem (f g : L) : (n d f g : G) ∈ D := c_mem (d.mt f).2 (d.mk' g).2

variable (r : Reduced A B C D)
include h r

private lemma a_mul (f g : L) : a d (f * g) = a d f * a d g * p d g f :=
  vertex_product h r.ca d.x d.y d.t (a d)
    (fun j => (d.mx j).1) (fun j => (d.my j).1) (fun j => (d.mt j).1) (xy d) f g

private lemma b_mul (f g : L) : b d (f * g) = b d f * b d g * (q d g f)⁻¹ := by
  have e := vertex_product h r.cb d.x (zinv d) d.k (b d)
    (fun j => (d.mx j).2) (fun j => B.inv_mem (d.mz j).1) (fun j => (d.mk' j).1) (xz d) f g
  exact e.trans (congrArg (fun w => b d f * b d g * w)
    (c_inv_right (wvertex h r.cb (q d g f).property (q_mem d g f) (d.mz f).1).symm))

private lemma p_symm (f g : L) : p d f g = p d g f := by
  letI := derivedGroup h
  apply mul_left_cancel (a := a d g * a d f)
  rw [← a_mul h d r, mul_comm (a d g), ← a_mul h d r, mul_comm g f]

private lemma q_symm (f g : L) : q d f g = q d g f := by
  letI := derivedGroup h
  apply inv_injective
  apply mul_left_cancel (a := b d g * b d f)
  rw [← b_mul h d r, mul_comm (b d g), ← b_mul h d r, mul_comm g f]

omit r in
private lemma eval_t (w : W G) (j : L) :
    c (w : G) (d.t j) = c (w : G) (d.x j) * c (w : G) (d.y j) := by
  rw [← c_wmul h, xy, c_wmul h, c_one (wcomm h w.property (a d j).property), one_mul]

omit r in
private lemma eval_k (w : W G) (j : L) :
    c (w : G) (d.k j) = c (w : G) (d.x j) * (c (w : G) (d.z j))⁻¹ := by
  rw [← c_winv h, ← c_wmul h, xz, c_wmul h, c_one (wcomm h w.property (b d j).property),
    one_mul]

-- Correcting the two vertex equations contributes exactly alpha and beta.
private lemma corrections (f g : L) :
    c (d.x f * d.y f) (d.x g * (d.z g)⁻¹) =
      (beta d g f)⁻¹ * ((alpha d f g)⁻¹ * n d f g) := by
  letI := derivedGroup h
  have hb : c (d.x f * d.y f) (b d g : G) = (beta d g f)⁻¹ := by
    rw [← c_inv, c_wmul h, c_one (wvertex h r.cb (b d g).property (b_mem d g) (d.mx f).2),
      one_mul]
    rfl
  rw [xz, c_mul_right (wcomm h (b d g).property (c (d.x f * d.y f) (d.k g)).property),
    hb, xy, c_mul_left (wcomm h (a d f).property (n d f g).property), eval_k h,
    c_one (wvertex h r.ca (a d f).property (a_mem d f) (d.mx g).1), one_mul,
    mul_comm (c (d.t f) (d.k g))]
  rfl

private lemma raw_z (f g : L) :
    c (d.x f * d.y f) (d.z g)⁻¹ = v d f g f * (m d f g)⁻¹ * (q d f g)⁻¹ := by
  rw [c_mul_l, c_inv_right (wvertex h r.cc (m d f g).property (m_mem d f g) (d.mz g).2).symm,
    c_inv_right (wvertex h r.cb (q d f g).property (q_mem d f g) (d.mz g).1).symm,
    ← c_inv _ (d.x f), c_invw h, inv_inv]
  rfl

private lemma raw (f g : L) :
    c (d.x f * d.y f) (d.x g * (d.z g)⁻¹) =
      (p d f g)⁻¹ * (v d f g g * (v d f g f * (m d f g)⁻¹ * (q d f g)⁻¹)) := by
  have ex : c (d.x f * d.y f) (d.x g) = (p d f g)⁻¹ := by
    have hc := wvertex h r.ca (c (d.y f) (d.x g)).property
      (c_mem (d.my f).1 (d.mx g).1) (d.mx f).1
    rw [c_mul_left hc.symm, c_one ((show Commute f g from mul_comm f g).map d.x),
      mul_one, p_symm h d r f g]
    exact (c_inv _ _).symm
  have eg : c (d.x g) (c (d.x f * d.y f) (d.z g)⁻¹ : G) = v d f g g := by
    rw [raw_z h d r, ← c_inv, c_mulw h, c_mulw h, v, c_central h, one_mul,
      c_invw h, c_invw h, c_one (wvertex h r.cb (q d f g).property (q_mem d f g) (d.mx g).2),
      inv_one, mul_one, inv_inv]
    rfl
  rw [c_mul_r, ex, eg, raw_z h d r]

-- This exact version of (9) works before passing to any quotient.
private lemma collected (f g : L) :
    n d f g * (m d f g * (q d f g * p d f g)) =
      alpha d f g * beta d g f * (v d f g f * v d f g g) := by
  letI := derivedGroup h
  have reord : c (d.x f * d.y f) (d.x g * (d.z g)⁻¹) =
      v d f g f * v d f g g * (m d f g * (q d f g * p d f g))⁻¹ := by
    rw [raw h d r]
    simp only [mul_inv_rev, mul_assoc, mul_left_comm, mul_comm]
  calc
    _ = alpha d f g * (beta d g f * c (d.x f * d.y f) (d.x g * (d.z g)⁻¹)) *
        (m d f g * (q d f g * p d f g)) := by
      rw [corrections h d r, mul_inv_cancel_left, mul_inv_cancel_left]
    _ = _ := by rw [reord, ← mul_assoc (alpha d f g),
      ← mul_assoc (alpha d f g * beta d g f), inv_mul_cancel_right]

private lemma bracket_collected (f g : L) (j : G) :
    c (n d f g : G) j * (c (m d f g : G) j * (c (q d f g : G) j * c (p d f g : G) j)) = 1 := by
  have e := congrArg (fun w : W G => c (w : G) j) (collected h d r f g)
  simpa only [c_mulw h, alpha, beta, v, c_central h, one_mul] using e

private lemma bracket_d (f g : L) {j : G} (hj : j ∈ D) :
    c (m d f g : G) j * (c (q d f g : G) j * c (p d f g : G) j) = 1 := by
  have e := bracket_collected h d r f g j
  rw [c_one (wvertex h r.cd (n d f g).property (n_mem d f g) hj), one_mul] at e
  exact e

omit r in
private lemma equal_of_brackets {K : Subgroup G} (eh : TrivialCenter H) (gen : H ⊔ K = ⊤)
    {w z : W G} (hw : (w : G) ∈ H) (hz : (z : G) ∈ H)
    (eq : ∀ j ∈ K, c (w : G) j = c (z : G) j) : w = z := by
  apply mul_inv_eq_one.mp
  apply Subtype.ext
  apply wcentral h eh gen (w * z⁻¹).property (H.mul_mem hw (H.inv_mem hz))
  intro j hj
  have e : c (↑(w * z⁻¹) : G) j = 1 := by
    rw [c_mulw h, c_invw h, eq j hj, mul_inv_cancel]
  exact commutatorElement_eq_one_iff_commute.mp (congrArg Subtype.val e)

private lemma m_symm (f g : L) : m d f g = m d g f := by
  apply equal_of_brackets h r.cc r.cdgen (m_mem d f g) (m_mem d g f)
  intro j hj
  rw [eq_inv_of_mul_eq_one_left (bracket_d h d r f g hj),
    eq_inv_of_mul_eq_one_left (bracket_d h d r g f hj), p_symm h d r f g, q_symm h d r f g]

private lemma n_symm (f g : L) : n d f g = n d g f := by
  apply equal_of_brackets h r.cd ((sup_comm D C).trans r.cdgen) (n_mem d f g) (n_mem d g f)
  intro j _
  rw [eq_inv_of_mul_eq_one_left (bracket_collected h d r f g j),
    eq_inv_of_mul_eq_one_left (bracket_collected h d r g f j), p_symm h d r f g,
    q_symm h d r f g, m_symm h d r f g]

-- Evaluating at k and t yields the two signs in (7).
private lemma u_eq_v (f g j : L) : u d f g j = v d f g j := by
  have e := bracket_d h d r f g (d.mk' j).2
  rw [eval_k h, eval_k h, eval_k h,
    c_one (wvertex h r.cc (m d f g).property (m_mem d f g) (d.mz j).2),
    c_one (wvertex h r.cb (q d f g).property (q_mem d f g) (d.mx j).2),
    c_one (wvertex h r.cb (q d f g).property (q_mem d f g) (d.mz j).1),
    c_one (wvertex h r.ca (p d f g).property (p_mem d f g) (d.mx j).1),
    inv_one, mul_one, one_mul, one_mul, one_mul] at e
  exact (mul_inv_eq_one.mp e).symm

private lemma u_eq_q (f g j : L) : u d f g j = (c (q d f g : G) (d.y j))⁻¹ := by
  have e := bracket_d h d r f g (d.mt j).2
  rw [eval_t h, eval_t h, eval_t h,
    c_one (wvertex h r.cc (m d f g).property (m_mem d f g) (d.my j).2),
    c_one (wvertex h r.cb (q d f g).property (q_mem d f g) (d.mx j).2),
    c_one (wvertex h r.ca (p d f g).property (p_mem d f g) (d.mx j).1),
    c_one (wvertex h r.ca (p d f g).property (p_mem d f g) (d.my j).1),
    mul_one, one_mul, one_mul, mul_one] at e
  rw [u_eq_v h d r]
  exact eq_inv_of_mul_eq_one_left e

private lemma polar_a (f g j : L) :
    alpha d (f * g) j = alpha d f j * alpha d g j * u d f g j := by
  rw [alpha, a_mul h d r, p_symm h d r g f, c_mulw h, c_mulw h]
  rfl

private lemma polar_b (f g j : L) :
    beta d (f * g) j = beta d f j * beta d g j * u d f g j := by
  rw [beta, b_mul h d r, q_symm h d r g f, c_mulw h, c_mulw h, c_invw h, u_eq_q h d r]
  rfl

private lemma cyclic (f g j : L) : u d f g j * u d g j f * u d j f g = 1 := by
  have e := jacobi h (d.x f) (d.y g) (d.z j)
  rw [← c_inv (d.x f) (d.z j), c_invw h] at e
  rw [u_eq_v h d r g j f, u_eq_q h d r j f g, q_symm h d r j f]
  exact e

private lemma symmetry (f g : L) :
    alpha d f g * (beta d f g)⁻¹ = alpha d g f * (beta d g f)⁻¹ := by
  letI := derivedGroup h
  have e := collected h d r f g
  have es : v d f g f * v d f g g = v d g f g * v d g f f := by
    unfold v
    rw [m_symm h d r f g, mul_comm]
  rw [n_symm h d r f g, m_symm h d r f g, q_symm h d r f g, p_symm h d r f g,
    collected h d r g f, es] at e
  rw [← div_eq_mul_inv, ← div_eq_mul_inv, div_eq_div_iff_mul_eq_mul]
  exact (mul_right_cancel e).symm

end Collection

theorem collect (c : Class3 G) (r : Reduced A B C D) (d : Diagram A B C D L) : d.Laws where
  pa f g j := congrArg Subtype.val (Collection.polar_a c d r f g j)
  pb f g j := congrArg Subtype.val (Collection.polar_b c d r f g j)
  cyc f g j := congrArg Subtype.val (Collection.cyclic c d r f g j)
  symm f g := congrArg Subtype.val (Collection.symmetry c d r f g)

end Threshold
