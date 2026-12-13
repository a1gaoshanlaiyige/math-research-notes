import Init

set_option autoImplicit false

namespace Tensor105

abbrev Vec (d : Nat) := Fin d → Int

def total {n : Nat} (f : Fin n → Int) : Int := ((List.finRange n).map f).sum
def dot {d : Nat} (a x : Vec d) : Int := total fun i => a i * x i
def plus {d : Nat} (x y : Vec d) : Vec d := fun i => x i + y i
def scale {d : Nat} (m : Nat) (x : Vec d) : Vec d := fun i => (m:Int) * x i

section Geometry

variable {d v b : Nat}

/-- Sum vectors on an arbitrary finite list, with multiplicities. -/
def vsum (xs : List (Vec d)) : Vec d := fun i => (xs.map fun x => x i).sum

/-- Inner certificate: clear a common positive denominator in a nonnegative
    combination of the prescribed columns having total mass k. -/
def Inner (V : Fin v → Vec d) (k : Nat) (x : Vec d) : Prop :=
  ∃ m : Nat, 0 < m ∧ ∃ js : List (Fin v),
    js.length = m * k ∧ vsum (js.map V) = scale m x

def Additive (f : Vec d → Int) : Prop :=
  ∀ x y, f (plus x y) = f x + f y

/-- Outer relaxation: every additive integral test bounded by c on all
    columns is bounded by k*c on the point. -/
def Outer (V : Fin v → Vec d) (k : Nat) (x : Vec d) : Prop :=
  ∀ f : Vec d → Int, Additive f → ∀ c : Int, (∀ j, f (V j) ≤ c) → f x ≤ (k:Int)*c

def Between (V : Fin v → Vec d) (P : Nat → Vec d → Prop) : Prop :=
  ∀ k x, (Inner V k x → P k x) ∧ (P k x → Outer V k x)

def NoSplit (P : Nat → Vec d → Prop) (k : Nat) (x : Vec d) : Prop :=
  ∀ a b : Nat, 0 < a → 0 < b → a + b = k →
    ∀ u v, P a u → P b v → plus u v ≠ x

def NoUnitSum (P : Nat → Vec d → Prop) (k : Nat) (x : Vec d) : Prop :=
  ∀ xs : List (Vec d), xs.length = k → (∀ z ∈ xs, P 1 z) → vsum xs ≠ x

theorem sumAdd {α : Type} (l : List α) (f g : α → Int) :
    (l.map (fun i => f i + g i)).sum = (l.map f).sum + (l.map g).sum := by
  induction l with
  | nil => simp
  | cons a l ih =>
     simp only [List.map_cons, List.sum_cons, ih]
     omega

theorem sumLower {α : Type} (l : List α) (f : α → Int) (c : Int)
    (hf : ∀ i, c ≤ f i) : (l.length : Int)*c ≤ (l.map f).sum := by
  induction l with
  | nil => simp
  | cons a l ih =>
     simp only [List.length_cons, Int.natCast_succ, Int.add_mul, Int.one_mul, List.map_cons,
        List.sum_cons]
     have := hf a
     omega

theorem dotAdd (a : Vec d) : Additive (dot a) := by
  intro x y
  unfold dot total plus
  simp only [Int.mul_add]
  exact sumAdd _ _ _

theorem lineAdd (f g : Vec d → Int) (hf : Additive f) (hg : Additive g) (s : Int) :
    Additive (fun x => s * f x - g x) := by
  intro x y
  simp only [hf x y, hg x y, Int.mul_add]
  omega

theorem aggAdd (U : Fin b → Vec d) :
    Additive (fun x => total fun i => dot (U i) x) := by
  intro x y
  unfold total
  change ((List.finRange b).map fun i => dot (U i) (plus x y)).sum = _
  simp only [show ∀ i, dot (U i) (plus x y) = dot (U i) x + dot (U i) y from
    fun i => dotAdd (U i) x y]
  exact sumAdd _ _ _

theorem zeroAdd (f : Vec d → Int) (hf : Additive f) :
    f (fun _ => 0) = 0 := by
  have hz := hf (fun _ => 0) (fun _ => 0)
  have hh : plus (d:=d) (fun _ => 0) (fun _ => 0) = (fun _ => 0) := by rfl
  rw [hh] at hz
  omega

theorem sumCons (a : Vec d) (l : List (Vec d)) :
    vsum (a :: l) = plus a (vsum l) := by rfl

theorem scaleAdd (f : Vec d → Int) (hf : Additive f) (m : Nat) (x : Vec d) :
    f (scale m x) = (m:Int) * f x := by
  induction m with
  | zero =>
    have hz : scale 0 x = fun _ => 0 := by funext i; simp [scale]
    rw [hz, zeroAdd f hf]; simp
  | succ n ih =>
    have hs : scale (n+1) x = plus (scale n x) x := by
      funext i; simp [plus,scale,Int.add_mul]
    rw [hs, hf, ih, Int.natCast_succ, Int.add_mul, Int.one_mul]

theorem linearUpper (V : Fin v → Vec d) (js : List (Fin v))
    (f : Vec d → Int) (hf : Additive f) (c : Int) (hc : ∀ j, f (V j) ≤ c) :
    f (vsum (js.map V)) ≤ (js.length:Int) * c := by
  induction js with
  | nil =>
    change f (fun _ => 0) ≤ _
    rw [zeroAdd _ hf]; simp
  | cons j js ih =>
    rw [List.map_cons, sumCons, hf, List.length_cons, Int.natCast_succ, Int.add_mul,
      Int.one_mul]
    have := hc j
    omega

theorem innerOuter (V : Fin v → Vec d) (k : Nat) (x : Vec d) :
    Inner V k x → Outer V k x := by
  rintro ⟨m, hm, js, hj, hs⟩ f hf c hc
  have t := linearUpper V js f hf c hc
  rw [hs, scaleAdd _ hf, hj, Int.natCast_mul, Int.mul_assoc] at t
  exact Int.le_of_mul_le_mul_left t (by omega)

theorem outerList {V : Fin v → Vec d} (xs : List (Vec d))
    (hx : ∀ x ∈ xs, Outer V 1 x) : Outer V xs.length (vsum xs) := by
  intro f hf c hc
  induction xs with
  | nil =>
    change f (fun _ => 0) ≤ _
    rw [zeroAdd _ hf]; simp
  | cons x xs ih =>
    have h := hx x (by simp) f hf c hc
    have t := ih (fun y hy => hx y (by simp [hy]))
    rw [sumCons, hf, List.length_cons, Int.natCast_succ, Int.add_mul, Int.one_mul]
    simp only [Int.ofNat_one, Int.one_mul] at h
    omega

theorem noUnit_of_noSplit {V : Fin v → Vec d} {k : Nat} {h : Vec d} (hk : 1 < k)
    (ns : NoSplit (Outer V) k h) : NoUnitSum (Outer V) k h := by
  intro xs hx hy
  cases xs with
  | nil => simp at hx; omega
  | cons x xs =>
    have a := hy x (by simp)
    have b := outerList (V:=V) xs (fun y h => hy y (by simp [h]))
    simp only [List.length_cons] at hx
    rw [sumCons]
    exact ns 1 xs.length (by omega) (by omega) (by omega) x _ a b

/-- An additive integral row congruence is preserved by evaluation. -/
theorem dotCongr (u w : Vec d) (hu : ∀ t, u t % 2 = w t % 2) (x : Vec d) :
    dot u x % 2 = dot w x % 2 := by
  unfold dot total
  generalize List.finRange d = l
  induction l with
  | nil => rfl
  | cons t l ih =>
    simp only [List.map_cons, List.sum_cons]
    have h : u t * x t % 2 = w t * x t % 2 := by
      rw [Int.mul_emod, hu t, ← Int.mul_emod]
    omega

/-- Dual data sufficient for indecomposability; no determinant,
    linear independence, or division lemma is assumed. -/
structure Barrier (V : Fin v → Vec d) (h : Vec d) (k : Nat)
    (E : Vec d) (U : Fin b → Vec d) (i₀ : Fin b) (c B : Int) : Prop where
  height : dot E h = (k:Int)*c
  ones : ∀ i, dot (U i) h = 1
  parity : ∀ i t, U i t % 2 = U i₀ t % 2
  support : ∀ j, dot E (V j) ≤ c
  each : ∀ i j, B * dot E (V j) - dot (U i) (V j) ≤ B*c
  joint : ∀ j, B * dot E (V j) - total (fun i => dot (U i) (V j)) ≤ B*c - 1

variable {V : Fin v → Vec d} {h E : Vec d} {U : Fin b → Vec d}
    {i₀ : Fin b} {c B : Int} {k : Nat}

theorem Barrier.forces (cert : Barrier V h k E U i₀ c B)
    {a : Nat} {x : Vec d} (ha : 0 < a) (hx : Outer V a x)
    (ht : dot E x = (a:Int)*c) :
    (∀ i, 0 ≤ dot (U i) x) ∧ 0 < total (fun i => dot (U i) x) := by
  have flip : B * ((a:Int)*c) = (a:Int)*(B*c) := Int.mul_left_comm _ _ _
  constructor
  · intro i
    have e := hx _ (lineAdd _ _ (dotAdd E) (dotAdd (U i)) B) _ (cert.each i)
    change B * dot E x - dot (U i) x ≤ _ at e
    rw [ht, flip] at e
    omega
  · have e := hx _ (lineAdd _ _ (dotAdd E) (aggAdd U) B) _ cert.joint
    change B * dot E x - total (fun i => dot (U i) x) ≤ _ at e
    rw [ht, flip, Int.mul_sub, Int.mul_one] at e
    omega

theorem Barrier.noSplit (cert : Barrier V h k E U i₀ c B) :
    NoSplit (Outer V) k h := by
  intro a z ha hz haz x y hx hy hxy
  have h₁ := hx _ (dotAdd E) c cert.support
  have h₂ := hy _ (dotAdd E) c cert.support
  have sum := dotAdd E x y
  rw [hxy, cert.height, ← haz, Int.natCast_add, Int.add_mul] at sum
  obtain ⟨posX, bigX⟩ := cert.forces ha hx (by omega)
  obtain ⟨posY, bigY⟩ := cert.forces hz hy (by omega)
  have pair (i) : dot (U i) x + dot (U i) y = 1 := by
    rw [← dotAdd, hxy, cert.ones]
  have flat (i) : dot (U i) x = dot (U i₀) x := by
    have a₁ := dotCongr _ _ (cert.parity i) x
    have a₂ := posX i
    have a₃ := posY i
    have a₄ := posX i₀
    have a₅ := posY i₀
    have a₆ := pair i
    have a₇ := pair i₀
    omega
  have tz (u : Vec d) (hu : ∀ i, dot (U i) u = 0) :
      total (fun i => dot (U i) u) = 0 := by
    unfold total
    generalize List.finRange b = l
    induction l with
    | nil => rfl
    | cons i l ih => rw [List.map_cons, List.sum_cons, hu i, ih, Int.add_zero]
  by_cases hi : dot (U i₀) x = 0
  · have z₁ := tz x (fun i => (flat i).trans hi)
    omega
  · have z₂ := tz y (fun i => by
      have := pair i
      have h' := flat i
      have hp := posX i
      have hq := posY i
      omega)
    omega

theorem Barrier.hole (cert : Barrier V h k E U i₀ c B) (hk : 1 < k)
    (hin : Inner V k h) (P : Nat → Vec d → Prop) (hp : Between V P) :
    P k h ∧ NoSplit P k h ∧ NoUnitSum P k h := by
  refine ⟨(hp _ _).1 hin, ?_, ?_⟩
  · intro a z ha hz haz x y hx hy
    exact cert.noSplit a z ha hz haz x y ((hp _ _).2 hx) ((hp _ _).2 hy)
  · intro xs hlen hxs
    exact noUnit_of_noSplit hk cert.noSplit xs hlen (fun x h => (hp _ _).2 (hxs x h))

end Geometry
end Tensor105

namespace Tensor105

section FiniteLinear

variable {d v : Nat}

theorem scaleIntAdd (f : Vec d → Int) (hf : Additive f) (z : Int) (x : Vec d) :
    f (fun i => z * x i) = z * f x := by
  by_cases hz : 0 ≤ z
  · have e : (z.toNat : Int) = z := by omega
    have h := scaleAdd f hf z.toNat x
    unfold scale at h
    rwa [e] at h
  · have e : ((-z).toNat : Int) = -z := by omega
    have h := scaleAdd f hf (-z).toNat x
    unfold scale at h
    rw [e, Int.neg_mul] at h
    have pair := hf (fun i => z * x i) (fun i => -z * x i)
    have he : plus (fun i => z * x i) (fun i => -z * x i) = fun _ => 0 := by
      funext i; simp [plus,Int.neg_mul]; omega
    rw [he, zeroAdd f hf, h] at pair
    omega

theorem additiveDot (f : Vec d → Int) (hf : Additive f) :
    ∃ a : Vec d, ∀ x, f x = dot a x := by
  induction d with
  | zero =>
    refine ⟨fun _ => 0, fun x => ?_⟩
    have e : x = fun _ => 0 := by funext i; exact Fin.elim0 i
    rw [e, zeroAdd f hf]
    rfl
  | succ d ih =>
    let head : Vec (d+1) := Fin.cases 1 (fun _ => 0)
    let ext : Vec d → Vec (d+1) := fun y => Fin.cases 0 y
    have ha : Additive (fun y => f (ext y)) := by
      intro x y
      have he : ext (plus x y) = plus (ext x) (ext y) := by
        funext i
        cases i using Fin.cases <;> simp [ext,plus]
      change f (ext (plus x y)) = _
      rw [he, hf]
    obtain ⟨a,hg⟩ := ih _ ha
    refine ⟨Fin.cases (f head) a, fun x => ?_⟩
    let y : Vec d := fun i => x i.succ
    have dec : x = plus (fun i => x 0 * head i) (ext y) := by
      funext i
      cases i using Fin.cases <;> simp [plus,head,ext,y]
    calc
      f x = f (plus (fun i => x 0 * head i) (ext y)) := congrArg f dec
      _ = x 0 * f head + dot a y := by rw [hf, scaleIntAdd f hf, hg]
      _ = dot (Fin.cases (f head) a) x := by
        simp [dot, total, List.finRange_succ, Function.comp_def, y, Int.mul_comm]

end FiniteLinear

section Weights

/-- The fragment of ordered scalar arithmetic used below. Read 'times u z'
    as u times the integer z. These are hypotheses, not new axioms.
    The rationals are instantiated below. -/
structure WeightSpace (R : Type) [Zero R] [Add R] [LE R] where
  emb : Int → R
  times : R → Int → R
  half : R
  embZero : emb 0 = 0
  embAdd : ∀ x y, emb (x+y) = emb x + emb y
  embMul : ∀ x y, times (emb x) y = emb (x*y)
  order : ∀ x y, emb x ≤ emb y → x ≤ y
  zeroLE : (0:R) ≤ 0
  monoAdd : ∀ {a b c d : R}, a ≤ b → c ≤ d → a+c ≤ b+d
  shuffle : ∀ a b c d : R, (a+b)+(c+d) = (a+c)+(b+d)
  add0 : (0:R) + 0 = 0
  timesAdd : ∀ u v i, times (u+v) i = times u i + times v i
  plusInt : ∀ u i j, times u (i+j) = times u i + times u j
  timesZero : ∀ u, times u 0 = 0
  zeroTimes : ∀ i, times 0 i = 0
  timesOne : ∀ u, times u 1 = u
  iter : ∀ u i j, times (times u i) j = times u (i*j)
  ordered : ∀ {u i j}, 0 ≤ u → i ≤ j → times u i ≤ times u j
  halfNonneg : 0 ≤ half
  halfDouble : ∀ z, times half (2*z) = emb z

variable {R : Type} [Zero R] [Add R] [LE R] {d v : Nat}
variable (S : WeightSpace R)

def weighted (xs : List (Fin v × R)) (g : Fin v → Int) : R :=
  (xs.map fun p => S.times p.2 (g p.1)).sum

/-- Genuine finite barycentric representations; vertices may repeat. -/
def Bary (V : Fin v → Vec d) (k : Nat) (x : Vec d) : Prop :=
  ∃ xs : List (Fin v × R),
    (∀ p ∈ xs, (0:R) ≤ p.2) ∧
    (xs.map Prod.snd).sum = S.emb (k:Int) ∧
    ∀ t, weighted S xs (fun j => V j t) = S.emb (x t)

theorem weightedPlus (xs : List (Fin v × R)) (f g : Fin v → Int) :
    weighted S xs (fun j => f j + g j) = weighted S xs f + weighted S xs g := by
  induction xs with
  | nil => exact S.add0.symm
  | cons p xs ih =>
    change S.times p.2 (f p.1 + g p.1) + weighted S xs (fun j => f j + g j) =
      (S.times p.2 (f p.1) + weighted S xs f) + (S.times p.2 (g p.1) + weighted S xs g)
    rw [S.plusInt, ih, S.shuffle]

theorem weightedMul (xs : List (Fin v × R)) (f : Fin v → Int) (a : Int) :
    weighted S xs (fun j => a * f j) = S.times (weighted S xs f) a := by
  induction xs with
  | nil => exact (S.zeroTimes a).symm
  | cons p xs ih =>
    change S.times p.2 (a * f p.1) + weighted S xs (fun j => a * f j) =
      S.times (S.times p.2 (f p.1) + weighted S xs f) a
    rw [S.timesAdd, S.iter, ih, Int.mul_comm a]

theorem weightedConst (xs : List (Fin v × R)) (c : Int) :
    weighted S xs (fun _ => c) = S.times (xs.map Prod.snd).sum c := by
  induction xs with
  | nil => exact (S.zeroTimes c).symm
  | cons p xs ih =>
    change S.times p.2 c + weighted S xs (fun _ => c) =
      S.times (p.2 + (xs.map Prod.snd).sum) c
    rw [S.timesAdd, ih]

theorem weightedLE (xs : List (Fin v × R)) (f g : Fin v → Int)
    (hnn : ∀ p ∈ xs, (0:R) ≤ p.2) (hfg : ∀ j, f j ≤ g j) :
    weighted S xs f ≤ weighted S xs g := by
  induction xs with
  | nil => exact S.zeroLE
  | cons p xs ih =>
    exact S.monoAdd (S.ordered (hnn p (by simp)) (hfg p.1))
      (ih (fun q hq => hnn q (by simp [hq])))

theorem weightedRow (V : Fin v → Vec d) (x a : Vec d) (xs : List (Fin v × R))
    (hc : ∀ t, weighted S xs (fun j => V j t) = S.emb (x t)) :
    weighted S xs (fun j => dot a (V j)) = S.emb (dot a x) := by
  unfold dot total
  generalize List.finRange d = ts
  induction ts with
  | nil =>
    change weighted S xs (fun _ => 0) = S.emb 0
    rw [weightedConst, S.timesZero, S.embZero]
  | cons t ts ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [weightedPlus, weightedMul, hc, S.embMul, ih, S.embAdd, Int.mul_comm (x t)]

theorem baryOuter (V : Fin v → Vec d) (k : Nat) (x : Vec d) :
    Bary S V k x → Outer V k x := by
  rintro ⟨xs,hnn,hm,hc⟩ f hf c hbound
  obtain ⟨a,ha⟩ := additiveDot f hf
  have e := weightedLE S xs (fun j => f (V j)) (fun _ => c) hnn hbound
  simp only [ha] at e
  rw [weightedRow S V x a xs hc, weightedConst, hm, S.embMul] at e
  rw [ha]
  exact S.order _ _ e

theorem uniformWeight (js : List (Fin v)) (f : Fin v → Int) (u : R) :
    weighted S (js.map (fun j => (j,u))) f = S.times u (js.map f).sum := by
  induction js with
  | nil => exact (S.timesZero u).symm
  | cons j js ih =>
    change S.times u (f j) + weighted S (js.map (fun i => (i,u))) f =
      S.times u (f j + (js.map f).sum)
    rw [S.plusInt, ih]

theorem sumOnes (js : List (Fin v)) :
    (js.map fun _ => (1:Int)).sum = (js.length : Int) := by
  induction js with
  | nil => rfl
  | cons j js ih =>
    rw [List.map_cons, List.sum_cons, List.length_cons, Int.natCast_succ, ih, Int.add_comm]

theorem halfBary (V : Fin v → Vec d) (k : Nat) (x : Vec d)
    (js : List (Fin v)) (hlen : js.length = 2*k) (hx : vsum (js.map V) = scale 2 x) :
    Bary S V k x := by
  refine ⟨js.map fun j => (j,S.half), ?_, ?_, ?_⟩
  · intro p hp
    obtain ⟨j,_,rfl⟩ := List.mem_map.mp hp
    exact S.halfNonneg
  · have t := uniformWeight S js (fun _ => 1) S.half
    rw [sumOnes, hlen, Int.natCast_mul] at t
    change weighted S (js.map fun i => (i,S.half)) (fun _ => 1) =
      S.times S.half (2 * (k:Int)) at t
    rw [S.halfDouble] at t
    unfold weighted at t
    simp only [S.timesOne] at t
    exact t
  · intro t
    have he := congrFun hx t
    change vsum (js.map V) t = 2 * x t at he
    simp only [vsum, List.map_map, Function.comp_def] at he
    rw [uniformWeight, he, S.halfDouble]

end Weights

def ratWeights : WeightSpace Rat where
  emb z := (z:Rat)
  times x z := x * (z:Rat)
  half := (1:Rat)/2
  embZero := Rat.intCast_zero
  embAdd := Rat.intCast_add
  embMul i j := (Rat.intCast_mul i j).symm
  order _ _ := Rat.intCast_le_intCast.mp
  zeroLE := Rat.le_refl
  monoAdd h g := Rat.le_trans (Rat.add_le_add_right.mpr h) (Rat.add_le_add_left.mpr g)
  shuffle a b c d := by
    rw [Rat.add_assoc a b, Rat.add_left_comm b c, ← Rat.add_assoc a c]
  add0 := by decide +kernel
  timesAdd x y i := Rat.add_mul x y i
  plusInt x i j := by rw [Rat.intCast_add, Rat.mul_add]
  timesZero x := by simp
  zeroTimes _ := Rat.zero_mul _
  timesOne x := by simp
  iter x i j := by rw [Rat.intCast_mul, Rat.mul_assoc]
  ordered h e := Rat.mul_le_mul_of_nonneg_left (Rat.intCast_le_intCast.mpr e) h
  halfNonneg := by decide +kernel
  halfDouble z := by
    have hh : (1:Rat)/2 * ((2:Int):Rat) = 1 := by decide +kernel
    rw [Rat.intCast_mul, ← Rat.mul_assoc, hh, Rat.one_mul]

end Tensor105

namespace Tensor105

/-- A column of the simplex with last column the negative sum of the basis. -/
def simplex (size col row : Nat) : Int :=
  if col + 1 = size then -1 else if col = row then 1 else 0

/-- All the columns, in lexicographic order on 3 × 7 × 5;
    coordinates in lexicographic order on 2 × 6 × 4. -/
def col (j : Fin 105) : Vec 48 := fun t =>
  simplex 3 (j.val / 35) (t.val / 24) *
  simplex 7 (j.val / 5 % 7) (t.val / 4 % 6) *
  simplex 5 (j.val % 5) (t.val % 4)

def faceIndices : Vector (Fin 105) 26 := #v[1, 2, 5, 10, 19, 24, 28, 33, 38, 44, 49, 50, 55, 61, 62, 66, 67, 74, 78, 83, 86, 87, 91, 92, 95, 100]
def sel (i : Fin 26) := faceIndices[i]
def hData : Vector Int 48 :=
  #v[1, 1, 1, 0, 1, 0, 0, -1, 1, 0, 0, -1, 0, -1, -1, -1, 0, -1, -1, -1, 0, 0, 0, 0, 1, 0, 0, 1, 0, -1, -1, -1, 0, -1, -1, -1, 1, -1, -1, 0, 1, -1, -1, 0, 0, 0, 0, 0]
def hole : Vec 48 := fun i => hData[i]
def eData : Vector Int 48 :=
  #v[-24, 128, 128, -116, 128, 34, 34, -98, 128, 34, 34, -98, -58, -49, -49, 28, -58, -49, -49, 28, -58, -49, -49, 128, 12, -64, -64, 128, -64, -17, -17, -30, -64, -17, -17, -30, 128, -79, -79, 62, 128, -79, -79, 62, -70, 128, 128, -96]
def expose : Vec 48 := fun i => eData[i]

/-- The 26 rows of twice the inverse minor, padded with zero columns. -/
def uData : Vector (Vector Int 48) 26 :=
  #v[#v[0, 2, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, -2, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 2, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, -2, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 2, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 2, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, -2, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 2, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, -2, 0, 0, 2, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, -2, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, 0, -2, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, -2, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, 0, -2, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 2, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, -2, 2, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, -2, 0, 2, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, -2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, -2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
     #v[0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
def adapter (i : Fin 26) : Vec 48 := fun t => uData[i][t]

set_option maxHeartbeats 10000000
set_option maxRecDepth 20000

/-- The first axis carries labels 1,2,3. The two other label maps and
    all three exposing tables include their omitted last coordinates. -/
def colourB : Vector Nat 7 := #v[0, 1, 1, 2, 2, 3, 3]
def colourC : Vector Nat 5 := #v[0, 1, 1, 2, 3]
def colourTest (j : Fin 105) : Prop :=
  j.val / 35 + 1 = (colourB[j.val / 5 % 7] ^^^ colourC[j.val % 5])
def scoreTable : Vector (Vector (Vector Int 4) 4) 3 :=
  #v[#v[#v[-24,128,-116,-116], #v[128,34,-98,-98], #v[-58,-49,28,128], #v[-58,-49,128,28]],
     #v[#v[12,-64,128,-12], #v[-64,-17,-30,128], #v[128,-79,62,-32], #v[-70,128,-96,-90]],
     #v[#v[12,-64,-12,128], #v[-64,-17,128,-30], #v[-70,128,-90,-96], #v[128,-79,-32,62]]]
def score (j : Fin 105) : Int :=
  scoreTable[j.val / 35]'(by omega)
    |>.get (Fin.ofNat 4 colourB[j.val / 5 % 7])
    |>.get (Fin.ofNat 4 colourC[j.val % 5])

theorem byColour : ∀ j, dot expose (col j) = score j := by decide +kernel
theorem colourClassification : ∀ j, dot expose (col j) = 128 ↔ colourTest j := by
  unfold colourTest
  decide +kernel

theorem halfSum : ∀ t : Fin 48,
    vsum (((List.finRange 26).map sel).map col) t = scale 2 hole t := by decide +kernel

theorem exposedOn : ∀ i : Fin 26, dot expose (col (sel i)) = 128 := by decide +kernel

theorem exposedOff : ∀ j : Fin 105,
    (∃ i : Fin 26, sel i = j) ∨ (-116 ≤ dot expose (col j) ∧ dot expose (col j) ≤ 62) :=
  by decide +kernel

theorem parityRows : ∀ (i : Fin 26) (t : Fin 48),
    adapter i t % 2 = adapter 0 t % 2 := by decide +kernel

theorem adapterBounds : ∀ (i : Fin 26) (t : Fin 48),
    -2 ≤ adapter i t ∧ adapter i t ≤ 2 := by decide +kernel

theorem colBounds : ∀ (j : Fin 105) (t : Fin 48),
    -1 ≤ col j t ∧ col j t ≤ 1 := by decide +kernel

theorem valueAtHole : dot expose hole = 1664 := by decide +kernel

theorem adapterAtHole : ∀ i : Fin 26, dot (adapter i) hole = 1 := by decide +kernel

theorem deltaTotal : ∀ j : Fin 26, total (fun i : Fin 26 => if i = j then 2 else 0) = 2 :=
  by decide +kernel

theorem inverse : ∀ i j : Fin 26,
    dot (adapter i) (col (sel j)) = if i = j then 2 else 0 := by decide +kernel

theorem marked_iff_maximal (j : Fin 105) :
    dot expose (col j) = 128 ↔ ∃ i : Fin 26, sel i = j := by
  constructor
  · intro h
    rcases exposedOff j with h' | h'
    · exact h'
    · omega
  · rintro ⟨i, rfl⟩
    exact exposedOn i

theorem marked_injective {i j : Fin 26} (e : sel i = sel j) : i = j := by
  have t := inverse i i
  rw [e, inverse] at t
  split at t
  · assumption
  · simp at t

theorem inThirteen : Inner col 13 hole := by
  refine ⟨2, by decide, (List.finRange 26).map sel, ?_, ?_⟩
  · rw [List.length_map, List.length_finRange]
  · exact funext halfSum

theorem adapterLower (i : Fin 26) (j : Fin 105) : -96 ≤ dot (adapter i) (col j) := by
  have bound (t : Fin 48) : -2 ≤ adapter i t * col j t := by
    obtain ⟨hl, hu⟩ := adapterBounds i t
    obtain ⟨cl, cu⟩ := colBounds j t
    have fork : col j t = -1 ∨ col j t = 0 ∨ col j t = 1 := by omega
    rcases fork with e | e | e <;> rw [e] <;> simp <;> omega
  have h := sumLower (List.finRange 48) (fun t => adapter i t * col j t) (-2) bound
  rw [List.length_finRange] at h
  exact h

/-- A single exposing functional, 26 row cuts and a joint cut. -/
theorem certified : Barrier col hole 13 expose adapter 0 128 40 := by
  refine ⟨valueAtHole, adapterAtHole, parityRows, ?_, ?_, ?_⟩
  · intro j
    rcases exposedOff j with ⟨i, rfl⟩ | h
    · rw [exposedOn]; exact Int.le_refl _
    · omega
  · intro i j
    rcases exposedOff j with ⟨a, rfl⟩ | h
    · rw [exposedOn, inverse]
      split <;> decide
    · have := adapterLower i j
      omega
  · intro j
    rcases exposedOff j with ⟨a, rfl⟩ | h
    · simp only [inverse, exposedOn, deltaTotal]
      decide
    · have low := sumLower (List.finRange 26) (fun i => dot (adapter i) (col j))
        (-96) (fun i => adapterLower i j)
      rw [List.length_finRange] at low
      unfold total
      omega

theorem tensor105_generic (P : Nat → Vec 48 → Prop) (hp : Between col P) :
    P 13 hole ∧ NoSplit P 13 hole ∧ NoUnitSum P 13 hole :=
  certified.hole (by decide) inThirteen P hp

theorem tensor105_degree13 :
    Inner col 13 hole ∧ NoSplit (Outer col) 13 hole ∧ NoUnitSum (Outer col) 13 hole :=
  ⟨inThirteen, certified.noSplit, noUnit_of_noSplit (by decide) certified.noSplit⟩

theorem tensor105_rational :
    Inner col 13 hole ∧ NoSplit (Inner col) 13 hole ∧ NoUnitSum (Inner col) 13 hole :=
  tensor105_generic _ (fun k x => ⟨id, innerOuter _ k x⟩)

/-- One explicit mixture with coefficient 1/2 per marked column,
    and exclusion of every positive binary split, for any ordered scalar
    model satisfying the elementary arithmetic of WeightSpace. -/
theorem tensor105_weighted {R : Type} [Zero R] [Add R] [LE R] (S : WeightSpace R) :
    Bary S col 13 hole ∧ NoSplit (Bary S col) 13 hole ∧ NoUnitSum (Bary S col) 13 hole := by
  refine ⟨halfBary S col 13 hole ((List.finRange 26).map sel) ?_ (funext halfSum), ?_, ?_⟩
  · rw [List.length_map, List.length_finRange]
  · intro a z ha hz haz x y hx hy
    exact certified.noSplit a z ha hz haz x y (baryOuter S col a x hx) (baryOuter S col z y hy)
  · intro xs hlen hs
    exact noUnit_of_noSplit (by decide) certified.noSplit xs hlen
      (fun x h => baryOuter S col 1 x (hs x h))

def RatHull (k : Nat) (x : Vec 48) : Prop :=
  ∃ xs : List (Fin 105 × Rat),
    (∀ p ∈ xs, 0 ≤ p.2) ∧
    (xs.map Prod.snd).sum = ((k:Int):Rat) ∧
    ∀ t, (xs.map fun p => p.2 * ((col p.1 t):Rat)).sum = ((x t):Rat)

theorem tensor105_ratHull :
    RatHull 13 hole ∧ NoSplit RatHull 13 hole ∧ NoUnitSum RatHull 13 hole :=
  tensor105_weighted ratWeights

end Tensor105
