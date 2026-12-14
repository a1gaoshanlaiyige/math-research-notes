/-
Exact nilpotency class for the cyclic Ingleton family.
Lean 4.26.0, depending only on IngletonFamily (itself Std-only).

We use the recursive upper central series, starting with the identity.
For n = p^r the wreath product UT_3(F_p) wr C_n has class exactly 2*n.
For r >= 3 the same group violates Ingleton. No appeal to a general
nilpotency theorem for p-groups or wreath products is needed.
-/
import IngletonFamily

namespace IngletonFamily.ClassProof

set_option maxHeartbeats 1200000

def Prime (p : Nat) := 1 < p ∧ ∀ a : Nat, a ∣ p → a = 1 ∨ a = p

variable {s m : Nat}

local notation "F" => Fin (s+2)
local notation "T" => Fin (m+1)
local notation "Word" => T → F
local notation "G" => Wreath s m

/- A finite-difference proof of Frobenius. Put E f(i) = f(i+1),
   D = I - E, M f(i) = i f(i). Then [D^t,M] = -t E D^(t-1).
   Hence D^p commutes with M. At 0, all interior points of the
   p-step stencil can be eliminated by multiplying by (k - M). -/

def c (i : Nat) : F := Fin.ofNat _ i

theorem c0 : c (s:=s) 0 = 0 := by apply Fin.ext; simp [c]

theorem cp : c (s:=s) (s+2) = 0 := by apply Fin.ext; simp [c]

theorem cs (i : Nat) : c (s:=s) (i+1) = c i + 1 := by
  rw [c, c, Fin.ofNat_add, Fin.val_one]

theorem cancel_c (hp : Prime (s+2)) {k : Nat} (hk : 0 < k) (hlt : k < s+2)
    {x y : F} (h : c k*x = c k*y) : x = y := by
  have cop : Nat.Coprime (s+2) k := by
    apply Nat.coprime_iff_gcd_eq_one.mpr
    rcases hp.2 _ (Nat.gcd_dvd_left (s+2) k) with h|h
    · exact h
    · have t := Nat.gcd_dvd_right (s+2) k
      rw [h] at t
      exact False.elim (Nat.not_le_of_gt hlt (Nat.le_of_dvd hk t))
  have z : c k*(x-y) = 0 := by grind
  have e := congrArg Fin.val z
  rw [Fin.val_mul, c, Fin.val_ofNat, Nat.mod_eq_of_lt hlt, Fin.val_zero] at e
  have dvd := cop.dvd_of_dvd_mul_left (Nat.dvd_of_mod_eq_zero e)
  have z' : x-y = 0 := by
    apply Fin.ext
    rw [Fin.val_zero, ← Nat.mod_eq_of_lt (x-y).isLt, Nat.mod_eq_zero_of_dvd dvd]
  grind

def fd (f : Nat → F) : Nat → Nat → F
  | 0 => f
  | r+1 => fun i => fd f r i - fd f r (i+1)

theorem fd_succ (f : Nat → F) (t i : Nat) :
    fd f (t+1) i = fd f t i - fd f t (i+1) := rfl

theorem fdM (f : Nat → F) (a : F) (t i : Nat) :
    fd (fun j => (a-c j)*f j) (t+1) i =
      (a-c i)*fd f (t+1) i + c (t+1)*fd f t (i+1) := by
  induction t generalizing i with
  | zero =>
    simp only [fd, cs, c0]
    grind
  | succ t ih =>
    rw [fd_succ _ (t+1) i, ih i, ih (i+1), cs (t+1), cs i]
    simp only [fd]
    grind

theorem fdMp (f : Nat → F) (a : F) :
    fd (fun j => (a-c j)*f j) (s+2) 0 = a*fd f (s+2) 0 := by
  rw [fdM f a (s+1) 0, c0, cp]
  grind

theorem fd_tail (f : Nat → F) (t i : Nat)
    (h : ∀ j, i < j → j ≤ i+t → f j = 0) :
    fd f t i = f i := by
  induction t generalizing i with
  | zero => rfl
  | succ t ih =>
    rw [fd_succ, ih i (by intro j hj hj'; exact h j hj (by omega)),
      ih (i+1) (by intro j hj hj'; exact h j (by omega) (by omega)),
      h (i+1) (by omega) (by omega)]
    grind

theorem eliminate (hp : Prime (s+2)) (f : Nat → F) (k : Nat) (hk : k < s+2)
    (h : ∀ j, k < j → j ≤ s+2 → f j = 0) :
    fd f (s+2) 0 = f 0 := by
  induction k generalizing f with
  | zero =>
    exact fd_tail f (s+2) 0 (by simpa using h)
  | succ k ih =>
    let g : Nat → F := fun j => (c (k+1)-c j)*f j
    have z : fd g (s+2) 0 = g 0 := by
      apply ih g (by omega)
      intro j hj ht
      dsimp only [g]
      by_cases e : j = k+1
      · rw [e]; grind
      · rw [h j (by omega) ht]; grind
    dsimp only [g] at z
    rw [fdMp, c0] at z
    exact cancel_c hp (Nat.succ_pos _) hk (by grind)

theorem fd_const (f : Nat → F) (a : F) (t i : Nat) :
    fd (fun j => f j - a) (t+1) i = fd f (t+1) i := by
  induction t generalizing i with
  | zero => simp only [fd]; grind
  | succ t ih => rw [fd_succ _ (t+1) i, ih, ih, fd_succ f (t+1) i]

theorem frob (hp : Prime (s+2)) (f : Nat → F) :
    fd f (s+2) 0 = f 0 - f (s+2) := by
  have h := eliminate hp (fun i => f i - f (s+2)) (s+1) (by omega) (by
    intro j hj hj'
    rw [show j = s+2 by omega]
    exact Fin.sub_self)
  rw [fd_const f (f (s+2)) (s+1)] at h
  exact h

/- Directional differences on the actual cyclic shift group. -/

def cyc (i : Nat) : T := Fin.ofNat _ i

theorem cyc0 : cyc (m:=m) 0 = 0 := by apply Fin.ext; simp [cyc]

theorem cycn : cyc (m:=m) (m+1) = 0 := by apply Fin.ext; simp [cyc]

theorem cyc1 : cyc (m:=m) 1 = 1 := rfl

theorem cycs (j : Nat) : cyc (m:=m) (j+1) = cyc j + 1 := by
  apply Fin.ext
  rw [cyc, cyc, Fin.val_ofNat, Fin.val_add, Fin.val_ofNat, Nat.mod_add_mod]
  change (j+1)%(m+1) = (j + 1%(m+1))%(m+1)
  rw [Nat.add_mod_mod]

theorem cycm (i j : Nat) : cyc (m:=m) (i*j) = cyc i * cyc j := by
  apply Fin.ext
  rw [cyc, cyc, cyc, Fin.val_ofNat, Fin.val_mul, Fin.val_ofNat, Fin.val_ofNat,
    Nat.mod_mul_mod, Nat.mul_mod_mod]

def dif (k : T) (f : Word) : Word := fun i => f i - f (i-k)

def it (k : T) : Nat → Word → Word
  | 0, f => f
  | t+1, f => dif k (it k t f)

theorem it_succ (k : T) (t : Nat) (f : Word) :
    it k (t+1) f = dif k (it k t f) := rfl

theorem it_add (k : T) (a b : Nat) (f : Word) :
    it k (a+b) f = it k b (it k a f) := by
  induction b with
  | zero => rfl
  | succ b ih => rw [Nat.add_succ a b, it_succ, ih, it_succ k b]

theorem it_mul {j k : T} {a : Nat} (h : ∀ f : Word, it k a f = dif j f) (b : Nat)
    (f : Word) : it k (a*b) f = it j b f := by
  induction b with
  | zero => rw [Nat.mul_zero]; rfl
  | succ b ih => rw [Nat.mul_succ, it_add, ih, h, it_succ]

theorem sample (f : Word) (k i : T) (t j : Nat) :
    fd (fun a => f (i - cyc a*k)) t j = it k t f (i - cyc j*k) := by
  induction t generalizing j with
  | zero => rfl
  | succ t ih =>
    rw [fd_succ, ih, ih, it_succ, cycs]
    unfold dif
    rw [show i - (cyc j+1)*k = i - cyc j*k - k by grind]

theorem it_p (hp : Prime (s+2)) (k : T) (f : Word) :
    it k (s+2) f = dif (cyc (s+2)*k) f := by
  funext i
  have e := frob hp (fun a => f (i - cyc a*k))
  rw [sample, cyc0, Fin.zero_mul, tz] at e
  exact e

theorem it_power (hp : Prime (s+2)) (r : Nat) (k : T) (f : Word) :
    it k ((s+2)^r) f = dif (cyc ((s+2)^r)*k) f := by
  induction r generalizing f with
  | zero => rw [Nat.pow_zero, cyc1, Fin.one_mul]; rfl
  | succ r ih =>
    rw [Nat.pow_succ, it_mul ih, it_p hp, cycm]
    rw [show cyc (s+2)*(cyc ((s+2)^r)*k) = cyc ((s+2)^r)*cyc (s+2)*k by grind]

def ann (r : Nat) (f : Word) : Prop := ∀ i, it 1 r f i = 0

theorem ann_all (hp : Prime (s+2)) {r : Nat} (hn : m+1 = (s+2)^r)
    (f : Word) : ann (m+1) f := by
  intro i
  have e := congrArg (fun a => it (1:T) a f i) hn
  have z : cyc (m:=m) ((s+2)^r) = 0 := (congrArg (cyc (m:=m)) hn.symm).trans cycn
  apply e.trans
  change it 1 ((s+2)^r) f i = 0
  rw [it_power hp, z, Fin.zero_mul]
  unfold dif
  rw [tz, Fin.sub_self]

theorem it_comm (k j : T) (t : Nat) (f : Word) :
    it k t (dif j f) = dif j (it k t f) := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [it_succ, ih, it_succ k t f]
    funext i
    unfold dif
    rw [show i-k-j = i-j-k by grind]
    grind

theorem const_dif (f : Word) (h : ∀ i, dif 1 f i = 0) (k i : T) : dif k f i = 0 := by
  induction k using Fin.induction with
  | zero => unfold dif; rw [tz, Fin.sub_self]
  | succ k ih =>
    have e : k.succ = k.castSucc + 1 := by
      apply Fin.ext
      have ne : k.castSucc ≠ Fin.last m := by
        intro p
        have t := congrArg Fin.val p
        exact Nat.ne_of_lt k.isLt t
      rw [Fin.val_add_one, if_neg ne]
      rfl
    have u := h (i-k.castSucc)
    unfold dif at *
    rw [e, ← ts]
    grind

theorem ann_dif {t : Nat} {f : Word} (h : ann (t+1) f) (k : T) : ann t (dif k f) := by
  intro i
  rw [it_comm]
  exact const_dif _ h k i

theorem it_sub (k : T) (t : Nat) (f g : Word) :
    it k t (fun i => f i - g i) = fun i => it k t f i - it k t g i := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [it_succ, ih, it_succ k t f, it_succ k t g]
    funext i
    unfold dif
    grind

theorem ann_sub {t : Nat} {f g : Word} (a : ann t f) (b : ann t g) :
    ann t (fun i => f i - g i) := by
  intro i
  rw [it_sub]
  simp only [a i,b i,Fin.sub_self]

/- Nilpotency is stated in terms of the upper central series. For
   arbitrary g,h the convention for [g,h] here is (gh)(hg)^(-1).
   The previous term fails when there is a left-nested nonidentity
   commutator of length equal to the proposed class. -/

def Upper {α : Type} (mul : α → α → α) (unit : α) (inv : α → α) : Nat → α → Prop
  | 0, a => a = unit
  | t+1, a => ∀ b, Upper mul unit inv t (mul (mul a b) (inv (mul b a)))

def ExactClass {α : Type} (mul : α → α → α) (unit : α) (inv : α → α) (r : Nat) :=
  (∀ a, Upper mul unit inv r a) ∧ ¬ (∀ a, Upper mul unit inv (r-1) a)

def bracket (a b : G) : G := gm (gm a b) (gi (gm b a))
def pz (a : G) : Word := fun i => (a.w i).z
abbrev U (t : Nat) (a : G) := Upper gm ge gi t a

theorem bracket_k (a b : G) : (bracket a b).k = 0 := by
  simp only [bracket, gm, gi]
  grind

theorem bracket_cell (a b : G) (i : T) :
    (bracket a b).w i = km ((gm a b).w i) (ki ((gm b a).w i)) := by
  let j := (gm a b).k
  have h : (gm b a).k = j := by simp only [j,gm]; grind
  change km ((gm a b).w i) (ki ((gm b a).w (i-j- -(gm b a).k))) = _
  rw [h, ts, t3, tz]

theorem bracket_x (a b : G) :
    px (bracket a b) = fun i => dif b.k (px a) i - dif a.k (px b) i := by
  funext i
  simp only [px, bracket_cell, km, ki, gm, dif]
  grind

theorem bracket_y (a b : G) :
    py (bracket a b) = fun i => dif b.k (py a) i - dif a.k (py b) i := by
  funext i
  simp only [py, bracket_cell, km, ki, gm, dif]
  grind

theorem bracket_bx {a : G} (hk : a.k=0) (b : G) :
    px (bracket a b) = dif b.k (px a) := by
  funext i
  rw [bracket_x, hk]
  simp only [dif,tz,Fin.sub_self]

theorem bracket_by {a : G} (hk : a.k=0) (b : G) :
    py (bracket a b) = dif b.k (py a) := by
  funext i
  rw [bracket_y, hk]
  simp only [dif,tz,Fin.sub_self]

def Zword (a : G) := a.k = 0 ∧ (∀ i, px a i = 0) ∧ (∀ i, py a i = 0)

theorem bracket_Zword {a : G} (ha : Zword a) (b : G) :
    Zword (bracket a b) := by
  refine ⟨bracket_k a b, ?_, ?_⟩
  · intro i
    rw [bracket_bx ha.1]
    simp only [dif, ha.2.1, Fin.sub_self]
  · intro i
    rw [bracket_by ha.1]
    simp only [dif, ha.2.2, Fin.sub_self]

theorem bracket_z {a : G} (ha : Zword a) (b : G) :
    pz (bracket a b) = dif b.k (pz a) := by
  obtain ⟨hk,hx,hy⟩ := ha
  unfold px at hx
  unfold py at hy
  funext i
  simp only [pz, bracket_cell, km, ki, gm, dif, hk, tz, hx, hy]
  grind

theorem upper_z {a : G} {t : Nat} (h : Zword a) (z : ann t (pz a)) : U t a := by
  induction t generalizing a with
  | zero =>
    change a = ge
    apply gext h.1
    intro i
    exact kext (h.2.1 i) (h.2.2 i) (z i)
  | succ t ih =>
    intro b
    apply ih (bracket_Zword h b)
    rw [bracket_z h b]
    exact ann_dif z b.k

theorem upper_base (hp : Prime (s+2)) {r : Nat} (hn : m+1 = (s+2)^r)
    {a : G} {t : Nat} (hk : a.k=0) (hx : ann t (px a)) (hy : ann t (py a)) :
    U (m+1+t) a := by
  induction t generalizing a with
  | zero =>
    exact upper_z ⟨hk, hx, hy⟩ (ann_all hp hn _)
  | succ t ih =>
    intro b
    apply ih (bracket_k a b)
    · rw [bracket_bx hk]
      exact ann_dif hx b.k
    · rw [bracket_by hk]
      exact ann_dif hy b.k

theorem class_le (hp : Prime (s+2)) {r : Nat} (hn : m+1 = (s+2)^r)
    (a : G) : U (2*(m+1)) a := by
  rw [Nat.two_mul, Nat.add_succ (m+1) m]
  intro b
  apply upper_base hp hn (t:=m) (bracket_k a b)
  · rw [bracket_x]
    exact ann_sub (ann_dif (ann_all hp hn (px a)) _) (ann_dif (ann_all hp hn (px b)) _)
  · rw [bracket_y]
    exact ann_sub (ann_dif (ann_all hp hn (py a)) _) (ann_dif (ann_all hp hn (py b)) _)

/- A witness for the lower bound, valid for any modulus >= 2 and
   any number of slots >= 1. Rotate a marked matrix m times by
   commutators, hit the other axis at zero, and rotate m more times.
   Only at the next difference could the mark have wrapped around. -/

theorem marked : it (1:T) m (mark (s:=s)) 0 = 1 := by
  have h := sample (mark (s:=s)) (1:T) 0 m 0
  rw [cyc0, Fin.zero_mul, tz] at h
  rw [← h, fd_tail]
  · rw [cyc0, Fin.zero_mul, tz, mark0]
  · intro j hj hj'
    have ne : cyc (m:=m) j ≠ 0 := by
      intro e
      have v := congrArg Fin.val e
      rw [cyc, Fin.val_ofNat, Fin.val_zero, Nat.mod_eq_of_lt (by omega)] at v
      omega
    rw [Fin.mul_one]
    exact markNZ _ ne

def chain (a b : G) : Nat → G
  | 0 => a
  | t+1 => bracket (chain a b t) b

theorem u_chain {a : G} (b : G) (r t : Nat) (h : U (t+r) a) : U t (chain a b r) := by
  induction r generalizing t with
  | zero => exact h
  | succ r ih =>
    rw [show t + (r+1) = t+1+r by omega] at h
    exact ih (t+1) h b

theorem chain_base {a : G} (h : a.k=0) (b : G) (t : Nat) : (chain a b t).k = 0 := by
  cases t with
  | zero => exact h
  | succ => exact bracket_k _ _

theorem chain_x {a : G} (h : a.k=0) (b : G) (t : Nat) :
    px (chain a b t) = it b.k t (px a) := by
  induction t with
  | zero => rfl
  | succ t ih =>
    rw [chain, bracket_bx (chain_base h b t), ih, it_succ]

theorem chain_z {a : G} (h : Zword a) (b : G) (t : Nat) :
    Zword (chain a b t) ∧ pz (chain a b t) = it b.k t (pz a) := by
  induction t with
  | zero => exact ⟨h,rfl⟩
  | succ t ih =>
    rw [chain]
    exact ⟨bracket_Zword ih.1 b,by rw [bracket_z ih.1, ih.2, it_succ]⟩

def ax : G := wa 0 mark
def ay : G := wb 0 mark
def rot : G := ⟨1,fun _ => ke⟩

theorem hit {a : G} (h : a.k=0) (hx : px a 0 = 1) :
    Zword (bracket a ay) ∧ pz (bracket a ay) = mark := by
  refine ⟨⟨bracket_k _ _,?_,?_⟩,?_⟩
  · intro i
    rw [bracket_bx h]
    simp only [dif,ay,wb,tz,Fin.sub_self]
  · intro i
    rw [bracket_by h]
    simp only [dif,ay,wb,tz,Fin.sub_self]
  · funext i
    simp only [pz, bracket_cell, ay, wb, km, ki, gm, h, tz]
    by_cases e : i = 0
    · unfold px at hx
      rw [e, mark0, hx]
      grind
    · rw [mark, if_neg e]
      grind

theorem class_gt : ¬ (∀ a : G, U (2*(m+1)-1) a) := by
  intro allU
  let x : G := chain ax rot m
  have hx : px x 0 = 1 := by
    unfold x
    rw [chain_x (show (ax : G).k=0 by rfl)]
    exact marked
  have hxk : x.k = 0 := chain_base rfl _ _
  let z := bracket x ay
  have hz : Zword z ∧ pz z = mark := hit hxk hx
  have p : pz (chain z rot m) 0 = 1 := by
    rw [(chain_z hz.1 rot m).2,hz.2]
    exact marked
  have u := allU ax
  rw [show 2*(m+1)-1 = m+1+m by omega] at u
  have v : U (m+1) x := u_chain rot m (m+1) u
  have w : U m z := v ay
  have e : chain z rot m = ge := u_chain rot m 0 (by rwa [Nat.zero_add])
  rw [e] at p
  exact oneNZ (s:=s) p.symm

theorem exact_class (hp : Prime (s+2)) {r : Nat} (hn : m+1 = (s+2)^r) :
    ExactClass (gm (s:=s) (m:=m)) ge gi (2*(m+1)) :=
  ⟨class_le hp hn, class_gt⟩

theorem ExactClass.minimum {α : Type} {mul : α → α → α} {unit : α} {inv : α → α}
    {r : Nat} (h : ExactClass mul unit inv r) (t : Nat)
    (hu : ∀ a, Upper mul unit inv t a) : r ≤ t := by
  have up : ∀ j, t ≤ j → ∀ a, Upper mul unit inv j a := by
    intro j hj
    induction hj with
    | refl => exact hu
    | step _ ih => exact fun a b => ih _
  by_cases e : r ≤ t
  · exact e
  exact False.elim (h.2 (up (r-1) (by omega)))

/- The class assertion and the offender are witnessed by the same group. -/

def Classified (p n : Nat) : Prop :=
  ∃ (β : Type) (mul : β → β → β) (unit : β) (inv : β → β),
    GroupLaw mul unit inv ∧ Nonempty (Iso β (Fin (p^(3*n)*n))) ∧
    ExactClass mul unit inv (2*n) ∧
    ∃ P Q R S : β → Prop, Closed mul unit inv P ∧ Closed mul unit inv Q ∧
    Closed mul unit inv R ∧ Closed mul unit inv S ∧
    Count (P ⊓ₛ Q) n ∧ Count (P ⊓ₛ R) n ∧ Count (P ⊓ₛ S) (p^(n-1)) ∧
    Count (Q ⊓ₛ R) (p^(n-1)) ∧ Count (Q ⊓ₛ S) n ∧ Count (R ⊓ₛ S) 1 ∧
    ¬ Ingleton P Q R S

theorem classified_offenders (p r : Nat) (hp : Prime p) (hr : 2 < r) :
    Classified p (p^r) := by
  have hgt := Nat.pow_lt_pow_right hp.1 hr
  have p2 := hp.1
  have hn : 0 < p^r := Nat.pow_pos (by omega)
  obtain ⟨s,rfl⟩ : ∃ s, p = s+2 := ⟨p-2,by omega⟩
  obtain ⟨m,hm⟩ : ∃ m, (s+2)^r = m+1 := ⟨(s+2)^r-1,by omega⟩
  rw [hm] at hgt ⊢
  exact ⟨Wreath s m, gm, ge, gi, gg, ⟨gCount⟩, exact_class hp hm.symm,
    A, B, C, D, cA, cB, cC, cD, nAB, nAC, nAD, nBC, nBD, nCD,
    fun h => Nat.not_le_of_gt hgt (threshold.mp h)⟩

def OddCount {α : Type} (P : α → Prop) := ∃ k : Nat, Count P (2*k+1)

theorem prime_three : Prime 3 := by
  refine ⟨by decide,?_⟩
  intro a ha
  have hl := Nat.le_of_dvd (by decide : 0<3) ha
  have h0 : a ≠ 0 := by intro h; rw [h] at ha; exact (by decide : ¬ 0 ∣ 3) ha
  have h2 : a ≠ 2 := by intro h; rw [h] at ha; exact (by decide : ¬ 2 ∣ 3) ha
  omega

theorem odd_nilpotent_offender :
    ∃ (β : Type) (mul : β → β → β) (unit : β) (inv : β → β),
    GroupLaw mul unit inv ∧ Nonempty (Iso β (Fin (3^84))) ∧
    (∃ k : Nat, 3^84 = 2*k+1) ∧ ExactClass mul unit inv 54 ∧
    ∃ P Q R S : β → Prop, Closed mul unit inv P ∧ Closed mul unit inv Q ∧
    Closed mul unit inv R ∧ Closed mul unit inv S ∧
    OddCount (P ⊓ₛ Q) ∧ OddCount (P ⊓ₛ R) ∧ OddCount (P ⊓ₛ S) ∧
    OddCount (Q ⊓ₛ R) ∧ OddCount (Q ⊓ₛ S) ∧ OddCount (R ⊓ₛ S) ∧
    ¬ Ingleton P Q R S := by
  obtain ⟨β,mul,unit,inv,law,size,cl,P,Q,R,S,a,b,c',e,
    h12,h13,h14,h23,h24,h34,hbad⟩ := classified_offenders 3 3 prime_three (by decide)
  exact ⟨β,mul,unit,inv,law,size,⟨3^84/2,by decide⟩,cl,P,Q,R,S,a,b,c',e,
    ⟨13,h12⟩,⟨13,h13⟩,⟨3^26/2,h14⟩,⟨3^26/2,h23⟩,⟨13,h24⟩,⟨0,h34⟩,hbad⟩

#print axioms exact_class
#print axioms ExactClass.minimum
#print axioms classified_offenders
#print axioms odd_nilpotent_offender

end IngletonFamily.ClassProof
