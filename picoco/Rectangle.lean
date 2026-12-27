/-
Numerical steps in "A sharp curve bound for finite Cayley–Bacharach schemes".
Lean 4.26.0, standard library only. This file treats sequences of natural
numbers. Geometric facts used to obtain its hypotheses are external.
-/
import Std

namespace CBRectangle

/-- The sum of the first n entries, with indices 0 through n - 1. -/
def total (u : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => total u n + u n

/-- Diagonal lengths for an a by b rectangle with a ≤ b. -/
def diag (a b i : Nat) : Nat := min (i + 1) (min a (a + b - 1 - i))

/-- Macaulay's small-value consequence, in the range we use. -/
def Growth (u : Nat → Nat) (N : Nat) : Prop :=
  ∀ i, i + 1 < N → u i ≤ i → u (i + 1) ≤ u i

/-- The plateau that would produce a curve of degree below a. -/
def Plateau (u : Nat → Nat) (a N : Nat) : Prop :=
  ∃ q, q + 1 < N ∧ 0 < u q ∧ u q ≤ q ∧ u q < a ∧ u q = u (q + 1)

/-- Any entry below the rectangle forces a small plateau. -/
theorem find_plateau {u : Nat → Nat} {a b i : Nat}
    (pos : ∀ j, j < a + b - 1 → 0 < u j)
    (grow : Growth u (a + b - 1))
    (low : u i < diag a b i) :
    Plateau u a (a + b - 1) := by
  have aux : ∀ k j, u j = k → u j < diag a b j → Plateau u a (a + b - 1) := by
    intro k
    induction k using Nat.strongRecOn with
    | ind k ih =>
      intro j hj lt
      unfold diag at lt
      have pj := pos j (by omega)
      have next : j + 1 < a + b - 1 := by omega
      have step := grow j next (by omega)
      by_cases eq : u j = u (j + 1)
      · exact ⟨j, next, pj, by omega, by omega, eq⟩
      · exact ih (u (j+1)) (by omega) (j+1) rfl (by unfold diag; omega)
  exact aux (u i) i rfl low

theorem envelope {u : Nat → Nat} {a b : Nat}
    (pos : ∀ j, j < a + b - 1 → 0 < u j)
    (grow : Growth u (a + b - 1))
    (none : ¬ Plateau u a (a + b - 1)) :
    ∀ i, diag a b i ≤ u i := by
  intro i
  exact Nat.le_of_not_gt (fun h => none (find_plateau pos grow h))

private def quad (n : Nat) := n * (n + 1)

private theorem qstep (n : Nat) : quad (n+1) = quad n + 2*(n+1) := by
  simp only [quad, Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
  omega

private theorem qcut (k c : Nat) :
    quad (k+1-c) = quad (k-c) + 2*(k+1-c) := by
  by_cases h : c ≤ k
  · rw [show k+1-c=k-c+1 by omega, qstep]
  · rw [show k+1-c=0 by omega, show k-c=0 by omega]
    simp

/-- A telescoping identity for every prefix of the rectangle. -/
theorem prefix_formula {a b : Nat} (ha : 0 < a) (ab : a ≤ b)
    (n : Nat) (hn : n ≤ a + b - 1) :
    2 * total (diag a b) n + (n-a)*(n-a+1) + (n-b)*(n-b+1) = n*(n+1) := by
  change 2 * total (diag a b) n + quad (n-a) + quad (n-b) = quad n
  induction n with
  | zero => simp [total, quad]
  | succ n ih =>
    have prev := ih (by omega)
    have step : diag a b n + (n+1-a) + (n+1-b) = n+1 := by
      unfold diag
      omega
    rw [total, Nat.mul_add, qcut, qcut, qstep n]
    omega

theorem rectangle_area {a b : Nat} (ha : 0 < a) (ab : a ≤ b) :
    total (diag a b) (a+b-1) = a*b := by
  have h := prefix_formula ha ab (a+b-1) (Nat.le_refl _)
  change 2 * total (diag a b) (a+b-1) + quad (a+b-1-a) + quad (a+b-1-b) =
    quad (a+b-1) at h
  rw [show a+b-1-a=b-1 by omega, show a+b-1-b=a-1 by omega] at h
  have prev (k : Nat) (hk : 0 < k) : quad (k-1) + 2*k = quad k := by
    have e := qstep (k-1)
    rw [show k-1+1=k by omega] at e
    exact e.symm
  have hh : quad (a+b) = quad a + quad b + 2*(a*b) := by
    simp only [quad, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.mul_comm b a]
    omega
  have h₁ := prev a ha
  have h₂ := prev b (by omega)
  have h₃ := prev (a+b) (by omega)
  omega

theorem dominates {u v : Nat → Nat} {n : Nat}
    (le : ∀ i, i < n → v i ≤ u i) : total v n ≤ total u n := by
  induction n with
  | zero => exact Nat.le_refl _
  | succ n ih =>
    exact Nat.add_le_add (ih (fun i hi => le i (by omega))) (le n (by omega))

theorem equality_forces {u v : Nat → Nat} {n : Nat}
    (le : ∀ i, v i ≤ u i) (eq : total u n = total v n) :
    ∀ i, i < n → u i = v i := by
  induction n with
  | zero => intro i hi; omega
  | succ n ih =>
    have earlier : total v n ≤ total u n := dominates (fun i _ => le i)
    have last := le n
    rw [total, total] at eq
    intro i hi
    by_cases e : i = n
    · subst i; omega
    · exact ih (by omega) i (by omega)

/-- Numerical length bound, including the equality case. -/
theorem curve_bound {u : Nat → Nat} {a b d : Nat}
    (ha : 0 < a) (ab : a ≤ b)
    (pos : ∀ j, j < a + b - 1 → 0 < u j)
    (grow : Growth u (a + b - 1))
    (none : ¬ Plateau u a (a + b - 1))
    (budget : total u (a+b-1) ≤ d) :
    a*b ≤ d ∧ (d = a*b → ∀ i, i < a+b-1 → u i = diag a b i) := by
  have le := envelope pos grow none
  have area := rectangle_area ha ab
  have h : total (diag a b) (a+b-1) ≤ total u (a+b-1) :=
    dominates (fun i _ => le i)
  exact ⟨by omega, fun _ => equality_forces le (by omega)⟩

private theorem qadd (a t : Nat) :
    quad (a+t) = quad a + quad t + 2*(a*t) := by
  simp only [quad, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.mul_comm t a]
  omega

/-- The two complementary prefix sums used in the pairing argument. -/
theorem complementary {a b : Nat} (ha : 0 < a) (ab : a ≤ b) :
    total (diag a b) (a-1) + total (diag a b) b = a*b := by
  have l := prefix_formula ha ab (a-1) (by omega)
  have r := prefix_formula ha ab b (by omega)
  change 2 * total (diag a b) (a-1) + quad (a-1-a) + quad (a-1-b) = quad (a-1) at l
  change 2 * total (diag a b) b + quad (b-a) + quad (b-b) = quad b at r
  rw [show a-1-a=0 by omega, show a-1-b=0 by omega] at l
  rw [Nat.sub_self] at r
  have zero : quad 0 = 0 := rfl
  have qa := qstep (a-1)
  rw [show a-1+1=a by omega] at qa
  have qb := qadd a (b-a)
  rw [show a+(b-a)=b by omega] at qb
  have cross : a*a + a*(b-a) = a*b := by
    rw [← Nat.mul_add, show a+(b-a)=b by omega]
  have one : quad a = a*a+a := by simp [quad,Nat.mul_add]
  omega

/-- Count the extra units forced at indices 1 through k. -/
theorem bonus {u v : Nat → Nat} {k : Nat}
    (le : ∀ i, v i ≤ u i)
    (more : ∀ i, 1 ≤ i → i ≤ k → v i < u i) (n : Nat) :
    total v n + min (n-1) k ≤ total u n := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total, total]
    have h := le n
    by_cases e : 1 ≤ n ∧ n ≤ k
    · have ex := more n e.1 e.2
      omega
    · omega

/-- Numerical part of the planarity range. The pairing inequality is
    needed only if the evaluation image has codimension exactly one.
    The output is the second growth pattern of Lemma 3 of the paper. -/
theorem plane_step {u : Nat → Nat} {a b d : Nat}
    (ha : 3 ≤ a) (ab : a ≤ b)
    (pos : ∀ j, j < a + b - 1 → 0 < u j)
    (grow : Growth u (a + b - 1))
    (none : ¬ Plateau u a (a + b - 1))
    (budget : total u (a+b-1) ≤ d)
    (limit : d ≤ a*b+(a-2))
    (pairing : total u (a+b-2) + 1 = d →
      total u (a-1) + total u b ≤ d) :
    ∃ q, 1 ≤ q ∧ q ≤ a-2 ∧ u q = q+1 ∧ q+2 ≤ u (q+1) := by
  have le := envelope pos grow none
  apply Classical.byContradiction
  intro deny
  have more : ∀ i, 1 ≤ i → i ≤ a-2 → diag a b i < u i := by
    intro i lo hi
    have li := le i
    have ri := le (i+1)
    unfold diag at li ri ⊢
    by_cases e : u i = i+1
    · exact False.elim (deny ⟨i,lo,hi,e,by omega⟩)
    · omega
  have tail := bonus le more (a+b-2)
  have area := rectangle_area (a:=a) (by omega) ab
  have ix : a+b-1 = (a+b-2)+1 := by omega
  rw [ix, total] at area budget
  have last : diag a b (a+b-2) = 1 := by unfold diag; omega
  have top := pos (a+b-2) (by omega)
  have inequality := pairing (by omega)
  have left := bonus le more (a-1)
  have right := bonus le more b
  have split := complementary (a:=a) (by omega) ab
  omega

/-- The excess degree available to separate the residual scheme. -/
theorem residual_degree {a b c l : Nat}
    (deg : a + b = l + 3) (ab : a ≤ b) (hc : 0 < c) (small : c < a) :
    l - c = (a - c + (b - c) - 2) + (c - 1) := by omega

end CBRectangle

#print axioms CBRectangle.find_plateau
#print axioms CBRectangle.envelope
#print axioms CBRectangle.prefix_formula
#print axioms CBRectangle.rectangle_area
#print axioms CBRectangle.equality_forces
#print axioms CBRectangle.curve_bound
#print axioms CBRectangle.complementary
#print axioms CBRectangle.bonus
#print axioms CBRectangle.plane_step
#print axioms CBRectangle.residual_degree
