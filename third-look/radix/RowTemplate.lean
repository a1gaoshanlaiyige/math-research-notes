import Unary

/-!
# Selecting a natural number from a radix with one positive valuation atom

A finite list of equations over nonnegative integers has two distinguished
wires, e and n. The compiler keeps only e free. It assigns each radix B ≥ 2
to a unique row and column, hence to one value of n. All wires of the input
system are required to be below B. The auxiliary variables of the valuation
test and the product used for the row number need no such bound.
-/

namespace RadixRows

open OneValuation OneValuation.Flat

deriving instance DecidableEq for OneValuation.Slot

/-- Number of places in the first k rows. -/
def tri : Nat → Nat
  | 0 => 0
  | k+1 => tri k + (k+1)

theorem double_tri (k : Nat) : 2 * tri k = k * (k+1) := by
  induction k with
  | zero => rfl
  | succ k ih => rw [tri, Nat.mul_add, ih]; grind

theorem tri_ge (k : Nat) : k ≤ tri k := by
  cases k with
  | zero => exact Nat.le_refl 0
  | succ k => rw [tri]; omega

/-- Row k+1 has places r = 1,...,k+1. The first radix is two. -/
def Select (B n : Nat) : Prop :=
  ∃ k r : Nat, 1 ≤ r ∧ r ≤ k+1 ∧ B = tri k + r + 1 ∧ n+1 = (k+1) / r

theorem select_arith (B n : Nat) : Select B n ↔
    ∃ k r : Nat, 1 ≤ r ∧ r ≤ k+1 ∧ B+B = k*(k+1)+(r+1+(r+1)) ∧
      (n+1)*r ≤ k+1 ∧ k+1 < (n+1)*r+r := by
  have aux (k r : Nat) (hr : 1 ≤ r) : n+1 = (k+1)/r ↔
      (n+1)*r ≤ k+1 ∧ k+1 < (n+1)*r+r := by
    have a := Nat.le_div_iff_mul_le hr (x := n+1) (y := k+1)
    have b := Nat.div_lt_iff_lt_mul hr (x := k+1) (y := n+1+1)
    rw [Nat.succ_mul] at b
    omega
  unfold Select
  apply exists_congr
  intro k
  apply exists_congr
  intro r
  have h := double_tri k
  exact ⟨fun ⟨hr,hm,hb,he⟩ => ⟨hr,hm,by omega,(aux k r hr).mp he⟩,
    fun ⟨hr,hm,hb,he⟩ => ⟨hr,hm,by omega,(aux k r hr).mpr he⟩⟩

/-- The wire count is m+2, including e and n. -/
abbrev Wire (m : Nat) := Fin (m+2)
abbrev Values (m : Nat) := Wire m → Nat

inductive Gate (m : Nat) where
  | zero (x : Wire m)
  | one (x : Wire m)
  | eq (x y : Wire m)
  | add (x y z : Wire m)
  | mul (x y z : Wire m)

abbrev System (m : Nat) := List (Gate m)

variable {m : Nat}

def Gate.valid (v : Values m) : Gate m → Prop
  | .zero i => v i = 0
  | .one i => v i = 1
  | .eq i j => v i = v j
  | .add i j h => v i + v j = v h
  | .mul i j h => v i * v j = v h

def Solution (g : System m) (e n : Nat) (v : Values m) : Prop :=
  v 0 = e ∧ v 1 = n ∧ ∀ a ∈ g, Gate.valid v a

def Fits (g : System m) (e n B : Nat) : Prop :=
  ∃ v, Solution g e n v ∧ ∀ i, v i < B

def Domain (g : System m) (e n : Nat) : Prop := ∃ v, Solution g e n v

namespace Compile

def X (i : Nat) : Term := .var (.x i)
def Y (i : Nat) : Term := .var (.y i)
def R (i j : Nat) : Term := .var (.r i j)
def wire (i : Wire m) := X (i.val+2)

def test : Gate m → Formula
  | .zero i => .eq (wire i) .zero
  | .one i => .eq (wire i) .one
  | .eq i j => .eq (wire i) (wire j)
  | .add i j h => .eq (.plus (wire i) (wire j)) (wire h)
  | .mul i j h =>
    .both (.eq (Y (j.val+2)) (wire j)) (.eq (R (i.val+2) (j.val+2)) (wire h))

def gates : System m → Formula
  | [] => .eq .zero .zero
  | a :: g => .both (test a) (gates g)

/-- X₀=k, Y₀=k+1, X₁=n+1, Y₁=r, X₂=e, X₃=n. -/
def row : Formula :=
  let B := Term.radix .one
  let r1 := Term.plus (Y 1) .one
  .both (.eq (.plus (X 0) .one) (Y 0))
  (.both (.eq (.plus (X 3) .one) (X 1))
  (.both (.lt .zero (Y 1))
  (.both (.lt (Y 1) (.plus (Y 0) .one))
  (.both (.eq (.plus B B) (.plus (R 0 0) (.plus r1 r1)))
  (.both (.lt (R 1 1) (.plus (Y 0) .one))
         (.lt (Y 0) (.plus (R 1 1) (Y 1))))))))

def body (g : System m) : Formula :=
  .both (matrix (m+4) 1) (.both row (gates g))

/-- A closed unary formula containing only the variable-level atoms. -/
def template (g : System m) : PP Unit :=
  Unary.close (compile (body g)) (.x 2)

theorem template_count (g : System m) : (template g).countV = 1 := by
  have aux : (gates g).countV = 0 := by
    induction g with
    | nil => rfl
    | cons a g ih =>
      rw [gates, Formula.countV, ih]
      cases a <;> rfl
  rw [template, Unary.close_count, count_compile, body, Formula.countV, Formula.countV,
    OneValuation.one_val, aux]
  rfl


def read (x : VectorN) : Values m := fun i => x (i.val+2)

/-- Only the cross entries actually used by multiplication gates are read. -/
private theorem gates_iff (g : System m) (B : Nat) (x y : VectorN) (r : MatrixN)
    (P Z t u : Nat) (hr : ∀ i, i < m+4 → ∀ j, j < m+4 → r i j = x i * y j) :
    (gates g).holds B (assign x y r P Z t u) ↔
    ∀ a ∈ g, Gate.valid (read x) a ∧
      match a with
      | .mul _ j _ => y (j.val+2) = x (j.val+2)
      | _ => True := by
  induction g with
  | nil => simp [gates, Formula.holds, Term.eval]
  | cons a g ih =>
    rw [gates, Formula.holds, ih, List.forall_mem_cons]
    apply and_congr_left
    intro _
    cases a with
    | mul i j h =>
      simp only [test, Formula.holds, Term.eval, X, Y, R, assign, Gate.valid, wire, read]
      rw [hr (i.val+2) (by omega) (j.val+2) (by omega)]
      exact ⟨fun ⟨a,b⟩ => ⟨a ▸ b, a⟩, fun ⟨b,a⟩ => ⟨a, by rw [a,b]⟩⟩
    | _ => simp [test, Formula.holds, Term.eval, X, assign, Gate.valid, wire, read]

private theorem row_iff (B : Nat) (x y : VectorN) (r : MatrixN)
    (P Z t u : Nat) (h0 : r 0 0 = x 0 * y 0) (h1 : r 1 1 = x 1 * y 1) :
    row.holds B (assign x y r P Z t u) ↔
    x 0 + 1 = y 0 ∧ x 3 + 1 = x 1 ∧ 1 ≤ y 1 ∧ y 1 ≤ y 0 ∧
      B+B = x 0 * y 0 + (y 1+1 + (y 1+1)) ∧
      x 1 * y 1 ≤ y 0 ∧ y 0 < x 1 * y 1 + y 1 := by
  simp only [row, Formula.holds, X, Y, R, Term.eval, assign, Nat.mul_one, h0, h1,
    Nat.lt_succ_iff]
  omega

/-- The same arbitrary assignment can be viewed as arrays and four scalars. -/
private theorem template_iff (g : System m) (B e : Nat) :
    (template g).holds B (fun _ => e) ↔
      ∃ x y r P Z t u, x 2 = e ∧ (body g).holds B (assign x y r P Z t u) := by
  rw [template, Unary.close_holds]
  constructor
  · rintro ⟨σ,he,h⟩
    rw [holds_compile] at h
    have hσ : assign (fun i => σ (.x i)) (fun j => σ (.y j))
        (fun i j => σ (.r i j)) (σ .P) (σ .Z) (σ .t) (σ .u) = σ := by
      funext a; cases a <;> rfl
    refine ⟨fun i => σ (.x i), fun j => σ (.y j), fun i j => σ (.r i j),
      σ .P, σ .Z, σ .t, σ .u, he, ?_⟩
    rwa [hσ]
  · rintro ⟨x,y,r,P,Z,t,u,he,h⟩
    exact ⟨assign x y r P Z t u, he, (holds_compile _ _ _).mpr h⟩

theorem sound (g : System m) (B e : Nat) (hb : 2 ≤ B)
    (h : (template g).holds B (fun _ => e)) : ∃ n, Select B n ∧ Fits g e n B := by
  obtain ⟨x,y,r,P,Z,t,u,he,h⟩ := (template_iff g B e).mp h
  rw [body, Formula.holds, Formula.holds] at h
  obtain ⟨hma,hrow,hg⟩ := h
  obtain ⟨hx,_,hr⟩ := (OneValuation.matrix_iff hb (by omega : 1 ≤ m+4) (by decide : 1 ≤ 1)
    x y r).mp ⟨P,Z,t,u,hma⟩
  rw [gates_iff _ _ _ _ _ _ _ _ _ hr] at hg
  obtain ⟨h0,h1,h2,h3,h4,h5,h6⟩ :=
    (row_iff _ _ _ _ _ _ _ _ (hr 0 (by omega) 0 (by omega))
      (hr 1 (by omega) 1 (by omega))).mp hrow
  refine ⟨x 3, (select_arith B _).mpr ⟨x 0,y 1,h2,?_⟩, read x, ⟨he,rfl,?_⟩, ?_⟩
  · rw [h0, h1]
    exact ⟨h3,h4,h5,h6⟩
  · exact fun a ha => (hg a ha).1
  · intro i
    simpa only [Nat.pow_one] using hx (i.val+2) (by omega)


def line (a b : Nat) (v : Values m) : VectorN
  | 0 => a
  | 1 => b
  | i+2 => if h : i < m+2 then v ⟨i,h⟩ else 0

private theorem line_small {B a b : Nat} {v : Values m} (ha : a < B) (hb : b < B)
    (hv : ∀ i, v i < B) : ∀ i, i < m+4 → line a b v i < B^1 := by
  intro i hi
  rw [Nat.pow_one]
  match i with
  | 0 => exact ha
  | 1 => exact hb
  | i+2 =>
    simp only [line, dif_pos (by omega : i < m+2)]
    exact hv _

private theorem line_read (a b : Nat) (v : Values m) :
    read (line a b v) = v := by
  funext i
  simp [read, line, i.isLt]

theorem complete (g : System m) (B e : Nat) (hb : 2 ≤ B)
    (h : ∃ n, Select B n ∧ Fits g e n B) : (template g).holds B (fun _ => e) := by
  obtain ⟨n,⟨k,r,hp,hr,hB,hn⟩,v,⟨he,hv,hg⟩,hl⟩ := h
  have hk : k+1 < B := by have := tri_ge k; omega
  have hn' : n+1 < B := Nat.lt_of_le_of_lt (Nat.le_trans (Nat.le_of_eq hn) (Nat.div_le_self _ _)) hk
  let x := line k (n+1) v
  let y := line (k+1) r v
  let z := fun i j => x i * y j
  obtain ⟨P,Z,t,u,hm⟩ :=
    (OneValuation.matrix_iff hb (by omega : 1 ≤ m+4) (by decide : 1 ≤ 1) x y z).mpr
      ⟨line_small (by omega) hn' hl, line_small hk (by omega) hl, fun _ _ _ _ => rfl⟩
  have hread : read x = v := line_read _ _ v
  have he' : x 2 = e := by rw [← he, ← hread]; rfl
  have hn'' : x 3 = n := by rw [← hv, ← hread]; rfl
  apply (template_iff g B e).mpr
  refine ⟨x,y,z,P,Z,t,u,he',hm,?_,?_⟩
  · apply (row_iff _ _ _ _ _ _ _ _ rfl rfl).mpr
    rw [hn'']
    change k+1 = k+1 ∧ n+1 = n+1 ∧ 1 ≤ r ∧ r ≤ k+1 ∧
      B+B = k*(k+1)+(r+1+(r+1)) ∧ (n+1)*r ≤ k+1 ∧ k+1 < (n+1)*r+r
    have hq := double_tri k
    have h₁ := (Nat.le_div_iff_mul_le hp).mp (Nat.le_of_eq hn)
    have h₂ := (Nat.div_lt_iff_lt_mul hp).mp (show (k+1)/r < n+1+1 by omega)
    rw [Nat.succ_mul] at h₂
    exact ⟨rfl,rfl,hp,hr,by omega,h₁,h₂⟩
  · rw [gates_iff g B x y z P Z t u (fun _ _ _ _ => rfl), hread]
    intro a ha
    refine ⟨hg a ha, ?_⟩
    cases a <;> first | trivial | rfl

/-- A single finite list of atoms, independent of the radix and the parameter. -/
theorem one_val_selector (g : System m) :
    ∃ p : PP Unit, p.countV = 1 ∧
      ∀ B, 2 ≤ B → ∀ e, p.holds B (fun _ => e) ↔ ∃ n, Select B n ∧ Fits g e n B :=
  ⟨template g, template_count g, fun B hb e => ⟨sound g B e hb, complete g B e hb⟩⟩

#print axioms template_count
#print axioms sound
#print axioms complete
#print axioms one_val_selector

end Compile
end RadixRows
