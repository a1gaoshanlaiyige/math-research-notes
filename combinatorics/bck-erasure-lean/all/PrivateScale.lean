import PrivateMask

/-!
# Extending a board by one determined column

The extra Boolean column is the complement of the union of two
columns that never meet on the retained rows. For each such choice,
check just the tests involving the extra column, and only on blocks
where that choice is possible.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


namespace Board
def extra (N x y : Nat) := (2^N-1) ^^^ (x ||| y)
def core (x y : Nat) (D : Blocks) :=
  D.filter (fun b => (x &&& y &&& b.1) == 0)
def walk (p : Nat → Nat → Bool) : List Nat → Bool
  | [] => true
  | x :: l => (x :: l).all (p x) && walk p l

def checkOne (N : Nat) (C : List Nat) (D : Blocks) (x y : Nat) : Bool :=
  let z := extra N x y
  let E := core x y D
  walk (fun a b => test E (majority a b z) && test E (reject N a b z)) (z :: C)
def extended (N : Nat) (C : List Nat) (D : Blocks) : Bool :=
  walk (checkOne N C D) C

def Extendable (N : Nat) (C : List Nat) :=
  ∃ D : Blocks, checked N C D ∧ covers D 0 N 10 ∧ extended N C D

def SolvedPlus (v w : Nat) := ∃ N C, Extendable N C ∧ Lookup v w N C

theorem walk_member {p : Nat → Nat → Bool} {C : List Nat} {x y : Nat} (h : walk p C)
    (mx : x ∈ C) (my : y ∈ C) : p x y ∨ p y x := by
  induction C with
  | nil => simp at mx
  | cons a t ih =>
    rw [walk,Bool.and_eq_true] at h
    rcases List.mem_cons.mp mx with rfl|tx
    · exact .inl (List.all_eq_true.mp h.1 y my)
    rcases List.mem_cons.mp my with rfl|ty
    · exact .inr (List.all_eq_true.mp h.1 x mx)
    exact ih h.2 tx ty

end Board
end Erasure.Star
