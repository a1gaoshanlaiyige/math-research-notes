import PrivateEight

/-!
# A checkable certificate for small ordinary tables

Rows are given codes in a finite universe; each Boolean column is a
packed natural-number mask. Each private row must be singled out by
a mismatch of one exact-one test or by a strict majority of three
columns. A block certifies that one of its codes is never singled out
on the whole block. A second recursion checks that any sufficiently
large subset contains a block. The search for blocks is not trusted.
-/

namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}

namespace Board

abbrev Blocks := List (Nat × Nat)

def majority (x y z : Nat) := (x &&& y) ||| ((x ||| y) &&& z)
def reject (N x y z : Nat) :=
  majority x y z ||| ((2^N-1) ^^^ (x ||| y ||| z))

def test (D : Blocks) (q : Nat) :=
  D.all fun b => (q &&& b.1) != 2^b.2

def checked (N : Nat) (C : List Nat) (D : Blocks) : Bool :=
  (D.all fun b => b.1.testBit b.2) &&
  C.all fun x => C.all fun y => C.all fun z =>
    test D (majority x y z) && test D (reject N x y z)

def covers (D : Blocks) (a : Nat) : Nat → Nat → Bool
  | _, 0 => D.any (fun b => (a &&& b.1) == b.1)
  | 0, _+1 => true
  | n+1, k+1 => if k > n then true else
    covers D (a ||| (2^n)) n k && covers D a n (k+1)
termination_by structural n _ => n

theorem cover_extract {D : Blocks} {N a k : Nat} (h : covers D a N k)
    (s : List Nat) (nd : s.Nodup) (sub : ∀ i ∈ s, i < N)
    (size : k ≤ s.length) :
    ∃ b ∈ D, ∀ i, b.1.testBit i → a.testBit i ∨ i ∈ s := by
  induction N generalizing a k s with
  | zero =>
    have empty : s = [] := List.eq_nil_iff_forall_not_mem.mpr
      (fun i hi => Nat.not_lt_zero _ (sub i hi))
    have e : k = 0 := by simp [empty] at size; assumption
    subst k
    rw [covers] at h
    obtain ⟨b,hb,c⟩ := List.any_eq_true.mp h
    refine ⟨b,hb,fun i hi => Or.inl ?_⟩
    have f := congrArg (fun x : Nat => x.testBit i) (eq_of_beq c)
    simp [Nat.testBit_and,hi] at f
    exact f
  | succ N ih =>
    cases k with
    | zero =>
      rw [covers] at h
      obtain ⟨b,hb,c⟩ := List.any_eq_true.mp h
      refine ⟨b,hb,fun i hi => Or.inl ?_⟩
      have f := congrArg (fun x : Nat => x.testBit i) (eq_of_beq c)
      simp [Nat.testBit_and,hi] at f
      exact f
    | succ k =>
      have b := size_of_subset nd (r := List.range (N+1))
        (fun i hi => List.mem_range.mpr (sub i hi))
      rw [List.length_range] at b
      rw [covers,if_neg (by omega)] at h
      obtain ⟨f,g⟩ := Bool.and_eq_true _ _ |>.mp h
      by_cases mem : N ∈ s
      · have sub' : ∀ i ∈ s.erase N, i < N := by
          intro i hi
          have ne : N ∉ s.erase N := nd.not_mem_erase
          have b := sub i (List.mem_of_mem_erase hi)
          exact Nat.lt_of_le_of_ne (by omega) (fun e => ne (e ▸ hi))
        obtain ⟨v,hv,q⟩ := ih f _ (nd.erase N) sub'
          (by rw [List.length_erase_of_mem mem]; omega)
        refine ⟨v,hv,?_⟩
        intro i hi
        rcases q i hi with h|h
        · simp only [Nat.testBit_or,Nat.testBit_two_pow,Bool.or_eq_true,decide_eq_true_eq] at h
          exact h.imp_right fun (e : N = i) => e ▸ mem
        exact Or.inr (List.mem_of_mem_erase h)
      exact ih g _ nd (fun i hi => Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp (sub i hi))
        (fun e => mem (e ▸ hi))) size

def Ticket (T : Table n t m) (U : List (Fin n)) (i : Fin t) :=
  ∃ x ∈ U, ∃ y ∈ U, ∃ z ∈ U, LinearHit T i x y z ∨
    ∀ j, 2 ≤ (T.w j x).toNat + (T.w j y).toNat + (T.w j z).toNat ↔ j = i

theorem bits (x y z i : Nat) :
    (majority x y z).testBit i ↔
      2 ≤ (x.testBit i).toNat + (y.testBit i).toNat + (z.testBit i).toNat := by
  simp only [majority,Nat.testBit_or,Nat.testBit_and]
  cases x.testBit i <;> cases y.testBit i <;> cases z.testBit i <;> decide

theorem failure (x y z i N : Nat) (hi : i < N) :
    (reject N x y z).testBit i ↔
      ¬ one (x.testBit i) (y.testBit i) (z.testBit i) := by
  simp only [reject,Nat.testBit_or,Nat.testBit_xor,Nat.testBit_two_pow_sub_one,
    decide_eq_true hi,majority,Nat.testBit_and]
  unfold one
  cases x.testBit i <;> cases y.testBit i <;> cases z.testBit i <;> decide

def Certificate (N : Nat) (C : List Nat) :=
  ∃ D : Blocks, checked N C D ∧ covers D 0 N 10

theorem Certificate.bound {N : Nat} {C : List Nat} (ok : Certificate N C)
    (ticket : ∀ i, Ticket T U i) (code : Fin t → Nat)
    (limit : ∀ i, code i < N)
    (read : ∀ v ∈ U, ∃ x ∈ C, ∀ i, x.testBit (code i) = T.w i v) :
    t ≤ 9 := by
  obtain ⟨D,good,h⟩ := ok
  obtain ⟨ac,hc⟩ := (Bool.and_eq_true _ _).mp good
  have each (i) : ∃ q, test D q ∧ ∀ j, q.testBit (code j) ↔ j = i := by
    obtain ⟨x,hx,y,hy,z,hz,flag⟩ := ticket i
    obtain ⟨X,mx,xv⟩ := read x hx
    obtain ⟨Y,my,yv⟩ := read y hy
    obtain ⟨Z,mz,zv⟩ := read z hz
    have pair := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp hc X mx) Y my) Z mz
    obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp pair
    rcases flag with g|g
    · refine ⟨_,b,fun j => ?_⟩
      rw [failure _ _ _ _ _ (limit j),xv,yv,zv,g j]
      simp
    refine ⟨_,a,fun j => ?_⟩
    rw [bits,xv,yv,zv,g j]
  have inj : ∀ ⦃i j⦄, code i = code j → i = j := by
    intro i j eq
    obtain ⟨q,_,p⟩ := each j
    exact (p i).mp (eq.symm ▸ (p j).mpr rfl)
  let s := (List.finRange t).map code
  have len : s.length = t := by simp [s]
  have nd : s.Nodup := List.Pairwise.map code (fun _ _ ne h => ne (inj h)) (P1.Ordered.indices t)
  have sub (i) (hi : i ∈ s) : i < N := by
    obtain ⟨j,_,rfl⟩ := List.mem_map.mp hi
    exact limit j
  apply Nat.le_of_not_gt
  intro many
  obtain ⟨b,hb,c⟩ := cover_extract h _ nd sub (by omega)
  have live (j) (hj : b.1.testBit j) : j ∈ s :=
    (c j hj).resolve_left (by simp)
  obtain ⟨i,_,eq⟩ := List.mem_map.mp (live _ (List.all_eq_true.mp ac b hb))
  obtain ⟨q,tq,e⟩ := each i
  have ne := List.all_eq_true.mp tq b hb
  have same : q &&& b.1 = 2^b.2 := by
    apply Nat.eq_of_testBit_eq
    intro j
    rw [Nat.testBit_and,Nat.testBit_two_pow]
    by_cases f : b.2 = j
    · subst j
      have hc := (e i).mpr rfl
      rw [eq] at hc
      simp [hc,List.all_eq_true.mp ac b hb]
    simp only [decide_eq_false f]
    by_cases live' : b.1.testBit j
    · obtain ⟨k,_,rfl⟩ := List.mem_map.mp (live j live')
      have p : q.testBit (code k) = false := Bool.eq_false_iff.mpr
        (fun hit => f (((e k).mp hit).symm ▸ eq.symm))
      simp [p]
    simp [live']
  simp [same] at ne

end Board
end Erasure.Star
#print axioms Erasure.Star.Board.Certificate.bound

namespace Erasure.Star.Board

open Latin

def Lookup (v w N : Nat) (C : List Nat) :=
  ∀ z x a y b d e f g : Bool,
   one z x a → one z y b →
   one ([z,x,a].getD v false) d e → one ([z,x,a,y,b,d,e].getD w false) f g →
   (x = true ∧ y = true → d = false ∧ f = false) →
   ∃ j : Fin N, C.map (fun X => X.testBit j.val) = [z,x,a,y,b,d,e,f,g]

def Solved (v w : Nat) := ∃ N C, Certificate N C ∧ Lookup v w N C

end Erasure.Star.Board
