import PrivateSeventeen

/-!
# Paying one row to recover the last physical bit

Every used coordinate occurs on a three-position line which is valid away
from its own test. That one line still determines the bit when its name
is repeated in the same test. Unused coordinates may be set to zero.
-/
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


def Tested (T : Table n t m) : Prop :=
  ∀ x, (∀ i, T.w i x = false) ∨
    ∃ a b i, ∀ j, j ≠ i → one (T.w j x) (T.w j a) (T.w j b)

theorem Table.tested (T : Table n t m) : ∃ S : Table n t m, Tested S := by
  classical
  let live := fun x => ∃ i, x ∈ cols (T.c i)
  let v := fun i x => if live x then T.w i x else false
  have eq (i j) : P1.evaluate (v i) (T.c j) = P1.evaluate (T.w i) (T.c j) := by
    have agree (x) (hx : x ∈ cols (T.c j)) : v i x = T.w i x := if_pos ⟨j,hx⟩
    rcases h : T.c j with ⟨x,a,r,b,y,u,w,l⟩
    rw [h] at agree
    simp only [P1.evaluate]
    repeat' first | apply Prod.ext | exact agree _ (by simp [cols])
  let S : Table n t m := ⟨T.c,v,by intro i j;rw [eq];exact T.law _ _⟩
  refine ⟨S,?_⟩
  intro x
  by_cases h : live x
  · obtain ⟨i,hi⟩ := h
    obtain ⟨a,_,b,_,run⟩ := through (m i) (T.c i) _ hi
    exact .inr ⟨a,b,i,fun j ne => run _ ((S.law _ _).mpr ne.symm)⟩
  exact .inl (fun i => if_neg h)

theorem Tested.drop_last (test : Tested T) (x : Fin n) :
    ∃ r : List (Fin t), r.Nodup ∧ t ≤ r.length+1 ∧
      ∀ f, Space T r f → (∀ y, y ≠ x → f y=0) → f x=0 := by
  rcases test x with none|⟨a,b,i,h⟩
  · refine ⟨List.finRange t,P1.Ordered.indices _,by simp,?_⟩
    intro f hf _
    exact fixed_tangent T none hf
  let r := (List.finRange t).erase i
  refine ⟨r,(P1.Ordered.indices t).erase _,?_,?_⟩
  · unfold r
    rw [List.length_erase_of_mem (List.mem_finRange _),List.length_finRange]
    omega
  intro f hf hz
  have line : Holds T r (total x a b) 1 := by
    intro j hj
    have ne : j ≠ i := fun e => (List.Nodup.not_mem_erase (P1.Ordered.indices _)) (e ▸ hj)
    exact (total_one x a b T j).mpr (h j ne)
  have p := hf _ _ (total_hom _ _ _) line
  unfold total at p
  by_cases ea : a=x <;> by_cases eb : b=x <;> grind

theorem Tested.project (test : Tested T) (nd : G.Nodup)
    (chart : ChartOn T (List.finRange t) G D) :
    ∃ r : List (Fin t), r.Nodup ∧ t ≤ r.length + min 1 (n-G.length) ∧
      ∃ F, ChartOn T r (List.finRange n) F ∧ F.length + G.length + min 1 (n-G.length) = D.length + n ∧ (n ≤ G.length+1 → F=D) := by
  let L := without (List.finRange n) G
  have nl : L.Nodup := omit_nd G (P1.Ordered.indices n)
  have ll := omit_len (P1.Ordered.indices n) nd (show G ⊆ List.finRange n from fun _ _ => List.mem_finRange _)
  change G.length + L.length = _ at ll
  rw [List.length_finRange] at ll
  by_cases eq : L = []
  · have sz : G.length=n := by rw [eq,List.length_nil] at ll;omega
    refine ⟨_,P1.Ordered.indices t,by simp,_,?_,show D.length+G.length+min 1 (n-G.length)=D.length+n by omega,fun _ => rfl⟩
    intro f hf hz y hy
    exact chart f hf hz y (Classical.byContradiction fun h =>
      List.not_mem_nil (eq ▸ (show y ∈ L from omitted.mpr ⟨hy,h⟩)))
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos (List.length_pos_iff.mpr eq)
  obtain ⟨r,nr,price,ok⟩ := test.drop_last x
  have pos := List.length_pos_of_mem hx
  refine ⟨r,nr,by omega,D++L.erase x,?_,?_,?_⟩
  · intro f hf hz y hy
    obtain ⟨a,b⟩ := zero_append.mp hz
    have live := chart f (hf.restrict (fun _ _ => List.mem_finRange _)) a
    have out (u) (ne : u ≠ x) : f u=0 := by
      by_cases h : u ∈ G
      · exact live _ h
      exact b _ ((List.mem_erase_of_ne ne).mpr (omitted.mpr ⟨List.mem_finRange _,h⟩))
    by_cases yx : y=x
    · rw [yx]; exact ok f hf out
    exact out y yx
  · rw [List.length_append,List.length_erase_of_mem hx]
    omega
  intro high
  rw [List.length_eq_zero_iff.mp (show (L.erase x).length=0 by rw [List.length_erase_of_mem hx];omega),List.append_nil]
end Erasure.Star
#print axioms Erasure.Star.Tested.project
