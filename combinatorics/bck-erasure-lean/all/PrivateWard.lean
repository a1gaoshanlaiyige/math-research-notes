import PrivateOctad

/-!
# The two-pair obstruction

A block marked with a forbidden column excludes private mismatches,
private majorities, and every private pair not using that column.
Two disjoint pairs cannot both use it. This also applies if the column
is absent from the representation.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board
namespace Ten

theorem read_masks (i : Fin t) (C : List Nat) (code : Fin t → Nat)
    (L : List (Fin n))
    (p : ∀ j, C.map (fun X => X.testBit (code j)) = L.map (T.w j)) :
    ∀ v ∈ L, ∃ X ∈ C, ∀ j, X.testBit (code j) = T.w j v := by
  induction L generalizing C with
  | nil => simp
  | cons a l ih =>
    cases C with
    | nil => have bad := p i; simp at bad
    | cons x c =>
      simp only [List.map_cons,List.cons.injEq] at p
      intro v h
      rcases List.mem_cons.mp h with rfl|h
      · exact ⟨x,by simp,fun j => (p j).1⟩
      obtain ⟨X,hX,q⟩ := ih c (fun j => (p j).2) v h
      exact ⟨X,List.mem_cons_of_mem x hX,q⟩

def sealedBoard (N : Nat) (C : List Nat) (D : Blocks) (ban : Nat) :=
  checked N C D &&
    C.all (fun x => C.all fun y => x == ban || y == ban || test D (x &&& y))

def Prevent (N : Nat) (C : List Nat) :=
  ∃ D ban, sealedBoard N C D ban ∧ covers D 0 N 11

theorem Prevent.stop {N : Nat} {C : List Nat} (ok : Prevent N C)
    (u : Reps T U) (many : 11 ≤ t) (code : Fin t → Nat)
    (limit : ∀ i, code i < N)
    (read : ∀ v ∈ U, ∃ x ∈ C, ∀ i, x.testBit (code i) = T.w i v) :
    False := by
  obtain ⟨D,ban,proved,h⟩ := ok
  obtain ⟨good,avoid⟩ := (Bool.and_eq_true _ _).mp proved
  obtain ⟨ac,hc⟩ := (Bool.and_eq_true _ _).mp good
  have each (i) : ∃ q, test D q ∧ ∀ j, q.testBit (code j) ↔ j = i := by
    rcases row_case u i with ⟨x,hx,y,hy,z,hz,flag⟩ | ⟨g,nd⟩
    · obtain ⟨X,mx,xv⟩ := read x (kept.mp hx).1
      obtain ⟨Y,my,yv⟩ := read y (kept.mp hy).1
      obtain ⟨Z,mz,zv⟩ := read z (kept.mp hz).1
      have pair := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp hc X mx) Y my) Z mz
      obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp pair
      rcases flag with f|f
      · refine ⟨_,b,fun j => ?_⟩
        rw [failure _ _ _ _ _ (limit j),xv,yv,zv,f j]
        simp
      refine ⟨_,a,fun j => ?_⟩
      rw [bits,xv,yv,zv,f j]
    apply Classical.byContradiction
    intro miss
    have hit {x y} (hx : x ∈ U) (hy : y ∈ U) (p : Spot T i x y) :
        ∃ v ∈ U, (v = x ∨ v = y) ∧ ∀ j, T.w j v = ban.testBit (code j) := by
      obtain ⟨X,mx,xv⟩ := read x hx
      obtain ⟨Y,my,yv⟩ := read y hy
      have ok := List.all_eq_true.mp (List.all_eq_true.mp avoid X mx) Y my
      simp only [Bool.or_eq_true,beq_iff_eq] at ok
      rcases ok with (rfl|rfl)|ok
      · exact ⟨_,hx,.inl rfl,fun j => (xv j).symm⟩
      · exact ⟨_,hy,.inr rfl,fun j => (yv j).symm⟩
      apply False.elim
      refine miss ⟨_,ok,fun j => ?_⟩
      simp only [Nat.testBit_and,Bool.and_eq_true,xv,yv,p j]
    obtain ⟨v,hv,vp,ve⟩ := hit g.memR g.memU g.spot
    obtain ⟨w,hw,wp,we⟩ := hit g.memW g.memV g.otherSpot
    have vw := u.sep _ hv _ hw (fun j => (ve j).trans (we j).symm)
    simp [Grid.labels] at nd
    grind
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


end Ten
end Erasure.Star
#print axioms Erasure.Star.Ten.Prevent.stop
