import PrivateRidge
import PrivateExtra

/-!
# An eighth label

Whenever eight columns give at most eight joint readings, a family
with eleven private rows on ten variables needs both remaining columns
together in a true triple attached to the eight. Otherwise deletion of
at most two rows leaves at least nine distinct readings.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board
namespace Ten

def Collide (T : Table n t m) (L : List (Fin n)) :=
  ∀ s : List (Fin t), s.Nodup → 9 ≤ s.length →
    ∃ j ∈ s, ∃ k ∈ s, j ≠ k ∧ ∀ v ∈ L, T.w j v = T.w k v

theorem both_fresh (col : Collide T L) (u : Reps T U) (ht : 11 ≤ t)
    (sub : U ⊆ L ++ [a,b]) :
    ∃ j k, (∀ v ∈ L, T.w j v = T.w k v) ∧ T.w j a ≠ T.w k a := by
  apply Classical.byContradiction
  intro no
  obtain ⟨j,_,k,_,ne,eq⟩ := col _ (P1.Ordered.indices t) (by simpa using (show 9 ≤ t by omega))
  have det : ∀ {j k}, (∀ v ∈ L, T.w j v = T.w k v) → ∀ v ∈ a :: L, T.w j v = T.w k v := by
    intro j k e v hv
    rcases List.mem_cons.mp hv with rfl|p
    · exact Classical.byContradiction fun n => no ⟨j,k,e,n⟩
    exact e _ p
  have cover : U ⊆ (a :: L) ++ [b] := by
    intro v hv
    have p := sub hv
    simp only [List.mem_append,List.mem_cons,List.not_mem_nil] at p ⊢
    grind
  obtain ⟨s,large,c⟩ := Nine.one_trim u (by omega) cover (det eq) (Ne.symm ne)
  obtain ⟨j,hj,k,hk,n,p⟩ := col _ c.nd (by omega)
  exact n (c.inject j hj k hk (det p))

def Extend (T : Table n t m) (U L : List (Fin n)) (i : Fin t) :=
  ∃ v ∈ L, ∃ f ∈ U, ∃ g ∈ U,
  f ∉ L ∧ g ∉ L ∧ f ≠ g ∧ Triple T v f g ∧ T.w i f = false

private theorem turns (col : Collide T L) (u : Reps T U) (ht : 11 ≤ t)
    (sub : U ⊆ L ++ [a,b]) (ha : a ∉ L) (fresh : a ∈ U)
    (hx : x ∈ U) (hy : y ∈ U) (l : Triple T a x y) :
    Extend T U L i := by
  have rep {v} (r : Triple T a a v) : False := by
    obtain ⟨j,k,_,ne⟩ := both_fresh col u ht sub
    have first (q) : T.w q a = false := by
      have p := r q
      cases z : T.w q a <;> simp [z,one] at p ⊢ <;> omega
    exact ne ((first j).trans (first k).symm)
  have dx : x ≠ a := fun e => rep (e ▸ l)
  have dy : y ≠ a := fun e => rep (e ▸ l.flip)
  have hit (v) (hv : v ∈ U) (diff : v ≠ a) : v ∈ L ∨ v = b := by
    have p := sub hv
    simp [diff] at p
    exact p
  have make {v f} (hv : v ∈ L) (hf : f ∈ U) (nf : f ∉ L)
      (ne : f ≠ a) (p : Triple T v a f) : Extend T U L i := by
    cases h : T.w i a
    · exact ⟨_,hv,_,fresh,_,hf,ha,nf,Ne.symm ne,p,h⟩
    exact ⟨_,hv,_,hf,_,fresh,nf,ha,ne,p.flip,p.rotate.rotate.flip.blocked h⟩
  by_cases xC : x ∈ L
  · by_cases yC : y ∈ L
    · obtain ⟨j,k,eq,d⟩ := both_fresh col u ht sub
      exact False.elim (d (l.rotate.tail (eq _ xC) (eq _ yC)))
    exact make xC hy yC dy l.rotate.flip
  by_cases yC : y ∈ L
  · exact make yC hx xC dx l.rotate.rotate
  have xb := (hit x hx dx).resolve_left xC
  have yb := (hit y hy dy).resolve_left yC
  subst x y
  obtain ⟨j,k,_,ne⟩ := both_fresh col u ht sub
  have first (q) : T.w q a = true := by
    have p := l q
    cases z : T.w q a <;> simp [z,one] at p ⊢ <;> omega
  exact False.elim (ne ((first j).trans (first k).symm))

theorem confined (col : Collide T L) (u : Reps T U) (ht : 11 ≤ t)
    (sub : U ⊆ L ++ [a,b]) (stop : ¬Extend T U L i) :
    ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U, Triple T x y z → x ∈ L ∧ y ∈ L ∧ z ∈ L := by
  have flip : U ⊆ L ++ [b,a] := by
    intro v hv
    have p := sub hv
    simp at p ⊢
    grind
  have first {x y z} (hx : x ∈ U) (hy : y ∈ U) (hz : z ∈ U) (l : Triple T x y z) : x ∈ L := by
    have p := sub hx
    simp at p
    rcases p with f|rfl|rfl
    · exact f
    · exact Classical.byContradiction fun miss => stop (turns (i := i) col u ht sub miss hx hy hz l)
    exact Classical.byContradiction fun miss => stop (turns (i := i) col u ht flip miss hx hy hz l)
  exact fun _ hx _ hy _ hz l => ⟨first hx hy hz l,first hy hz hx l.rotate,first hz hx hy l.rotate.rotate⟩


private theorem reject_trim {s : List (Fin t)} (col : Collide T L)
    (c : Trimmed T U L s) (len : 9 ≤ s.length) : False := by
  obtain ⟨j,hj,k,hk,ne,p⟩ := col s c.nd len
  exact ne (c.inject j hj k hk p)

theorem force {i : Fin t} (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t)
    (sub : L ⊆ U) (nd : L.Nodup) (len : L.length = 8) (col : Collide T L) : Extend T U L i := by
  have nums : L.length + (without U L).length = U.length := omit_len u.nd nd sub
  have cover := omit_cover U L
  have small := u.col_bound
  apply Classical.byContradiction
  intro stop
  obtain ⟨j,_,k,_,ne,p⟩ := col _ (P1.Ordered.indices t) (by simp; omega)
  cases h : without U L with
  | nil =>
    rw [h,List.append_nil] at cover
    exact ne (u.track fun v hv => p _ (cover hv))
  | cons a l =>
    cases l with
    | nil =>
      rw [h] at cover
      obtain ⟨_,le,c⟩ := Nine.one_trim u (by omega) cover p (Ne.symm ne)
      exact reject_trim col c (by omega)
    | cons b q =>
      rw [h,List.length_cons,List.length_cons] at nums
      have emp : q = [] := List.eq_nil_of_length_eq_zero (by omega)
      rw [h,emp] at cover
      by_cases ab : a = b
      · have w : U ⊆ L ++ [a] := by
          intro v hv
          simpa [ab] using cover hv
        obtain ⟨_,le,c⟩ := Nine.one_trim u (by omega) w p (Ne.symm ne)
        exact reject_trim col c (by omega)
      obtain ⟨_,le,c⟩ := Nine.two_trim u (by omega) (confined col u ht cover stop) cover ab
        col
      exact reject_trim col c (by omega)


end Ten
end Erasure.Star
#print axioms Erasure.Star.Ten.force
