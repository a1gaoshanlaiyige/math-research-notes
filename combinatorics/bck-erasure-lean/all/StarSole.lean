import StarRateTen

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

/-- A single unused vertex cannot support a sparse noncentral row
if all but one of the ordinary triples are spokes. -/
private theorem at_most_one {A : Type} {l : List A} {a b : A} (small : l.length ≤ 1)
    (ha : a ∈ l) (hb : b ∈ l) : a=b := by
  cases l with
  | nil => simp at ha
  | cons x xs =>
    have : xs.length=0 := by simpa using small
    rw [List.length_eq_zero_iff.mp this] at ha hb
    exact (List.mem_singleton.mp ha).trans (List.mem_singleton.mp hb).symm

private theorem lone (P : Pool T G E) (I : Indexing T G E z d)
    (oneV : (without G (z::I.leaves)).length ≤ 1)
    (oneE : (without E (arms E z)).length ≤ 1)
    (hs : Sparse T s) (hi : i ∈ s) (M : Meets T G i e f w)
    (ex : e x) (xw : x ≠ w) (fy : f y) (yw : y ≠ w)
    (sp : Spot T i x y) (fresh : x ∉ z::I.leaves) : False := by
  have ne : x ≠ z := fun eq => fresh (List.mem_cons.mpr (.inl eq))
  have off : ¬e z := fun h => fresh (List.mem_cons.mpr (.inr
    ((I.adj P).mpr ⟨ne,e,(P.mem _).mpr M.first,h,ex⟩)))
  have cen : f z := by
    by_cases g : f z
    · exact g
    exact False.elim (M.diff (at_most_one oneE
      (omitted.mpr ⟨(P.mem _).mpr M.first,fun h => off (in_arms.mp h).2⟩)
      (omitted.mpr ⟨(P.mem _).mpr M.second,fun h => g (in_arms.mp h).2⟩)))
  obtain ⟨a,A⟩ := M.first.through M.ez ex (Ne.symm xw)
  obtain ⟨b,B⟩ := M.second.through M.fz fy (Ne.symm yw)
  have xout := omitted.mpr (show x ∈ G ∧ x ∉ z::I.leaves from ⟨A.ha,fresh⟩)
  have away : ∀ u, e u → u ≠ x → Adj E z u := by
    intro u eu ux
    by_cases hu : u ∈ z::I.leaves
    · apply (I.adj P).mp
      exact (List.mem_cons.mp hu).resolve_left (fun eq => off (eq ▸ eu))
    exact False.elim (ux (at_most_one oneV (omitted.mpr ⟨M.first.in_G eu,hu⟩) xout))
  have wz := away w M.ez A.xa
  have az := away a A.rotate.rotate.here (Ne.symm A.ab)
  have lift (j) (h : T.w j z = true) : T.w j x = true :=
    A.line.flip.other (wz.off P h) (az.off P h)
  have on := (sp i).mpr rfl
  rcases (B.mark z).mp cen with zw|zy|zb
  · exact off (zw.symm ▸ M.ez)
  · subst z
    have g := hs.bit y [i] (by simp) (by
      intro j _ no
      cases jh : T.w j y
      · rfl
      exact False.elim (no (List.mem_singleton.mpr ((sp j).mp ⟨lift _ jh,jh⟩)))) _ hi
    exact Bool.false_ne_true (g.symm.trans on.2)
  subst z
  have g := hs.line x w y [i] (by simp) (by
    intro j _ no
    have eq : T.w j x = T.w j b := by
      cases jx : T.w j x <;> cases jb : T.w j b
      · rfl
      · exact (jx.symm.trans (lift _ jb))
      · have wy := B.line.flip.other (A.line.blocked jx) jb
        exact False.elim (no (List.mem_singleton.mpr ((sp j).mp ⟨jx,wy⟩)))
      rfl
    rw [eq]
    exact B.line.rotate.rotate j) _ hi
  simp [one,on.1,on.2] at g

theorem Giant.sole (J : Giant T U G k) (P : Pool T G E)
    (I : Indexing T G E z d) (hz : z ∈ G)
    (small : (without U G).length ≤ 3)
    (oneV : (without G (z::I.leaves)).length ≤ 1)
    (oneE : (without E (arms E z)).length ≤ 1)
    (hs : Sparse T s) (hi : i ∈ s) : Through T G z i := by
  apply Classical.byContradiction
  intro miss
  obtain ⟨g⟩ := hs.grid J.reps hi
  have hr := g.sparse_inside J small hs hi
  obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
  have use (l h : Fin n) (lh : Spot T i l h) (gl : l ∈ G) (gh : h ∈ G) :
      l ∈ without G (z::I.leaves) ∨ h ∈ without G (z::I.leaves) := by
    by_cases p : l ∈ z::I.leaves
    · exact .inr (omitted.mpr ⟨gh,fun q => miss (lh.through P I hz p q hs hi)⟩)
    exact .inl (omitted.mpr ⟨gl,p⟩)
  have wed : Wedge T G i := by
    rcases use _ _ g.spot r u with h|h <;> rcases use _ _ g.otherSpot w v with q|q <;>
      have same := at_most_one oneV h q
    · exact ⟨_,b,_,r,_,u,_,x,_,y,same.symm ▸ g.left.rotate,g.bottom.flip,g.spot⟩
    · exact ⟨_,y,_,r,_,u,_,a,_,b,same.symm ▸ g.right.rotate,g.bottom.rotate,g.spot⟩
    · exact ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,same.symm ▸ g.left.flip,g.spot⟩
    exact ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,same.symm ▸ g.right.flip,g.spot⟩
  obtain ⟨w,_,e,f,M⟩ := wed.meets hs hi
  obtain ⟨x,ex,xw,y,fy,yw,sp⟩ := M.spot
  rcases use _ _ sp (M.first.in_G ex) (M.second.in_G fy) with l|l
  · exact lone P I oneV oneE hs hi M ex xw fy yw sp (omitted.mp l).2
  exact lone P I oneV oneE hs hi M.flip fy yw ex xw sp.flip (omitted.mp l).2

end Erasure.Star
#print axioms Erasure.Star.Giant.sole
