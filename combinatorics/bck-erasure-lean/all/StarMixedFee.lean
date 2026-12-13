import StarCodingBits
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit

def TangentPair (T : Table n t m) (G : List (Fin n)) (z : Fin n)
    (E : List (Edge n)) (i : Fin t) (e : Edge n) :=
  e ∈ without E (arms E z) ∧ ∃ f∈arms E z, ∃ w, Meets T G i e f w

def Across (T : Table n t m) (G : List (Fin n)) (z : Fin n)
    (E : List (Edge n)) (i : Fin t) :=
  ∃ e, TangentPair T G z E i e

private theorem noLone (P : Pool T G E)
    (hs : Sparse T s) (hi : i ∈ s) (M : Meets T G i e f w)
    (ex : e x) (xw : x ≠ w) (fy : f y) (yw : y ≠ w)
    (sp : Spot T i x y)
    (off : ¬ e z) (cen : f z)
    (away : ∀ u, e u → u ≠ x → Adj E z u) : False := by
  obtain ⟨a,A⟩ := M.first.through M.ez ex (Ne.symm xw)
  obtain ⟨b,B⟩ := M.second.through M.fz fy (Ne.symm yw)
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



theorem single (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Sparse T s) (hi : i∈s) (no : ¬ Through T G z i)
    (a : TangentPair T G z E i e) {j : Fin t} (b : TangentPair T G z E j e) : i=j := by
  obtain ⟨he,f,hf,w,M⟩ := a
  obtain ⟨_,g,hg,v,N⟩ := b
  have off : ¬ e z := fun h => (omitted.mp he).2 (in_arms.mpr ⟨(omitted.mp he).1,h⟩)
  have wz : z ≠ w := fun eq => off (eq.symm ▸ M.ez)
  have vz : z ≠ v := fun eq => off (eq.symm ▸ N.ez)
  by_cases h : w=v
  · subst v
    have same := P.off hf hg M.fz N.fz wz
    subst g
    exact Meets.only hs hi M N
  obtain ⟨x,xe,xw,y,fy,yw,sp⟩ := M.spot
  have adjacent {g : Edge n} {v} (hg : g∈arms E z) (hv : g v) :
      v∈z::I.leaves := by
    by_cases vz : v=z
    · exact List.mem_cons.mpr (.inl vz)
    exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨vz,_,(in_arms.mp hg).1,(in_arms.mp hg).2,hv⟩))
  have fresh : x ∉ z::I.leaves := fun a => no (sp.through P I hz a (adjacent hf fy) hs hi)
  have leaf := adjacent hg N.fz
  have xv : x ≠ v := fun eq => fresh (eq.symm ▸ leaf)
  have root := adjacent hf M.fz
  obtain ⟨u,B⟩ := M.first.through M.ez xe xw.symm
  have top : v = u := (((B.mark _).mp N.ez).resolve_left (Ne.symm h)).resolve_left xv.symm
  apply False.elim
  apply noLone P hs hi M xe xw fy yw sp off (in_arms.mp hf).2
  intro w' hw ne
  have seen : w' ∈ z::I.leaves := by
    rcases (B.mark _).mp hw with rfl|rfl|rfl
    · exact root
    · contradiction
    exact top ▸ leaf
  exact (I.adj P).mp ((List.mem_cons.mp seen).resolve_left (fun eq => off (eq ▸ hw)))

def Charge (T : Table n t m) (G : List (Fin n)) (i : Fin t) (e f : Edge n) :=
  ∃ w, Meets T G i e f w

theorem classify (P : Pool T G E)
    (hs : Sparse T s) (hi : i∈s) (no : ¬ Through T G z i)
    (miss : ¬ Across T G z E i) (yes : Wedge T G i) :
    ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z),
      e≠f ∧ Charge T G i e f := by
  obtain ⟨w,_,e,f,M⟩ := yes.meets hs hi
  have eE := (P.mem _).mpr M.first
  have fE := (P.mem _).mpr M.second
  by_cases a : e∈arms E z
  · by_cases b : f∈arms E z
    · have wz : w=z := Classical.byContradiction (fun ne => M.diff (P.sep.unique
        M.first M.second M.ez (in_arms.mp a).2 M.fz (in_arms.mp b).2 ne))
      subst w; exact False.elim (no ⟨_,_,M⟩)
    exact False.elim (miss ⟨_,omitted.mpr ⟨fE,b⟩,_,a,_,M.flip⟩)
  have l := omitted.mpr (show e∈E ∧ e∉arms E z from ⟨eE,a⟩)
  by_cases b : f∈arms E z
  · exact False.elim (miss ⟨_,l,_,b,_,M⟩)
  exact ⟨_,l,_,omitted.mpr ⟨fE,b⟩,M.diff,_,M⟩

theorem mix (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Sparse T s) (nd : r.Nodup) (sub : r ⊆ s)
    (no : ∀i∈r, ¬ Through T G z i) (hit : ∀i∈r, Across T G z E i) :
    r.length ≤ (without E (arms E z)).length := by
  apply disjoint_charge _ _ (TangentPair T G z E) nd
  · intro i hi
    obtain ⟨e,b⟩ := hit i hi
    exact ⟨e,b.1,b⟩
  exact fun _ hi _ _ _ a b => single P I hz hs (sub hi) (no _ hi) a b

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.mix
