import StarEvenPrice

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

/-- A singleton off-centre edge has at most three distinct contact points. -/
private theorem at_most_one {A : Type} {l : List A} {a b : A} (small : l.length ≤ 1)
    (ha : a ∈ l) (hb : b ∈ l) : a=b := by
  cases l with
  | nil => simp at ha
  | cons x xs =>
    have : xs.length=0 := by simpa using small
    rw [List.length_eq_zero_iff.mp this] at ha hb
    exact (List.mem_singleton.mp ha).trans (List.mem_singleton.mp hb).symm


private theorem unique_off (P : Pool T G E) (I : Indexing T G E z d)
    (oneE : (without E (arms E z)).length ≤ 1)
    (a : Ordinary T G e) (b : Ordinary T G f) (ex : e x) (fy : f y)
    (xf : x ∈ without G (z::I.leaves)) (yf : y ∈ without G (z::I.leaves))
    (xi : T.w i x = true) (yi : T.w i y = true) : x=y := by
  have off {g : Edge n} {u} (A : Ordinary T G g) (h : g u) (fr : u ∈ without G (z::I.leaves)) :
      g ∈ without E (arms E z) := by
    have ng := (omitted.mp fr).2
    have nz : u ≠ z := fun eq => ng (List.mem_cons.mpr (.inl eq))
    exact omitted.mpr ⟨(P.mem _).mpr A,fun hz => ng (List.mem_cons.mpr (.inr
      ((I.adj P).mpr ⟨nz,g,(P.mem _).mpr A,(in_arms.mp hz).2,h⟩)))⟩
  have same := at_most_one oneE (off a ex xf) (off b fy yf)
  subst f
  apply Classical.byContradiction
  intro ne
  obtain ⟨_,m⟩ := a.through ex fy ne
  exact Bool.false_ne_true ((m.line.blocked yi).symm.trans xi)

theorem Giant.one_off (J : Giant T U G k) (P : Pool T G E)
    (I : Indexing T G E z (deg E z)) (hz : z ∈ G)
    (small : (without U G).length ≤ 3)
    (oneE : (without E (arms E z)).length ≤ 1)
    (nd : s.Nodup)
    (hs : Sparse T s) : s.length ≤ Anchor.bin (deg E z) + 3 := by
  let good := keep s (Through T G z)
  have ng : good.Nodup := List.filter_sublist.nodup nd
  have inG : good ⊆ s := List.filter_sublist.subset
  have top := P.through (z:=z) hs ng inG (fun i hi => (kept.mp hi).2)
  have size := omit_len nd ng inG
  let rest := without s good
  have nr : rest.Nodup := omit_nd _ nd
  have hit : ∀ i ∈ rest, ∃ e ∈ without E (arms E z), ∃ w, ∃ f ∈ arms E z, Meets T G i e f w := by
    intro i member
    obtain ⟨hi,no⟩ := omitted.mp member
    have miss : ¬Through T G z i := fun g => no (kept.mpr ⟨hi,g⟩)
    obtain ⟨g⟩ := hs.grid J.reps hi
    have hr := g.sparse_inside J small hs hi
    obtain ⟨x,a,r,b,y,u,w,v⟩ := g.inside J.shut hr
    have use (l h : Fin n) (lh : Spot T i l h) (gl : l ∈ G) (gh : h ∈ G) :
        l ∈ without G (z::I.leaves) ∨ h ∈ without G (z::I.leaves) := by
      by_cases p : l ∈ z::I.leaves
      · exact .inr (omitted.mpr ⟨gh,fun q => miss (lh.through P I hz p q hs hi)⟩)
      exact .inl (omitted.mpr ⟨gl,p⟩)
    have wed : Wedge T G i := by
      have h₁ := (g.spot i).mpr rfl
      have h₂ := (g.otherSpot i).mpr rfl
      have rr := g.spot.arm hs hi x r a g.top.flip
      have uu := g.spot.flip.arm hs hi b u y g.bottom.flip
      have ww := g.otherSpot.arm hs hi x w b g.left.flip
      have vv := g.otherSpot.flip.arm hs hi a v y g.right.flip
      rcases use _ _ g.spot r u with h|h <;> rcases use _ _ g.otherSpot w v with q|q
      · have same := unique_off P I oneE rr.hits ww.hits rr.rotate.here ww.rotate.here h q h₁.1 h₂.1
        exact ⟨_,b,_,r,_,u,_,x,_,y,same.symm ▸ g.left.rotate,g.bottom.flip,g.spot⟩
      · have same := unique_off P I oneE rr.hits vv.hits rr.rotate.here vv.rotate.here h q h₁.1 h₂.2
        exact ⟨_,y,_,r,_,u,_,a,_,b,same.symm ▸ g.right.rotate,g.bottom.rotate,g.spot⟩
      · have same := unique_off P I oneE uu.hits ww.hits uu.rotate.here ww.rotate.here h q h₁.2 h₂.1
        exact ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,same.symm ▸ g.left.flip,g.spot⟩
      have same := unique_off P I oneE uu.hits vv.hits uu.rotate.here vv.rotate.here h q h₁.2 h₂.2
      exact ⟨_,a,_,r,_,u,_,x,_,y,g.top.rotate,same.symm ▸ g.right.flip,g.spot⟩
    obtain ⟨w,_,e,f,M⟩ := wed.meets hs hi
    obtain ⟨x,ex,xw,y,fy,yw,sp⟩ := M.spot

    have off {g : Edge n} {u} (A : Ordinary T G g) (h : g u) (fr : u ∈ without G (z::I.leaves)) :
        g ∈ without E (arms E z) := by
      have ng := (omitted.mp fr).2
      have nz : u ≠ z := fun eq => ng (List.mem_cons.mpr (.inl eq))
      exact omitted.mpr ⟨(P.mem _).mpr A,fun hz => ng (List.mem_cons.mpr (.inr
        ((I.adj P).mpr ⟨nz,g,(P.mem _).mpr A,(in_arms.mp hz).2,h⟩)))⟩
    have other {e f} (m : Meets T G i e f w) (h : e ∈ without E (arms E z)) : f ∈ arms E z := by
      apply Classical.byContradiction
      intro v
      exact m.diff (at_most_one oneE h (omitted.mpr ⟨(P.mem _).mpr m.second,v⟩))
    rcases use _ _ sp (M.first.in_G ex) (M.second.in_G fy) with l|l
    · have eh := off M.first ex l
      exact ⟨e,eh,w,f,other M eh,M⟩
    have fh := off M.second fy l
    exact ⟨f,fh,w,e,other M.flip fh,M.flip⟩
  suffices rest.length ≤ 3 by unfold rest at this;omega
  by_cases pos : 0 < rest.length
  · obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos pos
    obtain ⟨e,he,_,_,_,M⟩ := hit _ hi
    obtain ⟨x,y,b,A⟩ := M.first
    change rest.length ≤ [x,y,b].length
    apply disjoint_charge _ _ (fun j w => ∃ f ∈ arms E z, Meets T G j e f w) nr
    · intro j hj
      obtain ⟨a,ha,w,f,hf,M⟩ := hit _ hj
      have := at_most_one oneE he ha
      subst a
      exact ⟨w,by simpa using (A.mark _).mp M.ez,f,hf,M⟩
    intro j hj l _ w f g
    obtain ⟨f,hf,a⟩ := f
    obtain ⟨g,hg,b⟩ := g
    have fg := P.off hf hg a.fz b.fz (fun eq =>
      (omitted.mp he).2 (in_arms.mpr ⟨(omitted.mp he).1,eq.symm ▸ a.ez⟩))
    subst g
    exact Meets.only hs (omitted.mp hj).1 a b
  omega

end Erasure.Star
#print axioms Erasure.Star.Giant.one_off
