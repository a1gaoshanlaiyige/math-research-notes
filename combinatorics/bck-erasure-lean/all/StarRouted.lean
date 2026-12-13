import StarSingle

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


/-- Disjoint off-centre lines permit a single charge per contact vertex. -/
def Remote (N : List (Edge n)) : Prop :=
  ∀ e ∈ N, ∀ f ∈ N, ∀ x, e x → f x → e=f

noncomputable def contacts (G : List (Fin n)) (N : List (Edge n)) (L : List (Fin n)) :=
  keep (keep G (fun x => ∃ e ∈ N, e x)) (fun x => x ∈ L)

private theorem remote_one (P : Pool T G E) (I : Indexing T G E z d)
    (oneE : Remote (without E (arms E z)))
    (a : Ordinary T G e) (b : Ordinary T G f) {v : Fin n} (ev : e v) (fv : f v) (ex : e x) (fy : f y)
    (xf : x ∈ without G (z::I.leaves)) (yf : y ∈ without G (z::I.leaves))
    (xi : T.w i x = true) (yi : T.w i y = true) : x=y := by
  have off {g : Edge n} {u} (A : Ordinary T G g) (h : g u) (fr : u ∈ without G (z::I.leaves)) :
      g ∈ without E (arms E z) := by
    have ng := (omitted.mp fr).2
    have nz : u ≠ z := fun eq => ng (List.mem_cons.mpr (.inl eq))
    exact omitted.mpr ⟨(P.mem _).mpr A,fun hz => ng (List.mem_cons.mpr (.inr
      ((I.adj P).mpr ⟨nz,g,(P.mem _).mpr A,(in_arms.mp hz).2,h⟩)))⟩
  have same := oneE _ (off a ex xf) _ (off b fy yf) _ ev fv
  subst f
  apply Classical.byContradiction
  intro ne
  obtain ⟨_,m⟩ := a.through ex fy ne
  exact Bool.false_ne_true ((m.line.blocked yi).symm.trans xi)

theorem Giant.remote_bill (J : Giant T U G k) (P : Pool T G E)
    (I : Indexing T G E z (deg E z)) (hz : z ∈ G)
    (small : (without U G).length ≤ 3)
    (oneE : Remote (without E (arms E z)))
    (nd : s.Nodup)
    (hs : Sparse T s) : s.length ≤ Anchor.bin (deg E z) + (contacts G (without E (arms E z)) I.leaves).length := by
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
      · have same := remote_one P I oneE rr.hits ww.hits rr.here ww.here rr.rotate.here ww.rotate.here h q h₁.1 h₂.1
        exact ⟨_,b,_,r,_,u,_,x,_,y,same.symm ▸ g.left.rotate,g.bottom.flip,g.spot⟩
      · have same := remote_one P I oneE rr.hits vv.hits rr.rotate.rotate.here vv.here rr.rotate.here vv.rotate.here h q h₁.1 h₂.2
        exact ⟨_,y,_,r,_,u,_,a,_,b,same.symm ▸ g.right.rotate,g.bottom.rotate,g.spot⟩
      · have same := remote_one P I oneE uu.hits ww.hits uu.here ww.rotate.rotate.here uu.rotate.here ww.rotate.here h q h₁.2 h₂.1
        exact ⟨_,x,_,r,_,u,_,a,_,b,g.top.flip,same.symm ▸ g.left.flip,g.spot⟩
      have same := remote_one P I oneE uu.hits vv.hits uu.rotate.rotate.here vv.rotate.rotate.here uu.rotate.here vv.rotate.here h q h₁.2 h₂.2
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
      exact m.diff (oneE _ h _ (omitted.mpr ⟨(P.mem _).mpr m.second,v⟩) _ m.ez m.fz)
    rcases use _ _ sp (M.first.in_G ex) (M.second.in_G fy) with l|l
    · have eh := off M.first ex l
      exact ⟨e,eh,w,f,other M eh,M⟩
    have fh := off M.second fy l
    exact ⟨f,fh,w,e,other M.flip fh,M.flip⟩

  suffices rest.length ≤ (contacts G (without E (arms E z)) I.leaves).length by unfold rest at this;omega
  apply disjoint_charge _ _ (fun j w => ∃ e ∈ without E (arms E z), ∃ f ∈ arms E z, Meets T G j e f w) nr
  · intro j hj
    obtain ⟨e,he,w,f,hf,M⟩ := hit _ hj
    have wn : w ≠ z := fun h => (omitted.mp he).2 (in_arms.mpr ⟨(omitted.mp he).1,h ▸ M.ez⟩)
    exact ⟨w,kept.mpr ⟨kept.mpr ⟨M.first.in_G M.ez,e,he,M.ez⟩,
      (I.adj P).mpr ⟨wn,_,(in_arms.mp hf).1,(in_arms.mp hf).2,M.fz⟩⟩,e,he,f,hf,M⟩
  intro j hj l _ w f g
  obtain ⟨e,he,f,hf,a⟩ := f
  obtain ⟨d,hd,g,hg,b⟩ := g
  have same := oneE _ he _ hd _ a.ez b.ez
  subst d
  have fg := P.off hf hg a.fz b.fz (fun eq =>
    (omitted.mp he).2 (in_arms.mpr ⟨(omitted.mp he).1,eq.symm ▸ a.ez⟩))
  subst g
  exact Meets.only hs (omitted.mp hj).1 a b

end Erasure.Star
#print axioms Erasure.Star.Giant.remote_bill
