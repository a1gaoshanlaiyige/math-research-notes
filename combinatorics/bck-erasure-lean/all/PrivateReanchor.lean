import PrivateBarrier

/-!
# Re-rooting an arm

If the third arm and one of the first five labels determine a fresh
column, that column forces the last two labels to form a fourth arm.
Use the determining line itself as the third arm. The same certificate
then excludes it. Only triples with three distinct labels are needed.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board

private theorem new_branch (F : Twin T U i)
    (hv : x ∈ F.nodes) (hd : d ∈ U) (he : e ∈ U) (fd : d ∉ F.nodes) (fe : e ∉ F.nodes)
    (ne : d ≠ e) (l : Triple T x d e) :
    ∃ G : Twin T U i, ∃ R : Thorn G, ∀ v, v ∈ R.cols ↔ v = d ∨ v = e ∨ v ∈ F.nodes := by
  have make (G : Twin T U i) (side : x = G.z ∨ x = G.x ∨ x = G.a)
      (same : ∀ v, v ∈ G.nodes ↔ v ∈ F.nodes) :
      ∃ R : Thorn G, ∀ v, v ∈ R.cols ↔ v = d ∨ v = e ∨ v ∈ F.nodes := by
    have qd := mt (same d).mp fd
    have qe := mt (same e).mp fe
    cases h : T.w i d
    · exact ⟨⟨x,d,e,side,hd,he,qd,qe,ne,l,h⟩,fun v => by simp [Thorn.cols,same]⟩
    exact ⟨⟨x,e,d,side,he,hd,qe,qd,Ne.symm ne,l.flip,l.rotate.rotate.flip.blocked h⟩,
      fun v => by simp [Thorn.cols,same]; grind⟩
  by_cases side : x = F.z ∨ x = F.x ∨ x = F.a
  · exact ⟨F,make F side (fun _ => Iff.rfl)⟩
  simp [Twin.nodes] at hv
  exact ⟨F.swap,make F.swap (by simp [Twin.swap]; grind) F.swapped⟩

namespace Thorn
variable {F : Twin T U i} (R : Thorn F)

theorem chain (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t)
    (hx : x ∈ F.nodes) (hy : y ∈ R.cols) (fy : y ∉ F.nodes)
    (hz : z ∈ U) (fz : z ∉ R.cols) (l : Triple T x y z) : False := by
  have near : F.nodes ⊆ R.cols := fun _ h => List.mem_cons_of_mem _ (List.mem_cons_of_mem _ h)
  obtain ⟨G,A,mem⟩ := new_branch F hx (R.subset hy) hz fy (fun h => fz (near h))
    (fun e => fz (e ▸ hy)) l
  let W := z :: R.cols
  have col : Ten.Collide T W := by
    intro s nd len
    obtain ⟨j,hj,k,hk,ne,p⟩ := R.collision9 nd len
    refine ⟨j,hj,k,hk,ne,fun v hv => ?_⟩
    rcases List.mem_cons.mp hv with rfl|hv
    · exact l.tail (p _ (near hx)) (p _ hy)
    exact p _ hv
  have sub : W ⊆ U := by
    intro w hw
    rcases List.mem_cons.mp hw with rfl|hw
    · exact hz
    exact R.subset hw
  have ndw := List.nodup_cons.mpr ⟨fz,R.distinct⟩
  obtain ⟨r,hr,p,hp,q,hq,fp,fq,ne,h,off⟩ := Ten.force (i := i) u hn ht sub ndw rfl col
  have subA : A.cols ⊆ W := by
    intro v hv
    rcases (mem v).mp hv with rfl|rfl|hv
    · exact List.mem_cons_of_mem _ hy
    · exact List.mem_cons_self
    exact List.mem_cons_of_mem _ (near hv)
  rcases List.mem_cons.mp hr with rfl|hr
  · exact A.stops u hn ht ⟨_,(mem _).mpr (.inr (.inl rfl)),_,hp,_,hq,
      fun v => fp (subA v), fun v => fq (subA v),ne,h,off⟩
  exact R.stops u hn ht ⟨_,hr,_,hp,_,hq,
    fun v => fp (List.mem_cons_of_mem _ v),fun v => fq (List.mem_cons_of_mem _ v),ne,h,off⟩

theorem closed10 (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t)
    (hx : x ∈ R.cols) (hy : y ∈ U) (hz : z ∈ U)
    (d : x ≠ z) (ne : y ≠ z) (p : Triple T x y z) : y ∈ R.cols := by
  apply Classical.byContradiction
  intro fy
  by_cases h : z ∈ R.cols
  · by_cases x0 : x ∈ F.nodes
    · by_cases z0 : z ∈ F.nodes
      · exact fy (by simp [cols,F.closed u hy d x0 z0 p.flip])
      exact R.chain u hn ht x0 h z0 hy fy p.flip
    by_cases z0 : z ∈ F.nodes
    · exact R.chain u hn ht z0 hx x0 hy fy p.rotate.rotate
    have side : R.v ∈ F.nodes := by have := R.side; simp [Twin.nodes]; grind
    have differ : y ≠ R.v := fun q => fy (by simp [cols,q,side])
    have nh : x = R.d ∨ x = R.e := by simpa [cols,x0] using hx
    have nq : z = R.d ∨ z = R.e := by simpa [cols,z0] using h
    apply differ
    apply u.sep.third hy (F.sub side) p.flip
    rcases nh with rfl|rfl <;> rcases nq with rfl|rfl
    · contradiction
    · exact R.l.rotate
    · exact R.l.flip.rotate
    contradiction
  apply R.stops u hn ht
  cases t : T.w i y
  · exact ⟨_,hx,_,hy,_,hz,fy,h,ne,p,t⟩
  exact ⟨_,hx,_,hz,_,hy,h,fy,Ne.symm ne,p.flip,p.rotate.rotate.flip.blocked t⟩

theorem absorbs (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) (G : Twin T U j) :
    G.nodes ⊆ R.cols := by
  have nd := G.nd
  simp at nd
  have enters : G.z ∈ R.cols := by
    apply Classical.byContradiction
    intro nz
    have out : G.nodes ⊆ without U R.cols := by
      intro v hv
      refine omitted.mpr ⟨G.sub hv,?_⟩
      intro hv'
      apply nz
      simp [Twin.nodes] at hv
      rcases hv with rfl|rfl|rfl|rfl|rfl
      · exact hv'
      · exact R.closed10 u hn ht hv' G.hz G.ha (by grind) (by grind) G.l.rotate.flip
      · exact R.closed10 u hn ht hv' G.hz G.hx (by grind) (by grind) G.l.rotate.rotate
      · exact R.closed10 u hn ht hv' G.hz G.hb (by grind) (by grind) G.r.rotate.flip
      exact R.closed10 u hn ht hv' G.hz G.hy (by grind) (by grind) G.r.rotate.rotate
    have len : 7 + (without U R.cols).length = U.length := omit_len u.nd R.distinct R.subset
    have size : 5 ≤ (without U R.cols).length := size_of_subset G.nd out
    have small := u.col_bound
    omega
  intro v hv
  simp [Twin.nodes] at hv
  rcases hv with rfl|rfl|rfl|rfl|rfl
  · exact enters
  · exact R.closed10 u hn ht enters G.hx G.ha (by grind) (by grind) G.l
  · exact R.closed10 u hn ht enters G.ha G.hx (by grind) (by grind) G.l.flip
  · exact R.closed10 u hn ht enters G.hy G.hb (by grind) (by grind) G.r
  exact R.closed10 u hn ht enters G.hb G.hy (by grind) (by grind) G.r.flip

end Thorn
end Erasure.Star
#print axioms Erasure.Star.Thorn.absorbs
