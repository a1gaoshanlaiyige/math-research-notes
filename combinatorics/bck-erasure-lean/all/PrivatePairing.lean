import PrivateGenuine

/-!
# Two disjoint fans are not enough

Each fan frees a slot to record all five of its own states.
When the two fans are disjoint these replacements can be performed
at the same time. A private row that is still nonlinear must then
cross them, giving a third arm.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open P1.Trace
namespace Twin
variable (F : Twin T U i)

theorem owns (G : Twin T U j) (sub : G.nodes ⊆ F.nodes) : Pin F.boost j := by
  refine ⟨_,F.homogeneous (F.shape j),?_⟩
  intro k
  rw [F.read]
  constructor
  · exact fun h q => h (congrArg F.shape q.symm)
  intro n eq
  have y := (G.p j).mpr rfl
  rw [F.shaped eq _ (sub (by simp [nodes] : G.x ∈ G.nodes)),
      F.shaped eq _ (sub (by simp [nodes] : G.y ∈ G.nodes))] at y
  exact n ((G.p k).mp y)


theorem second10 (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) (many : n < t) :
    ∃ j, ∃ G : Twin T U j, ¬G.nodes ⊆ F.nodes := by
  have loss : ∃ j, ¬Pin F.boost j :=
    Classical.byContradiction fun f => Nat.not_le.mpr many (pin_bound _ fun j =>
      Classical.byContradiction fun p => f ⟨j,p⟩)
  obtain ⟨j,hj⟩ := loss
  have free : ¬Pin (row T) j := fun h => hj (F.upgrade h)
  rcases u.row j with ⟨_,_,_,_,_,_,p⟩|hg
  · exact False.elim (free (p.pin F.l))
  obtain ⟨g⟩ := hg
  obtain ⟨G⟩ := u.fan10 hn ht free g

  exact ⟨j,G,fun sub => hj (F.owns G sub)⟩

theorem isolates (u : Reps T U) (stop : ¬F.NewArm)
    (hx : x ∈ U) (hy : y ∈ U) (hz : z ∈ U)
    (ne : x ≠ y) (p : x ≠ z) (q : y ≠ z) (l : Triple T x y z) :
    (x ∈ F.nodes ↔ y ∈ F.nodes) ∧ (x ∈ F.nodes ↔ z ∈ F.nodes) := by
  have move {a b c : Fin n} (hb : b ∈ U) (hc : c ∈ U) (ac : a ≠ c) (bc : b ≠ c)
      (r : Triple T a b c) (ha : a ∈ F.nodes) : b ∈ F.nodes := by
    by_cases cc : c ∈ F.nodes
    · exact F.closed u hb ac ha cc r.flip
    exact Classical.byContradiction fun bb => stop ⟨_,ha,_,hb,_,hc,bb,cc,bc,r⟩
  exact ⟨⟨move hy hz p q l,move hx hz q p l.rotate.flip⟩,
    ⟨move hz hy ne (Ne.symm q) l.flip,move hx hy (Ne.symm q) ne l.rotate.rotate⟩⟩



theorem elsewhere (u : Reps T U) (stop : ¬F.NewArm)
    (G : Twin T U j) (fresh : ¬G.nodes ⊆ F.nodes) : G.nodes ⊆ without U F.nodes := by
  have nd := G.nd
  simp at nd
  have l := F.isolates u stop G.hz G.hx G.ha (by grind) (by grind) (by grind) G.l
  have r := F.isolates u stop G.hz G.hy G.hb (by grind) (by grind) (by grind) G.r
  by_cases h : G.z ∈ F.nodes
  · exfalso; exact fresh (by
      intro v hv
      simp only [nodes,List.mem_cons,List.not_mem_nil] at hv
      grind)
  have sub : G.nodes ⊆ without U F.nodes := by
    intro v hv
    refine omitted.mpr ⟨G.sub hv,?_⟩
    simp only [nodes,List.mem_cons,List.not_mem_nil] at hv
    grind
  exact sub

def twice (G : Twin T U j) (k : Fin t) (v : Fin n) :=
  if v = G.b then G.boost k v else F.boost k v

theorem symmetry (G : Twin T U j) (n : F.b ≠ G.b) : F.twice G = G.twice F := by
  funext k v
  by_cases e : v = G.b
  · simp [twice,e,Ne.symm n]
  by_cases f : v = F.b
  · simp [twice,f,n]
  simp [twice,e,f,boost]

theorem dual (G : Twin T U j) (away : F.b ∉ G.nodes) (p : Pin F.boost k) :
    Pin (F.twice G) k := by
  have restore (h : Fin t) : G.undo (F.twice G h) = F.boost h := by
    funext v
    by_cases e : v = G.b
    · subst v
      have nd := G.fresh
      have c := congrFun (G.restore h) G.b
      simp [nodes] at away
      simp only [undo,twice,nd.1,nd.2.1,nd.2.2.1,if_true,if_false]
      simp [undo,boost,nd.1,nd.2.1,nd.2.2.1] at c
      simpa [boost,Ne.symm away.1,Ne.symm away.2.1,Ne.symm away.2.2.1,
        Ne.symm away.2.2.2.1,Ne.symm away.2.2.2.2] using c
    simp [undo,twice,e]
  obtain ⟨f,h,g⟩ := p
  refine ⟨fun v => f (G.undo v),?_,by intro k; simp [restore,g]⟩
  intro v w c
  have eq : G.undo (axpy v w c) = axpy (G.undo v) (G.undo w) c := by
    funext a
    unfold undo axpy
    split <;> grind
  dsimp only
  rw [eq,h]


theorem exposed10 (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) (many : n < t) :
    F.NewArm := by
  obtain ⟨_,G,fresh⟩ := F.second10 u hn ht many
  apply Classical.byContradiction
  intro stop
  have sub := F.elsewhere u stop G fresh
  have len : 5 + (without U F.nodes).length = U.length := omit_len u.nd F.nd F.sub
  have small := u.col_bound
  have all : without U F.nodes ⊆ G.nodes := Classical.byContradiction fun no => by
    have bad : 5 < (without U F.nodes).length := strict_sub G.nd sub no
    omega
  have gb : G.b ∉ F.nodes := (omitted.mp (sub (by simp [nodes] : G.b ∈ G.nodes))).2
  have fb : F.b ∉ G.nodes := fun h => (omitted.mp (sub h)).2 (by simp [nodes])
  have pins (k) : Pin (F.twice G) k := by
    by_cases pk : Pin (row T) k
    · exact F.dual G fb (F.upgrade pk)
    rcases u.row k with ⟨_,_,_,_,_,_,p⟩|hg
    · exact False.elim (pk (p.pin F.l))
    obtain ⟨g⟩ := hg
    obtain ⟨H⟩ := u.fan10 hn ht pk g
    by_cases side : H.nodes ⊆ F.nodes
    · exact F.dual G fb (F.owns H side)
    rw [F.symmetry G (fun e => gb (e ▸ (by simp [nodes] : F.b ∈ F.nodes)))]
    exact G.dual F gb (G.owns H fun _ h => all (F.elsewhere u stop H side h))
  exact Nat.not_le.mpr many (pin_bound _ pins)

end Twin
end Erasure.Star
#print axioms Erasure.Star.Twin.exposed10
