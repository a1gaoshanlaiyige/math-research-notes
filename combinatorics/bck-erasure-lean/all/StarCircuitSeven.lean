import StarSevenProfile
import StarSevenCut
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



namespace Circuit

set_option maxHeartbeats 1000000 in
theorem seven (J : Giant T U G 7) (P : Pool T G E)
    (hz : z∈G) (mx : ∀ v∈G, deg E v≤deg E z) (test : Tested T)
    (sz : 13≤G.length) (large : 22≤t) (odd : n≤15 ∨ 23≤t) :
    deg E z = 7 ∧ E.length ≤ 8 := by
  have ne : n≤16 := J.small
  have g := omit_len J.reps.nd J.conn.nd J.sub
  have u := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at u
  obtain ⟨D,chart,Z,lo,cap⟩ := J.actual
  obtain ⟨r,nr,p,F,c,h,_⟩ := test.project J.conn.nd chart
  have high (big : 15≤G.length) : 7≤D.length := by
    have := row_seven J.reps nr c (by omega)
    omega
  have dmax : D.length ≤ 8 := by omega
  have bz : 13 ≤ G.length ∧ G.length≤16 := ⟨sz,by omega⟩
  have fbound : F.length ≤ 9 ∧ (14 ≤ G.length → F.length≤8) ∧
      (n≤15 → F.length≤8) ∧ (n≤15 → G.length=14 → F.length≤7) ∧
      (G.length=15 → D.length=7 → F.length≤7) := by
    clear p odd large high lo
    by_cases big : 15≤G.length
    · omega
    have lo : D.length≤7 := by omega
    omega
  have fw : 15 ≤ G.length → D.length=7 → F.length≤7 := by clear p; omega
  clear h
  have rl : 21≤r.length ∧ (n≤15 ∨ 22≤r.length) ∧
      (15≤G.length → 22≤r.length) ∧ (16≤G.length → 23≤r.length) := by
    omega
  clear p
  obtain ⟨s,ns,hs,r9,r8,r8',r7,_⟩ := J.reps.seven_rows nr c fbound.1 rl.1
  have rows : 14≤s.length ∧ (14≤G.length → 18≤s.length) ∧
      (15≤G.length → D.length=7 → 20≤s.length) ∧ (16≤G.length → 19≤s.length) := by
    clear high
    have h14 : 14≤s.length := by
      rcases rl.2.1 with h|h
      · specialize r8 (fbound.2.2.1 h); omega
      omega
    refine ⟨h14,?_,?_,?_⟩
    · intro h
      rcases Nat.eq_or_lt_of_le h with k|k
      · rcases rl.2.1 with y|y
        · specialize r7 (fbound.2.2.2.1 y k.symm);have := rl.1;omega
        specialize r8' (fbound.2.1 h) y;omega
      have y := rl.2.2.1 k
      specialize r8' (fbound.2.1 h) y
      omega
    · intro h k
      have u := fw h k
      specialize r7 u
      have := rl.2.2.1 h
      omega
    intro h
    have top := rl.2.2.2 h
    specialize r8' (fbound.2.1 (by omega)) (by omega)
    omega
  clear fbound fw r7 r8 r8' rl r9
  obtain ⟨a,b,e,l⟩ := profile J P Z chart sz (by omega) cap high large odd
  have mz := root_mutable J P (by omega) mx
  obtain ⟨w,fee⟩ := active_size J P Z (by omega) (by omega) (by omega) hz mz
  have bound := J.degree P hz
  refine ⟨concentrate J P hz mz (by omega) hs ns mx bound sz w ?_ ?_ ?_,l⟩
  · intro eq
    refine ⟨a eq,by omega,?_⟩
    intro d
    have := J.edge_case P hz rfl d eq hs ns (by omega)
    exact Nat.not_le_of_lt (show n+6<t from by clear a b e fee rows;omega) this
  · intro big
    exact ⟨l,by omega,by omega⟩
  intro big full
  have mid : G.length≠14 := fun h => by have := b h;omega
  have up : 15≤G.length := by omega
  have d := high up
  have perf : G.length=15 → D.length=7 := fun h => (e h).2 full
  have wide : G.length ≤ (window T G).length := by omega
  exact ⟨by omega,by omega,by omega⟩

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.seven
