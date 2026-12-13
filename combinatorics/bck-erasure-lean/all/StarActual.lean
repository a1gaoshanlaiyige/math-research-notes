import StarCrossing

/-!
# The actual rank and the exterior

Keep the smallest possible chart length throughout, without requiring
its pivots to be indices in the component. A missing unit of rank can
only occur in the presence of a silent vertex. The portion outside
the giant component then forces a corresponding leader deficit.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace Form


private theorem chart_price (U : List (Fin n)) (h : ChartOn T s G D) :
    Form.Cost T s U G (Anchor.bin (D.length+1)) := by
  refine ⟨slots D,by simp [Form.slots_length],?_⟩
  intro F hf hz z
  have v (x) (hx : x ∈ D) (y) (hy : y ∈ D) : matrix F x y = 0 := by
    rcases slots_mem D hx hy with hv|hv
    · exact z _ hv
    exact (hf.sym x y).trans (z _ hv)
  have hd : Zero G (diag F) := h _ (hf.lin_tangent hz) (fun x hx => v x hx x hx)
  have rows (x) (hx : x ∈ D) : Zero G (matrix F x) :=
    h _ (hf.col_tangent (v x hx x hx)) (v x hx)
  intro x hx y hy _
  exact h _ (hf.col_tangent (hd x hx)) (fun a ha => (hf.sym x a).trans (rows a ha x hx)) y hy

private theorem min_chart (J : Giant T U G k) (D : List (Fin n))
    (h : ChartOn T (List.finRange t) G D) :
    ∃ F, ChartOn T (List.finRange t) G F ∧ Tight T G F.length := by
  by_cases good : Tight T G D.length
  · exact ⟨D,h,good⟩
  obtain ⟨F,hf,step⟩ : ∃ F, ChartOn T (List.finRange t) G F ∧ F.length < D.length := by
    apply Classical.byContradiction
    intro none
    exact good fun W c => Nat.le_of_not_lt fun e => none ⟨_,c,e⟩
  exact min_chart J F hf
termination_by D.length

theorem Giant.actual (J : Giant T U G k) :
    ∃ D, ChartOn T (List.finRange t) G D ∧ Tight T G D.length ∧
      k ≤ D.length+1 ∧ 2*D.length ≤ G.length+1 := by
  obtain ⟨A,_,chart,sz⟩ := J.conn.chart (List.finRange t)
  obtain ⟨D,ok,tight⟩ := min_chart J _ chart
  have upper := tight A chart
  refine ⟨D,ok,tight,?_,by omega⟩
  have rem := J.refined.2
  have a := chart_price U ok
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  obtain ⟨d,b,p⟩ := (sh.minus J.shut (List.Subset.refl U)).local_cost (p:=5) (List.finRange t)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) rem)
  have upper := Form.Cost.bound J.reps (a.join b (omit_cover U G) J.shut) (P1.Ordered.indices t)
  rw [List.length_finRange] at upper
  apply Classical.byContradiction
  intro hn
  have hk := J.enough
  have ht := J.large
  have ll := omit_len J.reps.nd J.conn.nd J.sub
  have up := J.left
  have limit := Anchor.bin_mono (show D.length+1 ≤ k-1 by omega)
  have e := Anchor.bin_add (k-1) 1
  rw [show k-1+1=k by omega,show Anchor.bin 1 = 0 by decide,Nat.mul_one] at e
  omega

theorem Giant.small_rank (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (strong : Anchor.bin k < t) (chart : ChartOn T (List.finRange t) G D)
    (fail : D.length < k) : 2*k ≤ G.length + 1 ∧ q ≤ (without U G).length + 2 := by
  have hk := J.enough
  have lim := Anchor.bin_mono (show D.length ≤ k-1 by omega)
  have be := Anchor.bin_add (k-1) 1
  rw [show k-1+1=k by omega,show Anchor.bin 1 = 0 by decide,Nat.mul_one] at be
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have aux := sh.minus J.shut (List.Subset.refl U)
  have nd := P1.Ordered.indices t
  by_cases test : ∃ w ∈ G, Silent T w
  · obtain ⟨w,hw,sil⟩ := test
    have u : Unused T G E (arms E w) [w] := by
      intro x hx s e he _
      have := P.sep x hx w hw (fun i => (s i).trans (sil i).symm)
      subst x
      exact he
    have work := begin_account (U:=U) P J.conn hw u chart
    have c : ChartOn T (List.finRange t) [w] [] := by
      intro f hf _ y hy
      have := List.mem_singleton.mp hy
      subst y
      exact fixed_tangent T sil hf
    obtain ⟨A,sub,ok,cost⟩ := J.conn.extend (by simp) (by simp [hw]) (by simp) (by simp) c
    have lower := J.rank nd (by simp) ok sub
    have len := omit_len J.reps.nd J.conn.nd J.sub
    have ub := J.left
    have rem : (without U G).length ≤ 3 := by simp only [List.length_nil,List.length_singleton] at cost; omega
    obtain ⟨d,b,p⟩ := aux.local_cost (p:=3) (List.finRange t)
      (omit_sub _ _) (omit_nd _ J.reps.nd)
      (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) rem)
    have upper := Form.Cost.bound J.reps (work.join b (omit_cover U G) J.shut) nd
    rw [List.length_finRange] at upper
    have bd := mx w hw
    have sz := C.size
    unfold deg at bd sz
    simp only [List.length_nil,List.length_singleton] at cost
    omega
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos J.conn.pos
  have u : Unused T G E [] [x] := fun _ h g => False.elim (test ⟨_,h,g⟩)
  have work := begin_account (U:=U) P J.conn hx u chart
  have rem := J.refined.2
  obtain ⟨d,b,p⟩ := aux.local_cost (p:=5) (List.finRange t)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) rem)
  have upper := Form.Cost.bound J.reps (work.join b (omit_cover U G) J.shut) nd
  rw [List.length_finRange,List.length_nil] at upper
  have ll := omit_len J.reps.nd J.conn.nd J.sub
  have up := J.left
  omega

theorem Giant.small_both (J : Giant T U G k) (P : Pool T G E)
    (C : Chief G E k z q) (mx : ∀ w ∈ G, deg E w ≤ deg E z)
    (strong : Anchor.bin k < t) (chart : ChartOn T (List.finRange t) G D)
    (fail : D.length < k) (ex : n ≤ 2*k+1 ∨ Anchor.bin k+1 < t) : 2*k ≤ G.length + 1 ∧ q+G.length+1 ≤ 2*k+4 := by
  have hk := J.enough
  have lim := Anchor.bin_mono (show D.length ≤ k-1 by omega)
  have be := Anchor.bin_add (k-1) 1
  rw [show k-1+1=k by omega,show Anchor.bin 1 = 0 by decide,Nat.mul_one] at be
  have sh : Shut T U U := fun _ _ _ h _ _ _ => h
  have aux := sh.minus J.shut (List.Subset.refl U)
  have nd := P1.Ordered.indices t
  by_cases test : ∃ w ∈ G, Silent T w
  · obtain ⟨w,hw,sil⟩ := test
    have u : Unused T G E (arms E w) [w] := by
      intro x hx s e he _
      have := P.sep x hx w hw (fun i => (s i).trans (sil i).symm)
      subst x
      exact he
    have work := begin_account (U:=U) P J.conn hw u chart
    have c : ChartOn T (List.finRange t) [w] [] := by
      intro f hf _ y hy
      have := List.mem_singleton.mp hy
      subst y
      exact fixed_tangent T sil hf
    obtain ⟨A,sub,ok,cost⟩ := J.conn.extend (by simp) (by simp [hw]) (by simp) (by simp) c
    have lower := J.rank nd (by simp) ok sub
    have len := omit_len J.reps.nd J.conn.nd J.sub
    have ub := J.left
    have rem : (without U G).length ≤ 3 := by simp only [List.length_nil,List.length_singleton] at cost; omega
    obtain ⟨d,b,p⟩ := aux.local_cost (p:=3) (List.finRange t)
      (omit_sub _ _) (omit_nd _ J.reps.nd)
      (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) rem)
    have upper := Form.Cost.bound J.reps (work.join b (omit_cover U G) J.shut) nd
    rw [List.length_finRange] at upper
    have raw := size_of_subset J.reps.nd (show U ⊆ List.finRange n from fun x _ => List.mem_finRange x)
    rw [List.length_finRange] at raw
    have bd := mx w hw
    have sz := C.size
    unfold deg at bd sz
    simp only [List.length_nil,List.length_singleton] at cost
    omega
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos J.conn.pos
  have u : Unused T G E [] [x] := fun _ h g => False.elim (test ⟨_,h,g⟩)
  have work := begin_account (U:=U) P J.conn hx u chart
  have rem := J.refined.2
  obtain ⟨d,b,p⟩ := aux.local_cost (p:=5) (List.finRange t)
    (omit_sub _ _) (omit_nd _ J.reps.nd)
    (fun _ sub _ c => Nat.le_trans (size_of_subset c.nd sub) rem)
  have upper := Form.Cost.bound J.reps (work.join b (omit_cover U G) J.shut) nd
  rw [List.length_finRange,List.length_nil] at upper
  have ll := omit_len J.reps.nd J.conn.nd J.sub
  have up := J.left
  omega

private theorem trim_rank (J : Giant T U G k) (safe : 8 ≤ k) {j : Nat} (cap : j ≤ k+4 ∧ (21 ≤ k ∨ j ≤ k+3) ∧ (21 ≤ k ∨ 2*k+1 < n ∨ j ≤ k+2))
    {s : List (Fin t)} {D : List (Fin n)}
    (nd : s.Nodup) (h : ChartOn T s U D)
    (loss : (k≠8 ∨ j≥k+2 ∨ t≤s.length+6) ∧ (k≠9 ∨ t>Anchor.bin k+1 ∨ j=k+3 ∨ j=k+2 ∧ n≤2*k+1 ∨ t≤s.length+6) ∧ t ≤ s.length+12 ∧ (21 ≤ k ∨ t ≤ s.length+10 ∨ (k≤10 ∧ j=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ j=k+2)) ∧ (11 ≤ k ∧ (12 ≤ k ∨ Anchor.bin k+1<t ∨ t ≤ s.length+9) ∨ t ≤ s.length+8 ∨ ((k≤10 ∧ j=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ j=k+2))))
    (inv : t + 2*D.length ≤ s.length + 2*j) :
    ∃ r : List (Fin t), r.Nodup ∧ t + 2*k ≤ r.length + 2*(j+1) + (if (k≤10 ∧ j=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ j=k+2) then 2 else 0) ∧ Sparse T r := by
  have rank : k ≤ D.length+1 ∨ (k≤10 ∧ j=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ j=k+2) ∧ k ≤ D.length+2 := by
    have charge := Form.Cost.bound J.reps (chart_price U h) nd
    apply Classical.byContradiction
    intro hn
    have hk := J.enough
    have ht := J.large
    have cut : D.length+1 ≤ k-1 := by omega
    have limit := Anchor.bin_mono cut
    have e := Anchor.bin_add (k-1) 1
    rw [show k-1+1=k by omega,show Anchor.bin 1 = 0 by decide,Nat.mul_one] at e
    by_cases yes : k ≤ D.length+2
    · omega
    have cnt := Anchor.bin_mono (show D.length+1 ≤ k-2 by omega)
    have z := Anchor.bin_add (k-2) 2
    rw [show k-2+2=k by omega,show Anchor.bin 2 = 1 by decide,Nat.mul_comm _ 2] at z
    omega
  by_cases good : Sparse T s
  · exact ⟨s,nd,by split <;> omega,good⟩
  have ht := Nat.le_trans (Anchor.bin_mono J.threshold) J.large
  rw [show Anchor.bin 7 = 21 by decide] at ht
  obtain ⟨r,nd',inside,cost,drop⟩ := sparse_fail nd (by omega) good
  obtain ⟨p,hp,h'⟩ := h.pivot J.reps inside drop
  have cut := List.length_erase_of_mem hp
  have pos := List.length_pos_of_mem hp
  have sharper := J.enough
  exact trim_rank J safe cap nd' h' (by omega) (by omega)
termination_by D.length
decreasing_by omega

theorem Giant.trim_two (J : Giant T U G k) (h : ChartOn T (List.finRange t) G D)
    (cap : 2*D.length ≤ G.length+1) (safe : 8 ≤ k) :
    ∃ r : List (Fin t), r.Nodup ∧ t + 2*k ≤ r.length + 2*(D.length+(without U G).length+1) +
      (if (k≤10 ∧ D.length+(without U G).length=k+3 ∨ (k=9 ∧ n≤2*k+1 ∨ k=8) ∧ D.length+(without U G).length=k+2) then 2 else 0) ∧
      Sparse T r := by
  have ng := J.refined.2
  have len := omit_len J.reps.nd J.conn.nd J.sub
  have ub := J.left
  have finite := size_of_subset J.reps.nd (show U ⊆ List.finRange n from
    fun x _ => List.mem_finRange x)
  rw [List.length_finRange] at finite
  have sharp := J.enough
  apply trim_rank J safe (by omega) (D:=D++without U G) (P1.Ordered.indices t)
  · intro f hf hz x hx
    obtain ⟨p,q⟩ := zero_append.mp hz
    exact (List.mem_append.mp (omit_cover U G hx)).elim (h f hf p x) (q x)
  · simp
  simp only [List.length_append,List.length_finRange,Nat.le_refl]

theorem Giant.trim_exact (J : Giant T U G k) (h : ChartOn T (List.finRange t) G D)
    (cap : 2*D.length ≤ G.length+1) (safe : 8 ≤ k) :
    ∃ r : List (Fin t), r.Nodup ∧ t + 3*k ≤ r.length + 3*(D.length+(without U G).length+1) +
      (if k=15 ∧ D.length+(without U G).length=k+3 then 3 else 0) ∧
      Sparse T r := by
  obtain ⟨r,nr,fee,ok⟩ := J.trim_two h cap safe
  have low := (Classical.choose_spec J.actual)
  obtain ⟨u,tight,size,_⟩ := low
  have le := tight D h
  split at fee <;> exact ⟨_,nr,by split <;> omega,ok⟩

end Erasure.Star

#print axioms Erasure.Star.Giant.actual
#print axioms Erasure.Star.Giant.small_rank
#print axioms Erasure.Star.Giant.trim_exact
