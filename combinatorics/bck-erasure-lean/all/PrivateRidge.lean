import PrivateFault

/-!
# Forcing growth to a nine-label board

A first unpinned fan has to branch. If at most one column outside
the resulting seven-label board varies on its fibres, one deletion
is enough. If two vary, they must share a true line, or else two
independent private linear tests eliminate them simultaneously.
-/

namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board
namespace Twin
variable (F : Twin T U i)

theorem second9 (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t) (many : n < t) :
    ∃ j, ∃ G : Twin T U j, ¬G.nodes ⊆ F.nodes := by
  have loss : ∃ j, ¬Pin F.boost j :=
    Classical.byContradiction fun f => Nat.not_le.mpr many (pin_bound _ fun j =>
      Classical.byContradiction fun p => f ⟨j,p⟩)
  obtain ⟨j,hj⟩ := loss
  have free : ¬Pin (row T) j := fun h => hj (F.upgrade h)
  rcases u.row j with ⟨_,_,_,_,_,_,p⟩|hg
  · exact False.elim (free (p.pin F.l))
  obtain ⟨g⟩ := hg
  obtain ⟨G⟩ := u.fan9 hn ht free g
  refine ⟨j,G,fun sub => hj ⟨_, F.homogeneous (F.shape j),?_⟩⟩
  intro k
  rw [F.read]
  constructor
  · exact fun h q => h (congrArg F.shape q.symm)
  intro n eq
  have y := (G.p j).mpr rfl
  rw [F.shaped eq _ (sub (by simp [nodes] : G.x ∈ G.nodes)),
      F.shaped eq _ (sub (by simp [nodes] : G.y ∈ G.nodes))] at y
  exact n ((G.p k).mp y)

private theorem constancy9 (u : Reps T U) (stop : ¬F.NewArm)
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

theorem exposed9 (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t) (many : n < t) :
    F.NewArm := by
  obtain ⟨_,G,fresh⟩ := F.second9 u hn ht many
  apply Classical.byContradiction
  intro stop
  have nd := G.nd
  simp at nd
  have l := F.constancy9 u stop G.hz G.hx G.ha (by grind) (by grind) (by grind) G.l
  have r := F.constancy9 u stop G.hz G.hy G.hb (by grind) (by grind) (by grind) G.r
  by_cases h : G.z ∈ F.nodes
  · exact fresh (by
      intro v hv
      simp only [nodes,List.mem_cons,List.not_mem_nil] at hv
      grind)
  have sub : G.nodes ⊆ without U F.nodes := by
    intro v hv
    refine omitted.mpr ⟨G.sub hv,?_⟩
    simp only [nodes,List.mem_cons,List.not_mem_nil] at hv
    grind
  have len : 5 + (without U F.nodes).length = U.length := omit_len u.nd F.nd F.sub
  have size : 5 ≤ (without U F.nodes).length := size_of_subset G.nd sub
  have small := u.col_bound
  omega


end Twin
namespace Thorn
variable {F : Twin T U i} (R : Thorn F) {s : List (Fin t)}

theorem collision9 (nd : s.Nodup) (len : 9 ≤ s.length) :
    ∃ j ∈ s, ∃ k ∈ s, j ≠ k ∧ ∀ v ∈ R.cols, T.w j v = T.w k v := by
  apply Classical.byContradiction
  intro no
  have sz := disjoint_charge s R.keys (fun j v => R.code j = v) nd
    (fun j _ => ⟨_,R.name j,rfl⟩)
    (fun j hj k hk _ a b => Classical.byContradiction fun ne =>
      no ⟨j,hj,k,hk,ne,R.recover (a.trans b.symm)⟩)
  have bound := R.size
  omega

theorem both_fresh (u : Reps T U) (ht : 10 ≤ t)
    (sub : U ⊆ R.cols ++ [a,b]) :
    ∃ j k, (∀ v ∈ R.cols, T.w j v = T.w k v) ∧ T.w j a ≠ T.w k a := by
  apply Classical.byContradiction
  intro no
  obtain ⟨j,_,k,_,ne,eq⟩ := R.collision9 (P1.Ordered.indices t) (by simpa using (show 9 ≤ t by omega))
  have det : ∀ {j k}, (∀ v ∈ R.cols, T.w j v = T.w k v) → ∀ v ∈ a :: R.cols, T.w j v = T.w k v := by
    intro j k e v hv
    rcases List.mem_cons.mp hv with rfl|p
    · exact Classical.byContradiction fun n => no ⟨j,k,e,n⟩
    exact e _ p
  have cover : U ⊆ (a :: R.cols) ++ [b] := by
    intro v hv
    have p := sub hv
    simp only [List.mem_append,List.mem_cons,List.not_mem_nil] at p ⊢
    grind
  obtain ⟨s,large,c⟩ := Nine.one_trim u (by omega) cover (det eq) (Ne.symm ne)
  obtain ⟨j,hj,k,hk,n,p⟩ := R.collision9 c.nd (by omega)
  exact n (c.inject j hj k hk (det p))

def Extend :=
  ∃ v ∈ R.cols, ∃ f ∈ U, ∃ g ∈ U,
  f ∉ R.cols ∧ g ∉ R.cols ∧ f ≠ g ∧ Triple T v f g ∧ T.w i f = false

private theorem turns (u : Reps T U) (ht : 10 ≤ t)
    (sub : U ⊆ R.cols ++ [a,b]) (ha : a ∉ R.cols) (fresh : a ∈ U)
    (hx : x ∈ U) (hy : y ∈ U) (l : Triple T a x y) :
    R.Extend := by
  have rep {v} (r : Triple T a a v) : False := by
    obtain ⟨j,k,_,ne⟩ := R.both_fresh u ht sub
    have first (q) : T.w q a = false := by
      have p := r q
      cases z : T.w q a <;> simp [z,one] at p ⊢ <;> omega
    exact ne ((first j).trans (first k).symm)
  have dx : x ≠ a := fun e => rep (e ▸ l)
  have dy : y ≠ a := fun e => rep (e ▸ l.flip)
  have hit (v) (hv : v ∈ U) (diff : v ≠ a) : v ∈ R.cols ∨ v = b := by
    have p := sub hv
    simp [diff] at p
    exact p
  have make {v f} (hv : v ∈ R.cols) (hf : f ∈ U) (nf : f ∉ R.cols)
      (ne : f ≠ a) (p : Triple T v a f) : R.Extend := by
    cases h : T.w i a
    · exact ⟨_,hv,_,fresh,_,hf,ha,nf,Ne.symm ne,p,h⟩
    exact ⟨_,hv,_,hf,_,fresh,nf,ha,ne,p.flip,p.rotate.rotate.flip.blocked h⟩
  by_cases xC : x ∈ R.cols
  · by_cases yC : y ∈ R.cols
    · obtain ⟨j,k,eq,d⟩ := R.both_fresh u ht sub
      exact False.elim (d (l.rotate.tail (eq _ xC) (eq _ yC)))
    exact make xC hy yC dy l.rotate.flip
  by_cases yC : y ∈ R.cols
  · exact make yC hx xC dx l.rotate.rotate
  have xb := (hit x hx dx).resolve_left xC
  have yb := (hit y hy dy).resolve_left yC
  subst x y
  obtain ⟨j,k,_,ne⟩ := R.both_fresh u ht sub
  have first (q) : T.w q a = true := by
    have p := l q
    cases z : T.w q a <;> simp [z,one] at p ⊢ <;> omega
  exact False.elim (ne ((first j).trans (first k).symm))

theorem confined (u : Reps T U) (ht : 10 ≤ t)
    (sub : U ⊆ R.cols ++ [a,b]) (stop : ¬R.Extend) :
    ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U, Triple T x y z → x ∈ R.cols ∧ y ∈ R.cols ∧ z ∈ R.cols := by
  have flip : U ⊆ R.cols ++ [b,a] := by
    intro v hv
    have p := sub hv
    simp at p ⊢
    grind
  have first {x y z} (hx : x ∈ U) (hy : y ∈ U) (hz : z ∈ U) (l : Triple T x y z) : x ∈ R.cols := by
    have p := sub hx
    simp at p
    rcases p with f|rfl|rfl
    · exact f
    · exact Classical.byContradiction fun miss => stop (R.turns u ht sub miss hx hy hz l)
    exact Classical.byContradiction fun miss => stop (R.turns u ht flip miss hx hy hz l)
  exact fun _ hx _ hy _ hz l => ⟨first hx hy hz l,first hy hz hx l.rotate,first hz hx hy l.rotate.rotate⟩

end Thorn

namespace Nine

private theorem nonsingular (A B C D x y z w a b : Int)
    (p : A*x+B*y ≠ 0)
    (r : A*z+B*w = 0) (s : C*z+D*w ≠ 0)
    (m : A*a+B*b = 0) (n : C*a+D*b = 0) : a = 0 ∧ b = 0 := by
  have det : A*D-B*C ≠ 0 := by
    have id : (A*x+B*y)*(C*z+D*w) =
        (C*x+D*y)*(A*z+B*w)+(A*D-B*C)*(x*w-y*z) := by grind
    intro f
    rw [f,r,Int.mul_zero,Int.zero_mul,Int.zero_add] at id
    exact (Int.mul_eq_zero.mp id).elim p s
  have u : (A*D-B*C)*a = D*(A*a+B*b)-B*(C*a+D*b) := by grind
  have v : (A*D-B*C)*b = A*(C*a+D*b)-C*(A*a+B*b) := by grind
  simp only [m,n,Int.mul_zero,Int.sub_zero] at u v
  exact ⟨(Int.mul_eq_zero.mp u).resolve_left det,
    (Int.mul_eq_zero.mp v).resolve_left det⟩

private def value (T : Table n t m) (i j h k : Fin t) (v : Fin n) : Int :=
  (T.w i v).toNat + ((T.w j v).toNat : Int) - (T.w h v).toNat - (T.w k v).toNat

private theorem eqzero (v : Fin n) :
    value T i j h k v = 0 ↔ Parallel T i j h k v := by
  unfold value Parallel
  omega

private theorem eqword (v : Fin n) : value T i k j k v = 0 ↔ T.w i v = T.w j v := by
  unfold value
  cases T.w i v <;> cases T.w j v <;> simp <;> omega

private def mult (a x y z : Fin n) : Int :=
   (if x = a then 1 else 0)+(if y = a then 1 else 0)+(if z = a then 1 else 0)

private theorem sum_two (sub : U ⊆ L ++ [a,b]) (ne : a ≠ b)
    (hx : x ∈ U) (hy : y ∈ U) (hz : z ∈ U)
    (f : Fin n → Int) (v : ∀ d ∈ L, f d = 0) :
    mult a x y z * f a + mult b x y z * f b = f x + f y + f z := by
  have atv (c) (hc : c ∈ U) :
      (if c = a then (1 : Int) else 0)*f a + (if c = b then (1 : Int) else 0)*f b = f c := by
    by_cases ca : c = a
    · simp [ca,ne]
    by_cases cb : c = b
    · simp [cb,Ne.symm ne]
    have p := sub hc
    simp [ca,cb] at p
    simp [ca,cb,v c p]
  have ux := atv _ hx
  have uy := atv _ hy
  have uz := atv _ hz
  unfold mult
  grind

private theorem pivot (u : Reps T U)
    (safe : ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U, Triple T x y z → x ∈ L ∧ y ∈ L ∧ z ∈ L)
    (sub : U ⊆ L ++ [a,b]) (ne : a ≠ b) (q : i ≠ j)
    (p : ∀ v ∈ L, T.w i v = T.w j v) :
    ∃ A B : Int,
      A * value T i j j j a + B * value T i j j j b ≠ 0 ∧
      ∀ r s u v, r ≠ i → s ≠ i → u ≠ i → v ≠ i →
        (∀ c ∈ L, value T r s u v c = 0) →
        A * value T r s u v a + B * value T r s u v b = 0 := by
  rcases u.row i with ⟨x,hx,y,hy,z,hz,l⟩|hg
  · refine ⟨mult a x y z,mult b x y z,?_,?_⟩
    · rw [sum_two sub ne hx hy hz _ (fun c hc => (eqword c).mpr (p _ hc))]
      have a := (l j).mpr (Ne.symm q)
      have b := mt (l i).mp (by simp)
      unfold one at a b
      unfold value
      omega
    intro r s d e hr hs hd he h
    rw [sum_two sub ne hx hy hz _ h]
    have p := (l r).mpr hr
    have q := (l s).mpr hs
    have m := (l d).mpr hd
    have n := (l e).mpr he
    unfold one at p q m n
    unfold value
    omega
  obtain ⟨g⟩ := hg
  have lr := (safe _ g.memX _ g.memA _ g.memR g.top).2.2
  have lu := (safe _ g.memB _ g.memY _ g.memU g.bottom).2.2
  have both := (g.spot i).mpr rfl
  rw [p _ lr,p _ lu] at both
  exact False.elim (q ((g.spot j).mp both).symm)

theorem two_trim (u : Reps T U) (ht : 10 ≤ t)
    (safe : ∀ x ∈ U, ∀ y ∈ U, ∀ z ∈ U, Triple T x y z → x ∈ L ∧ y ∈ L ∧ z ∈ L)
    (sub : U ⊆ L ++ [a,b]) (ne : a ≠ b)
    (bound : ∀ s : List (Fin t), s.Nodup → 9 ≤ s.length →
      ∃ i ∈ s, ∃ j ∈ s, i ≠ j ∧ ∀ v ∈ L, T.w i v = T.w j v) :
    ∃ s, t ≤ s.length + 2 ∧ Trimmed T U L s := by
  obtain ⟨i,hi,j,_,d,p⟩ := bound _ (P1.Ordered.indices t) (by simp; omega)
  let S := (List.finRange t).erase i
  have len : S.length = t-1 := by
    unfold S
    rw [List.length_erase_of_mem hi,List.length_finRange]
  have nd := (P1.Ordered.indices t).erase i
  obtain ⟨r,hr,k,hk,e,q⟩ := bound S nd (by omega)
  let s := S.erase r
  have ls : s.length = t-2 := by
    unfold s
    rw [List.length_erase_of_mem hr,len]
    omega
  have avoid {x} (hx : x ∈ S) : x ≠ i := by
    intro f
    exact (P1.Ordered.indices t).not_mem_erase (f ▸ hx)
  have away {x} (hx : x ∈ s) : x ≠ r := by
    intro f
    exact nd.not_mem_erase (f ▸ hx)
  have first {x} (hx : x ∈ s) : x ≠ i := avoid (List.mem_of_mem_erase hx)
  obtain ⟨A,B,ha,hb⟩ := pivot u safe sub ne d p
  obtain ⟨C,D,hc,hd⟩ := pivot u safe sub ne e q
  have off := hb r k k k (avoid hr) (avoid hk) (avoid hk) (avoid hk)
    (fun v hv => (eqword _).mpr (q v hv))
  have extend : ∀ j ∈ s, ∀ h ∈ s, ∀ c ∈ s, ∀ f ∈ s, (∀ v ∈ L, value T j h c f v = 0) →
      ∀ v ∈ U, value T j h c f v = 0 := by
    intro j hj h hh c hk f hf g v hv
    have x := hb j h c f (first hj) (first hh) (first hk) (first hf) g
    have y := hd j h c f (away hj) (away hh) (away hk) (away hf) g
    obtain ⟨fa,fb⟩ := nonsingular _ _ _ _ _ _ _ _ _ _ ha off hc x y
    have mem := sub hv
    simp at mem
    rcases mem with hx|rfl|rfl
    · exact g v hx
    · exact fa
    exact fb
  refine ⟨s,by omega,nd.erase r,by omega,?_,safe,?_⟩
  · intro j hj h hh eq
    exact u.track fun v hv => (eqword _).mp (extend j hj h hh h hh h hh
      (fun x hx => (eqword _).mpr (eq x hx)) v hv)
  intro j hj h hh c hk f hf g v hv
  exact (eqzero v).mp (extend j hj h hh c hk f hf (fun x hx => (eqzero _).mpr (g x hx)) v hv)

end Nine

theorem Thorn.fourth_arm {F : Twin T U i} (R : Thorn F)
    (u : Reps T U) (hn : n ≤ 9) (ht : 10 ≤ t) : R.Extend := by
  have nums : 7 + (without U R.cols).length = U.length := omit_len u.nd R.distinct R.subset
  have cover := omit_cover U R.cols
  have small := u.col_bound
  apply Classical.byContradiction
  intro stop
  obtain ⟨j,_,k,_,ne,p⟩ := R.collision9 (P1.Ordered.indices t) (by simp; omega)
  cases h : without U R.cols with
  | nil =>
    rw [h,List.append_nil] at cover
    exact ne (u.track fun v hv => p _ (cover hv))
  | cons a l =>
    cases l with
    | nil =>
      rw [h] at cover
      obtain ⟨_,_,c⟩ := Nine.one_trim u (by omega) cover p (Ne.symm ne)
      exact R.impossible u c
    | cons b q =>
      rw [h,List.length_cons,List.length_cons] at nums
      have emp : q = [] := List.eq_nil_of_length_eq_zero (by omega)
      rw [h,emp] at cover
      by_cases ab : a = b
      · have w : U ⊆ R.cols ++ [a] := by
          intro v hv
          simpa [ab] using cover hv
        obtain ⟨_,_,c⟩ := Nine.one_trim u (by omega) w p (Ne.symm ne)
        exact R.impossible u c
      obtain ⟨_,_,c⟩ := Nine.two_trim u ht (R.confined u ht cover stop) cover ab
        (fun _ => R.collision9)
      exact R.impossible u c

end Erasure.Star
#print axioms Erasure.Star.Thorn.fourth_arm
#print axioms Erasure.Star.Twin.exposed9
