import StarFar

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

structure Trail (T : Table n t m) (G H : List (Fin n)) (k : Nat) : Prop where
  nd : H.Nodup
  sub : H ⊆ G
  pos : 0 < H.length
  pad : ∃ F, ChartOn T (List.finRange t) G (H ++ F) ∧ H.length + F.length ≤ k
  paid : Form.Block T (List.finRange t) H (Anchor.bin H.length + 1)

structure Costly (T : Table n t m) (G : List (Fin n)) (k : Nat) : Prop where
  live : ∀ x ∈ G, ¬Silent T x
  sep : Separated T G
  conn : Connected T G
  supplies : ∃ D, ChartOn T (List.finRange t) G D ∧ D.length ≤ k
  no : ¬ Form.Block T (List.finRange t) G (Anchor.bin k)

theorem Costly.start (u : Costly T G k) (hx : x ∈ G) (ha : a ∈ G) (hb : b ∈ G)
    (l : Triple T x a b) : Trail T G [x] k := by
  obtain ⟨D,chart,cap⟩ := u.supplies
  have p : OpenAt T (List.finRange t) [] x := Classical.byContradiction fun w =>
    u.live _ hx (open_silent l w (l.widen (u.live _ ha) (u.live _ hb)))
  obtain ⟨j,hj,drop⟩ := rotate_chart (D:=D) T _ p (fun _ f _ z => chart _ f z x hx)
  refine ⟨by simp,by simp [hx],by simp,⟨D.erase j,?_,?_⟩,(Form.Block.one T _ x).relax (by simp [Anchor.bin])⟩
  · intro f hf hz
    exact chart _ hf (drop _ hf (by simp [Forest.Zero]) (hz _ (by simp))
      (fun w hw => hz _ (by simp; grind)))
  rw [List.length_erase_of_mem hj]
  have := List.length_pos_of_mem hj
  simp only [List.length_singleton]
  omega

theorem Trail.more (r : Trail T G H k) (u : Costly T G k) (hx : x ∈ H)
    (ha : a ∈ G) (l : Triple T x a b) (p : OpenAt T (List.finRange t) H a) :
    Trail T G (a::H) k := by
  have fresh : a ∉ H := fun e => by
    obtain ⟨f,_,zero,ne⟩ := p
    exact ne (zero _ e)
  obtain ⟨F,rem,bound⟩ := r.pad
  obtain ⟨j,hj,drop⟩ := rotate_chart (D:=F) T _ p
    (fun f hf hz zero => rem _ hf (fun v hv => (List.mem_append.mp hv).elim
        (hz v) (zero v)) a ha)
  have wide : OpenAt T (List.finRange t) [] x := Classical.byContradiction fun g =>
      u.live _ (r.sub hx) (open_silent l g p)
  refine ⟨List.nodup_cons.mpr ⟨fresh,r.nd⟩,by simp [ha,r.sub],by simp,⟨F.erase j,?_,?_⟩,?_⟩
  · intro f hf z
    have v : Zero H f := fun y hy => z _ (by simp; grind)
    have g := drop _ hf v (z a (by simp)) (fun y hy => z _ (by simp; grind))
    exact rem _ hf (fun y hy => (List.mem_append.mp hy).elim (v y) (g y))
  · rw [List.length_cons,List.length_erase_of_mem hj]
    have := List.length_pos_of_mem hj
    omega
  apply (r.paid.save (D:=H) (fun _ _ z => z) hx wide l).relax
  simp only [List.length_cons,Anchor.bin_add,show Anchor.bin 1=0 by decide,Nat.mul_one,Nat.add_zero]
  omega

theorem Trail.forced (r : Trail T G H k) (u : Costly T G k) (hx : x ∈ H)
    (ha : a ∈ G) (hb : b ∈ G) (l : Triple T x a b) (p : OpenAt T (List.finRange t) H a)
    (hw : w ∈ G) (hc : c ∈ G) (r' : Triple T a w c) (nw : w ≠ x) (nb : w ≠ b) :
    OpenAt T (List.finRange t) (a::H) w := by
  apply Classical.byContradiction
  intro closed
  have why := l.far r' u.sep (r.sub hx) hw hb nw nb (u.live _ hw) (u.live _ hc)
  have wide : OpenAt T (List.finRange t) [] x := Classical.byContradiction fun g =>
      u.live _ (r.sub hx) (open_silent l g p)
  have bill := r.paid.save_two (D:=H) (fun _ _ z => z) hx wide l r' why closed
  have r2 := r.more u hx ha l p
  obtain ⟨F,cf,cap⟩ := r2.pad
  apply u.no
  apply account_live u.live u.conn r2.nd r2.sub r2.pos (D:=a::H)
    (fun _ _ z => z) cf bill _ cap
  simp only [List.length_cons,Anchor.bin_add,show Anchor.bin 1=0 by decide,Nat.mul_one,Nat.add_zero]
  omega

end Erasure.Star
