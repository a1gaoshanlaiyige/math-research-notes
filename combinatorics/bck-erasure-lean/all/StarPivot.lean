import StarGram

/-!
# Saving a pivot in each burst

If the fork coordinates stay minimal, the last free increment gives
a nonzero tangent off the closed prefix. Charge each new line
   to opposite signs or to two zero positions. If the coordinates
are not minimal, tightness already limits the total number of singles.
-/

namespace Erasure.Star
open P1.Spread Latin Forest

variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s : List (Fin t)} {U G V D : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}

variable {X F W B : List (Fin n)} {i : Fin t} {q : Nat}

variable {r : List (Fin t)}


open P1.Trace



private def Minimal (T : Table n t m) (V D : List (Fin n)) :=
  ∀ W, ChartOn T (List.finRange t) V W → D.length ≤ W.length

private theorem min_single (hx : x ∈ V) (hb : b ∈ a::V)
    (l : Triple T x a b) (p : Minimal T (a::V) D) : Minimal T V D := by
  intro W chart
  apply p W
  intro f hf hz y hy
  have vz := chart f hf hz
  rcases List.mem_cons.mp hy with rfl | h
  · have q := hf.sum l
    have fx := vz _ hx
    rcases List.mem_cons.mp hb with eq|g
    · rw [eq] at q; grind
    have := vz _ g
    grind
  exact vz _ h

private theorem min_fork (hx : x ∈ V) (l : Triple T x a b)
    (p : Minimal T (b::a::V) (a::D)) : Minimal T V D := by
  intro W chart
  have q : ChartOn T (List.finRange t) (b::a::V) (a::W) := by
    intro f hf hz y hy
    have vz := chart f hf (fun _ h => hz _ (List.mem_cons_of_mem _ h))
    have pa := hz a List.mem_cons_self
    rcases List.mem_cons.mp hy with rfl | h
    · have q := hf.sum l
      have fx := vz _ hx
      grind
    exact (List.mem_cons.mp h).elim (fun e => e.symm ▸ pa) (vz y)
  have := p (a::W) q
  simp at this
  exact this

private def Swing (T : Table n t m) (V X : List (Fin n)) :=
  ∃ f, Space T (List.finRange t) f ∧ Zero X f ∧ ∃ x ∈ V, f x ≠ 0

private theorem swing_fork (a b : Fin n)
    (h : ChartOn T (List.finRange t) V D)
    (p : Minimal T (b::a::V) (a::D)) : Swing T (b::a::V) V := by
  apply Classical.byContradiction
  intro no
  have q : ChartOn T (List.finRange t) (b::a::V) D := by
    intro f hf hz y hy
    exact Classical.byContradiction fun ne => no ⟨f,hf,h _ hf hz,y,hy,ne⟩
  have := p D q
  rw [List.length_cons] at this
  omega

private theorem opposite (x y z : Rat) (sum : x + y + z = 0) :
    (0 < x ∧ y < 0) ∨ (0 < x ∧ z < 0) ∨ (0 < y ∧ x < 0) ∨
    (0 < y ∧ z < 0) ∨ (0 < z ∧ x < 0) ∨ (0 < z ∧ y < 0) ∨
    x = 0 ∧ y = 0 ∧ z = 0 := by grind

private def floor4 (n : Nat) := n*n/4

private theorem tiny :
    ∀ a b c : Fin 6, a.val+b.val+c.val ≤ 5 → 0 < a.val+b.val →
      a.val*b.val+Anchor.bin c.val ≤ floor4 (a.val+b.val+c.val) := by decide

private theorem burst (P : Pool T G E) (beginning : ¬ Saving T G X)
    (nx : X.Nodup) (nd : V.Nodup) (sub : X ⊆ V)
    (sw : Swing T V X) (tinySize : V.length ≤ X.length+5) :
    (within E V).length ≤ (within E X).length + floor4 (V.length-X.length) := by
  obtain ⟨f,hf,hz,x,hx,ne⟩ := sw
  let Y := without V X
  let A := keep Y (fun x => 0 < f x)
  let R := without Y A
  let B := keep R (fun x => f x < 0)
  let C := without R B
  have pos (a) (ha : a ∈ V) (p : 0 < f a) : a ∈ A := by
    exact kept.mpr ⟨omitted.mpr ⟨ha,fun h => by have := hz _ h;grind⟩,p⟩
  have neg (a) (ha : a ∈ V) (p : f a < 0) : a ∈ B := by
    exact kept.mpr ⟨omitted.mpr ⟨omitted.mpr ⟨ha,fun h => by have := hz _ h;grind⟩,
      fun h => by have q : 0 < f a := (kept.mp h).2; grind⟩,p⟩
  have nul (a) (ha : a ∈ V) (u : a ∉ X) (e : f a = 0) : a ∈ C := by
    exact omitted.mpr ⟨omitted.mpr ⟨omitted.mpr ⟨ha,u⟩,
      fun h => by have q : 0 < f a := (kept.mp h).2; grind⟩,
      fun h => by have q : f a < 0 := (kept.mp h).2; grind⟩
  have size : A.length+B.length+C.length = V.length-X.length := by
    have ny : Y.Nodup := omit_nd _ nd
    have nr : R.Nodup := omit_nd _ ny
    have a : X.length + Y.length = V.length := omit_len nd nx sub
    have b : A.length + R.length = Y.length :=
      omit_len ny (List.filter_sublist.nodup ny) List.filter_sublist.subset
    have c : B.length + C.length = R.length :=
      omit_len nr (List.filter_sublist.nodup nr) List.filter_sublist.subset
    omega
  have non : 0 < A.length+B.length := by
    rcases (show 0 < f x ∨ f x < 0 by grind) with g|g
    · have := List.length_pos_of_mem (pos x hx g); omega
    have := List.length_pos_of_mem (neg x hx g); omega
  have bound := tiny ⟨A.length,by omega⟩ ⟨B.length,by omega⟩ ⟨C.length,by omega⟩ (by simp;omega) non
  simp only at bound
  rw [size] at bound
  let M := without (within E V) (within E X)
  let slots : List (Form.Slot n) := (Anchor.box A B).map some ++ Form.corners C
  have charge : M.length ≤ slots.length := by
    apply disjoint_charge _ _ (fun e p => ∃ x y, p = some (x,y) ∧ e x ∧ e y ∧ x ≠ y)
      (omit_nd _ (within_nd P _))
    · intro e he
      obtain ⟨h,off⟩ := omitted.mp he
      obtain ⟨u,inc⟩ := within_mem.mp h
      obtain ⟨a,ea,na⟩ : ∃ a, e a ∧ a ∉ X := by
        apply Classical.byContradiction
        exact fun bad => off (within_mem.mpr ⟨u,fun a h => Classical.byContradiction
          fun g => bad ⟨a,h,g⟩⟩)
      obtain ⟨b,c,l⟩ := ((P.mem _).mp u).at_vertex ea
      have eb := l.rotate.here
      have ec := l.rotate.rotate.here
      have pn (x y) (ex : e x) (ey : e y) (p : 0 < f x ∧ f y < 0) :
          ∃ s ∈ slots, ∃ a b, s = some (a,b) ∧ e a ∧ e b ∧ a ≠ b := by
        have pair : (x,y) ∈ Anchor.box A B :=
          List.mem_flatMap.mpr ⟨x,pos _ (inc _ ex) p.1,
            List.mem_map.mpr ⟨y,neg _ (inc _ ey) p.2,rfl⟩⟩
        exact ⟨_,List.mem_append.mpr (.inl (List.mem_map.mpr ⟨_,pair,rfl⟩)),x,y,rfl,ex,ey,by grind⟩
      rcases opposite _ _ _ (hf.sum l.line) with g|g|g|g|g|g|⟨za,zb,zc⟩
      · exact pn _ _ ea eb g
      · exact pn _ _ ea ec g
      · exact pn _ _ eb ea g
      · exact pn _ _ eb ec g
      · exact pn _ _ ec ea g
      · exact pn _ _ ec eb g
      have ac := nul a (inc _ ea) na za
      have partner : ∃ x ∈ C, e x ∧ a ≠ x := by
        by_cases old : b ∈ X
        · have fresh : c ∉ X := fun g => beginning ⟨b,old,a,l.hx,na,c,
            List.mem_cons_of_mem _ g,l.line.rotate.flip⟩
          exact ⟨c,nul _ (inc _ ec) fresh zc,ec,l.xb⟩
        exact ⟨b,nul _ (inc _ eb) old zb,eb,l.xa⟩
      obtain ⟨x,hx,ex,nx⟩ := partner
      rcases Form.corners_mem C ac hx nx with h | h
      · exact ⟨_,List.mem_append.mpr (.inr h),a,x,rfl,ea,ex,nx⟩
      exact ⟨_,List.mem_append.mpr (.inr h),x,a,rfl,ex,ea,Ne.symm nx⟩
    rintro e he g hg _ ⟨u,v,rfl,eu,ev,n⟩ ⟨y,z,h,gy,gz,_⟩
    obtain ⟨rfl,rfl⟩ := Prod.mk.inj (Option.some.inj h)
    exact P.sep.unique ((P.mem _).mp (within_mem.mp (omitted.mp he).1).1)
      ((P.mem _).mp (within_mem.mp (omitted.mp hg).1).1) eu ev gy gz n
  have len : slots.length = A.length*B.length+Anchor.bin C.length := by
    unfold slots
    rw [List.length_append,List.length_map,Anchor.box_size,Form.corners_length]
  have pay : (within E V).length ≤ (within E X ++ M).length :=
    size_of_subset (within_nd P _) (omit_cover _ _)
  rw [List.length_append] at pay
  omega

private def fee (b : Nat) := floor4 (b+2)-1

private theorem prices : ∀ b : Fin 4, ∀ p : Fin 4, ∀ u : Fin 3,
    p.val ≤ b.val → 1 ≤ u.val →
    fee p.val + floor4 (b.val+u.val-p.val) ≤ fee b.val + (u.val-1) := by decide

private def Invoice (T : Table n t m) (E : List (Edge n)) (V X : List (Fin n)) (l b : Nat) :=
  Swing T V X ∧ ∃ p u : Nat, p ≤ b ∧ 1 ≤ u ∧ u ≤ 2 ∧ V.length+p = X.length+b+u ∧
    (within E X).length + (u-1) ≤ l + fee p

private theorem Invoice.single {l b : Nat} (bill : Invoice T E V X l b) (a : Fin n) :
    Invoice T E (a::V) X l (b+1) := by
  obtain ⟨⟨f,hf,zero,x,hx,d⟩,p,u,le,h₁,h₂,len,prior⟩ := bill
  exact ⟨⟨f,hf,zero,x,List.mem_cons_of_mem _ hx,d⟩,p,u,by omega,h₁,h₂,by simp;omega,prior⟩

private theorem Invoice.due {l b : Nat} (bill : Invoice T E V X l b)
    (P : Pool T G E) (beginning : ¬ Saving T G X) (nx : X.Nodup)
    (nd : V.Nodup) (sub : X ⊆ V) (ub : b ≤ 3) :
    (within E V).length ≤ l + fee b := by
  obtain ⟨sw,p,u,le,h₁,h₂,len,prior⟩ := bill
  have cost := burst P beginning nx nd sub sw (by omega)
  rw [show V.length-X.length=b+u-p by omega] at cost
  have table := prices ⟨b,by omega⟩ ⟨p,by omega⟩ ⟨u,by omega⟩ le h₁
  simp only at table
  omega
private theorem Tight.small_burst (Z : Tight T G k) (J : Connected T G) (sz : G.length ≤ 2*k+2) (P : Pool T G E)
    {V D B H X : List (Fin n)} {L : List (Edge n)}
    (R : Forks T G z V D B H L) (nx : X.Nodup) (part : X ⊆ V)
    (first : ¬Saving T G X) (age : V.length ≤ X.length+B.length+2)
    (size : 2*L.length+1+B.length = V.length)
    (cost : (within E V).length ≤ L.length+2*B.length+Anchor.bin B.length)
    (extra : Minimal T V D → Invoice T E V X L.length B.length) :
    3*E.length+3 ≤ G.length+k+13 ∧
      (G.length ≤ 2*k+1 → 3*E.length+3 ≤ G.length+k+8) ∧
      (G.length ≤ 2*k → 3*E.length+3 ≤ G.length+k+3) := by
  have cap : V.length ≤ 2*D.length+2 := by
    obtain ⟨L,_,chart,cost⟩ := J.extend R.ex.nd R.ex.sub R.ex.pos R.ex.inside R.ex.chart
    have := Z L chart
    omega
  have bal := R.balance
  have ub : B.length ≤ 3 := by omega
  by_cases done : G ⊆ V
  · have short := size_of_subset R.ex.nd R.ex.sub
    have paid : E ⊆ within E V :=
      fun _ h => within_mem.mpr ⟨h,fun _ g => done (((P.mem _).mp h).in_G g)⟩
    have bill := size_of_subset P.nd paid
    have reverse := size_of_subset J.nd done
    have good : ChartOn T (List.finRange t) G D :=
      fun f hf z x hx => R.ex.chart _ hf z x (done hx)
    have lo := Z D good
    have better (m : k = D.length) : Minimal T V D := by
      intro W h
      rw [← m]
      exact Z W fun f hf z x hx => h _ hf z x (done hx)
    by_cases h : k = D.length
    · have saved := (extra (better h)).due P first nx R.ex.nd part ub
      have small : (B.length ≤ 1 ∧ fee B.length ≤ 1) ∨ (B.length = 2 ∧ fee B.length = 3) ∨
          (B.length = 3 ∧ fee B.length = 5) := by
        rcases (show B.length = 0 ∨ B.length = 1 ∨ B.length = 2 ∨ B.length = 3 by omega) with e|e|e|e <;>
          rw [e] <;> decide
      have low : B.length = 0 → fee B.length = 0 := by intro h;rw [h];rfl
      omega
    have b := Anchor.bin_mono (show B.length ≤ 1 by omega)
    rw [show Anchor.bin 1=0 by decide] at b
    omega
  have short := strict_sub R.ex.nd R.ex.sub done
  by_cases save : Saving T G V
  · obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := save
    have price := charge_single P first nx R.ex.nd part fa
    have fee := Anchor.bin_add B.length 1
    rw [show Anchor.bin 1=0 by decide,Nat.mul_one] at fee
    exact Z.small_burst J sz P (R.single hx ha fa hb l) nx (List.subset_cons_of_subset _ part) first
      (by simp only [List.length_cons];omega)
      (by simp only [List.length_cons];omega)
      (by simp only [List.length_cons];omega)
      (fun con => (extra (min_single hx hb l con)).single a)
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := J.cross _ R.ex.nd R.ex.sub R.ex.pos done
  have fresh : b ∉ a::V := fun g => save ⟨x,hx,a,ha,fa,b,g,l⟩
  have fb : b ∉ V := fun g => fresh (List.mem_cons_of_mem _ g)
  have A : ArmAt T G (tri x a b) x a b := ⟨R.ex.sub hx,ha,hb,
    fun h => fa (h ▸ hx),fun h => fb (h ▸ hx),
    fun h => fresh (List.mem_cons.mpr (.inl h.symm)),l,fun _ => Iff.rfl⟩
  have price := charge_fork P save A fa fb
  have old : V ⊆ b::a::V :=
    List.subset_cons_of_subset _ (List.subset_cons_of_subset _ (List.Subset.refl V))
  exact Z.small_burst J sz P (R.fork save P.sep hx ha fa hb l) R.ex.nd old save
    (by simp only [List.length_cons];omega)
    (by simp only [List.length_cons];omega)
    (by simp only [List.length_cons];omega)
    (by
      intro con
      have prior := (extra (min_fork hx l con)).due P first nx R.ex.nd part ub
      exact ⟨swing_fork a b R.ex.chart con,B.length,2,by omega,by decide,by decide,
        by simp only [List.length_cons];omega,by simp only [List.length_cons];omega⟩)
termination_by G.length - V.length
decreasing_by all_goals simp only [List.length_cons] <;> omega

theorem Tight.connected_surplus (Z : Tight T G k) (J : Connected T G) (sz : G.length ≤ 2*k+2) (P : Pool T G E) :
    3*E.length+3 ≤ G.length+k+13 ∧
      (G.length ≤ 2*k+1 → 3*E.length+3 ≤ G.length+k+8) ∧
      (G.length ≤ 2*k → 3*E.length+3 ≤ G.length+k+3) := by
  obtain ⟨z,hz⟩ := List.exists_mem_of_length_pos J.pos
  have empty : within E [z] = [] := by
    apply List.eq_nil_iff_forall_not_mem.mpr
    intro e he
    obtain ⟨h,seen⟩ := within_mem.mp he
    obtain ⟨x,a,b,l⟩ := (P.mem _).mp h
    exact l.xa ((List.mem_singleton.mp (seen _ l.here)).trans
      (List.mem_singleton.mp (seen _ l.rotate.here)).symm)
  exact Z.small_burst J sz P (Forks.start T hz) (X:=[]) (by simp) (by simp)
    (by simp [Saving]) (by simp) rfl (by rw [empty];simp)
    (by
      intro con
      have sw : Swing T [z] [] := by
        apply Classical.byContradiction
        intro none
        have d : ChartOn T (List.finRange t) [z] [] := by
          intro f hf zero x hx
          exact Classical.byContradiction fun ne => none ⟨f,hf,zero,x,hx,ne⟩
        have := con [] d
        simp at this
      have none : within E [] = [] := by
        apply List.eq_nil_iff_forall_not_mem.mpr
        intro e he
        obtain ⟨h,seen⟩ := within_mem.mp he
        obtain ⟨x,a,b,l⟩ := (P.mem _).mp h
        exact List.not_mem_nil (seen _ l.here)
      exact ⟨sw,0,1,by simp,by decide,by decide,rfl,by rw [none];simp⟩)

theorem Tight.surplus (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E) :
    3*E.length+3 ≤ G.length+k+13 ∧
      (G.length ≤ 2*k+1 → 3*E.length+3 ≤ G.length+k+8) ∧
      (G.length ≤ 2*k → 3*E.length+3 ≤ G.length+k+3) := by
  exact Z.connected_surplus J.conn J.size P

end Erasure.Star
#print axioms Erasure.Star.Tight.surplus
