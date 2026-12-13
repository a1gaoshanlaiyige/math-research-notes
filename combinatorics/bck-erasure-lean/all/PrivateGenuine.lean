import PrivateSpread

/-!
# Ten variables force genuine fans

If a private nonlinear row has eight distinct labels then the
forced last pair gives a forbidden full-square extension.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board
namespace Ten

theorem location (T : Table n t m) (hx : x ∈ L) :
    ∃ p, p < L.length ∧ ∀ i, (L.map (T.w i)).getD p false = T.w i x := by
  induction L with
  | nil => simp at hx
  | cons a l ih =>
    rcases List.mem_cons.mp hx with rfl|h
    · exact ⟨0,Nat.zero_lt_succ _,fun _ => rfl⟩
    obtain ⟨p,hp,eq⟩ := ih h
    exact ⟨p+1,Nat.succ_lt_succ hp,eq⟩

theorem closed (u : Reps T U) (hn : n ≤ 10)
    (len : L.length = 8) (nd : L.Nodup) (sub : L ⊆ U)
    (ha : a ∈ U) (hb : b ∈ U) (a0 : a ∉ L) (b0 : b ∉ L) (ab : a ≠ b) :
    U ⊆ a :: b :: L := by
  let V := a :: b :: L
  have ndv : V.Nodup :=
    List.nodup_cons.mpr ⟨by simp [a0,ab],List.nodup_cons.mpr ⟨b0,nd⟩⟩
  have keep : V ⊆ U := by
    intro v hv
    rcases List.mem_cons.mp hv with rfl|hv
    · exact ha
    rcases List.mem_cons.mp hv with rfl|hv
    · exact hb
    exact sub hv
  apply Classical.byContradiction
  intro miss
  have large := strict_sub ndv keep miss
  simp [V,len] at large
  have bound := u.col_bound
  omega

end Ten

theorem Grid.notFull (g : Grid T U i) (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) :
    ¬ g.labels.Nodup := by
  intro nd
  obtain ⟨v,hv,f,hf,h,hh,af,ah,fh,l,off⟩ :=
    Ten.force (i := i) u hn ht g.sub_labels nd rfl (Ten.collide g)
  have all := Ten.closed u hn rfl nd g.sub_labels hf hh af ah fh
  obtain ⟨w,hw,q⟩ := Ten.location T hv
  obtain ⟨C,ok,table⟩ := Ten.wide w hw
  have decoded (j : Fin t) := table
    (T.w j g.x) (T.w j g.a) (T.w j g.b) (T.w j g.y)
    (T.w j g.r) (T.w j g.u) (T.w j g.w) (T.w j g.v) (T.w j f) (T.w j h)
    (g.top j) (g.bottom j) (g.left j) (g.right j)
    (by change one ((g.labels.map (T.w j)).getD w false) _ _; rw [q j]; exact l j)
    (fun e => (g.spot j).mp e ▸ off)
  let code (j : Fin t) := (Classical.choose (decoded j)).val
  let W := [g.x,g.a,g.b,g.y,g.r,g.u,g.w,g.v,f,h]
  have read : ∀ j, C.map (fun X => X.testBit (code j)) = W.map (T.w j) :=
    fun j => Classical.choose_spec (decoded j)
  have sub : U ⊆ W := by
    intro x hx
    have p := all hx
    simp [W,labels] at p ⊢
    grind
  exact ok.stop u ht code (fun j => (Classical.choose (decoded j)).isLt)
    (fun x hx => Ten.read_masks i C code W read _ (sub hx))

theorem Reps.all_tickets10 (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) :
    ∀ i, Ticket T (used T U) i := by
  intro i
  rcases Ten.row_case u i with p|⟨g,nd⟩
  · exact p
  exact False.elim (g.notFull u hn ht nd)

theorem Reps.fan10 (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t)
    (free : ¬Pin (Star.row T) i) (g : Grid T U i) : Nonempty (Twin T U i) := by
  obtain ⟨z,hz,a,ha,b,hb,l,r⟩ := (g.either u (g.spot.unpinned free).1
    (g.otherSpot.unpinned free).1 (g.spot.apart free g.top.flip).1
    (g.spot.flip.apart free g.bottom.flip).1).resolve_right (g.notFull u hn ht)
  exact ⟨⟨z,g.r,a,g.u,b,hz,g.memR,ha,g.memU,hb,joint_nd u g.memR g.memU g.spot free l r,
    l,r,g.spot,free⟩⟩

end Erasure.Star
#print axioms Erasure.Star.Reps.fan10
#print axioms Erasure.Star.Reps.all_tickets10
