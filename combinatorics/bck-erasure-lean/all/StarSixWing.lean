import StarSixCode
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

theorem Loose.unary (hs : Loose T G s) (hi : i∈s) (x : Fin n)
    (off : ∀j, j∉[i] → T.w j x=false) : T.w i x=false := by
  apply Bool.eq_false_iff.mpr
  intro h
  apply hs.clear _ hi
  right
  refine ⟨x,fun j => ⟨fun a => ?_,fun e => e ▸ h⟩⟩
  by_cases e : i=j
  · exact e
  rw [off _ (fun z => e (List.mem_singleton.mp z).symm)] at a
  contradiction

theorem Loose.linear (hs : Loose T G s) (hi : i∈s) (x a b : Fin n)
    (off : ∀j, j∉[i] → one (T.w j x) (T.w j a) (T.w j b)) :
    one (T.w i x) (T.w i a) (T.w i b) := by
  apply Classical.byContradiction
  intro fail
  apply hs.clear _ hi
  left
  exact ⟨x,a,b,fun j => ⟨fun h e => fail (e ▸ h),fun h => off j (fun e => h (List.mem_singleton.mp e))⟩⟩

namespace Invoice
def TangentPair (T : Table n t m) (G : List (Fin n)) (z : Fin n)
    (E : List (Edge n)) (i : Fin t) (e : Edge n) :=
  e ∈ without E (arms E z) ∧ ∃ f∈arms E z, ∃ w, Meets T G i e f w

def Across (T : Table n t m) (G : List (Fin n)) (z : Fin n)
    (E : List (Edge n)) (i : Fin t) :=
  ∃ e, TangentPair T G z E i e

private theorem noLone (P : Pool T G E)
    (hs : Loose T G s) (hi : i ∈ s) (M : Meets T G i e f w)
    (ex : e x) (xw : x ≠ w) (fy : f y) (yw : y ≠ w)
    (sp : Spot T i x y)
    (off : ¬ e z) (cen : f z)
    (away : ∀ u, e u → u ≠ x → Adj E z u) : False := by
  obtain ⟨a,A⟩ := M.first.through M.ez ex (Ne.symm xw)
  obtain ⟨b,B⟩ := M.second.through M.fz fy (Ne.symm yw)
  have wz := away w M.ez A.xa
  have az := away a A.rotate.rotate.here (Ne.symm A.ab)
  have lift (j) (h : T.w j z = true) : T.w j x = true :=
    A.line.flip.other (wz.off P h) (az.off P h)
  have on := (sp i).mpr rfl
  rcases (B.mark z).mp cen with zw|zy|zb
  · exact off (zw.symm ▸ M.ez)
  · subst z
    have g := hs.unary hi y (by
      intro j no
      cases jh : T.w j y
      · rfl
      exact False.elim (no (List.mem_singleton.mpr ((sp j).mp ⟨lift _ jh,jh⟩))))
    exact Bool.false_ne_true (g.symm.trans on.2)
  subst z
  have g := hs.linear hi x w y (by
    intro j no
    have eq : T.w j x = T.w j b := by
      cases jx : T.w j x <;> cases jb : T.w j b
      · rfl
      · exact (jx.symm.trans (lift _ jb))
      · have wy := B.line.flip.other (A.line.blocked jx) jb
        exact False.elim (no (List.mem_singleton.mpr ((sp j).mp ⟨jx,wy⟩)))
      rfl
    rw [eq]
    exact B.line.rotate.rotate j)
  simp [one,on.1,on.2] at g



theorem single (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (hi : i∈s) (no : ¬ Through T G z i)
    (a : TangentPair T G z E i e) {j : Fin t} (hj : j∈s) (b : TangentPair T G z E j e) : i=j := by
  obtain ⟨he,f,hf,w,M⟩ := a
  obtain ⟨_,g,hg,v,N⟩ := b
  have off : ¬ e z := fun h => (omitted.mp he).2 (in_arms.mpr ⟨(omitted.mp he).1,h⟩)
  have wz : z ≠ w := fun eq => off (eq.symm ▸ M.ez)
  have vz : z ≠ v := fun eq => off (eq.symm ▸ N.ez)
  by_cases h : w=v
  · subst v
    have same := P.off hf hg M.fz N.fz wz
    subst g
    exact Meets.unique hs hi hj M N
  obtain ⟨x,xe,xw,y,fy,yw,sp⟩ := M.spot
  have adjacent {g : Edge n} {v} (hg : g∈arms E z) (hv : g v) :
      v∈z::I.leaves := by
    by_cases vz : v=z
    · exact List.mem_cons.mpr (.inl vz)
    exact List.mem_cons.mpr (.inr ((I.adj P).mpr ⟨vz,_,(in_arms.mp hg).1,(in_arms.mp hg).2,hv⟩))
  have fresh : x ∉ z::I.leaves := fun a => no (sp.hard_through P I hz a (adjacent hf fy) (hs.clear _ hi))
  have leaf := adjacent hg N.fz
  have xv : x ≠ v := fun eq => fresh (eq.symm ▸ leaf)
  have root := adjacent hf M.fz
  obtain ⟨u,B⟩ := M.first.through M.ez xe xw.symm
  have top : v = u := (((B.mark _).mp N.ez).resolve_left (Ne.symm h)).resolve_left xv.symm
  apply False.elim
  apply noLone P hs hi M xe xw fy yw sp off (in_arms.mp hf).2
  intro w' hw ne
  have seen : w' ∈ z::I.leaves := by
    rcases (B.mark _).mp hw with rfl|rfl|rfl
    · exact root
    · contradiction
    exact top ▸ leaf
  exact (I.adj P).mp ((List.mem_cons.mp seen).resolve_left (fun eq => off (eq ▸ hw)))

def Charge (T : Table n t m) (G : List (Fin n)) (i : Fin t) (e f : Edge n) :=
  ∃ w, Meets T G i e f w

theorem classify (P : Pool T G E)
    (hs : Loose T G s) (hi : i∈s) (no : ¬ Through T G z i)
    (miss : ¬ Across T G z E i) (yes : Wedge T G i) :
    ∃ e ∈ without E (arms E z), ∃ f ∈ without E (arms E z),
      e≠f ∧ Charge T G i e f := by
  obtain ⟨w,_,e,f,M⟩ := yes.raw hs hi
  have eE := (P.mem _).mpr M.first
  have fE := (P.mem _).mpr M.second
  by_cases a : e∈arms E z
  · by_cases b : f∈arms E z
    · have wz : w=z := Classical.byContradiction (fun ne => M.diff (P.sep.unique
        M.first M.second M.ez (in_arms.mp a).2 M.fz (in_arms.mp b).2 ne))
      subst w; exact False.elim (no ⟨_,_,M⟩)
    exact False.elim (miss ⟨_,omitted.mpr ⟨fE,b⟩,_,a,_,M.flip⟩)
  have l := omitted.mpr (show e∈E ∧ e∉arms E z from ⟨eE,a⟩)
  by_cases b : f∈arms E z
  · exact False.elim (miss ⟨_,l,_,b,_,M⟩)
  exact ⟨_,l,_,omitted.mpr ⟨fE,b⟩,M.diff,_,M⟩

theorem mix (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (nd : r.Nodup) (sub : r ⊆ s)
    (no : ∀i∈r, ¬ Through T G z i) (hit : ∀i∈r, Across T G z E i) :
    r.length ≤ (without E (arms E z)).length := by
  apply disjoint_charge _ _ (TangentPair T G z E) nd
  · intro i hi
    obtain ⟨e,b⟩ := hit i hi
    exact ⟨e,b.1,b⟩
  exact fun _ hi _ hj _ a b => single P I hz hs (sub hi) (no _ hi) a (sub hj) b

theorem double (P : Pool T G E) (hs : Loose T G s) (nd : r.Nodup) (sub : r ⊆ s)
    (no : ∀i∈r, ¬ Through T G z i) (miss : ∀i∈r, ¬ Across T G z E i)
    (wed : ∀ i∈r, Wedge T G i) :
    r.length ≤ Anchor.bin (without E (arms E z)).length := by
  apply PairCharge.count r nd (without E (arms E z)) (Charge T G)
  · rintro _ _ _ ⟨_,p⟩
    exact ⟨_,p.flip⟩
  · exact fun _ hi => classify P hs (sub hi) (no _ hi) (miss _ hi) (wed _ hi)
  rintro _ hi _ hj _ _ ⟨x,p⟩ ⟨y,q⟩
  have eq := Meets.axis P.sep p q
  subst y
  exact Meets.unique hs (sub hi) (sub hj) p q

theorem partition (s : List (Fin t)) (nd : s.Nodup) (p : Fin t → Prop) :
    ∃ a b, a.Nodup ∧ b.Nodup ∧ a ⊆ s ∧ b ⊆ s ∧ a.length+b.length=s.length ∧
      (∀i∈a,p i) ∧ (∀i∈b,¬p i) := by
  let a := keep s p
  have na : a.Nodup := List.filter_sublist.nodup nd
  have inc : a ⊆ s := List.filter_sublist.subset
  exact ⟨a,without s a,na,omit_nd a nd,inc,omit_sub _ _,omit_len nd na inc,
    fun _ h => (kept.mp h).2,fun _ h g => (omitted.mp h).2 (kept.mpr ⟨(omitted.mp h).1,g⟩)⟩

theorem plain (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Loose T G s) (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i) :
    r.length ≤ Anchor.bin (deg E z) + (without E (arms E z)).length +
      Anchor.bin (without E (arms E z)).length := by
  obtain ⟨a,b,na,nb,sa,sb,l,i,o⟩ := partition r nd (Through T G z)
  have aa := P.raw_through hs na (sa.trans sub) i
  obtain ⟨c,e,nc,ne,sc,se,h,j,k⟩ := partition b nb (Across T G z E)
  have cc := mix P I hz hs nc (sc.trans (sb.trans sub)) (fun _ t => o _ (sc t)) j
  have ee := double P hs ne (se.trans (sb.trans sub))
    (fun _ t => o _ (se t)) k (fun _ t => wed _ (sb (se t)))
  omega

theorem volume (J : Arena T U G) (P : Pool T G E)
    (hs : Loose T G s) (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i)
    (max : ∀ v∈G, deg E v ≤ d) :
    2*r.length + d*(window T G).length ≤ d*(3*E.length) := by
  have tot := P.raw_total hs nd sub wed
  have pay : 2*tally G (fun v => Anchor.bin (deg E v)) + d*(window T G).length ≤ d*tally G (deg E) := by
    have pay (V : List (Fin n)) (inc : V ⊆ G) :
        2*tally V (fun v => Anchor.bin (deg E v)) + d*(window T V).length ≤ d*tally V (deg E) := by
      classical
      induction V with
      | nil => simp [window,keep]
      | cons x V ih =>
        specialize ih (fun _ h => inc (List.mem_cons_of_mem _ h))
        have hx := inc List.mem_cons_self
        have mx := max _ hx
        have eq := bin_eq (deg E x)
        have small := Nat.mul_le_mul_right (deg E x - 1) mx
        rw [Nat.mul_sub,Nat.mul_sub] at small
        rw [tally_cons,tally_cons,Nat.mul_add d]
        by_cases h : Mutable T x
        · have pos : deg E x > 0 := by
            obtain ⟨i,off⟩ := h
            exact Nat.pos_of_ne_zero fun e => Bool.false_ne_true (off.symm.trans (raw_true J P hx e i))
          have q := Nat.mul_le_mul_left d pos
          have u : (window T (x::V)).length = (window T V).length+1 := by simp [window,keep,h]
          rw [u,Nat.mul_add d]
          omega
        have e : deg E x = 0 := by
          apply Nat.eq_zero_of_not_pos
          intro pos
          obtain ⟨e,he⟩ := List.exists_mem_of_length_pos (show 0<(arms E x).length from pos)
          obtain ⟨_,_,b⟩ := P.arm he
          exact h (b.mutable_col P)
        have u : (window T (x::V)).length = (window T V).length := by simp [window,keep,h]
        rw [u,e,show Anchor.bin 0=0 by decide,Nat.mul_zero];omega
    exact pay G (List.Subset.refl _)
  have cost := Nat.mul_le_mul_left d (sum_incidence P (List.Subset.refl E) J.conn.nd)
  omega

theorem sparse_bounds (J : Arena T U G) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (hs : Loose T G s) (nd : s.Nodup)
    (max : ∀ v∈G, deg E v ≤ deg E z) :
    ∃ b c, b+deg E z=E.length ∧ s.length+1 ≤ c+2^(2*E.length+1-(window T G).length) ∧
      c ≤ Anchor.bin (deg E z)+b+Anchor.bin b ∧
      2*c+deg E z*(window T G).length ≤ deg E z*(3*E.length) := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨a,b,na,nb,sa,sb,l,i,o⟩ := partition s nd (Wedge T G)
  have aa := plain P I hz hs na sa i
  have bb := count J P hz mz hs nb sb o
  have size : deg E z+(without E (arms E z)).length=E.length :=
    omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
  exact ⟨_,_,(Nat.add_comm _ _).trans size,by show s.length+1 ≤ a.length+_;omega,
    aa,volume J P hs na sa i max⟩

end Invoice
end Erasure.Star
