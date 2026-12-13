import StarMixedFee
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}


namespace Circuit

theorem double (P : Pool T G E) (hs : Sparse T s) (nd : r.Nodup) (sub : r ⊆ s)
    (no : ∀i∈r, ¬ Through T G z i) (miss : ∀i∈r, ¬ Across T G z E i)
    (wed : ∀ i∈r, Wedge T G i) :
    r.length ≤ Anchor.bin (without E (arms E z)).length := by
  apply PairCharge.count r nd (without E (arms E z)) (Charge T G)
  · rintro _ _ _ ⟨_,p⟩
    exact ⟨_,p.flip⟩
  · exact fun _ hi => classify P hs (sub hi) (no _ hi) (miss _ hi) (wed _ hi)
  rintro _ hi _ _ _ _ ⟨x,p⟩ ⟨y,q⟩
  have eq := Meets.axis P.sep p q
  subst y
  exact Meets.only hs (sub hi) p q

theorem partition (s : List (Fin t)) (nd : s.Nodup) (p : Fin t → Prop) :
    ∃ a b, a.Nodup ∧ b.Nodup ∧ a ⊆ s ∧ b ⊆ s ∧ a.length+b.length=s.length ∧
      (∀i∈a,p i) ∧ (∀i∈b,¬p i) := by
  let a := keep s p
  have na : a.Nodup := List.filter_sublist.nodup nd
  have inc : a ⊆ s := List.filter_sublist.subset
  exact ⟨a,without s a,na,omit_nd a nd,inc,omit_sub _ _,omit_len nd na inc,
    fun _ h => (kept.mp h).2,fun _ h g => (omitted.mp h).2 (kept.mpr ⟨(omitted.mp h).1,g⟩)⟩

theorem plain (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (hs : Sparse T s) (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i) :
    r.length ≤ Anchor.bin (deg E z) + (without E (arms E z)).length +
      Anchor.bin (without E (arms E z)).length := by
  obtain ⟨a,b,na,nb,sa,sb,l,i,o⟩ := partition r nd (Through T G z)
  have aa := P.through hs na (sa.trans sub) i
  obtain ⟨c,e,nc,ne,sc,se,h,j,k⟩ := partition b nb (Across T G z E)
  have cc := mix P I hz hs nc (sc.trans (sb.trans sub)) (fun _ t => o _ (sc t)) j
  have ee := double P hs ne (se.trans (sb.trans sub))
    (fun _ t => o _ (se t)) k (fun _ t => wed _ (sb (se t)))
  omega

theorem volume (J : Giant T U G k) (P : Pool T G E)
    (hs : Sparse T s) (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i)
    (max : ∀ v∈G, deg E v ≤ d) :
    2*r.length + d*(window T G).length ≤ d*(3*E.length) := by
  have tot := P.total hs nd sub wed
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
            exact Nat.pos_of_ne_zero fun e => Bool.false_ne_true (off.symm.trans (isolated_true J P hx e i))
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

theorem sparse_bounds (J : Giant T U G k) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (nd : s.Nodup)
    (max : ∀ v∈G, deg E v ≤ deg E z) :
    ∃ b c, b+deg E z=E.length ∧ s.length+1 ≤ c+2^(2*E.length+1-(window T G).length) ∧
      c ≤ Anchor.bin (deg E z)+b+Anchor.bin b ∧
      2*c+deg E z*(window T G).length ≤ deg E z*(3*E.length) := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨a,b,na,nb,sa,sb,l,i,o⟩ := partition s nd (Wedge T G)
  have aa := plain P I hz hs na sa i
  have bb := count J P hz mz small hs nb sb o
  have size : deg E z+(without E (arms E z)).length=E.length :=
    omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
  exact ⟨_,_,(Nat.add_comm _ _).trans size,by show s.length+1 ≤ a.length+_;omega,
    aa,volume J P hs na sa i max⟩

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.sparse_bounds
