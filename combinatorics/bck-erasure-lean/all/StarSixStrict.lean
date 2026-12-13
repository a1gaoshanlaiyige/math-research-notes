import StarSixSpare
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Invoice

theorem strict_tax (J : Arena T U G) (P : Pool T G E)
    (hs : Loose T G s) (hi : i∈s) (miss : ¬Wedge T G i)
    (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i) :
    r.length+1 ≤ tally G (fun v => Anchor.bin (deg E v)) := by
  classical
  obtain ⟨x,hx,y,hy,xy,e,he,f,hf,ne,redirect⟩ := corner J P hs hi miss
  let R := fun j z => Through T G z j ∧ (z=x → ¬Meets T G j e f x)
  have reach : ∀j∈r, ∃ z∈G, R j z := by
    intro j hj
    by_cases occ : Meets T G j e f x
    · exact ⟨_,hy,redirect _ (sub hj) occ,fun eq => False.elim (xy eq.symm)⟩
    obtain ⟨z,hz,g⟩ := (wed j hj).raw hs (sub hj)
    exact ⟨_,hz,g,fun _ => occ⟩
  let fee := fun z => (keep r fun j => R j z).length
  let flag := fun z => if z=x then 1 else 0
  have count := tally_cover nd reach fee (fun _ _ => Nat.le_refl _)
  have pos : 1≤tally G flag := by
    have := tally_subset (show [x].Nodup by simp) (show [x] ⊆ G by simp [hx]) flag
    simpa [flag] using this
  have cost : tally G (fun z => fee z + flag z) ≤ tally G (fun z => Anchor.bin (deg E z)) := by
    apply tally_mono
    intro z _
    let V := keep r fun j => R j z
    have nv : V.Nodup := List.filter_sublist.nodup nd
    have inc : V ⊆ r := List.filter_sublist.subset
    have h : ∀j∈V, Through T G z j := fun _ h => (kept.mp h).2.1
    have toll := P.raw_through hs nv (inc.trans sub) h
    by_cases eq : z=x
    · have ez : e∈arms E z := eq.symm ▸ he
      have fz : f∈arms E z := eq.symm ▸ hf
      have extra : i∉V := fun h => miss (wed _ (inc h))
      change V.length + flag z ≤ _
      rw [show flag z=1 by simp [flag,eq]]
      refine spare nv extra (fun j a b => Meets T G j a b z)
        (fun _ _ _ h => h.flip) ?_ (fun _ a _ b _ _ => Meets.unique hs (sub (inc a)) (sub (inc b)))
        ez fz ne ?_
      · intro j hj
        obtain ⟨a,b,p⟩ := h j hj
        exact ⟨a,in_arms.mpr ⟨(P.mem _).mpr p.first,p.ez⟩,b,in_arms.mpr ⟨(P.mem _).mpr p.second,p.fz⟩,p.diff,p⟩
      intro j hj w
      exact (kept.mp hj).2.2 eq (eq ▸ w)
    exact Nat.le_trans (show fee z + flag z ≤ fee z by simp [flag,eq]) toll
  rw [tally_plus] at cost
  omega

theorem strict_volume (J : Arena T U G) (P : Pool T G E)
    (hs : Loose T G s) (nd : r.Nodup) (sub : r ⊆ s) (wed : ∀ i∈r, Wedge T G i)
    (hi : i∈s) (miss : ¬Wedge T G i) (max : ∀ v∈G, deg E v ≤ d) :
    2*(r.length+1) + d*(window T G).length ≤ d*(3*E.length) := by
  have tot := strict_tax J P hs hi miss nd sub wed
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


theorem critical (J : Arena T U G) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (hs : Loose T G s) (nd : s.Nodup) (max : ∀ v∈G, deg E v ≤ deg E z)
    (ed : E.length=7) (wd : 13 ≤ (window T G).length)
    (du : deg E z=3 ∨ deg E z=4) : s.length ≤ 14 := by
  obtain ⟨I⟩ := P.index z
  obtain ⟨a,b,na,nb,sa,sb,l,h,o⟩ := partition s nd (Wedge T G)
  have aa := plain P I hz hs na sa h
  have bill := count J P hz mz hs nb sb o
  have size : deg E z+(without E (arms E z)).length=E.length :=
    omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
  have small : b.length≤3 := by
    have p := Nat.pow_le_pow_right (n:=2) (by decide)
      (show 2*E.length+1-(window T G).length ≤ 2 by omega)
    rw [show (2:Nat)^2=4 by decide] at p
    omega
  have p := volume J P hs na sa h max
  by_cases ne : b.length=0
  · rcases du with eq|eq
    · rw [ed,eq] at p; omega
    rw [eq,show (without E (arms E z)).length=3 by omega,show Anchor.bin 4=6 by decide,show Anchor.bin 3=3 by decide] at aa
    omega
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (Nat.pos_of_ne_zero ne)
  rcases du with eq|eq
  · have c := strict_volume J P hs na sa h (sb hi) (o _ hi) max
    rw [ed,eq] at c;omega
  have f := strict_mix J P I hz hs (sb hi) (o _ hi) na sa h
  rw [eq,show (without E (arms E z)).length=3 by omega,show Anchor.bin 4=6 by decide,show Anchor.bin 3=3 by decide] at f
  omega

end Invoice
end Erasure.Star
#print axioms Erasure.Star.Invoice.critical
