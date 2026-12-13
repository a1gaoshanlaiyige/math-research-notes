import StarBracePrice
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



namespace Circuit

theorem firm (J : Giant T U G k) (P : Pool T G E) (I : Indexing T G E z d) (hz : z∈G)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (nd : s.Nodup)
    (two : (without E (arms E z)).length ≤ 2) :
    s.length ≤ Anchor.bin (deg E z)+(without E (arms E z)).length+
      Anchor.bin (without E (arms E z)).length := by
  obtain ⟨a,b,na,nb,sa,sb,l,g,o⟩ := partition s nd (Through T G z)
  have aa := P.through hs na sa g
  obtain ⟨c,r,nc,nr,sc,sr,h,j,k⟩ := partition b nb (Across T G z E)
  have cc := mix P I hz hs nc (sc.trans sb) (fun _ t => o _ (sc t)) j
  have last : r.length ≤ Anchor.bin (without E (arms E z)).length := by
    apply PairCharge.count r nr (without E (arms E z))
      (fun i e f => e≠f ∧ (Charge T G i e f ∨ Bracket T G (z::I.leaves) z i e f))
    · rintro _ _ _ ⟨ne,⟨w,p⟩|p⟩
      · exact ⟨ne.symm,.inl ⟨_,p.flip⟩⟩
      exact ⟨ne.symm,.inr p.flip⟩
    · intro i hi
      have is := sb (sr hi)
      by_cases yes : Wedge T G i
      · obtain ⟨e,a,f,b,d,g⟩ := classify P hs is (o _ (sr hi)) (k _ hi) yes
        exact ⟨_,a,_,b,d,d,.inl g⟩
      obtain ⟨e,a,f,b,d,g⟩ := bracket_pay P I hz hs is yes J small two
      exact ⟨_,a,_,b,d,d,.inr g⟩
    rintro _ hi _ hj _ _ ⟨d,⟨x,p⟩|p⟩ ⟨_,⟨y,q⟩|q⟩
    · have eq := Meets.axis P.sep p q
      subst y
      exact Meets.only hs (sb (sr hi)) p q
    · exact False.elim (o _ (sr hi) (q.conflict P I hz hs (sb (sr hi)) p))
    · exact False.elim (o _ (sr hj) (p.conflict P I hz hs (sb (sr hj)) q))
    exact p.unique P d q
  omega

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.firm
