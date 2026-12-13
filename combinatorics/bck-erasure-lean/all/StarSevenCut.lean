import StarFirmCharge
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}



namespace Circuit

def price (a w d : Nat) :=
  let b := a-d
  let p := Anchor.bin d+b+Anchor.bin b
  let g := min p (d*(3*a-w)/2) + (2^(2*a+1-w)-1)
  if b ≤ 2 then min p g else g

private theorem price_small : ∀ d : Fin 7,
    (d.val≤5 → price 6 12 d.val ≤ 11) ∧
    price 7 13 d.val ≤ 16 ∧ price 8 15 d.val ≤ 19 ∧ price 8 16 d.val ≤ 18 := by
  decide +kernel

theorem boundary (J : Giant T U G k) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (nd : s.Nodup)
    (mx : ∀ v∈G, deg E v ≤ deg E z)
    {a w : Nat} (cap : E.length≤a) (sz : w≤(window T G).length) :
    s.length ≤ price a w (deg E z) := by
  obtain ⟨b,c,bd,left,right,low⟩ := sparse_bounds J P hz mz small hs nd mx
  have move := Nat.mul_le_mul_left (deg E z) sz
  have high := Nat.mul_le_mul_left (deg E z) (Nat.mul_le_mul_left 3 cap)
  have pay := Nat.pow_le_pow_right (n:=2) (by decide) (show 2*E.length+1-(window T G).length ≤
    2*a+1-w by omega)
  have h := Anchor.bin_mono (show b ≤ a-deg E z by omega)
  have rem : 2*c ≤ deg E z*(3*a-w) := by rw [Nat.mul_sub]; omega
  have g : s.length ≤ min (Anchor.bin (deg E z)+(a-deg E z)+Anchor.bin (a-deg E z))
      (deg E z*(3*a-w)/2) + (2^(2*a+1-w)-1) := by omega
  unfold price
  dsimp only
  split
  · rename_i e
    obtain ⟨I⟩ := P.index z
    have sum : deg E z + (without E (arms E z)).length = E.length :=
      omit_len P.nd (P.arm_nd _) List.filter_sublist.subset
    have f := firm J P I hz small hs nd (by omega)
    rw [show (without E (arms E z)).length=b by omega] at f
    omega
  exact g

theorem concentrate (J : Giant T U G k) (P : Pool T G E) (hz : z∈G) (mz : Mutable T z)
    (small : (without U G).length ≤ 3) (hs : Sparse T s) (nd : s.Nodup)
    (mx : ∀ v∈G, deg E v ≤ deg E z) (dk : deg E z≤7)
    (low : 13≤G.length) (wide : G.length≤(window T G).length+1)
    (a : G.length=13 → E.length≤6 ∧ 14≤s.length ∧ deg E z≠6)
    (b : 14≤G.length → E.length≤8 ∧ 13≤(window T G).length ∧ 18≤s.length)
    (c : 14≤G.length → E.length=8 → 15≤(window T G).length ∧ 19≤s.length ∧
      ((window T G).length≤15 → 20≤s.length)) :
    deg E z=7 := by
  by_cases yes : 7≤deg E z
  · omega
  obtain ⟨l,m,h,j⟩ := price_small ⟨deg E z,by omega⟩
  simp only at l m h j
  by_cases so : G.length=13
  · obtain ⟨e,g,p⟩ := a so
    have v := boundary J P hz mz small hs nd mx (w:=12) e (by omega)
    specialize l (by omega)
    omega
  obtain ⟨e,g,p⟩ := b (by omega)
  by_cases only : E.length≤7
  · have v := boundary J P hz mz small hs nd mx only g
    omega
  obtain ⟨v,y,q⟩ := c (by omega) (by omega)
  by_cases sixteen : 16≤(window T G).length
  · have close := boundary J P hz mz small hs nd mx e sixteen
    omega
  specialize q (by omega)
  have close := boundary J P hz mz small hs nd mx e v
  omega

end Circuit
end Erasure.Star
#print axioms Erasure.Star.Circuit.concentrate
