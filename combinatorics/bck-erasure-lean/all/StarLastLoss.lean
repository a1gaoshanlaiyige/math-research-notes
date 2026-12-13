import StarLastProjection
import StarLastPay
import StarLastFee
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

/-- Five arms, at most one missing pair. Each jointly absent set touches
at most one arm or the two ends of the missing pair. The exterior letter
and the discarded affine test therefore fit together in three arms.
Discarding that test would reduce the rank on these arms to at most two. -/
theorem no_loss (I : Indexing T G E z 5) (P : Pool T G E)
    (N : Packing I.fan s) (hs : Sparse T s)
    (near : Anchor.bin 5 ≤ N.rows.length+1) (zero : ∀ i∈r,T.w i z=false)
    (ind : Independent T r B)
    (loc : ∀ f, Space T r f → (∀ y∈B, y ∈ z::I.leaves → f y=0) → ∀ x, x ∉ z::I.leaves → f x=0)
    (A : List (List (Fin n))) (his : History T r s A) (one : A.length ≤ 1) :
    r.length ≤ s.length := by
  classical
  cases A with
  | nil => simpa using his.cost
  | cons X rest =>
    have nil : rest=[] := List.length_eq_zero_iff.mp (by rw [List.length_cons] at one;omega)
    subst rest
    let touch (Y : List (Fin n)) (i : Fin 5) := ∃ b, I.pair i b ∈ Y
    have sep (Y : List (Fin n)) (abs : Independent T s Y) :
        ∀ i j, touch Y i → touch Y j → i≠j → ¬ N.link i j := by
      rintro i j ⟨a,ha⟩ ⟨b,hb⟩ ne link
      obtain ⟨u,hu,both⟩ := full hs link a b
      exact abs _ ha _ hb (fun g => ne (I.arm_eq P g)) _ hu both
    have bs : Independent T s B :=
      fun x hx y hy ne i hi => ind x hx y hy ne i (his.sub hi)
    obtain ⟨i,j,k,ne,ik,jk,cover⟩ := trio N hs near (touch X) (touch B)
      (sep X (his.clean X (by simp))) (sep B bs)
    let K := keep (List.finRange n) fun y =>
      ∀ u b, y=I.pair u b → u=i ∨ u=j ∨ u=k
    let D := [I.pair i false,I.pair j false,I.pair k false]
    have inc (p : Fin 5) (hp : p=i ∨ p=j ∨ p=k) (b) : I.fan.endp p b ∈ K := by
      refine kept.mpr ⟨List.mem_finRange _,?_⟩
      intro u a eq
      rw [← I.arm_eq P eq]
      exact hp
    have bx : B⊆K := by
      intro y hy
      exact kept.mpr ⟨List.mem_finRange _,fun u b e => cover u (.inr ⟨b,e ▸ hy⟩)⟩
    have noX : ∀ Y∈[X],Y⊆K := by
      intro Y hy v hv
      have eq := List.mem_singleton.mp hy
      subst Y
      exact kept.mpr ⟨List.mem_finRange _,fun u b e => cover u (.inl ⟨b,e ▸ hv⟩)⟩
    have ax : ChartOn T r K D := by
      intro f hf hd x hx
      have van : ∀ y∈K, y∈z::I.leaves → f y=0 := by
        intro y hy g
        have off : f z=0 := hf (fun g => g z) 0 (fun _ _ _ => rfl)
          (fun i hi => by simp [row,bit,zero _ hi])
        rcases List.mem_cons.mp g with eq|l
        · rw [eq]; exact off
        obtain ⟨p,_,h⟩ := List.mem_flatMap.mp l
        have opt : y = I.pair p false ∨ y = I.pair p true := by simpa using h
        have pos : p=i ∨ p=j ∨ p=k := by
          rcases opt with e|e <;> exact (kept.mp hy).2 _ _ e
        have fe : f (I.pair p false) = 0 := by
          apply hd
          rcases pos with rfl|rfl|rfl <;> simp [D]
        obtain rfl|rfl := opt
        · exact fe
        have q := hf.sum (I.valid p).line
        grind
      by_cases g : x∈z::I.leaves
      · exact van _ hx g
      exact loc _ hf (fun y hy => van y (bx hy)) x g
    obtain ⟨D',chart,low⟩ := his.drop K D noX ax
    have high := rank3 hs ne ik jk inc chart
    simp only [D,List.length_cons,List.length_nil] at low
    omega

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.no_loss
