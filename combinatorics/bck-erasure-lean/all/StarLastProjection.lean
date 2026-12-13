import StarLastTriangle
import StarLastTrio
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
variable {C : Fan T 5} {N : Packing C s} {p l v : Fin 5}

/-- A linked pair displays every sign pattern on the sparse rows. -/
theorem full (hs : Sparse T s) (link : N.link p v) (a b : Bool) :
    ∃ i∈s, T.w i (C.endp p a)=true ∧ T.w i (C.endp v b)=true := by
  obtain ⟨r,h⟩ := link
  obtain ⟨hr,u,w,sp⟩ := Packing.ticket h
  apply Classical.byContradiction
  intro no
  have := hs.force hr sp (C.line_at p u) (C.line_at v w)
    (C.either p u a) (C.either v w b) (ban:=[]) (by simp)
    (fun j hj _ g => no ⟨j,hj,g⟩)
  simp at this

/-- Two linked pairs with one common axis force rank three on any
projection retaining their endpoints. Otherwise the second ticket
would isolate a sign combination of the first pair on the sparse rows. -/
theorem rank3 (hs : Sparse T s) (ne : p≠l) (pv : N.link p v) (lv : N.link l v)
    (inc : ∀ i, i=p ∨ i=l ∨ i=v → ∀ b, C.endp i b ∈ G)
    (chart : ChartOn T s G D) : 3 ≤ D.length := by
  apply Nat.le_of_not_gt
  intro small
  obtain ⟨r,hit⟩ := pv
  obtain ⟨q,on⟩ := lv
  obtain ⟨hr,u,w,sp⟩ := Packing.ticket hit
  obtain ⟨hq,d,b,tik⟩ := Packing.ticket on
  have live := (tik q).mpr rfl
  have off := (C.line_at v b).blocked live.2
  have pick : ∃ a, T.w q (C.endp p a) = true := by
    cases eq : T.w q (C.endp p false)
    · exact ⟨true,(C.line p).other off eq⟩
    exact ⟨false,eq⟩
  obtain ⟨a,qa⟩ := pick
  have lp := (C.line_at p a).rotate.rotate.flip
  have lk := (C.line_at v b).rotate.rotate.flip
  obtain ⟨r₁,m₁,u₁,_⟩ := full hs (show N.link p v from ⟨r,hit⟩) (!a) b
  obtain ⟨r₂,m₂,w₂,u₂⟩ := full hs (show N.link p v from ⟨r,hit⟩) a (!b)
  let S := keep s fun i => T.w i (C.endp p a)=true
  have sub : S ⊆ s := List.filter_sublist.subset
  have qm : q ∈ S := kept.mpr ⟨hq,qa⟩
  have nh := vary (inc p (by simp) (!a)) m₁ hq u₁ (lp.blocked qa) sub
    (fun _ hi => lp.blocked (kept.mp hi).2)
  obtain ⟨B,hB,bnd⟩ := nh _ _ (List.Subset.refl G) chart
  have solo (i) (hi : i∈s) (ia : T.w i (C.endp p a)=true)
      (ib : T.w i (C.endp v b)=true) : i=q := by
    have keep2 : [i,q] ⊆ S := by
      simp [List.cons_subset,qm,show i∈S from kept.mpr ⟨hi,ia⟩]
    have nh' := vary (inc v (by simp) (!b)) (show r₂ ∈ S from kept.mpr ⟨m₂,w₂⟩)
      qm u₂ (lk.blocked live.2) keep2 (by
        intro j hj
        simp at hj
        rcases hj with rfl|rfl
        · exact lk.blocked ib
        exact lk.blocked live.2)
    obtain ⟨V,hV,bnd'⟩ := nh' _ _ (List.Subset.refl G) hB
    have empty : V=[] := List.length_eq_zero_iff.mp (by omega)
    have e := hV _ (Space.diff (show i∈[i,q] by simp) (show q∈[i,q] by simp) T)
      (by rw [empty];intro _ h;cases h) (C.endp l d) (inc l (by simp) d)
    apply (tik i).mp
    refine ⟨?_,ib⟩
    cases ix : T.w i (C.endp l d) <;> simp [axpy,row,bit,ix,live.1] at e ⊢ <;> grind
  have eq := hs.force hr sp (C.line_at p u) (C.line_at v w)
    (C.either p u a) (C.either v w b) (ban:=[q]) (by simp)
    (fun i hi nq both => nq (List.mem_singleton.mpr (solo i hi both.1 both.2)))
  have eq' := List.mem_singleton.mp eq
  subst q
  exact ne (Packing.apart (Packing.flip hit) (Packing.flip on))

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.rank3
