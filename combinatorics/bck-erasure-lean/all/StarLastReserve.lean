import StarLastRestore
import StarLastTriangle
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last
variable {Q : List (Fin t)}

theorem reserve (J : Arena T U G) (nd : r.Nodup) (c : ChartOn T r G D)
    (clear : ∀i∈r,¬Plain T i) (p : Fin t → Fin t) (nq : Q.Nodup) (inc : Q ⊆ r)
    (spon : ∀i∈Q, p i∉Q ∧ Sponsor T G i (p i))
    (big : 2*D.length ≤ r.length) (lo : 2≤D.length)
    (h : G.length+1=2*D.length)
    (tight : ∀B,ChartOn T r G B → D.length≤B.length) :
    Q.length+2 ≤ D.length := by
  apply Nat.le_of_not_gt
  intro tooMany
  let L := Q.take (D.length-1)
  have le : L ⊆ Q := List.take_subset _ _
  have len : L.length+1=D.length := by rw [show L=Q.take (D.length-1) by rfl,List.length_take];omega
  obtain ⟨s,sub,l,ns,ext⟩ := restore J nd c clear p ((List.take_sublist _ _).nodup nq)
    (le.trans inc) (fun a ha => ⟨fun e => (spon _ (le ha)).1 (le e),(spon _ (le ha)).2⟩)
    big len lo
  obtain ⟨i,hi,j,hj,ne⟩ : ∃i∈s,∃j∈s,i≠j := by
    obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos (show 0<s.length by omega)
    obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos
      (show 0<(s.erase i).length by rw [List.length_erase_of_mem hi];omega)
    exact ⟨_,hi,_,List.erase_subset hj,fun e => ns.not_mem_erase (e.symm ▸ hj)⟩
  obtain ⟨x,hx,y,hy,p,_⟩ := Invoice.unplain J i (clear _ (sub hi))
  have state := (p i).mpr rfl
  obtain ⟨x,hx,xi,xj⟩ : ∃x∈G,T.w i x=true ∧ T.w j x=false := by
    cases a : T.w j x
    · exact ⟨_,hx,state.1,a⟩
    cases b : T.w j y
    · exact ⟨_,hy,state.2,b⟩
    exact False.elim (ne ((p j).mp ⟨a,b⟩).symm)
  obtain ⟨x',hx',a,ha,_,b,hb,p⟩ := J.conn.cross [x] (by simp) (by simp [hx]) (by simp) (by
    intro all
    have := size_of_subset J.conn.nd all
    rw [List.length_singleton] at this
    have := J.big
    omega)
  have := List.mem_singleton.mp hx'
  subst x'
  have stop (a b) (ha : a∈G) (hb : b∈G) (p : Triple T x a b) (aj : T.w j a=true) : False := by
    obtain ⟨w,hw,bw⟩ := support J h tight _ hb
    obtain ⟨v,F,nv,vr,many,cv,cap,sv,hv⟩ := ext _ hw
    have lim := triangle J cv cap nv (fun _ h => clear _ (vr h)) hx ha hb p
      ⟨_,sv hi,xi⟩ ⟨_,sv hj,aj⟩ ⟨_,hv,bw⟩
    omega
  cases q : T.w j a
  · exact stop _ _ hb ha p.flip (p.other xj q)
  exact stop _ _ ha hb p q

theorem reserve1 (J : Arena T U G) (nd : r.Nodup) (c : ChartOn T r G D)
    (clear : ∀i∈r,¬Plain T i) (p : Fin t → Fin t) (nq : Q.Nodup) (inc : Q ⊆ r)
    (spon : ∀i∈Q, p i∉Q ∧ Sponsor T G i (p i))
    (big : 2*D.length+1 ≤ r.length) (lo : 2≤D.length) :
    Q.length+3 ≤ D.length := by
  apply Nat.le_of_not_gt
  intro tooMany
  let L := Q.take (D.length-2)
  have le : L ⊆ Q := List.take_subset _ _
  have len : L.length+2=D.length := by rw [show L=Q.take (D.length-2) by rfl,List.length_take];omega
  unfold L at len
  obtain ⟨s,F,ns,sub,l,cs,cf,_⟩ := strip nd c p ((List.take_sublist _ _).nodup nq)
    (le.trans inc) (fun a ha => ⟨fun e => (spon _ (le ha)).1 (le e),(spon _ (le ha)).2⟩)
    (by omega)
  have bound := Invoice.cover_bound J cs ns (fun _ h => clear _ (sub h))
  have top := Anchor.bin_mono (show F.length+1 ≤ 3 by omega)
  rw [show Anchor.bin 3=3 by decide] at top
  omega

end Last
end Erasure.Star
#print axioms Erasure.Star.Last.reserve
