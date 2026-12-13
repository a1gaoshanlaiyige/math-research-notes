import StarSixDrop
import StarSixTrigger
namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

variable {j : Fin t}

namespace Last

theorem vary (hx : x ∈ G) (hi : i ∈ r) (hj : j ∈ r)
    (on : T.w i x = true) (off : T.w j x = false) (sub : s⊆r)
    (van : ∀ l∈s, T.w l x=false) : Peels T r s G := by
  refine sponsor_peel (p:=fun g => g x) (fun _ _ _ => rfl) (fun _ f => f _ hx)
    ⟨_,Space.diff hi hj T,?_⟩ (fun f h => h (fun g => g x) 0 (fun _ _ _ => rfl)
      (fun i hi => by simp [row,bit,van i hi])) sub
  simp [axpy,row,bit,on,off]; grind

theorem tip (J : Arena T U G) (chart : ChartOn T r G D) (cap : D.length≤2)
    (g : ∀i∈r, ¬Plain T i)
    (hx : x∈G) (ha : a∈G) (p : Triple T x a b)
    (actX : ∃i∈r,T.w i x=true) (actA : ∃i∈r,T.w i a=true)
    (hi : i∈r) (hj : j∈r) (bi : T.w i b=true) (bj : T.w j b=true) :
    i = j := by
  obtain ⟨v,hv,xv⟩ := actX
  obtain ⟨w,hw,aw⟩ := actA
  let u := keep r fun l => T.w l x=false
  have sub : u⊆r := List.filter_sublist.subset
  have van : ∀ l∈u,T.w l x=false := fun _ h => (kept.mp h).2
  have xi := p.flip.blocked bi
  have xj := p.flip.blocked bj
  have ai := p.rotate.blocked bi
  have aj := p.rotate.blocked bj
  have nh := vary hx hv hi xv xi sub van
  obtain ⟨B,c,l⟩ := nh _ _ (List.Subset.refl G) chart
  have inc : [i,j] ⊆ u := by
    intro l hl
    simp at hl
    rcases hl with rfl|rfl
    · exact kept.mpr ⟨hi,xi⟩
    · exact kept.mpr ⟨hj,xj⟩
  have nh' := vary ha (show w∈u from kept.mpr ⟨hw,p.blocked aw⟩)
    (inc List.mem_cons_self) aw ai inc (by
      intro z hz
      simp at hz
      rcases hz with rfl|rfl <;> assumption)
  obtain ⟨F,d,k⟩ := nh' _ _ (List.Subset.refl G) c
  apply Classical.byContradiction
  intro ne
  have f := Invoice.cover_bound J d (by simp [ne]) (fun _ h => g _ (sub (inc h)))
  rw [show F.length=0 by omega,show Anchor.bin (0+1)=0 by decide] at f
  simp at f

/-- Four private rows of affine rank two cannot display all three
states of a true triple. Each of its three fibres would have size one. -/
theorem triangle (J : Arena T U G) (chart : ChartOn T r G D) (cap : D.length≤2)
    (nd : r.Nodup) (g : ∀i∈r, ¬Plain T i)
    (hx : x∈G) (ha : a∈G) (hb : b∈G) (p : Triple T x a b)
    (X : ∃i∈r,T.w i x=true) (A : ∃i∈r,T.w i a=true) (B : ∃i∈r,T.w i b=true) :
    r.length ≤ 3 := by
  apply disjoint_charge r [x,a,b] (fun i y => y ∈ [x,a,b] ∧ T.w i y=true) nd
  · intro i hi
    by_cases f : T.w i x=true
    · exact ⟨x,by simp,by simp,f⟩
    by_cases l : T.w i a=true
    · exact ⟨a,by simp,by simp,l⟩
    exact ⟨b,by simp,by simp,p.other (by simpa using f) (by simpa using l)⟩
  intro i hi j hj z
  rintro ⟨hz,zi⟩ ⟨_,zj⟩
  simp at hz
  rcases hz with rfl|rfl|rfl
  · exact tip J chart cap g ha hb p.rotate A B hi hj zi zj
  · exact tip J chart cap g hb hx p.rotate.rotate B X hi hj zi zj
  exact tip J chart cap g hx ha p X A hi hj zi zj

theorem support (J : Arena T U G) (h : G.length+1 = 2*d)
    (big : ∀ B, ChartOn T r G B → d ≤ B.length)
    (x) (hx : x ∈ G) : ∃ i∈r,T.w i x=true := by
  apply Classical.byContradiction
  intro no
  have init : ChartOn T r [x] [] := by
    intro f hf _ y hy
    have e := List.mem_singleton.mp hy
    subst y
    apply hf (fun g => g x) 0 (fun _ _ _ => rfl)
    intro j hj
    have z : T.w j x=false := Bool.eq_false_iff.mpr (fun p => no ⟨_,hj,p⟩)
    simp [row,bit,z]
  obtain ⟨B,_,c,l⟩ := J.conn.extend (by simp) (by simp [hx]) (by simp) (by simp) init
  simp only [List.length_singleton,List.length_nil] at l
  have := big B c
  omega
end Last
end Erasure.Star
#print axioms Erasure.Star.Last.triangle
