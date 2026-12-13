import StarFasten

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

theorem Exposure.close (v : Exposure T G V D) (hx : x ∈ V)
    (ha : a ∈ G) (na : a ∉ V) (hb : b ∈ a::V) (p : Triple T x a b) :
    Exposure T G (a::V) D := by
  refine ⟨List.nodup_cons.mpr ⟨na,v.nd⟩,
    fun _ h => (List.mem_cons.mp h).elim (fun eq => eq.symm ▸ ha) (fun g => v.sub g),
    by simp,List.subset_cons_of_subset _ v.inside,?_⟩
  intro f hf hz y hy
  have zero := v.chart f hf hz
  rcases List.mem_cons.mp hy with rfl|y'
  · have e := hf.sum p
    have z := zero _ hx
    rcases List.mem_cons.mp hb with rfl|hb'
    · grind
    have g := zero _ hb'
    grind
  exact zero _ y'

theorem Exposure.double (v : Exposure T G V D)
    (hx : x ∈ V) (ha : a ∈ G) (na : a ∉ V) (hb : b ∈ G) (nb : b ∉ a::V)
    (p : Triple T x a b) : Exposure T G (b::a::V) (a::D) := by
  apply (v.add ha na).close (List.mem_cons_of_mem _ hx) hb nb
    (show a ∈ b::a::V by simp) p.flip

theorem Tight.allow (Z : Tight T G k) (cc : Connected T G)
    (v : Exposure T G V D) : 2*k+V.length ≤ 2*D.length + G.length := by
  obtain ⟨L,_,q,price⟩ := cc.extend v.nd v.sub v.pos v.inside v.chart
  have := Z L q
  omega

theorem Tight.unique_pair (Z : Tight T G k) (cc : Connected T G) (P : Pool T G E)
    (v : Exposure T G V D) (hx : x ∈ V) (na : a ∉ V) (nb : b ∉ a::V)
    (A : ArmAt T G f x a b) (no : ¬Saving T G V)
    (used : 2*D.length + G.length ≤ 2*k + V.length + 1) : UnitStep E G (b::a::V) := by
  apply unit_of_unique P
  intro c hc out e g p r
  have force {u w : Fin n} (hu : u ∈ V) (hw : w ∈ V)
      (l : Triple T a c u) (s : Triple T b c w) : False := by
    have full : Exposure T G (c::b::a::V) D := by
      have h := v.double hx A.ha na A.hb nb A.line
      refine ⟨List.nodup_cons.mpr ⟨out,h.nd⟩,
        fun _ hv => (List.mem_cons.mp hv).elim (fun e => e.symm ▸ hc) (fun y => h.sub y), by simp,
        List.subset_cons_of_subset _ (List.subset_cons_of_subset _ (List.subset_cons_of_subset _ v.inside)),?_⟩
      intro F hf hz y hy
      have z := v.chart F hf hz
      have fx := z x hx
      have fu := z u hu
      have fw := z w hw
      have eq := hf.sum A.line
      have el := hf.sum l
      have er := hf.sum s
      simp only [List.mem_cons] at hy
      rcases hy with rfl|rfl|rfl|old
      · grind
      · grind
      · grind
      exact z _ old
    have bad := Z.allow cc full
    simp only [List.length_cons] at bad
    omega
  have fb : b ∉ V := fun h => nb (List.mem_cons_of_mem _ h)
  obtain ⟨u,hu,pu⟩ := p.place A P.sep na fb hx out no
  obtain ⟨w,hw,pw⟩ := r.place A P.sep na fb hx out no
  rcases pu with ⟨ea,l⟩|⟨eb,l⟩ <;> rcases pw with ⟨ga,s⟩|⟨gb,s⟩
  · exact P.sep.unique p.1 r.1 p.2.1 ea r.2.1 ga (fun eq => out (by simp [eq]))
  · exact False.elim (force hu hw l s)
  · exact False.elim (force hw hu s l)
  exact P.sep.unique p.1 r.1 p.2.1 eb r.2.1 gb (fun eq => out (by simp [eq]))

theorem Tight.unit_cap {V D : List (Fin n)} (Z : Tight T G k) (cc : Connected T G) (P : Pool T G E)
    (v : Exposure T G V D) (bound : 2*D.length + G.length ≤ 2*k + V.length + 1)
    (pay : UnitStep E G V) (bill : (within E V).length + D.length + 1 ≤ V.length) :
    E.length + k + 1 ≤ G.length := by
  by_cases done : G ⊆ V
  · have len := size_of_subset v.nd v.sub
    have paid : E ⊆ within E V :=
      fun _ h => within_mem.mpr ⟨h,fun _ g => done (((P.mem _).mp h).in_G g)⟩
    have b := size_of_subset P.nd paid
    have lt := Z D (fun f hf hz x hx => v.chart _ hf hz x (done hx))
    omega
  have small := strict_sub v.nd v.sub done
  by_cases save : Saving T G V
  · obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := save
    have lift := v.close hx ha fa hb l
    have charge := pay a ha fa
    apply Z.unit_cap cc P lift (by simp only [List.length_cons];omega) _ (by simp only [List.length_cons];omega)
    apply unit_of_unique P
    intro w _ out e _ p _
    obtain ⟨y,hy,j,hj,fj,d,hd,r⟩ := p.save out
    have c := Z.allow cc (lift.close hy hj fj hd r)
    simp only [List.length_cons] at c
    omega
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := cc.cross _ v.nd v.sub v.pos done
  have fresh : b ∉ a::V := fun g => save ⟨x,hx,a,ha,fa,b,g,l⟩
  have fb : b ∉ V := fun g => fresh (List.mem_cons_of_mem _ g)
  have A : ArmAt T G (tri x a b) x a b := ⟨v.sub hx,ha,hb,
    fun h => fa (h ▸ hx),fun h => fb (h ▸ hx),
    fun h => fresh (List.mem_cons.mpr (.inl h.symm)),l,fun _ => Iff.rfl⟩
  have price := charge_fork P save A fa fb
  exact Z.unit_cap cc P (v.double hx ha fa hb fresh l)
    (by simp only [List.length_cons];omega)
    (Z.unique_pair cc P v hx fa fresh A save bound) (by simp only [List.length_cons];omega)
termination_by G.length - V.length
decreasing_by all_goals simp only [List.length_cons] <;> omega

theorem Tight.unit_start (Z : Tight T G k) (cc : Connected T G) (P : Pool T G E)
    (hx : x ∈ G) (sil : Silent T x) (h : G.length ≤ 2*k+2) :
    E.length + k + 1 ≤ G.length := by
  have empty : within E [x] = [] := by
    apply List.eq_nil_iff_forall_not_mem.mpr
    intro e he
    obtain ⟨h,seen⟩ := within_mem.mp he
    obtain ⟨u,a,b,l⟩ := (P.mem _).mp h
    exact l.xa ((List.mem_singleton.mp (seen _ l.here)).trans
      (List.mem_singleton.mp (seen _ l.rotate.here)).symm)
  have start : UnitStep E G [x] := by
    apply unit_of_unique P
    intro c _ _ e _ p _
    obtain ⟨u,w,l⟩ := p.1.at_vertex p.2.1
    have f := (List.mem_cons.mp (p.2.2 _ l.rotate.here)).resolve_left l.xa.symm
    have g := (List.mem_cons.mp (p.2.2 _ l.rotate.rotate.here)).resolve_left l.xb.symm
    exact False.elim (l.ab ((List.mem_singleton.mp f).trans (List.mem_singleton.mp g).symm))
  have c : ChartOn T (List.finRange t) [x] [] := by
    intro f hf _ y hy
    obtain rfl := List.mem_singleton.mp hy
    exact fixed_tangent T sil hf
  exact Z.unit_cap cc P ⟨by simp,by simp [hx],by simp,by simp,c⟩ (by simp only [List.length_singleton,List.length_nil];omega)
    start (by simp [empty])

end Erasure.Star
#print axioms Erasure.Star.Tight.unit_start
