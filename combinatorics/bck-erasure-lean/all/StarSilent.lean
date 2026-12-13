import StarPendant

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}
theorem Tight.silent_burst (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    {V D B H X : List (Fin n)} {L : List (Edge n)}
    (sil : Silent T z) (R : Forks T G z V D B H L) (inD : z ∈ D) (nx : X.Nodup) (part : X ⊆ V)
    (first : ¬Saving T G X) (age : V.length ≤ X.length+B.length+2)
    (size : 2*L.length+1+B.length = V.length)
    (cost : (within E V).length ≤ L.length+2*B.length+Anchor.bin B.length) :
    E.length ≤ k+2 ∧ (G.length ≤ 2*k+1 → E.length ≤ k ∧ 2*k+1 ≤ G.length) := by
  have bal := R.balance
  by_cases done : G ⊆ V
  · have short := size_of_subset R.ex.nd R.ex.sub
    have lim := J.size
    have paid : E ⊆ within E V :=
      fun _ h => within_mem.mpr ⟨h,fun _ g => done (((P.mem _).mp h).in_G g)⟩
    have bill := size_of_subset P.nd paid
    have ok : ChartOn T (List.finRange t) G (D.erase z) := by
      intro h hh u x hx
      apply R.ex.chart h hh _ x (done hx)
      intro y hy
      by_cases yz : y=z
      · subst y;exact fixed_tangent T sil hh
      exact u _ ((List.mem_erase_of_ne yz).mpr hy)
    have lower := Z _ ok
    rw [List.length_erase_of_mem inD] at lower
    have b := Anchor.bin_mono (show B.length ≤ 1 by omega)
    rw [show Anchor.bin 1=0 by decide] at b
    omega
  have short := strict_sub R.ex.nd R.ex.sub done
  by_cases save : Saving T G V
  · obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := save
    have price := charge_single P first nx R.ex.nd part fa
    have fee := Anchor.bin_add B.length 1
    rw [show Anchor.bin 1=0 by decide,Nat.mul_one] at fee
    exact Z.silent_burst J P sil (R.single hx ha fa hb l) inD nx (List.subset_cons_of_subset _ part) first
      (by simp only [List.length_cons];omega)
      (by simp only [List.length_cons];omega)
      (by simp only [List.length_cons];omega)
  obtain ⟨x,hx,a,ha,fa,b,hb,l⟩ := J.conn.cross _ R.ex.nd R.ex.sub R.ex.pos done
  have fresh : b ∉ a::V := fun g => save ⟨x,hx,a,ha,fa,b,g,l⟩
  have fb : b ∉ V := fun g => fresh (List.mem_cons_of_mem _ g)
  have A : ArmAt T G (tri x a b) x a b := ⟨R.ex.sub hx,ha,hb,
    fun h => fa (h ▸ hx),fun h => fb (h ▸ hx),
    fun h => fresh (List.mem_cons.mpr (.inl h.symm)),l,fun _ => Iff.rfl⟩
  have price := charge_fork P save A fa fb
  have old : V ⊆ b::a::V :=
    List.subset_cons_of_subset _ (List.subset_cons_of_subset _ (List.Subset.refl V))
  exact Z.silent_burst J P sil (R.fork save P.sep hx ha fa hb l) (List.mem_cons_of_mem _ inD) R.ex.nd old save
    (by simp only [List.length_cons];omega)
    (by simp only [List.length_cons];omega)
    (by simp only [List.length_cons];omega)
termination_by G.length - V.length
decreasing_by all_goals simp only [List.length_cons] <;> omega

theorem Tight.silent_count (Z : Tight T G k) (J : Giant T U G k) (P : Pool T G E)
    (hz : z ∈ G) (sil : Silent T z) :
    E.length ≤ k+2 ∧ (G.length ≤ 2*k+1 → E.length ≤ k ∧ 2*k+1 ≤ G.length) := by
  have empty : within E [z] = [] := by
    apply List.eq_nil_iff_forall_not_mem.mpr
    intro e he
    obtain ⟨h,seen⟩ := within_mem.mp he
    obtain ⟨x,a,b,l⟩ := (P.mem _).mp h
    exact l.xa ((List.mem_singleton.mp (seen _ l.here)).trans
      (List.mem_singleton.mp (seen _ l.rotate.here)).symm)
  exact Z.silent_burst J P sil (Forks.start T hz) List.mem_cons_self (X:=[]) (by simp) (by simp)
    (by simp [Saving]) (by simp) rfl (by rw [empty];simp)


end Erasure.Star
#print axioms Erasure.Star.Tight.silent_count
