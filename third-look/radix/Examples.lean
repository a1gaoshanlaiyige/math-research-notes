import RadixDensity

/-!
# Four small systems

The final computations count the atoms of actual compiled formulas.
They are separate from the kernel-checked theorems.
-/

namespace RadixRows.Examples

open OneValuation.Flat Filter Topology

def single : System 0 := [.eq 0 1]
def even : System 1 := [.add 2 2 1]
def square : System 1 := [.mul 2 2 1]

def metrics (p : PP Unit) : ℕ × ℕ := (p.body.length, p.countV)

theorem single_domain (e n : ℕ) : Domain single e n ↔ e = n := by
  constructor
  · rintro ⟨v,he,hn,h⟩
    exact he.symm.trans ((show v 0 = v 1 from h (.eq 0 1) (by simp [single])).trans hn)
  · rintro rfl
    exact ⟨fun _ => e, rfl, rfl, by simp [single, Gate.valid]⟩

theorem even_domain (e n : ℕ) : Domain even e n ↔ ∃ u : ℕ, u+u = n := by
  constructor
  · rintro ⟨v,_,hn,h⟩
    exact ⟨v 2, (show v 2 + v 2 = v 1 from h (.add 2 2 1) (by simp [even])).trans hn⟩
  · rintro ⟨u,rfl⟩
    exact ⟨fun j => if j = 0 then e else if j = 1 then u+u else u, rfl, rfl,
      by simp [even, Gate.valid]⟩

theorem square_domain (e n : ℕ) : Domain square e n ↔ ∃ u : ℕ, u*u = n := by
  constructor
  · rintro ⟨v,_,hn,h⟩
    exact ⟨v 2, (show v 2 * v 2 = v 1 from h (.mul 2 2 1) (by simp [square])).trans hn⟩
  · rintro ⟨u,rfl⟩
    exact ⟨fun j => if j = 0 then e else if j = 1 then u*u else u, rfl, rfl,
      by simp [square, Gate.valid]⟩

theorem single_density (e : ℕ) :
    Tendsto (share (spectrum (Compile.template single) e)) atTop
      (𝓝 (1 / (((e : ℝ)+1)*(e+2)))) := by
  have h := density_transfer (tracks_system single e)
  have hw : density (Domain single e) = weight e := by
    rw [density, tsum_eq_single e]
    · simp [mass, single_domain]
    · intro j hj
      simp [mass, single_domain, Ne.symm hj]
  rw [hw,weight_eq] at h
  exact h

/-- Two square gates compute the fourth power, and every wire must fit. -/
def delayed : System 2 := [.mul 1 1 2, .mul 2 2 3]

private def values (n : ℕ) : Values 2 :=
  fun j => if j = 0 then 0 else if j = 1 then n else if j = 2 then n^2 else n^4

private theorem witness (n : ℕ) : Solution delayed 0 n (values n) := by
  refine ⟨rfl, rfl, ?_⟩
  simp [delayed,Gate.valid,values]
  constructor <;> ring

theorem fits_fourth (n B : ℕ) : Fits delayed 0 n B ↔ n^4 < B := by
  constructor
  · rintro ⟨v,⟨_,hn,hg⟩,hv⟩
    have h₂ : v 1 * v 1 = v 2 := hg (.mul 1 1 2) (by simp [delayed])
    have h₃ : v 2 * v 2 = v 3 := hg (.mul 2 2 3) (by simp [delayed])
    have he : n^4 = v 3 := by rw [← h₃, ← h₂, hn]; ring
    exact he.trans_lt (hv 3)
  · intro h
    have hn := Nat.le_self_pow (by decide : 4 ≠ 0) n
    have h₂ : n^2 ≤ n^4 := by
      calc
        n^2 ≤ (n^2)^2 := Nat.le_self_pow (by decide : 2 ≠ 0) _
        _ = n^4 := by ring
    refine ⟨values n,witness n,fun i => ?_⟩
    unfold values
    split_ifs <;> omega

theorem delayed_iff (i : ℕ) :
    spectrum (Compile.template delayed) 0 i ↔ label i ^ 4 < i+2 := by
  constructor
  · intro h
    obtain ⟨n,hs,hf⟩ := Compile.sound delayed (i+2) 0 (by omega) h
    rw [(select_iff _ _).mp hs]
    exact (fits_fourth n _).mp hf
  · intro h
    exact Compile.complete delayed _ _ (by omega)
      ⟨label i,(select_iff _ _).mpr rfl,(fits_fourth _ _).mpr h⟩

theorem delayed_limit :
    Tendsto (share (spectrum (Compile.template delayed) 0)) atTop (𝓝 1) := by
  have h := density_transfer (tracks_system delayed 0)
  rwa [(density_one _).mpr (fun n => ⟨values n,witness n⟩)] at h

/-- Arbitrarily late intervals of any prescribed length are missed. -/
theorem delayed_gaps (M L : ℕ) :
    ∃ N ≥ M, ∀ i < L, ¬ spectrum (Compile.template delayed) 0 (N+i) := by
  let t := 2*(M+L+1)
  let k := t^2 - 1
  have ht : 2 ≤ t := by unfold t; omega
  have hk : k+1 = t^2 := by
    have := Nat.le_self_pow (by decide : 2 ≠ 0) t
    unfold k; omega
  have hlarge : t ≤ k+1 := hk.symm ▸ (Nat.le_self_pow (by decide : 2 ≠ 0) t)
  have hM : M ≤ tri k := by
    have := tri_ge k
    unfold t at hlarge
    omega
  refine ⟨tri k, hM, fun i hi => ?_⟩
  have hsmall : 2*(i+1) ≤ t := by unfold t; omega
  have hir : i < k+1 := by omega
  have div : 2*t ≤ (k+1)/(i+1) := by
    rw [Nat.le_div_iff_mul_le (by omega), hk]
    nlinarith [Nat.mul_le_mul_left t hsmall]
  have bound : t ≤ label (tri k+i) := by rw [label_place hir]; omega
  have hbase : tri k+i+2 ≤ (k+1)^2 := by
    have hh : 2*tri k = k*(k+1) := double_tri k
    nlinarith
  have h₄ := Nat.pow_le_pow_left bound 4
  rw [delayed_iff, not_lt]
  rw [hk, ← pow_mul] at hbase
  exact hbase.trans h₄

#print axioms fits_fourth
#print axioms delayed_iff
#print axioms delayed_limit
#print axioms delayed_gaps


#print axioms single_domain
#print axioms even_domain
#print axioms square_domain
#print axioms single_density

#eval metrics (Compile.template single)
#eval metrics (Compile.template even)
#eval metrics (Compile.template square)

#eval metrics (Compile.template delayed)

end RadixRows.Examples
