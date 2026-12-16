import Frequencies

/-!
# Density transfer to a single primitive positive template

The input is any finite system of wire equations. No computability-theoretic
representation theorem is used by this file. All the limits concern initial
segments of the radices 2, 3, ..., not a selected subsequence.
-/

namespace RadixRows
open Filter Finset Topology OneValuation.Flat
open scoped Classical
noncomputable section

def mass (W : ℕ → Prop) (n : ℕ) : ℝ := if W n then weight n else 0
def density (W : ℕ → Prop) : ℝ := ∑' n, mass W n

theorem mass_nonneg (W : ℕ → Prop) (n : ℕ) : 0 ≤ mass W n := by
  unfold mass
  split
  · exact (weight_pos n).le
  · exact le_rfl

theorem has_sum_mass (W : ℕ → Prop) : HasSum (mass W) (density W) := by
  have h (n : ℕ) : mass W n ≤ weight n := by
    by_cases hw : W n
    · simp [mass,hw]
    · simpa only [mass, if_neg hw] using (weight_pos n).le
  exact (Summable.of_nonneg_of_le (mass_nonneg W) h has_sum_weights.summable).hasSum

theorem complementary (W : ℕ → Prop) :
    density W + density (fun n => ¬ W n) = 1 := by
  have h := (has_sum_mass W).add (has_sum_mass (fun n => ¬ W n))
  have he : (fun n => mass W n + mass (fun j => ¬ W j) n) = weight := by
    funext n
    by_cases hw : W n <;> simp [mass,hw]
  rw [he] at h
  exact h.unique has_sum_weights

theorem weight_le (W : ℕ → Prop) {n : ℕ} (h : W n) : weight n ≤ density W := by
  have he := (has_sum_mass W).summable.sum_le_tsum {n} (fun i _ => mass_nonneg W i)
  simpa only [density, sum_singleton, mass, if_pos h] using he

theorem density_one (W : ℕ → Prop) : density W = 1 ↔ ∀ n, W n := by
  constructor
  · intro he n
    by_contra hn
    linarith [complementary W, weight_le (fun i => ¬ W i) hn, weight_pos n]
  · intro h
    have he : mass W = weight := by funext n; simp [mass,h]
    rw [density, he, has_sum_weights.tsum_eq]

theorem density_zero (W : ℕ → Prop) : density W = 0 ↔ ∀ n, ¬ W n := by
  rw [← density_one]
  have := complementary W
  constructor <;> intro h <;> linarith

theorem truncation (W : ℕ → Prop) (m : ℕ) :
    0 ≤ density W - ∑ n ∈ range m, mass W n ∧
    density W - ∑ n ∈ range m, mass W n ≤ tail m := by
  have lower (U : ℕ → Prop) : (∑ n ∈ range m, mass U n) ≤ density U :=
    (has_sum_mass U).summable.sum_le_tsum _ (fun n _ => mass_nonneg U n)
  have h : (∑ n ∈ range m, mass W n) + (∑ n ∈ range m, mass (fun j => ¬ W j) n)
      = 1 - tail m := by
    rw [← sum_weights, ← sum_add_distrib]
    apply sum_congr rfl
    intro n _
    by_cases hw : W n <;> simp [mass,hw]
  exact ⟨sub_nonneg.mpr (lower W),
    by linarith [lower (fun j => ¬ W j), complementary W]⟩

/-- A finite certificate for nonmembership given access to the total density.
Every label in F requires only positive membership information. -/
theorem missing_iff (W : ℕ → Prop) (n : ℕ) :
    ¬ W n ↔ ∃ F : Finset ℕ, n ∉ F ∧ (∀ j ∈ F, W j) ∧
      density W < (∑ j ∈ F, weight j) + weight n := by
  constructor
  · intro hn
    have hlim := (has_sum_mass W).tendsto_sum_nat
    have hs : density W - weight n < density W := sub_lt_self _ (weight_pos n)
    obtain ⟨m,hm⟩ := (hlim.eventually (lt_mem_nhds hs)).exists
    refine ⟨(range m).filter W, by simp [hn], fun j hj => (mem_filter.mp hj).2, ?_⟩
    rw [sum_filter]
    exact sub_lt_iff_lt_add.mp hm
  · rintro ⟨F,hn,hf,hd⟩ h
    have hle : (∑ j ∈ insert n F, mass W j) ≤ density W :=
      (has_sum_mass W).summable.sum_le_tsum _ (fun j _ => mass_nonneg W j)
    have he : (∑ j ∈ F, mass W j) = ∑ j ∈ F, weight j :=
      sum_congr rfl (fun j hj => if_pos (hf j hj))
    rw [sum_insert hn, he, add_comm, mass, if_pos h] at hle
    exact hd.not_ge hle


private theorem transfer_finite {P Q : ℕ → Prop} {L : ℝ}
    (he : ∀ᶠ i in atTop, P i ↔ Q i) (hl : Tendsto (share Q) atTop (𝓝 L)) :
    Tendsto (share P) atTop (𝓝 L) := by
  obtain ⟨k,hk⟩ := eventually_atTop.mp he
  let c := total P k - total Q k
  have hd : Tendsto (fun N : ℕ => c / N) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_natCast_atTop_atTop
  have h : Tendsto (fun N => share Q N + c / N) atTop (𝓝 L) := by
    simpa only [add_zero] using hl.add hd
  apply h.congr'
  filter_upwards [eventually_ge_atTop k] with N hN
  obtain ⟨j,rfl⟩ := Nat.exists_eq_add_of_le hN
  have hsum : ∑ i ∈ range j, bit (P (k+i)) = ∑ i ∈ range j, bit (Q (k+i)) := by
    apply sum_congr rfl
    intro i _
    rw [hk (k+i) (by omega)]
  simp only [share, ← add_div, c, total, sum_range_add, hsum]
  ring

/-- Agreement is eventually required for each fixed label separately. -/
def Tracks (P W : ℕ → Prop) : Prop :=
  ∀ n, ∀ᶠ i in atTop, label i = n → (P i ↔ W n)

def joint (P : ℕ → Prop) (n i : ℕ) : Prop := label i = n ∧ P i

private theorem joint_limit {P W : ℕ → Prop} (h : Tracks P W) (n : ℕ) :
    Tendsto (share (joint P n)) atTop (𝓝 (mass W n)) := by
  by_cases hw : W n
  · rw [mass, if_pos hw]
    apply transfer_finite _ (point_limit n)
    filter_upwards [h n] with i hi
    exact ⟨And.left, fun he => ⟨he,(hi he).mpr hw⟩⟩
  · rw [mass, if_neg hw]
    apply transfer_finite (Q := fun _ => False)
    · filter_upwards [h n] with i hi
      exact ⟨fun ⟨he,hp⟩ => hw ((hi he).mp hp), False.elim⟩
    · have hh : share (fun _ => False) = fun _ => 0 := by funext i; simp [share,total,bit]
      rw [hh]
      exact tendsto_const_nhds


private theorem prefix_lower (P : ℕ → Prop) (m N : ℕ) :
    ∑ n ∈ range m, share (joint P n) N ≤ share P N := by
  simp only [share, total, div_eq_mul_inv, ← Finset.sum_mul]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  rw [sum_comm]
  apply sum_le_sum
  intro i _
  have h (n : ℕ) : bit (joint P n i) = if label i = n then bit (P i) else 0 := by
    by_cases e : label i = n <;> simp [bit,joint,e]
  simp_rw [h]
  rw [sum_ite_eq]
  split
  · exact le_rfl
  · exact bit_nonneg _

private theorem approach {P W : ℕ → Prop} (h : Tracks P W) {ε : ℝ} (hp : 0 < ε) :
    ∀ᶠ N in atTop, density W - ε < share P N := by
  have hlim := (has_sum_mass W).tendsto_sum_nat
  obtain ⟨m,hm⟩ := (hlim.eventually
    (lt_mem_nhds (show density W - ε < density W by linarith))).exists
  have hfin : Tendsto (fun N => ∑ n ∈ range m, share (joint P n) N)
      atTop (𝓝 (∑ n ∈ range m, mass W n)) :=
    tendsto_finset_sum _ (fun n _ => joint_limit h n)
  filter_upwards [hfin.eventually (lt_mem_nhds hm)] with N hN
  exact lt_of_lt_of_le hN (prefix_lower P m N)

private theorem share_complement (P : ℕ → Prop) {N : ℕ} (hn : 0 < N) :
    share P N + share (fun i => ¬ P i) N = 1 := by
  have h (i : ℕ) : bit (P i) + bit (¬ P i) = 1 := by
    by_cases hp : P i <;> simp [bit,hp]
  rw [share, share, ← add_div, total, total, ← sum_add_distrib]
  simp only [h, sum_const, card_range, nsmul_eq_mul, mul_one]
  exact div_self (by positivity)

theorem density_transfer {P W : ℕ → Prop} (h : Tracks P W) :
    Tendsto (share P) atTop (𝓝 (density W)) := by
  have hc : Tracks (fun i => ¬ P i) (fun n => ¬ W n) := by
    intro n
    filter_upwards [h n] with i hi
    exact fun e => not_congr (hi e)
  apply Metric.tendsto_nhds.mpr
  intro ε hp
  filter_upwards [approach h hp, approach hc hp, eventually_gt_atTop (0:ℕ)] with N a b hn
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith [share_complement P hn, complementary W]

variable {m : ℕ}

/-- Only a finite number of input circuit values need to fit at any fixed n. -/
theorem fits_eventually (g : System m) (e n : ℕ) :
    ∀ᶠ i : ℕ in atTop, Fits g e n (i+2) ↔ Domain g e n := by
  by_cases hd : Domain g e n
  · obtain ⟨v,hv⟩ := hd
    have bound : ∀ᶠ i : ℕ in atTop, ∀ j, v j < i := by
      rw [eventually_all]
      exact fun j => eventually_gt_atTop _
    filter_upwards [bound] with i hi
    exact ⟨fun _ => ⟨v,hv⟩, fun _ => ⟨v,hv,fun j => by have := hi j; omega⟩⟩
  · exact Eventually.of_forall (fun _ =>
      ⟨fun ⟨v,hv,_⟩ => ⟨v,hv⟩, fun h => (hd h).elim⟩)

def spectrum (p : PP Unit) (e i : ℕ) := p.holds (i+2) (fun _ => e)

theorem tracks_system (g : System m) (e : ℕ) :
    Tracks (spectrum (Compile.template g) e) (Domain g e) := by
  intro n
  filter_upwards [fits_eventually g e n] with i hi hn
  unfold spectrum
  constructor
  · intro hp
    obtain ⟨l,hl,hf⟩ := Compile.sound g (i+2) e (by omega) hp
    have he := ((select_iff i l).mp hl).symm.trans hn
    exact hi.mp (he ▸ hf)
  · intro hd
    exact Compile.complete g (i+2) e (by omega) ⟨n,(select_iff i n).mpr hn,hi.mpr hd⟩

/-- Density and both endpoints, uniformly in e. -/
theorem one_valuation_density (g : System m) :
    ∃ p : PP Unit, p.countV = 1 ∧ ∀ e,
      Tendsto (share (spectrum p e)) atTop (𝓝 (density (Domain g e))) ∧
      (density (Domain g e) = 1 ↔ ∀ n, Domain g e n) ∧
      (density (Domain g e) = 0 ↔ ∀ n, ¬ Domain g e n) :=
  ⟨Compile.template g, Compile.template_count g, fun e =>
    ⟨density_transfer (tracks_system g e), density_one _, density_zero _⟩⟩

#print axioms complementary
#print axioms truncation
#print axioms missing_iff
#print axioms density_one
#print axioms density_zero
#print axioms density_transfer
#print axioms tracks_system
#print axioms one_valuation_density

end
end RadixRows
