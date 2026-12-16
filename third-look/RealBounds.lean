import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import LogBound

/-!
# Natural-logarithm lower bounds for BCK and BoolBCK

The finite instance theorem is BCK.Budget.all_large_strong from the companion
repository, revision fba399f. We use its prime model and its integer budgets.
The extremal functions and the two consequences are defined and proved below.
-/

open Filter Real
namespace BCK.Budget
open BCK.Finite

/-- Removing the two integer roundings costs additive constants.
Both inequalities avoid division. -/
private theorem round_logs {n : ℕ} (hn : n ≠ 0) (hL : n.log2 ≠ 0) :
    log n - log 2 ≤ (n.log2 : ℝ) * log 2 ∧
    ((n.log2.log2 : ℝ) + 5) * log 2 ≤ log (log n) + (5 * log 2 - log (log 2)) := by
  have hn' : 0 < (n : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hn
  have hL' : 0 < (n.log2 : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hL
  have hc : 0 < log 2 := log_pos one_lt_two
  have aux {m : ℕ} (hm : m ≠ 0) : (m.log2 : ℝ) * log 2 ≤ log m := by
    rw [← log_pow]
    apply log_le_log (pow_pos (by norm_num) _)
    exact_mod_cast Nat.log2_self_le hm
  constructor
  · have hi : (n : ℝ) ≤ 2 ^ (n.log2 + 1) := by
      exact_mod_cast (Nat.lt_log2_self (n := n)).le
    have h := log_le_log hn' hi
    rw [log_pow, Nat.cast_add, Nat.cast_one, add_mul, one_mul] at h
    linarith
  · have h := log_le_log (mul_pos hL' hc) (aux hn)
    rw [log_mul hL'.ne' hc.ne'] at h
    linarith [aux hL]

/-- Both satisfiable instances use the same budget n. -/
theorem natural_log_budget (n : ℕ) (hn : 2^12 ≤ n.log2) :
    ∃ t : ℕ, HasBCK n (3*t) ∧ HasBoolBCK n t ∧
      (n : ℝ) * (log n - log 2) ≤
        9 * t * (log (log n) + (5 * log 2 - log (log 2))) := by
  have hne : n ≠ 0 := by
    intro e
    rw [e] at hn
    exact (by decide : ¬ (2^12 ≤ (0:ℕ).log2)) hn
  obtain ⟨a,b⟩ := round_logs hne (by omega)
  obtain ⟨t,ht,hb,h⟩ := all_large_strong n hn
  refine ⟨t,ht,hb,?_⟩
  have cast : (n : ℝ) * n.log2 ≤ 9 * ((n.log2.log2 : ℝ) + 5) * t := by
    exact_mod_cast h
  calc
    _ ≤ (n : ℝ) * (n.log2 * log 2) :=
      mul_le_mul_of_nonneg_left a (Nat.cast_nonneg n)
    _ = ((n : ℝ) * n.log2) * log 2 := (mul_assoc ..).symm
    _ ≤ 9 * ((n.log2.log2 : ℝ) + 5) * t * log 2 :=
      mul_le_mul_of_nonneg_right cast (log_pos one_lt_two).le
    _ = (9 * t : ℝ) * (((n.log2.log2 : ℝ) + 5) * log 2) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left b (by positivity)

private theorem remove_constants {n t x y a k ε : ℝ}
    (hn : 0 ≤ n) (ht : 0 ≤ t) (hx : 0 < x) (hy : 0 < y) (hε : 0 < ε)
    (ha : a ≤ ε / 2 * x) (hk : k ≤ ε / 2 * y)
    (h : n * (x - a) ≤ 9 * t * (y + k)) :
    (1 / 3 - ε) * (n * x / y) ≤ 3 * t ∧
    (1 / 9 - ε) * (n * x / y) ≤ t := by
  have p : 0 ≤ n*x := mul_nonneg hn hx.le
  have h1 : (1 - ε/2) * (n*x) ≤ (1 + ε/2) * (9*t*y) := by
    calc
      _ = n * (x - ε/2 * x) := by ring
      _ ≤ n * (x-a) := mul_le_mul_of_nonneg_left (sub_le_sub_left ha _) hn
      _ ≤ 9 * t * (y + k) := h
      _ ≤ 9 * t * (y + ε/2 * y) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
      _ = _ := by ring
  have h2 : (1-ε) * (n*x) ≤ 9*t*y := by
    apply (mul_le_mul_iff_right₀ (show (0:ℝ) < 1 + ε/2 by linarith)).mp
    rw [← mul_assoc]
    exact le_trans (mul_le_mul_of_nonneg_right (by nlinarith [sq_nonneg ε]) p) h1
  have h3 := mul_nonneg hε.le p
  constructor
  · rw [← mul_div_assoc, div_le_iff₀ hy]
    linarith
  · rw [← mul_div_assoc, div_le_iff₀ hy]
    linarith

/-- For every positive error, both leading constants hold simultaneously
for every sufficiently large integer variable budget, using natural logs. -/
theorem simultaneous_lower_bounds (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ n : ℕ in atTop, ∃ t : ℕ, HasBCK n (3*t) ∧ HasBoolBCK n t ∧
      (1 / 3 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (3*t : ℝ) ∧
      (1 / 9 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (t : ℝ) := by
  have lx : Tendsto (fun n : ℕ => log n) atTop atTop :=
    tendsto_log_atTop.comp tendsto_natCast_atTop_atTop
  have ly : Tendsto (fun n : ℕ => log (log n)) atTop atTop := tendsto_log_atTop.comp lx
  have hd : 0 < ε/2 := by positivity
  filter_upwards [eventually_gt_atTop (0:ℕ), eventually_ge_atTop ((2:ℕ)^(2^12:ℕ)),
    lx.eventually (eventually_gt_atTop 0), ly.eventually (eventually_gt_atTop 0),
    lx.eventually (eventually_ge_atTop (log 2 / (ε/2))),
    ly.eventually (eventually_ge_atTop ((5 * log 2 - log (log 2)) / (ε/2)))]
    with n hn hlarge hx hy ha hk
  obtain ⟨t,hc,hb,h⟩ := natural_log_budget n ((Nat.le_log2 hn.ne').mpr hlarge)
  have a := (div_le_iff₀ hd).mp ha
  have k := (div_le_iff₀ hd).mp hk
  rw [mul_comm _ (ε/2)] at a k
  exact ⟨t,hc,hb,remove_constants (Nat.cast_nonneg n) (Nat.cast_nonneg t) hx hy hε a k h⟩

#print axioms natural_log_budget
#print axioms simultaneous_lower_bounds


/-! ## The extremum and two consequences

Here α is the set of possible clauses and β is the set of assignments.
A list may repeat clauses a priori. Private witnesses will preclude this.
-/

namespace Extremal
variable {α β : Type} {t : ℕ} {pass : α → β → Prop} {f : Fin t → α}

def Private (R : α → β → Prop) (g : Fin t → α) : Prop :=
  ∀ i, ∃ σ, ∀ j, R (g j) σ ↔ j ≠ i

theorem Private.injective (h : Private pass f) : Function.Injective f := by
  intro i j e
  obtain ⟨σ, hs⟩ := h i
  by_contra hne
  have a := (hs j).mpr (Ne.symm hne)
  rw [← e] at a
  exact (hs i).mp a rfl

def sizes (R : α → β → Prop) := {k : ℕ | ∃ g : Fin k → α, Private R g}

noncomputable def NRD (R : α → β → Prop) : ℕ := sSup (sizes R)

private theorem sizes_bounded [Fintype α] (R : α → β → Prop) :
    BddAbove (sizes R) := by
  refine ⟨Fintype.card α, ?_⟩
  rintro k ⟨g, hg⟩
  simpa only [Fintype.card_fin] using Fintype.card_le_of_injective g hg.injective

/-- The maximum is attained even when there are no available clauses. -/
theorem maximum [Fintype α] (R : α → β → Prop) : IsGreatest (sizes R) (NRD R) := by
  have ne : (sizes R).Nonempty :=
    ⟨0, Fin.elim0, fun i => Fin.elim0 i⟩
  exact ⟨Nat.sSup_mem ne (sizes_bounded R), fun _ hk => le_csSup (sizes_bounded R) hk⟩

def solutions (R : α → β → Prop) (g : Fin t → α) (k : ℕ) : Set β :=
  {σ | ∀ i, i.val < k → R (g i) σ}

/-- Every step removes a solution, also after an arbitrary reordering. -/
theorem Private.chain (h : Private pass f) (e : Equiv.Perm (Fin t)) (i : Fin t) :
    solutions pass (f ∘ e) (i.val + 1) ⊂ solutions pass (f ∘ e) i.val := by
  obtain ⟨σ, hs⟩ := h (e i)
  have sub : solutions pass (f ∘ e) (i.val + 1) ⊆ solutions pass (f ∘ e) i.val :=
    fun _ hv j hj => hv j (Nat.lt_succ_of_lt hj)
  refine (Set.ssubset_iff_of_subset sub).mpr
    ⟨σ, fun j hj => (hs (e j)).mpr (e.injective.ne (Fin.ne_of_val_ne (ne_of_lt hj))), ?_⟩
  exact fun hc => (hs (e i)).mp (hc i (Nat.lt_succ_self _)) rfl

/-- Satisfied weight of the complemented clauses. Removed clauses have weight zero. -/
noncomputable def cost (R : α → β → Prop) (g : Fin t → α) (w : Fin t → ℝ) (σ : β) : ℝ := by
  classical
  exact ∑ i, if R (g i) σ then 0 else w i

/-- The lower half of the relative-error condition alone forces full support. -/
theorem Private.full_support (h : Private pass f) (w : Fin t → ℝ)
    {δ : ℝ} (hd : δ < 1)
    (hw : ∀ σ, (1 - δ) * cost pass f (fun _ => 1) σ ≤ cost pass f w σ) :
    ∀ i, 0 < w i := by
  intro i
  obtain ⟨σ, hs⟩ := h i
  have value (v : Fin t → ℝ) : cost pass f v σ = v i := by
    unfold cost
    rw [Finset.sum_eq_single i]
    · exact if_neg (fun a => (hs i).mp a rfl)
    · exact fun j _ hj => if_pos ((hs j).mpr hj)
    · exact fun hu => (hu (Finset.mem_univ i)).elim
  have hσ := hw σ
  rw [value, value, mul_one] at hσ
  exact lt_of_lt_of_le (sub_pos.mpr hd) hσ

open BCK.Cycles BCK.Encoding

def colourPass (n : ℕ) (c : Colour → Fin n) (σ : Fin n → Colour) : Prop :=
  Good (σ (c 0)) (σ (c 1)) (σ (c 2))

def bitPass (n : ℕ) (c : Colour → Colour → Fin n) (σ : Fin n → Bool) : Prop :=
  BoolBCK (fun i j => σ (c i j))

/-- The two extremal functions use all ordered triples and all nine-input
clauses respectively, with repetitions of variables allowed. -/
theorem nrd_lower_bounds (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ n : ℕ in atTop,
      (1 / 3 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (NRD (colourPass n) : ℝ) ∧
      (1 / 9 - ε) * ((n : ℝ) * log n / log (log n)) ≤ (NRD (bitPass n) : ℝ) := by
  filter_upwards [simultaneous_lower_bounds ε hε] with n hn
  obtain ⟨t, ht, hb, a, b⟩ := hn
  have hc : 3 * t ≤ NRD (colourPass n) := (maximum (colourPass n)).2 (to_NR ht)
  have hd : t ≤ NRD (bitPass n) := (maximum (bitPass n)).2 (to_NRBits hb)
  have ca : (3*t : ℝ) ≤ NRD (colourPass n) := by exact_mod_cast hc
  have cb : (t : ℝ) ≤ NRD (bitPass n) := by exact_mod_cast hd
  exact ⟨a.trans ca, b.trans cb⟩

#print axioms Private.injective
#print axioms maximum
#print axioms Private.chain
#print axioms Private.full_support
#print axioms nrd_lower_bounds

end Extremal
end BCK.Budget
