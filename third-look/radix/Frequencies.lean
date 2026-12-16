import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Order
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import RowTemplate

/-!
# Exact frequencies in triangular rows

Index i = 0, 1, ... represents radix i + 2. The final prefix need not end
at a row boundary. All prefix lengths N and row indices k start at zero.
-/

namespace RadixRows
open Filter Finset Topology
open scoped Classical
noncomputable section

theorem mono_tri : StrictMono tri :=
  strictMono_nat_of_lt_succ (fun k => by rw [tri]; omega)

theorem locate (N : ℕ) : ∃ k, tri k ≤ N ∧ N < tri (k+1) := by
  have h : ∃ k, N < tri (k+1) := ⟨N, by have := tri_ge (N+1); omega⟩
  refine ⟨Nat.find h, ?_, Nat.find_spec h⟩
  match he : Nat.find h with
  | 0 => simp [tri]
  | k+1 =>
    exact le_of_not_gt (Nat.find_min h (m := k) (by omega))

private theorem same_row {k l N : ℕ} (hk : tri k ≤ N) (hk' : N < tri (k+1))
    (hl : tri l ≤ N) (hl' : N < tri (l+1)) : k = l := by
  rcases lt_trichotomy k l with h | h | h
  · exact ((mono_tri.monotone h).not_gt (hl.trans_lt hk')).elim
  · exact h
  · exact ((mono_tri.monotone h).not_gt (hk.trans_lt hl')).elim

theorem select_place {k i : ℕ} (hi : i < k+1) (n : ℕ) :
    Select (tri k+i+2) n ↔ (k+1)/(i+1)-1 = n := by
  have hdiv : 1 ≤ (k+1)/(i+1) := by
    rw [Nat.le_div_iff_mul_le (by omega), one_mul]
    omega
  constructor
  · rintro ⟨l,r,hr,hl,he,h⟩
    have e : l = k := same_row (N := tri k+i)
      (by omega) (by rw [tri]; omega) (by omega) (by rw [tri]; omega)
    subst l
    have eq : r = i+1 := by omega
    rw [eq] at h
    omega
  · exact fun h => ⟨k,i+1,by omega,by omega,by omega,by omega⟩

theorem selects (i : ℕ) : ∃! n, Select (i+2) n := by
  obtain ⟨k,hk,hl⟩ := locate i
  rw [tri] at hl
  obtain ⟨j,rfl⟩ := Nat.exists_eq_add_of_le hk
  have hj : j < k+1 := by omega
  exact ⟨_, (select_place hj _).mpr rfl, fun _ h => ((select_place hj _).mp h).symm⟩

def label (i : ℕ) : ℕ := (selects i).choose

theorem select_iff (i n : ℕ) : Select (i+2) n ↔ label i = n :=
  ⟨fun h => (selects i).unique (selects i).choose_spec.1 h,
   fun h => h ▸ (selects i).choose_spec.1⟩

theorem label_place {k i : ℕ} (h : i < k+1) :
    label (tri k + i) = (k+1)/(i+1)-1 :=
  (select_iff _ _).mp ((select_place h _).mpr rfl)

def bit (P : Prop) : ℝ := if P then 1 else 0

theorem bit_nonneg (P : Prop) : 0 ≤ bit P := by unfold bit; split <;> norm_num
theorem bit_le (P : Prop) : bit P ≤ 1 := by unfold bit; split <;> norm_num

def total (P : ℕ → Prop) (N : ℕ) : ℝ := ∑ i ∈ range N, bit (P i)
def share (P : ℕ → Prop) (N : ℕ) : ℝ := total P N / N

theorem tail_count (k n : ℕ) :
    (∑ i ∈ range (k+1), bit (n ≤ label (tri k + i))) = (((k+1)/(n+1) : ℕ) : ℝ) := by
  let d := (k+1)/(n+1)
  have h (i : ℕ) (hi : i < k+1) : n ≤ label (tri k + i) ↔ i < d := by
    rw [label_place hi]
    have hp : 1 ≤ (k+1)/(i+1) := by
      rw [Nat.le_div_iff_mul_le (by omega), one_mul]
      omega
    have ha : n+1 ≤ (k+1)/(i+1) ↔ i+1 ≤ d := by
      unfold d
      rw [Nat.le_div_iff_mul_le (by omega), Nat.le_div_iff_mul_le (by omega), mul_comm]
    omega
  have hf : (range (k+1)).filter (fun i => n ≤ label (tri k+i)) = range d := by
    ext i
    simp only [mem_filter, mem_range]
    have hd : d ≤ k+1 := Nat.div_le_self _ _
    exact ⟨fun ⟨hi,hn⟩ => (h i hi).mp hn,
      fun hi => ⟨by omega,(h i (by omega)).mpr hi⟩⟩
  unfold bit
  convert (sum_boole (R := ℝ) (fun i => n ≤ label (tri k+i)) (range (k+1))).trans
    (show ((#{i ∈ range (k+1) | n ≤ label (tri k+i)}) : ℝ) = (d : ℝ) by rw [hf,card_range])
    using 3


def tail (n : ℕ) : ℝ := 1 / ((n : ℝ) + 1)
def weight (n : ℕ) := tail n - tail (n+1)

theorem tail_pos (n : ℕ) : 0 < tail n := by unfold tail; positivity
theorem tail_le (n : ℕ) : tail n ≤ 1 := by
  rw [tail, div_le_iff₀ (by positivity), one_mul]
  exact le_add_of_nonneg_left (Nat.cast_nonneg _)

theorem weight_pos (n : ℕ) : 0 < weight n := by
  unfold weight tail
  apply sub_pos.mpr
  apply one_div_lt_one_div_of_lt (by positivity)
  simp

private theorem floor_error (m n : ℕ) :
    |((m/(n+1) : ℕ) : ℝ) - m * tail n| ≤ 1 := by
  let d := m/(n+1)
  have a : d * (n+1) ≤ m := Nat.div_mul_le_self _ _
  have b : m < (d+1) * (n+1) :=
    (Nat.div_lt_iff_lt_mul (by omega)).mp (Nat.lt_succ_self _)
  have h₁ : (d : ℝ) * (n+1) ≤ m := by exact_mod_cast a
  have h₂ : (m : ℝ) < (d+1 : ℝ) * (n+1) := by exact_mod_cast b
  rw [tail, ← mul_div_assoc, mul_one, abs_sub_le_iff]
  have h₃ := (le_div_iff₀ (show (0:ℝ)<n+1 by positivity)).mpr h₁
  have h₄ := (div_lt_iff₀ (show (0:ℝ)<n+1 by positivity)).mpr h₂
  change (d : ℝ) - m / ((n : ℝ)+1) ≤ 1 ∧ m / ((n : ℝ)+1) - (d : ℝ) ≤ 1
  constructor <;> linarith

theorem full_rows (k n : ℕ) :
    |total (fun i => n ≤ label i) (tri k) - (tri k : ℝ) * tail n| ≤ k := by
  induction k with
  | zero => simp [tri, total]
  | succ k ih =>
    have h : total (fun i => n ≤ label i) (tri (k+1)) =
        total (fun i => n ≤ label i) (tri k) + (((k+1)/(n+1) : ℕ) : ℝ) := by
      rw [tri, total, sum_range_add, total, tail_count]
    rw [h, tri, Nat.cast_add, add_mul, add_sub_add_comm, Nat.cast_add, Nat.cast_one]
    apply (abs_add_le ..).trans
    exact add_le_add ih (by simpa only [Nat.cast_add, Nat.cast_one] using floor_error (k+1) n)

theorem total_inc (P : ℕ → Prop) (a b : ℕ) :
    0 ≤ total P (a+b) - total P a ∧ total P (a+b) - total P a ≤ b := by
  simp only [total, sum_range_add, add_sub_cancel_left]
  exact ⟨sum_nonneg (fun _ _ => bit_nonneg _),
    (sum_le_sum (fun _ _ => bit_le _)).trans (by simp)⟩

/-- At most k units of rounding error and k places in the unfinished row. -/
theorem prefix_error (n N k : ℕ) (h : tri k ≤ N) (h' : N < tri (k+1)) :
    |total (fun i => n ≤ label i) N - N * tail n| ≤ 2 * (k : ℝ) := by
  obtain ⟨s,rfl⟩ := Nat.exists_eq_add_of_le h
  rw [tri] at h'
  have hs : (s : ℝ) ≤ k := by exact_mod_cast (show s ≤ k by omega)
  have hl := mul_nonneg (Nat.cast_nonneg (α := ℝ) s) (tail_pos n).le
  have hu := mul_le_of_le_one_right (Nat.cast_nonneg (α := ℝ) s) (tail_le n)
  obtain ⟨a,b⟩ := total_inc (fun i => n ≤ label i) (tri k) s
  obtain ⟨c,d⟩ := abs_sub_le_iff.mp (full_rows k n)
  rw [Nat.cast_add, add_mul, abs_sub_le_iff]
  constructor <;> linarith

theorem tail_limit (n : ℕ) :
    Tendsto (share (fun i => n ≤ label i)) atTop (𝓝 (tail n)) := by
  refine Metric.tendsto_atTop.mpr ?_
  intro ε hε
  obtain ⟨m,hm⟩ := exists_nat_gt (4 / ε)
  refine ⟨tri m, fun N hN => ?_⟩
  obtain ⟨k,h,h'⟩ := locate N
  have hk : m ≤ k := Nat.le_of_lt_succ (mono_tri.lt_iff_lt.mp (hN.trans_lt h'))
  have hx : 4 < (k : ℝ) * ε := (div_lt_iff₀ hε).mp (hm.trans_le (by exact_mod_cast hk))
  have kp : 0 < (k : ℝ) := (by positivity : (0:ℝ) < 4 / ε).trans
      (hm.trans_le (by exact_mod_cast hk))
  have np : 0 < (N : ℝ) := kp.trans_le (by exact_mod_cast (tri_ge k).trans h)
  have ht : 2*(tri k : ℝ) = k*(k+1) := by exact_mod_cast double_tri k
  have hk2 : (k : ℝ) * k ≤ 2*N := by
    nlinarith [show (tri k : ℝ) ≤ N by exact_mod_cast h]
  rw [Real.dist_eq, share, div_sub' np.ne', abs_div, abs_of_pos np, div_lt_iff₀ np]
  apply (prefix_error n N k h h').trans_lt
  nlinarith [mul_lt_mul_of_pos_right hx kp, mul_le_mul_of_nonneg_right hk2 hε.le]


theorem count_label (n N : ℕ) :
    total (fun i => label i = n) N =
      total (fun i => n ≤ label i) N - total (fun i => n+1 ≤ label i) N := by
  unfold total
  rw [← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  rcases lt_trichotomy (label i) n with h | h | h
  · simp [bit,h.ne,not_le.mpr h,show ¬ n+1 ≤ label i by omega]
  · simp [bit,h]
  · simp [bit,h.ne',h.le,show n+1 ≤ label i by omega]

theorem point_limit (n : ℕ) :
    Tendsto (share (fun i => label i = n)) atTop (𝓝 (weight n)) := by
  have he : share (fun i => label i = n) =
      fun N => share (fun i => n ≤ label i) N - share (fun i => n+1 ≤ label i) N := by
    funext N
    rw [share, count_label, sub_div, share, share]
  rw [he]
  exact (tail_limit n).sub (tail_limit (n+1))

theorem weight_eq (n : ℕ) :
    weight n = 1 / (((n : ℝ)+1)*(n+2)) := by
  unfold weight tail
  push_cast
  rw [show (n : ℝ) + 1 + 1 = n+2 by ring]
  have ha : (0:ℝ) < n+1 := by positivity
  have hb : (0:ℝ) < n+2 := by positivity
  rw [div_sub_div _ _ ha.ne' hb.ne']
  ring

theorem sum_weights (m : ℕ) :
    ∑ n ∈ range m, weight n = 1 - tail m := by
  rw [show (∑ n ∈ range m, weight n) = tail 0 - tail m from sum_range_sub' tail m]
  simp [tail]

theorem has_sum_weights : HasSum weight 1 := by
  apply (hasSum_iff_tendsto_nat_of_nonneg (fun n => (weight_pos n).le) 1).mpr
  simp_rw [sum_weights]
  have h : Tendsto tail atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  simpa only [sub_zero] using (tendsto_const_nhds (x := (1:ℝ))).sub h

#print axioms selects
#print axioms tail_count
#print axioms prefix_error
#print axioms point_limit
#print axioms weight_eq
#print axioms has_sum_weights

end
end RadixRows
