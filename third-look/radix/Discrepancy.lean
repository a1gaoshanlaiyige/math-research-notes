import RadixDensity

/-!
# An effective estimate once a finite set of positive answers is known

In the first N places there are k full rows. After M initial exceptions
suppose labels less than m are classified correctly. No bound is assumed
on the time at which such an M can be found.
-/

namespace RadixRows
open Finset
open scoped Classical
noncomputable section

theorem point_error (n N k : ℕ) (hk : tri k ≤ N) (hl : N < tri (k+1)) :
    |total (fun i => label i = n) N - N * weight n| ≤ 4 * (k : ℝ) := by
  obtain ⟨a,b⟩ := abs_sub_le_iff.mp (prefix_error n N k hk hl)
  obtain ⟨c,d⟩ := abs_sub_le_iff.mp (prefix_error (n+1) N k hk hl)
  rw [count_label, weight, mul_sub, abs_sub_le_iff]
  constructor <;> linarith

def initial (W : ℕ → Prop) (m i : ℕ) := label i < m ∧ W (label i)

private theorem initial_count (W : ℕ → Prop) (m N : ℕ) :
    total (initial W m) N =
      ∑ n ∈ range m, if W n then total (fun i => label i = n) N else 0 := by
  have h (n : ℕ) : (if W n then total (fun i => label i = n) N else 0) =
      ∑ i ∈ range N, if label i = n then bit (W n) else 0 := by
    by_cases he : W n
    · rw [if_pos he, total]
      apply sum_congr rfl
      intro i _
      by_cases hi : label i = n <;> simp [bit,he,hi]
    · simp [bit,he]
  simp_rw [h]
  rw [sum_comm,total]
  apply sum_congr rfl
  intro i _
  rw [sum_ite_eq]
  by_cases hi : label i < m <;> simp [initial,bit,hi]

private theorem initial_error (W : ℕ → Prop) (m N k : ℕ)
    (hk : tri k ≤ N) (hl : N < tri (k+1)) :
    |total (initial W m) N - N * ∑ n ∈ range m, mass W n| ≤ 4 * m * (k : ℝ) := by
  rw [initial_count, mul_sum, ← sum_sub_distrib]
  apply (abs_sum_le_sum_abs ..).trans
  have he (n : ℕ) :
      |(if W n then total (fun i => label i = n) N else 0) - N * mass W n| ≤ 4 * (k:ℝ) := by
    by_cases h : W n
    · simpa [mass,h] using point_error n N k hk hl
    · simp [mass,h]
  apply (sum_le_sum (fun i _ => he i)).trans
  rw [sum_const, card_range, nsmul_eq_mul]
  exact le_of_eq (by ring)

private theorem first_exceptions (M N : ℕ) : total (fun i => i < M) N ≤ M := by
  have h : (range N).filter (fun i => i < M) ⊆ range M :=
    fun _ hi => mem_range.mpr (mem_filter.mp hi).2
  have he : total (fun i => i < M) N = (#{i ∈ range N | i < M} : ℝ) := by
    unfold total bit
    convert (sum_boole (R := ℝ) (fun i => i < M) (range N)) using 3
  rw [he]
  exact_mod_cast (card_le_card h).trans (card_range M).le

theorem cutoff_error (P W : ℕ → Prop) (m M N k : ℕ)
    (correct : ∀ i, M ≤ i → label i < m → (P i ↔ W (label i)))
    (hk : tri k ≤ N) (hl : N < tri (k+1)) :
    |total P N - N * density W| ≤
      M + (4 * (m:ℝ) + 2) * k + N * tail m := by
  have a : total (initial W m) N ≤ total P N + total (fun i => i < M) N := by
    unfold total
    rw [← sum_add_distrib]
    apply sum_le_sum
    intro i _
    by_cases hi : i < M
    · simpa [bit,hi] using (bit_le (initial W m i)).trans
        (le_add_of_nonneg_left (bit_nonneg (P i)))
    by_cases hj : label i < m
    · simp [initial,hj,hi,← correct i (by omega) hj,bit]
    · simpa [bit,initial,hj,hi] using bit_nonneg (P i)
  have b : total P N ≤ total (initial W m) N + total (fun i => i < M) N +
      total (fun i => m ≤ label i) N := by
    unfold total
    rw [← sum_add_distrib, ← sum_add_distrib]
    apply sum_le_sum
    intro i _
    by_cases hi : i < M
    · have eq : bit (i < M) = 1 := by simp [bit,hi]
      linarith [bit_le (P i), bit_nonneg (initial W m i), bit_nonneg (m ≤ label i)]
    by_cases hj : label i < m
    · simp [initial,hj,hi,← correct i (by omega) hj,bit,not_le.mpr hj]
    · simpa [bit,initial,hj,hi,le_of_not_gt hj] using bit_le (P i)
  have exc := first_exceptions M N
  obtain ⟨a₀,b₀⟩ := abs_sub_le_iff.mp (initial_error W m N k hk hl)
  have c := (abs_sub_le_iff.mp (prefix_error m N k hk hl)).1
  obtain ⟨u,v⟩ := truncation W m
  have h₀ := mul_nonneg (Nat.cast_nonneg (α := ℝ) N) u
  have h₁ := mul_le_mul_of_nonneg_left v (Nat.cast_nonneg (α := ℝ) N)
  rw [abs_sub_le_iff]
  constructor <;> linarith

#print axioms point_error
#print axioms cutoff_error

end
end RadixRows
