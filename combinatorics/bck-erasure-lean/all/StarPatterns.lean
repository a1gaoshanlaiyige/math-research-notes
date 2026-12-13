import StarSide

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r u : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}

/-- Any separating bit may also be read with the other sign. Only
the restricted rows u, not the full witness table, need this property. -/
structure Contrast (T : Table n t m) (X : Fin n → Prop) (u : List (Fin t)) : Prop where
  mark : ∀ i ∈ u, ∃ x, X x ∧ T.w i x = true
  separate : ∀ i ∈ u, ∀ j ∈ u, i ≠ j → ∃ x, X x ∧ T.w i x ≠ T.w j x
  neg : ∀ x, X x → ∃ y, X y ∧ ∀ i ∈ u, T.w i x = false ↔ T.w i y = true

variable {X₀ : Fin n → Prop}
namespace Contrast

theorem sub (h : Contrast T X₀ u) (a : s ⊆ u) : Contrast T X₀ s := by
  refine ⟨fun _ i => h.mark _ (a i),fun _ i _ j => h.separate _ (a i) _ (a j),?_⟩
  intro x hx
  obtain ⟨y,hy,p⟩ := h.neg x hx
  exact ⟨_,hy,fun _ i => p _ (a i)⟩

theorem smaller (h : Contrast T X₀ u) (nd : u.Nodup) (pos : 0 < u.length) :
    ∃ x, X₀ x ∧ ∃ l : List (Fin t), l.Nodup ∧ 0 < l.length ∧
      (2*l.length ≤ u.length ∨ l.length ≤ 1) ∧
      ∀ i, i ∈ l ↔ i ∈ u ∧ T.w i x = true := by
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos pos
  by_cases all : ∀ j ∈ u, i = j
  · obtain ⟨x,hx,a⟩ := h.mark _ hi
    refine ⟨_,hx,u,nd,pos,.inr (size_of_subset (r:=[i]) nd (fun j hj => ?_)),?_⟩
    · exact List.mem_singleton.mpr (all j hj).symm
    intro j
    exact ⟨fun hj => ⟨hj,all j hj ▸ a⟩,And.left⟩
  simp only [Classical.not_forall] at all
  obtain ⟨j,hj,ne⟩ := all
  obtain ⟨x,hx,diff⟩ := h.separate _ hi _ hj ne
  obtain ⟨y,hy,flip⟩ := h.neg _ hx
  let a := u.filter (fun i => T.w i x)
  let b := u.filter (fun i => !(T.w i x))
  have ha (l) : l ∈ a ↔ l ∈ u ∧ T.w l x = true := List.mem_filter
  have hb (l) : l ∈ b ↔ l ∈ u ∧ T.w l x = false := by simp [b]
  have both : 0 < a.length ∧ 0 < b.length := by
    cases u₁ : T.w i x <;> cases u₂ : T.w j x <;> try exact False.elim (diff (u₁.trans u₂.symm))
    · exact ⟨List.length_pos_of_mem ((ha _).mpr ⟨hj,u₂⟩),List.length_pos_of_mem ((hb _).mpr ⟨hi,u₁⟩)⟩
    exact ⟨List.length_pos_of_mem ((ha _).mpr ⟨hi,u₁⟩),List.length_pos_of_mem ((hb _).mpr ⟨hj,u₂⟩)⟩
  have len : a.length+b.length = u.length := filter_split u (fun i => T.w i x)
  by_cases q : a.length ≤ b.length
  · exact ⟨_,hx,a,List.filter_sublist.nodup nd,both.1,.inl (by omega),ha⟩
  refine ⟨_,hy,b,List.filter_sublist.nodup nd,both.2,.inl (by omega),?_⟩
  intro l
  rw [hb]
  exact and_congr_right (flip _)

/-- A first split leaves at most three rows on the small side.
A second split isolates an entire row by a positive quadratic. -/
theorem isolate (h : Contrast T X₀ u) (nd : u.Nodup) (pos : 0 < u.length) (small : u.length ≤ 7) :
    ∃ i ∈ u, ∃ x, X₀ x ∧ ∃ y, X₀ y ∧ T.w i x = true ∧ T.w i y = true ∧
      ∀ j ∈ u, T.w j x = true ∧ T.w j y = true → j = i := by
  obtain ⟨x,hx,l,nd₁,p₁,b₁,w₁⟩ := h.smaller nd pos
  have s₁ : l ⊆ u := fun _ i => ((w₁ _).mp i).1
  obtain ⟨y,hy,r,nd₂,p₂,b₂,w₂⟩ := (h.sub s₁).smaller nd₁ p₁
  obtain ⟨i,hi⟩ := List.exists_mem_of_length_pos p₂
  obtain ⟨il,iy⟩ := (w₂ i).mp hi
  refine ⟨_,s₁ il,_,hx,_,hy,((w₁ _).mp il).2,iy,?_⟩
  intro j hj a
  have jr := (w₂ j).mpr ⟨(w₁ j).mpr ⟨hj,a.1⟩,a.2⟩
  apply Classical.byContradiction
  intro ne
  have c : 2 ≤ r.length := size_of_subset (l:=[j,i]) (by simp [ne]) (by simp [jr,hi])
  omega

def Step (T : Table n t m) (X : Fin n → Prop) (u : List (Fin t)) :=
    ∀ i : Fin u.length, ∃ x, X x ∧ ∃ y, X y ∧ T.w (u.get i) x = true ∧ T.w (u.get i) y = true ∧
      ∀ j : Fin u.length, i < j → ¬(T.w (u.get j) x = true ∧ T.w (u.get j) y = true)

theorem order {u : List (Fin t)} (h : Contrast T X₀ u) (nd : u.Nodup) (small : u.length ≤ 7) :
    ∃ l : List (Fin t), l ⊆ u ∧ l.length = u.length ∧ Step T X₀ l := by
  by_cases pos : 0 < u.length
  · obtain ⟨i,hi,x,hx,y,hy,a,b,p⟩ := h.isolate nd pos small
    let v := u.erase i
    have sv : v ⊆ u := List.erase_subset
    have len : v.length = u.length-1 := List.length_erase_of_mem hi
    obtain ⟨l,sl,ll,st⟩ := order (h.sub sv) (nd.erase i) (by omega)
    refine ⟨i::l,List.cons_subset.mpr ⟨hi,sl.trans sv⟩,by rw [List.length_cons];omega,?_⟩
    intro r
    cases r using Fin.cases with
    | zero =>
      refine ⟨_,hx,_,hy,a,b,?_⟩
      intro j
      cases j using Fin.cases with
      | zero => exact fun lt => False.elim (Nat.lt_irrefl _ lt)
      | succ j =>
        have jm := sl (List.get_mem l j)
        intro _ q
        have ti : i ∈ v := by rw [← p _ (sv jm) q]; exact jm
        exact nd.not_mem_erase ti
    | succ r =>
      obtain ⟨x,hx,y,hy,a,b,w⟩ := st r
      refine ⟨_,hx,_,hy,a,b,?_⟩
      intro j
      cases j using Fin.cases with
      | zero => exact fun lt => False.elim (Nat.not_lt_zero _ lt)
      | succ j => exact fun lt => w j (Nat.lt_of_succ_lt_succ lt)
  exact ⟨[],by simp,by simp;omega,by intro i;exact Fin.elim0 i⟩
termination_by u.length
decreasing_by rw [List.length_erase_of_mem hi]; omega


theorem attach (st : Step T X₀ u) (nd : r.Nodup)
    (inside : ∀ i ∈ r, LocalRow T V i) (part : ∀ x, X₀ x → x ∈ V)
    (off : ∀ j ∈ u, j ∉ r) : Step T (fun x => x ∈ V) (r++u) := by
  induction r with
  | nil =>
    rw [List.nil_append]
    intro i
    obtain ⟨x,hx,y,hy,w⟩ := st i
    exact ⟨x,part _ hx,y,part _ hy,w⟩
  | cons i r ih =>
    rw [List.cons_append]
    have a := ih (List.nodup_cons.mp nd).2 (fun _ h => inside _ (List.mem_cons_of_mem _ h))
      (fun _ h g => off _ h (List.mem_cons_of_mem _ g))
    have miss : i ∉ r++u := fun q => (List.mem_append.mp q).elim (List.nodup_cons.mp nd).1
      (fun h => off i h List.mem_cons_self)
    intro j
    cases j using Fin.cases with
    | zero =>
      obtain ⟨x,hx,y,hy,p⟩ := inside _ List.mem_cons_self
      refine ⟨x,hx,y,hy,((p i).mpr rfl).1,((p i).mpr rfl).2,?_⟩
      intro l
      cases l using Fin.cases with
      | zero => exact fun lt => False.elim (Nat.lt_irrefl _ lt)
      | succ l =>
        intro _ q
        have eq : (r++u).get l = i := (p _).mp q
        exact miss (eq ▸ List.get_mem (r++u) l)
    | succ j =>
      obtain ⟨x,hx,y,hy,b,c,d⟩ := a j
      refine ⟨x,hx,y,hy,b,c,?_⟩
      intro l
      cases l using Fin.cases with
      | zero => exact fun lt => False.elim (Nat.not_lt_zero _ lt)
      | succ l => exact fun lt => d l (Nat.lt_of_succ_lt_succ lt)

theorem count (h : Contrast T X₀ u) (nd : u.Nodup)
    (block : Block T (List.finRange t) V d) (nr : r.Nodup)
    (inside : ∀ i ∈ r, LocalRow T V i) (part : ∀ x, X₀ x → x ∈ V)
    (off : ∀ i ∈ u, i ∉ r) :
    r.length + min 7 u.length ≤ d+1 := by
  have sub : u.take 7 ⊆ u := List.take_subset _ _
  obtain ⟨l,sl,ll,st⟩ := (h.sub sub).order nd.take (by rw [List.length_take];omega)
  have p := block.ordered (r++l).length (r++l).get (attach st nr inside part (fun _ h => off _ (sub (sl h))))
  rw [List.length_append,ll,List.length_take] at p
  exact p

end Contrast
end Erasure.Star
