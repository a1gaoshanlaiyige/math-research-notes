import ArithmeticCertificate

/-!
# Closing all but one variable in a flat primitive positive formula

Only the names occurring in the body need auxiliary slots. Repeated names
may allocate unused slots. Each variable is bound consistently.
-/

namespace OneValuation.Flat
namespace Unary

variable {α β γ : Type}

def names (proj : α → List β) : Atom α → List β
  | .zero x | .one x => proj x
  | .eq x y | .radix x y | .val x y => proj x ++ proj y
  | .add x y z => proj x ++ proj y ++ proj z

def freeName : (α ⊕ β) → List α
  | .inl x => [x]
  | .inr _ => []

def used (p : PP α) : List α := p.body.flatMap (names freeName)

private theorem local_atom (B : Nat) (ρ σ : α → Nat) (τ : β → Nat) (a : Atom (α ⊕ β))
    (h : ∀ x ∈ names freeName a, ρ x = σ x) :
    a.holds B (Sum.elim ρ τ) ↔ a.holds B (Sum.elim σ τ) := by
  have eq (y : α ⊕ β) (hy : ∀ x ∈ freeName y, ρ x = σ x) :
      Sum.elim ρ τ y = Sum.elim σ τ y := by
    cases y with
    | inl x => exact hy x (by simp [freeName])
    | inr => rfl
  cases a <;> simp only [names, List.forall_mem_append] at h <;>
    simp only [Atom.holds] <;>
    first | rw [eq _ h] | rw [eq _ h.1, eq _ h.2] | rw [eq _ h.1.1, eq _ h.1.2, eq _ h.2]

private theorem local_pp (B : Nat) (ρ σ : α → Nat) (p : PP α)
    (h : ∀ x ∈ used p, ρ x = σ x) : p.holds B ρ ↔ p.holds B σ := by
  apply exists_congr
  intro τ
  have aux (a : Atom (α ⊕ p.aux.Vars)) (ha : a ∈ p.body) :=
    local_atom B ρ σ τ a (fun x hx => h x (List.mem_flatMap.mpr ⟨a, ha, hx⟩))
  exact ⟨fun r a ha => (aux a ha).mp (r a ha), fun r a ha => (aux a ha).mpr (r a ha)⟩

def rename (f : α → β) (p : PP α) : PP β :=
  ⟨p.aux, p.body.map (Atom.rename (Sum.map f id))⟩

theorem rename_holds (f : α → β) (p : PP α) (B : Nat) (ρ : β → Nat) :
    (rename f p).holds B ρ ↔ p.holds B (ρ ∘ f) := by
  change (∃ σ : p.aux.Vars → Nat, run B (Sum.elim ρ σ) _) ↔ _
  apply exists_congr
  intro σ
  have map : Sum.elim ρ σ ∘ Sum.map f id = Sum.elim (ρ ∘ f) σ := by
    funext z; cases z <;> rfl
  have h (a : Atom (α ⊕ p.aux.Vars)) :
      (a.rename (Sum.map f id)).holds B (Sum.elim ρ σ) =
        a.holds B (Sum.elim ρ σ ∘ Sum.map f id) := by cases a <;> rfl
  simp only [run, rename, List.forall_mem_map, h, map]

theorem rename_count (f : α → β) (p : PP α) :
    (rename f p).countV = p.countV := by
  have h : Atom.isV ∘ Atom.rename (Sum.map f (id : p.aux.Vars → p.aux.Vars)) = Atom.isV :=
    by funext a; cases a <;> rfl
  simp only [PP.countV, rename, List.countP_map, h]

variable [DecidableEq α]

def fresh (x y : α) : Option α := if y = x then none else some y

def hide (x : α) (p : PP α) : PP α := bind (rename (fresh x) p)

def closeList (p : PP α) : List α → PP α
  | [] => p
  | x :: xs => hide x (closeList p xs)

theorem closeList_count (p : PP α) (xs : List α) : (closeList p xs).countV = p.countV := by
  induction xs with
  | nil => rfl
  | cons x xs ih => rw [closeList, hide, count_bind, rename_count, ih]

theorem closeList_holds (p : PP α) (xs : List α) (B : Nat) (ρ : α → Nat) :
    (closeList p xs).holds B ρ ↔
      ∃ σ, (∀ x, x ∉ xs → σ x = ρ x) ∧ p.holds B σ := by
  induction xs generalizing ρ with
  | nil =>
    refine ⟨fun h => ⟨ρ, fun _ _ => rfl, h⟩, ?_⟩
    rintro ⟨σ,h,e⟩
    exact (local_pp B σ ρ p (fun x _ => h x (by simp))).mp e
  | cons x xs ih =>
    simp only [closeList, hide, holds_bind, rename_holds, ih]
    constructor
    · rintro ⟨m,σ,h,e⟩
      refine ⟨σ, fun y hy => ?_, e⟩
      simp only [List.mem_cons, not_or] at hy
      rw [h y hy.2]
      simp [fresh, hy.1, extend]
    · rintro ⟨σ,h,e⟩
      refine ⟨σ x, σ, fun y hy => ?_, e⟩
      by_cases he : y = x
      · simp [he, fresh, extend]
      · simp [fresh, he, extend, h y (by simp [he,hy])]

def close (p : PP α) (d : α) : PP Unit :=
  rename (fun _ => ()) (closeList p ((used p).filter (· != d)))

theorem close_count (p : PP α) (d : α) : (close p d).countV = p.countV := by
  rw [close, rename_count, closeList_count]

theorem close_holds (p : PP α) (d : α) (B e : Nat) :
    (close p d).holds B (fun _ => e) ↔ ∃ σ : α → Nat, σ d = e ∧ p.holds B σ := by
  rw [close, rename_holds, closeList_holds]
  constructor
  · rintro ⟨σ,h,hp⟩
    exact ⟨σ, h d (by simp), hp⟩
  · rintro ⟨σ,h,hp⟩
    let τ := fun x => if x ∈ used p then σ x else e
    refine ⟨τ, ?_, (local_pp B σ τ p (fun x hx => by simp [τ, hx])).mp hp⟩
    intro x hx
    by_cases hm : x ∈ used p
    · have : x = d := by simpa [hm] using hx
      simp [τ, this, h]
    · simp [τ, hm]

#print axioms close_count
#print axioms close_holds

end Unary
end OneValuation.Flat
