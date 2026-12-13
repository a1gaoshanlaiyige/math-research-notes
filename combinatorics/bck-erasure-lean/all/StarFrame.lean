import StarColumn

/-!
# The data required of a near-complete star

The chart will be *proved*, not assumed. In particular this file
does not assume any accepted background row, any non-affine rank
bound, or any special form of the private failures. Only values of
actually used labels on the given witness list are constrained.
-/

namespace Erasure.Star

open P1.Spread
open P1 (Eight evaluate)
variable {n k h t : Nat} {m : Fin t → Mode}

def both (i j : Fin k) : Bits k := fun x => decide (x = i ∨ x = j)

/-- Data on private witnesses: all labels used in tests are read from
    the centre and the k paired arms, except possibly a common extra
    label. Repeated labels at any positions are allowed. A local
    extension property supplies each small partial word needed below.
    No preassignment is required outside this witness list. -/
structure Frame (T : Table n t m) (k h : Nat) where
  tag : Fin n → Tag k
  pay : ∀ x, tag x = none → 1 ≤ h
  z : Fin t → Bool
  bits : Fin t → Bits k
  e : Fin t → Bool
  word : ∀ i j x, x ∈ cols (T.c j) →
    T.w i x = project (tag x) (z i) (bits i) (e i)
  safe : List (Fin t)
  certify : ∀ x y z (i : Fin t), (∀ r, r ≠ i → Latin.one (T.w r x) (T.w r y) (T.w r z)) →
    ∀ r ∈ safe, Latin.one (T.w r x) (T.w r y) (T.w r z)
  reveal : ∀ b : Bits k, (b = origin ∨ ∃ i, b = single i) →
    ∀ arms : List (Fin k), arms.length ≤ 4 →
    ∀ ban : List (Fin t), ban.length+arms.length ≤ 4 →
    ∃ r ∈ safe, r ∉ ban ∧ z r = false ∧ ∀ x ∈ arms, bits r x = b x

open Latin

private theorem exactLines (x a s b y u w v : Bool)
    (ok : P1.Q (x,a,s,b,y,u,w,v)) :
    one x a s ∧ one b y u ∧ one x b w ∧ one a y v := by
  simp only [P1.Q,P1.P,P1.target,Prod.mk.injEq] at ok
  unfold one
  grind

private theorem changeLast {x y z : Bool} (h : one x y z) : one z x y := by
  unfold one at *
  omega

private theorem changeMiddle {x y z : Bool} (h : one x y z) : one y x z := by
  unfold one at *
  omega

private theorem throughQ {D : Type} (c : Eight D) (q : D) (hq : q ∈ cols c) :
    ∃ i ∈ cols c, ∃ j ∈ cols c, ∀ σ : D → Bool,
      P1.Q (evaluate σ c) → one (σ q) (σ i) (σ j) := by
  rcases c with ⟨x,a,s,b,y,u,w,v⟩
  have ok (σ : D → Bool) (h : P1.Q (evaluate σ (x,a,s,b,y,u,w,v))) :=
    exactLines (σ x) (σ a) (σ s) (σ b) (σ y) (σ u) (σ w) (σ v) h
  simp only [cols,List.mem_cons,List.not_mem_nil,or_false] at hq
  rcases hq with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact ⟨a,by simp [cols],s,by simp [cols],fun σ h => (ok σ h).1⟩
  · exact ⟨x,by simp [cols],s,by simp [cols],fun σ h => changeMiddle (ok σ h).1⟩
  · exact ⟨x,by simp [cols],a,by simp [cols],fun σ h => changeLast (ok σ h).1⟩
  · exact ⟨y,by simp [cols],u,by simp [cols],fun σ h => (ok σ h).2.1⟩
  · exact ⟨b,by simp [cols],u,by simp [cols],fun σ h => changeMiddle (ok σ h).2.1⟩
  · exact ⟨b,by simp [cols],y,by simp [cols],fun σ h => changeLast (ok σ h).2.1⟩
  · exact ⟨x,by simp [cols],b,by simp [cols],fun σ h => changeLast (ok σ h).2.2.1⟩
  · exact ⟨a,by simp [cols],y,by simp [cols],fun σ h => changeLast (ok σ h).2.2.2⟩

theorem through {D : Type} (m : Mode) (c : Eight D) (q : D) (hq : q ∈ cols c) :
    ∃ i ∈ cols c, ∃ j ∈ cols c, ∀ σ : D → Bool,
      accepts m (evaluate σ c) → one (σ q) (σ i) (σ j) := by
  have rev : base m (base m c) = c := by
    rcases c with ⟨x,a,s,b,y,u,w,v⟩
    unfold base
    split <;> rfl
  have hb : q ∈ cols (base m c) := cols_base m _ (show q ∈ cols (base m (base m c)) by rwa [rev])
  obtain ⟨i,hi,j,hj,ok⟩ := throughQ _ _ hb
  exact ⟨i,cols_base _ _ hi,j,cols_base _ _ hj,
    fun σ h => ok σ ((reduce _ _ _).mp h).1⟩

private theorem same_eval {D : Type} (c : Eight D) (a b : D → Bool)
    (h : ∀ x ∈ cols c, a x = b x) : evaluate a c = evaluate b c := by
  rcases c with ⟨x,y,z,w,r,s,t,u⟩
  simp only [evaluate,Prod.mk.injEq]
  repeat' first | constructor | exact h _ (by simp [cols])

theorem solve_eq : ∀ x y e : Bool, x.toNat+y.toNat+e.toNat = 1 → e = !(x || y) := by
  decide

variable {T : Table n t m}

/-- Outside skip, every witness agrees on used labels with one explicit
    rule for the spare. This still refers to the original table. -/
structure Trim (F : Frame T k h) where
  skip : List (Fin t)
  spared : ∀ r ∈ F.safe, r ∉ skip
  short : skip.length ≤ 1
  cost : skip.length ≤ h
  key : Rule k
  good : ∀ i, i ∉ skip → key.ok (F.z i) (F.bits i)
  fix : ∀ i, i ∉ skip → ∀ j x, x ∈ cols (T.c j) →
    T.w i x = read F.tag key (F.z i) (F.bits i) x

namespace Frame

variable (F : Frame T k h)

/-- A spare in a complete line is either forced zero (if repeated),
    or forced by the other two positions of that line. -/
theorem trim : Nonempty (Trim F) := by
  by_cases extra : ∃ j x, x ∈ cols (T.c j) ∧ F.tag x = none
  · obtain ⟨r,x,hx,he⟩ := extra
    obtain ⟨a,ha,b,hb,ok⟩ := through (m r) (T.c r) x hx
    let skip := if r ∈ F.safe then [] else [r]
    have law (i) (hi : i ∉ skip) : one (F.e i)
        (project (F.tag a) (F.z i) (F.bits i) (F.e i))
        (project (F.tag b) (F.z i) (F.bits i) (F.e i)) := by
      have original (j) (ne : j ≠ r) := ok (T.w j) ((T.law j r).mpr ne.symm)
      have hg : one (T.w i x) (T.w i a) (T.w i b) := by
        by_cases e : i=r
        · have sr : i ∈ F.safe := by
            apply Classical.byContradiction
            intro h
            subst i
            simp [skip,h] at hi
          exact F.certify x a b r original i sr
        exact original i e
      rw [F.word i r x hx,F.word i r a ha,F.word i r b hb,he] at hg
      exact hg
    have choose (u : Rule k) (good : ∀ i, i ∉ skip → u.ok (F.z i) (F.bits i))
        (same : ∀ i, i ∉ skip → F.e i = u.val (F.z i) (F.bits i)) : Nonempty (Trim F) := by
      refine ⟨skip,?_,?_,?_,u,good,?_⟩
      · intro j hj
        dsimp [skip]
        split <;> simp_all only [List.not_mem_nil, List.mem_singleton] <;> grind
      · unfold skip;split <;>simp
      · have := F.pay x he;unfold skip;split <;>simp_all
      intro i hi j x hx
      exact (F.word i j x hx).trans
        (congrArg (project (F.tag x) (F.z i) (F.bits i)) (same i hi))
    by_cases twice : F.tag a = none ∨ F.tag b = none
    · apply choose Rule.zero (fun _ _ => trivial)
      intro i hi
      have hh := law i hi
      change F.e i = false
      cases h₁ : F.e i
      · rfl
      rcases twice with e|e <;> simp [one,e,project,h₁] at hh <;> omega
    obtain ⟨u,hu⟩ := Option.ne_none_iff_exists'.mp (fun e => twice (Or.inl e))
    obtain ⟨v,hv⟩ := Option.ne_none_iff_exists'.mp (fun e => twice (Or.inr e))
    have one' (i) (hi : i ∉ skip) :
        one (u.val (F.z i) (F.bits i)) (v.val (F.z i) (F.bits i)) (F.e i) := by
      have hh := law i hi
      rw [hu,hv] at hh
      exact changeLast (changeLast hh)
    have eq (i) (hi : i ∉ skip) :
        F.e i = (Rule.wire u v).val (F.z i) (F.bits i) := solve_eq _ _ _ (one' i hi)
    apply choose (Rule.wire u v) _ eq
    intro i hi
    have hg := one' i hi
    rw [eq i hi] at hg
    exact hg
  refine ⟨[],by simp,by simp,by simp,Rule.zero,fun _ _ => trivial,?_⟩
  intro i _ j x hx
  rw [F.word i j x hx]
  unfold read
  cases eq : F.tag x with
  | none => exact (extra ⟨j,x,hx,eq⟩).elim
  | some _ => rfl

end Frame

namespace Trim

variable {F : Frame T k h} (U : Trim F)

def row (i : Fin t) : Fin n → Bool :=
  if i ∈ U.skip then T.w i else read F.tag U.key (F.z i) (F.bits i)

def adapted : Table n t m where
  c := T.c
  w := U.row
  law i j := by
    unfold row
    split
    · exact T.law i j
    next hi =>
      rw [← same_eval (T.c j) (T.w i) _ (U.fix i hi j)]
      exact T.law i j

theorem off {i} (hi : i ∉ U.skip) :
    U.adapted.w i = read F.tag U.key (F.z i) (F.bits i) := by
  simp [adapted,row,hi]

private def localRefs (q : Fin n → Tag k) (l : List (Fin n)) :=
  l.flatMap fun x => refs (q x)

set_option synthInstance.maxSize 2048 in
local instance : DecidableEq P1.Word := inferInstance

private theorem q_parts : ∀ x a s b y u w v : Bool,
    P1.Q (x,a,s,b,y,u,w,v) ↔
      (one x a s ∧ one b y u ∧ one x b w ∧ one a y v) ∧ ¬(s = true ∧ u = true) := by
  unfold one
  decide

private theorem q_local (F : Frame T k h) (i : Fin t) (c : Eight (Fin n)) (σ : Fin n → Bool)
    (inc : ∀ a ∈ cols c, a ∈ cols (T.c i))
    (regular : ∀ j, j ≠ i → P1.Q (evaluate (T.w j) c))
    (trip : ∀ x y z : Fin n, ∃ j ∈ F.safe, (x ∈ cols (T.c i) → T.w j x = σ x) ∧ (y ∈ cols (T.c i) → T.w j y = σ y) ∧ (z ∈ cols (T.c i) → T.w j z = σ z))
    (pair : ∀ x y : Fin n, ∃ j, j ≠ i ∧ (x ∈ cols (T.c i) → T.w j x = σ x) ∧ (y ∈ cols (T.c i) → T.w j y = σ y)) :
    P1.Q (evaluate σ c) := by
  rcases c with ⟨x,a,s,b,y,u,w,v⟩
  have good (j) (h : j ≠ i) := exactLines _ _ _ _ _ _ _ _ (regular j h)
  have through3 (l r d : Fin n) (mem : ∀ z ∈ [l,r,d], z ∈ cols (x,a,s,b,y,u,w,v)) (hl : ∀ j, j≠i → one (T.w j l) (T.w j r) (T.w j d)) :
      one (σ l) (σ r) (σ d) := by
    obtain ⟨j,hj,e,f,g⟩ := trip l r d
    rw [←e (inc _ (mem _ (by simp))),←f (inc _ (mem _ (by simp))),←g (inc _ (mem _ (by simp)))]
    exact F.certify l r d i hl j hj
  rw [P1.evaluate,q_parts]
  refine ⟨⟨through3 _ _ _ (by simp [cols] <;> grind) (fun _ h => (good _ h).1),through3 _ _ _ (by simp [cols] <;> grind) (fun _ h => (good _ h).2.1),
    through3 _ _ _ (by simp [cols] <;> grind) (fun _ h => (good _ h).2.2.1),through3 _ _ _ (by simp [cols] <;> grind) (fun _ h => (good _ h).2.2.2)⟩,?_⟩
  obtain ⟨j,hj,e,f⟩ := pair s u
  rw [←e (inc _ (by simp [cols])),←f (inc _ (by simp [cols]))]
  exact ((q_parts _ _ _ _ _ _ _ _).mp (regular j hj)).2

private def pins (q : Fin n → Tag k) (r : Rule k) (x y z : Fin n) :=
  let l := localRefs q [x,y,z]
  if (q x).isSome && (q y).isSome && (q z).isSome then l else r.refs ++ l

private theorem pins_size (q : Fin n → Tag k) (r : Rule k) (x y z : Fin n) :
    (pins q r x y z).length ≤ 4 := by
  have sr := r.size
  have sx := refs_size (q x)
  have sy := refs_size (q y)
  have sz := refs_size (q z)
  simp only [pins,localRefs,List.flatMap_cons,List.flatMap_nil,List.append_nil]
  split
  · rw [List.length_append,List.length_append]
    omega
  next h =>
    rw [List.length_append,List.length_append,List.length_append]
    have : q x = none ∨ q y = none ∨ q z = none := by
      cases hx : q x <;> cases hy : q y <;> cases hz : q z <;> simp_all
    rcases this with e|e|e <;> rw [e,show refs (none : Tag k) = [] by rfl,List.length_nil] <;> omega

private theorem pins_copy (q : Fin n → Tag k) (r : Rule k) (x y z : Fin n) {v b : Bits k}
    (eq : ∀ i ∈ pins q r x y z, v i = b i) :
    ∀ a ∈ [x,y,z], read q r false v a = read q r false b a := by
  intro a ha
  have refs_eq : ∀ i ∈ refs (q a), v i = b i := by
    intro i hi
    have h : i ∈ localRefs q [x,y,z] := List.mem_flatMap.mpr ⟨a,ha,hi⟩
    apply eq
    simp only [pins]
    split
    · exact h
    exact List.mem_append.mpr (.inr h)
  cases h : q a with
  | some arm =>
    rw [h] at refs_eq
    simp only [read,h,project]
    exact arm.copy refs_eq
  | none =>
    apply read_copy q r _ refs_eq
    apply (r.copy _).1
    intro i hi
    apply eq
    have e : ((q x).isSome && (q y).isSome && (q z).isSome) = false := by
      simp at ha
      rcases ha with rfl|rfl|rfl <;> simp [h]
    simp only [pins,e,Bool.false_eq_true,if_false]
    exact List.mem_append.mpr (.inl hi)

/-- Every prescribed test accepts the synthetic origin and all
    synthetic singleton rows. Each of the four lines and the illegal product is tested
    separately, so four pins suffice even with the extra label. -/
theorem seed (b : Bits k) (hb : b = origin ∨ ∃ i, b = single i) :
    U.key.ok false b ∧ U.adapted.Pass (read F.tag U.key false b) := by
  have good : U.key.ok false b := by
    obtain ⟨r,hr,_,hz,hcopy⟩ := F.reveal b hb U.key.refs
      (Nat.le_trans U.key.size (by decide)) [] (by have := U.key.size;simp;omega)
    have ok := U.good r (U.spared r hr)
    rw [hz] at ok
    exact (U.key.copy hcopy).2.mp ok
  refine ⟨good,?_⟩
  intro i
  let σ := read F.tag U.key false b
  have recover (x y z : Fin n) (ban : List (Fin t)) (small : ban.length+(pins F.tag U.key x y z).length ≤ 4) :
      ∃ j ∈ F.safe, j ∉ ban ∧ (x ∈ cols (T.c i) → T.w j x = σ x) ∧ (y ∈ cols (T.c i) → T.w j y = σ y) ∧ (z ∈ cols (T.c i) → T.w j z = σ z) := by
    obtain ⟨j,hj,notin,hz,eq⟩ := F.reveal b hb (pins F.tag U.key x y z) (pins_size _ _ _ _ _) ban small
    have cmp (a : Fin n) (ha : a ∈ [x,y,z]) : (a ∈ cols (T.c i) → T.w j a = σ a) := by
      intro m
      rw [U.fix j (U.spared j hj) i a m,hz]
      exact pins_copy _ _ _ _ _ eq a ha
    exact ⟨j,hj,notin,cmp _ (by simp),cmp _ (by simp),cmp _ (by simp)⟩
  have trip (x y z : Fin n) : ∃ j ∈ F.safe, (x ∈ cols (T.c i) → T.w j x = σ x) ∧ (y ∈ cols (T.c i) → T.w j y = σ y) ∧ (z ∈ cols (T.c i) → T.w j z = σ z) := by
    obtain ⟨j,hj,_,r⟩ := recover x y z [] (by simpa using pins_size F.tag U.key x y z)
    exact ⟨j,hj,r⟩
  have pair (x y : Fin n) : ∃ j, j≠i ∧ (x ∈ cols (T.c i) → T.w j x = σ x) ∧ (y ∈ cols (T.c i) → T.w j y = σ y) := by
    obtain ⟨z,hz⟩ : ∃ z, (pins F.tag U.key x y z).length ≤ 3 := by
      have hx := refs_size (F.tag x)
      have hy := refs_size (F.tag y)
      have hz := U.key.size
      by_cases ex : F.tag x = none
      · refine ⟨x,?_⟩
        simp [pins,localRefs,ex,show refs (none : Tag k) = [] by rfl]
        omega
      by_cases ey : F.tag y = none
      · refine ⟨y,?_⟩
        simp [pins,localRefs,ey,show refs (none : Tag k) = [] by rfl]
        omega
      refine ⟨x,?_⟩
      have xx : (F.tag x).isSome = true := Option.isSome_iff_ne_none.mpr ex
      have yy : (F.tag y).isSome = true := Option.isSome_iff_ne_none.mpr ey
      simp [pins,localRefs,xx,yy]
      omega
    obtain ⟨j,_,hj,e,f,_⟩ := recover x y z [i] (by simp;omega)
    exact ⟨j,by simpa using hj,e,f⟩
  refine (reduce _ _ _).mpr ⟨q_local F i _ _ (fun x h => cols_base (m i) _ h) ?_ trip pair,?_⟩
  · exact fun j h => ((reduce _ _ _).mp ((T.law j i).mpr h.symm)).1
  by_cases a : (m i).restore = true
  · exact .inl a
  exact .inr (q_local F i _ _ (fun x h => cols_aux _ h) (fun j h => (((reduce _ _ _).mp ((T.law j i).mpr h.symm)).2.resolve_left a)) trip pair)

def chart : Chart U.adapted k h where
  skip := U.skip
  cost := U.cost
  top := F.z
  I i := support (F.bits i)
  O := read F.tag U.key false origin
  S a := read F.tag U.key false (single a)
  pass := (U.seed _ (Or.inl rfl)).2
  singles a := (U.seed _ (Or.inr ⟨a,rfl⟩)).2
  low i hi hz := by
    have ok := U.good i hi
    rw [hz] at ok
    rw [U.off hi,hz]
    exact read_low _ (U.seed _ (Or.inl rfl)).1
      (fun a => (U.seed _ (Or.inr ⟨a,rfl⟩)).1) ok
  high i hi hz := by
    rw [U.off hi,hz,read_high]
    exact read_compatible _ (U.seed _ (Or.inl rfl)).1
      (fun a => (U.seed _ (Or.inr ⟨a,rfl⟩)).1)
  same i j hi hj hz hz' := by
    rw [U.off hi,U.off hj,hz,hz',read_high,read_high _ _ (F.bits j)]

end Trim

/-- The private upper bound conditional on the star data. The
    existence of this structure in a large extremal table is a
    separate stability result, not a consequence formalized here. -/
theorem Frame.upper (F : Frame T k h) :
    t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  obtain ⟨U⟩ := F.trim
  exact U.chart.upper

/-- In the presence of the stated stability implication, this is
    the exact private criterion, with a prescribed mode at each row. -/
theorem private_iff (m : Fin t → Mode) (hk : 0 < k) (pay : 2*k+1+h ≤ n)
    (stability : Anchor.bin k ≤ t → Private n t m →
      ∃ T : Table n t m, Nonempty (Frame T k h)) :
    Private n t m ↔ t ≤ Anchor.bin k+h ∨ t = Anchor.bin k+h+1 ∧ countP1 m ≤ h+1 := by
  refine ⟨?_,attain m hk pay⟩
  intro hf
  by_cases light : t < Anchor.bin k
  · exact Or.inl (by omega)
  obtain ⟨_,⟨F⟩⟩ := stability (by omega) hf
  exact F.upper

end Erasure.Star

#print axioms Erasure.Star.Frame.reveal
#print axioms Erasure.Star.Frame.trim
#print axioms Erasure.Star.Trim.seed
#print axioms Erasure.Star.Frame.upper
#print axioms Erasure.Star.private_iff
