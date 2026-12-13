import StarTrail

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

def Move (T : Table n t m) (U : List (Fin n)) (x a b : Fin n) :=
  ∃ w ∈ U, w ≠ x ∧ w ≠ b ∧ ∃ c ∈ U, Triple T a w c

def Tip (T : Table n t m) (U : List (Fin n)) (x a b : Fin n) :=
  ∀ y ∈ [a,b], ∀ w ∈ U, ∀ c ∈ U, Triple T y w c → w ∈ [x,a,b]

theorem Trail.terminal {H : List (Fin n)} {x a b : Fin n} (r : Trail T G H k) (u : Costly T G k) (sub : U ⊆ G)
    (hx : x ∈ H) (ux : x ∈ U) (ha : a ∈ U) (hb : b ∈ U) (l : Triple T x a b)
    (p : OpenAt T (List.finRange t) H a) :
    ∃ x ∈ U, ∃ a ∈ U, ∃ b ∈ U, Triple T x a b ∧ Tip T U x a b := by
  have small : H.length < k := by
    obtain ⟨F,_,cap⟩ := (r.more u hx (sub ha) l p).pad
    rw [List.length_cons] at cap
    omega
  by_cases go : Move T U x a b
  · obtain ⟨w,hw,nw,nb,c,hc,g⟩ := go
    exact Trail.terminal (r.more u hx (sub ha) l p) u sub List.mem_cons_self ha hw hc g
      (r.forced u hx (sub ha) (sub hb) l p (sub hw) (sub hc) g nw nb)
  by_cases back : Move T U x b a
  · obtain ⟨w,hw,nw,na,c,hc,g⟩ := back
    have opp : OpenAt T (List.finRange t) H b := by
      obtain ⟨f,hf,hz,ne⟩ := p
      refine ⟨_,hf,hz,?_⟩
      have eq := hf.sum l
      have fx := hz _ hx
      grind
    exact Trail.terminal (r.more u hx (sub hb) l.flip opp) u sub List.mem_cons_self hb hw hc g
      (r.forced u hx (sub hb) (sub ha) l.flip opp (sub hw) (sub hc) g nw na)
  refine ⟨_,ux,_,ha,_,hb,l,?_⟩
  intro y hy w hw c hc e
  apply Classical.byContradiction
  intro no
  simp at hy no
  rcases hy with rfl|rfl
  · exact go ⟨_,hw,no.1,no.2.2,_,hc,e⟩
  exact back ⟨_,hw,no.1,no.2.1,_,hc,e⟩
termination_by k - H.length
decreasing_by all_goals simp only [List.length_cons] <;> omega

theorem Tip.reduce (r : Tip T U x a b) (cc : Connected T U) (hx : x ∈ U)
    (ha : a ∈ U) (hb : b ∈ U) (xa : x ≠ a) (xb : x ≠ b) :
    Connected T (without U [a,b]) := by
  have rx := omitted.mpr (show x ∈ U ∧ x ∉ [a,b] from ⟨hx,by simp [xa,xb]⟩)
  refine ⟨omit_nd _ cc.nd,List.length_pos_of_mem rx,?_⟩
  intro Y _ sub pos out
  let R := keep U fun y => y ∈ Y ∨ (y ∈ [a,b] ∧ x ∈ Y)
  have nd : R.Nodup := List.filter_sublist.nodup cc.nd
  have su : R ⊆ U := List.filter_sublist.subset
  have yr : Y ⊆ R := fun _ hy => kept.mpr ⟨(omitted.mp (sub hy)).1,.inl hy⟩
  have extract : ∀ z ∈ R, z ∉ [a,b] → z ∈ Y := fun z hz h =>
    (kept.mp hz).2.resolve_right fun e => h e.1
  have no : ¬ U ⊆ R := fun h => out fun _ hu =>
    extract _ (h (omitted.mp hu).1) (omitted.mp hu).2
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos pos
  obtain ⟨u,hu,v,hv,nv,c,hc,e⟩ := cc.cross R nd su (List.length_pos_of_mem (yr hj)) no
  have tie (z) (hz : z ∈ [x,a,b]) : z ∈ R ↔ x ∈ Y := by
    rcases List.mem_cons.mp hz with rfl|h
    · exact ⟨fun p => extract _ p (omitted.mp rx).2,fun p => yr p⟩
    have zU : z ∈ U := by simp at h; grind
    exact ⟨fun p => ((kept.mp p).2.resolve_left (fun y => (omitted.mp (sub y)).2 h)).2,
      fun p => kept.mpr ⟨zU,.inr ⟨h,p⟩⟩⟩
  have diff : u ∈ [x,a,b] → v ∈ [x,a,b] → False :=
    fun p q => nv ((tie _ q).mpr ((tie _ p).mp hu))
  have nu : u ∉ [a,b] := fun h => diff (List.mem_cons_of_mem _ h) (r _ h _ hv _ hc e)
  have ng : v ∉ [a,b] := fun h => diff (r _ h _ (su hu) _ hc e.rotate.flip) (List.mem_cons_of_mem _ h)
  have nz : c ∉ [a,b] := fun h =>
    diff (r _ h _ (su hu) _ hv e.rotate.rotate) (r _ h _ hv _ (su hu) e.rotate.rotate.flip)
  exact ⟨_,extract _ hu nu,v,omitted.mpr ⟨hv,ng⟩,fun h => nv (yr h),c,omitted.mpr ⟨hc,nz⟩,e⟩

theorem Costly.odd_inside {U : List (Fin n)} (u : Costly T G k) (cc : Connected T U) (sub : U ⊆ G) :
    U.length % 2 = 1 := by
  obtain ⟨x,hx⟩ := List.exists_mem_of_length_pos cc.pos
  by_cases done : U ⊆ [x]
  · have h := size_of_subset cc.nd done
    simp at h
    have p := cc.pos
    omega
  obtain ⟨z,hz,a,ha,_,b,hb,l⟩ := cc.cross [x] (by simp) (by simp [hx]) (by simp) done
  have zx := List.mem_singleton.mp hz
  subst z
  have f := u.start (sub hx) (sub ha) (sub hb) l
  obtain ⟨r,hr,w,hw,c,hc,g,tip⟩ := f.terminal u sub List.mem_cons_self hx ha hb l
    (l.widen (u.live _ (sub ha)) (u.live _ (sub hb)))
  have rw' := g.distinct (u.live _ (sub hr))
  have rc := g.flip.distinct (u.live _ (sub hr))
  have wc := g.rotate.distinct (u.live _ (sub hw))
  have len := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at len
  have p := Costly.odd_inside u (tip.reduce cc hr hw hc rw' rc)
    (fun _ h => sub (omitted.mp h).1)
  omega
termination_by U.length
decreasing_by
  have nlem := omit_len (V:=[w,c]) cc.nd (by simp [wc]) (by simp [hw,hc])
  simp only [List.length_cons,List.length_nil] at nlem
  omega

theorem Connected.even_discount (cc : Connected T G) (sep : Separated T G)
    (live : ∀ x ∈ G, ¬Silent T x) (chart : ChartOn T (List.finRange t) G D)
    (even : G.length % 2 = 0) :
    Form.Block T (List.finRange t) G (Anchor.bin D.length) := by
  apply Classical.byContradiction
  intro no
  have u : Costly T G D.length := ⟨live,sep,cc,⟨_,chart,Nat.le_refl _⟩,no⟩
  have h := u.odd_inside cc (List.Subset.refl _)
  omega

end Erasure.Star
#print axioms Erasure.Star.Connected.even_discount
