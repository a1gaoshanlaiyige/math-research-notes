import PrivateScale

/-!
# Reading a ten-variable obstruction
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


namespace Board

private theorem pair (D : Blocks) (N : Nat) (C : List Nat) (z : Nat)
    (h : walk (fun a b => test D (majority a b z) && test D (reject N a b z)) C)
    {a b : Nat} (ha : a ∈ C) (hb : b ∈ C) :
    test D (majority a b z) ∧ test D (reject N a b z) := by
  rcases walk_member h ha hb with e|e
  · exact Bool.and_eq_true _ _ |>.mp e
  simp only [majority,reject,Nat.and_comm b a,Nat.or_comm b a] at e ⊢
  exact Bool.and_eq_true _ _ |>.mp e

private theorem turn (a b x N : Nat) :
    majority a b x = majority x a b ∧ reject N a b x = reject N x a b := by
  constructor <;> apply Nat.eq_of_testBit_eq <;> intro i <;>
    simp only [reject,majority,Nat.testBit_or,Nat.testBit_and,Nat.testBit_xor] <;>
    cases (a.testBit i) <;> cases (b.testBit i) <;> cases (x.testBit i) <;>
    cases (2^N-1).testBit i <;> rfl

theorem more {N : Nat} {C : List Nat} {D : Blocks} {X Y : Nat}
    (cheap : checked N C D) (heavy : extended N C D) (hx : X ∈ C) (hy : Y ∈ C) :
    checked N (extra N X Y :: C) (core X Y D) := by
  obtain ⟨good,old⟩ := (Bool.and_eq_true _ _).mp cheap
  let z := extra N X Y
  let E := core X Y D
  have restrict {q} (h : test D q) : test E q :=
    List.all_eq_true.mpr (fun b hb => List.all_eq_true.mp h b (List.mem_filter.mp hb).1)
  have new : checkOne N C D X Y := by
    rcases walk_member heavy hx hy with e|e
    · exact e
    simpa [checkOne,core,extra,Nat.and_comm Y X,Nat.or_comm Y X] using e
  have swap : ∀ a b, a ∈ z :: C → b ∈ z :: C →
      test E (majority a b z) ∧ test E (reject N a b z) := fun _ _ => pair E N _ z new
  apply (Bool.and_eq_true _ _).mpr
  refine ⟨List.all_eq_true.mpr (fun b hb => List.all_eq_true.mp good b (List.mem_filter.mp hb).1),?_⟩
  refine List.all_eq_true.mpr fun a ha => List.all_eq_true.mpr fun b hb =>
    List.all_eq_true.mpr fun c hc => (Bool.and_eq_true _ _).mpr ?_
  change a ∈ z :: C at ha
  change b ∈ z :: C at hb
  change c ∈ z :: C at hc
  rcases List.mem_cons.mp hc with rfl|hc'
  · exact swap a b ha hb
  rcases List.mem_cons.mp ha with rfl|ha'
  · rw [←(turn b c z N).1,←(turn b c z N).2]
    exact swap b c hb hc
  rcases List.mem_cons.mp hb with rfl|hb'
  · rw [(turn a z c N).1,(turn a z c N).2]
    exact swap c a hc ha
  have o := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp old a ha') b hb') c hc'
  exact And.imp restrict restrict ((Bool.and_eq_true _ _).mp o)

theorem board_short {C : List Nat} {N : Nat} {D : Blocks} {s : List (Fin t)}
    (nd : s.Nodup) (hs : 10 ≤ s.length)
    (ticket : ∀ i, Ticket T U i) (code : Fin t → Nat) (limit : ∀ i, code i < N)
    (read : ∀ v ∈ U, ∃ x ∈ C, ∀ i ∈ s, x.testBit (code i) = T.w i v)
    (good : checked N C D)
    (block : ∀ S : List Nat, S.Nodup → (∀ x ∈ S, x < N) → 10 ≤ S.length →
      (∀ x ∈ S, ∃ i ∈ s, code i = x) →
      ∃ b ∈ D, ∀ x, b.1.testBit x → x ∈ S) : False := by
  obtain ⟨ac,hc⟩ := (Bool.and_eq_true _ _).mp good
  have each (i) : ∃ q, test D q ∧ ∀ j ∈ s, q.testBit (code j) ↔ j = i := by
    obtain ⟨x,hx,y,hy,z,hz,flag⟩ := ticket i
    obtain ⟨X,mx,xv⟩ := read x hx
    obtain ⟨Y,my,yv⟩ := read y hy
    obtain ⟨Z,mz,zv⟩ := read z hz
    have pair := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp hc X mx) Y my) Z mz
    obtain ⟨a,b⟩ := (Bool.and_eq_true _ _).mp pair
    rcases flag with g|g
    · refine ⟨_,b,fun j hj => ?_⟩
      rw [failure _ _ _ _ _ (limit j),xv _ hj,yv _ hj,zv _ hj,g j]
      simp
    refine ⟨_,a,fun j hj => ?_⟩
    rw [bits,xv _ hj,yv _ hj,zv _ hj,g j]
  have inj : ∀ ⦃i⦄, i ∈ s → ∀ ⦃j⦄, j ∈ s → code i = code j → i = j := by
    intro i hi j hj eq
    obtain ⟨q,_,p⟩ := each j
    exact (p i hi).mp (eq.symm ▸ (p j hj).mpr rfl)
  let S := s.map code
  have len : S.length = s.length := by simp [S]
  have unique : S.Nodup := by
    rw [show S = s.map code from rfl,List.Nodup]
    exact List.pairwise_map.mpr (List.Pairwise.imp_of_mem (fun ha hb ne e => ne (inj ha hb e)) nd)
  have sub (i) (hi : i ∈ S) : i < N := by
    obtain ⟨j,_,rfl⟩ := List.mem_map.mp hi
    exact limit j
  obtain ⟨b,hb,live⟩ := block S unique sub (by omega) fun _ hx => List.mem_map.mp hx
  obtain ⟨i,hi,eq⟩ := List.mem_map.mp (live _ (List.all_eq_true.mp ac b hb))
  obtain ⟨q,tq,e⟩ := each i
  have ne := List.all_eq_true.mp tq b hb
  have same : q &&& b.1 = 2^b.2 := by
    apply Nat.eq_of_testBit_eq
    intro j
    rw [Nat.testBit_and,Nat.testBit_two_pow]
    by_cases f : b.2 = j
    · subst j
      have hc := (e i hi).mpr rfl
      rw [eq] at hc
      simp [hc,List.all_eq_true.mp ac b hb]
    simp only [decide_eq_false f]
    by_cases live' : b.1.testBit j
    · obtain ⟨k,hk,rfl⟩ := List.mem_map.mp (live j live')
      have p : q.testBit (code k) = false := Bool.eq_false_iff.mpr
        (fun hit => f (((e k hk).mp hit).symm ▸ eq.symm))
      simp [p]
    simp [live']
  simp [same] at ne


theorem Extendable.collapse {C : List Nat} {N : Nat} {s : List (Fin t)}
    (ok : Extendable N C) (nd : s.Nodup) (hs : 10 ≤ s.length)
    (ticket : ∀ i, Ticket T U i) (code : Fin t → Nat) (limit : ∀ i, code i < N)
    (read : ∀ v ∈ L, ∃ x ∈ C, ∀ i, x.testBit (code i) = T.w i v)
    (cover : U ⊆ L ++ [d]) (hx : x ∈ L) (hy : y ∈ L)
    (p : ∀ i ∈ s, one (T.w i x) (T.w i y) (T.w i d)) : False := by
  obtain ⟨D,cheap,h,heavy⟩ := ok
  obtain ⟨X,mx,xv⟩ := read _ hx
  obtain ⟨Y,my,yv⟩ := read _ hy
  have law := more cheap heavy mx my
  refine board_short nd hs ticket code limit ?_ law ?_
  · intro v hv
    rcases List.mem_append.mp (cover hv) with h|h
    · obtain ⟨q,mq,e⟩ := read _ h
      exact ⟨q,List.mem_cons_of_mem _ mq,fun j _ => e j⟩
    rw [List.mem_singleton.mp h]
    refine ⟨_,List.mem_cons_self,?_⟩
    intro j hj
    have g := p j hj
    simp only [extra,Nat.testBit_xor,Nat.testBit_or,Nat.testBit_two_pow_sub_one,
      decide_eq_true (limit j),xv,yv]
    cases a : T.w j x <;> cases b : T.w j y <;> cases c : T.w j d <;>
      simp [one,a,b,c] at g ⊢
  intro S hnd sub len e
  obtain ⟨b,hb,g⟩ := cover_extract h S hnd sub len
  have live (i) (hi : b.1.testBit i) : i ∈ S :=
    (g i hi).resolve_left (by simp)
  refine ⟨b,List.mem_filter.mpr ⟨hb,?_⟩,live⟩
  apply beq_iff_eq.mpr
  apply Nat.eq_of_testBit_eq
  intro v
  rw [Nat.testBit_and,Nat.testBit_and]
  by_cases hv : b.1.testBit v
  · obtain ⟨j,hj,rfl⟩ := e v (live v hv)
    have q := p _ hj
    simp [hv,xv,yv]
    cases a : T.w j x <;> cases b : T.w j y <;> simp [one,a,b] at q ⊢ <;> omega
  simp [hv]

theorem Extendable.short {C : List Nat} {N : Nat} (ok : Extendable N C)
    (ticket : ∀ i, Ticket T L i) (code : Fin t → Nat) (limit : ∀ i, code i < N)
    (read : ∀ v ∈ L, ∃ x ∈ C, ∀ i, x.testBit (code i) = T.w i v) : t ≤ 9 := by
  obtain ⟨D,h,p,_⟩ := ok
  exact Certificate.bound ⟨D,h,p⟩ ticket code limit read

def Loose (T : Table n t m) (x y z : Fin n) :=
  ∃ r, ∀ i, i ≠ r → one (T.w i x) (T.w i y) (T.w i z)

def Active (T : Table n t m) (U : List (Fin n)) (x : Fin n) :=
  ∃ a ∈ U, ∃ b ∈ U, Loose T x a b

def Roster (T : Table n t m) (L : List (Fin n)) :=
  ∀ x ∈ L, ∃ a ∈ L, ∃ b ∈ L, Triple T x a b

theorem Roster.evict (roster : Roster T L) (cover : U ⊆ L ++ [d]) (use : Active T U d)
    (ht : 11 ≤ t) :
    ∃ x ∈ L, ∃ y ∈ L, ∃ s : List (Fin t), s.Nodup ∧ 10 ≤ s.length ∧
      ∀ i ∈ s, one (T.w i x) (T.w i y) (T.w i d) := by
  obtain ⟨x,hx,y,hy,r,p⟩ := use
  let s := (List.finRange t).erase r
  have len : 10 ≤ s.length := by
    unfold s
    rw [List.length_erase_of_mem (List.mem_finRange r),List.length_finRange]
    omega
  have nd : s.Nodup := (P1.Ordered.indices t).erase r
  have g (i) (hi : i ∈ s) : one (T.w i d) (T.w i x) (T.w i y) :=
    p _ (fun e => (P1.Ordered.indices t).not_mem_erase (e ▸ hi))
  have single (u) (hu : u ∈ L)
      (q : ∀ i ∈ s, one (T.w i d) (T.w i d) (T.w i u)) :
      ∃ z ∈ L, ∀ i ∈ s, one (T.w i z) (T.w i u) (T.w i d) := by
    obtain ⟨z,hz,w,_,l⟩ := roster _ hu
    refine ⟨_,hz,fun i hi => ?_⟩
    have a := l i
    have b := q i hi
    unfold one at *
    omega
  have mx := cover hx
  have my := cover hy
  simp at mx my
  rcases mx with f|rfl <;> rcases my with h|rfl
  · exact ⟨_,f,_,h,s,nd,len,fun i hi => by have a := g i hi; unfold one at *; omega⟩
  · obtain ⟨z,hz,l⟩ := single _ f (fun i hi => by have a := g i hi; unfold one at *; omega)
    exact ⟨_,hz,_,f,s,nd,len,l⟩
  · obtain ⟨z,hz,l⟩ := single _ h g
    exact ⟨_,hz,_,h,s,nd,len,l⟩
  obtain ⟨j,hj⟩ := List.exists_mem_of_length_pos (show 0 < s.length by omega)
  have o := g j hj
  unfold one at o
  omega

noncomputable def used (T : Table n t m) (U : List (Fin n)) :=
  keep U (Active T U)

theorem Extendable.bound {C : List Nat} {N : Nat} (ok : Extendable N C)
    (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t)
    (ticket : ∀ i, Ticket T (used T U) i)
    (len : L.length = 9) (nd : L.Nodup) (sub : L ⊆ U)
    (roster : Roster T L)
    (code : Fin t → Nat) (limit : ∀ i, code i < N)
    (read : ∀ v ∈ L, ∃ x ∈ C, ∀ i, x.testBit (code i) = T.w i v) : False := by
  have full : ∀ i, Ticket T U i := by
    intro i
    obtain ⟨x,hx,y,hy,z,hz,p⟩ := ticket i
    exact ⟨_,(kept.mp hx).1,_,(kept.mp hy).1,_,(kept.mp hz).1,p⟩
  have same (co : used T U ⊆ L) : False := by
    have low := ok.short (L := used T U) ticket code limit fun v hv => read _ (co hv)
    omega
  have nums := omit_len u.nd nd sub
  have co := omit_cover U L
  have size := u.col_bound
  cases eq : without U L with
  | nil =>
    rw [eq,List.append_nil] at co
    exact same fun _ h => co (kept.mp h).1
  | cons a l =>
    rw [eq,List.length_cons] at nums
    rw [eq,List.eq_nil_of_length_eq_zero (show l.length = 0 by omega)] at co
    by_cases active : Active T U a
    · obtain ⟨x,hx,y,hy,s,ns,ls,p⟩ := roster.evict co active ht
      exact ok.collapse ns ls full code limit read co hx hy p
    apply same
    intro v hv
    have h := co (kept.mp hv).1
    simp at h
    exact h.resolve_right fun e => active (e ▸ (kept.mp hv).2)

end Board
end Erasure.Star

#print axioms Erasure.Star.Board.Extendable.bound
