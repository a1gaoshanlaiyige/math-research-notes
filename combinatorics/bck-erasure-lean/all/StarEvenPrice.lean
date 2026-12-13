import StarUnitCap

namespace Erasure.Star
open P1.Spread Latin Forest
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D H Y : List (Fin n)} {x y z w a b : Fin n}
  {e f : Edge n} {E L : List (Edge n)}
variable {X F W B R : List (Fin n)} {i : Fin t} {q : Nat}
open P1.Trace

variable {c : Fin n}

open Form

theorem Tight.no_constant {a0 : Bool} (Z : Tight T G k) (cc : Connected T G) (sz : G.length ≤ 2*k)
    (hx : x ∈ G) (h : ∀ i, T.w i x = a0) : False := by
  let d : Exposure T G [x] [] := ⟨by simp,by simp [hx],by simp,by simp,by
    intro f hf _ y hy
    obtain rfl := List.mem_singleton.mp hy
    exact fixed_tangent T h hf⟩
  have u := Z.allow cc d
  simp only [List.length_singleton,List.length_nil] at u
  omega

theorem Active.cover_count (cc : Connected T G) (P : Pool T G E)
    (L : Active T G E z V D) (I : Indexing T G E z (deg E z)) :
    V.length = (without G I.leaves).length+2*(suburbs V E z).length := by
  apply Nat.le_antisymm (L.width P I)
  let M := without G V
  let B := without (arms E z) (suburbs V E z)
  have mn : M.Nodup := omit_nd _ cc.nd
  have charge : M.length ≤ tally B (fun _ => 2) := by
    apply tally_cover (R := fun x e => e x) mn
    · intro x hx
      obtain ⟨g,out⟩ := omitted.mp hx
      obtain ⟨_,e,he,r,h⟩ := L.rest _ g out
      have ah : e ∈ arms E z := in_arms.mpr ⟨he,r⟩
      exact ⟨_,omitted.mpr ⟨ah,fun f => out ((in_suburbs.mp f).2 _ h)⟩,h⟩
    intro e he
    obtain ⟨a,b,A⟩ := P.arm (omitted.mp he).1
    have c : keep M (fun x => e x) ⊆ [a,b] := by
      intro x hx
      obtain ⟨hy,h⟩ := kept.mp hx
      have nx := (L.rest _ (omitted.mp hy).1 (omitted.mp hy).2).1
      simpa using ((A.mark x).mp h).resolve_left nx
    exact size_of_subset (List.filter_sublist.nodup mn) c
  rw [tally_const] at charge
  have outer := omit_len cc.nd L.ex.nd L.ex.sub
  have cnt := omit_len cc.nd (I.nd P) (show I.leaves ⊆ G from fun _ h => ((I.adj P).mp h).mem P)
  rw [I.len] at cnt
  have num : (suburbs V E z).length + B.length = deg E z :=
    omit_len (P.arm_nd _) (List.filter_sublist.nodup (P.arm_nd _)) List.filter_sublist.subset
  unfold M at charge
  omega

theorem Active.even_price (cc : Connected T G) (P : Pool T G E)
    (L : Active T G E z V D) (I : Indexing T G E z (deg E z))
    (ready : Filled E z V) (mz : Mutable T z)
    (Z : Tight T G k) (sz : G.length ≤ 2*k)
    (even : G.length % 2 = 0) :
    Block T (List.finRange t) V (Anchor.bin ((V.length+1)/2)) := by
  have a := L.cover_count cc P I
  have cnt := omit_len cc.nd (I.nd P) (show I.leaves ⊆ G from fun _ h => ((I.adj P).mp h).mem P)
  rw [I.len] at cnt
  have sub : V ⊆ window T V := by
    intro x hx
    apply in_window.mpr
    refine ⟨hx,?_⟩
    apply Classical.byContradiction
    intro no
    apply Z.no_constant cc sz (L.ex.sub hx) (a0:=true)
    intro i
    cases g : T.w i x
    · exact False.elim (no ⟨_,g⟩)
    rfl
  have eq : window T V = V := by
    classical
    apply List.filter_eq_self.mpr
    intro x hx
    exact decide_eq_true (in_window.mp (sub hx)).2
  have C := L.window_connected P cc ready mz
  rw [eq] at C
  obtain ⟨F,_,chart,b⟩ := C.chart (List.finRange t)
  have p := C.even_discount (fun _ h _ h' => P.sep _ (L.ex.sub h) _ (L.ex.sub h'))
    (fun _ h s => Z.no_constant cc sz (L.ex.sub h) s) chart (by omega)
  exact p.relax (Anchor.bin_mono (by omega))

end Erasure.Star
#print axioms Erasure.Star.Active.even_price
