import PrivatePairing
import PrivatePieces

/-!
# A fourth arm is forbidden under the ten-column budget

All nine labels of an extended three-arm board lie on true lines
internal to the board. Any active tenth label is then dealt with
by the extended lookup certificate.
-/
namespace Erasure.Star

open Latin P1.Spread
variable {n t : Nat} {m : Fin t → Mode} {T : Table n t m}
    {U V L : List (Fin n)} {i j h k : Fin t} {x y a b z d e : Fin n}


open Board

theorem Board.Roster.add (roster : Roster T L)
    (hx : x ∈ L) (l : Triple T x y z) : Roster T (y :: z :: L) := by
  intro v hv
  rcases List.mem_cons.mp hv with rfl|hv
  · exact ⟨_,by simp,_,by simp [hx],l.rotate⟩
  rcases List.mem_cons.mp hv with rfl|hv
  · exact ⟨_,by simp [hx],_,by simp,l.rotate.rotate⟩
  obtain ⟨a,ha,b,hb,f⟩ := roster v hv
  exact ⟨_,by simp [ha],_,by simp [hb],f⟩

theorem Twin.roster (F : Twin T U i) : Roster T F.nodes := by
  intro x hx
  simp [nodes] at hx
  rcases hx with rfl|rfl|rfl|rfl|rfl
  · exact ⟨_,by simp [nodes],_,by simp [nodes],F.l⟩
  · exact ⟨_,by simp [nodes],_,by simp [nodes],F.l.rotate⟩
  · exact ⟨_,by simp [nodes],_,by simp [nodes],F.l.rotate.rotate⟩
  · exact ⟨_,by simp [nodes],_,by simp [nodes],F.r.rotate⟩
  exact ⟨_,by simp [nodes],_,by simp [nodes],F.r.rotate.rotate⟩

namespace Thorn
variable {F : Twin T U i} (R : Thorn F)

theorem roster : Roster T R.cols :=
  F.roster.add (by have p := R.side; simp [Twin.nodes]; grind) R.l

theorem stops (u : Reps T U) (hn : n ≤ 10) (ht : 11 ≤ t) : ¬ R.Extend := by
  rintro ⟨r,hr,f,hf,g,hg,ff,fg,ne,l,off⟩
  let L := f :: g :: R.cols
  have nd : L.Nodup :=
    List.nodup_cons.mpr ⟨by simp [ff,ne],List.nodup_cons.mpr ⟨fg,R.distinct⟩⟩
  have sub : L ⊆ U := by
    intro v hv
    rcases List.mem_cons.mp hv with rfl|hv
    · exact hf
    rcases List.mem_cons.mp hv with rfl|hv
    · exact hg
    exact R.subset hv
  have roster := R.roster.add hr l
  have a : ∃ v : Nat, v < 3 ∧
      ∀ j, [T.w j F.z,T.w j F.x,T.w j F.a].getD v false = T.w j R.v := by
    rcases R.side with h|h|h
    · exact ⟨0,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨1,by decide,fun j => by rw [h]; rfl⟩
    exact ⟨2,by decide,fun j => by rw [h]; rfl⟩
  have b : ∃ w : Nat, w < 7 ∧ ∀ j,
      [T.w j F.z,T.w j F.x,T.w j F.a,T.w j F.y,T.w j F.b,T.w j R.d,T.w j R.e].getD w false =
       T.w j r := by
    simp [cols,Twin.nodes] at hr
    rcases hr with h|h|h|h|h|h|h
    · exact ⟨5,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨6,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨0,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨1,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨2,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨3,by decide,fun j => by rw [h]; rfl⟩
    · exact ⟨4,by decide,fun j => by rw [h]; rfl⟩
  obtain ⟨v,hv,p⟩ := a
  obtain ⟨w,hw,q⟩ := b
  obtain ⟨N,C,ok,table⟩ := certifiedPlus v w hv hw
  have decoded (j : Fin t) := table (T.w j F.z) (T.w j F.x) (T.w j F.a) (T.w j F.y) (T.w j F.b)
    (T.w j R.d) (T.w j R.e) (T.w j f) (T.w j g) (F.l j) (F.r j)
    (by rw [p]; exact R.l j) (by rw [q]; exact l j)
    (fun h => by have e := (F.p j).mp h; rw [e]; exact ⟨R.first,off⟩)
  let code (j : Fin t) := (Classical.choose (decoded j)).val
  let W := [F.z,F.x,F.a,F.y,F.b,R.d,R.e,f,g]
  have read : ∀ j, C.map (fun X => X.testBit (code j)) = W.map (T.w j) :=
    fun j => Classical.choose_spec (decoded j)

  have perm : L ⊆ W := by
    intro x hx
    simp [L,W,cols,Twin.nodes] at hx ⊢
    grind
  exact ok.bound u hn ht (u.all_tickets10 hn ht) rfl nd sub roster code
    (fun j => (Classical.choose (decoded j)).isLt)
    (fun x hx => Ten.read_masks i C code W read _ (perm hx))

end Thorn
end Erasure.Star
#print axioms Erasure.Star.Thorn.stops
