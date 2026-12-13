import StarStretch
import StarCycle
import StarBox

namespace Erasure.Star
open P1.Spread Latin Forest P1.Trace P1.Dynamic Form
variable {n t k d : Nat} {m : Fin t → Mode} {T : Table n t m}
  {s r : List (Fin t)} {U G V D K : List (Fin n)} {z : Fin n}
  {E L R : List (Edge n)}


variable {x y a b p q : Fin n}
variable {i j : Fin t} {q' : Nat} {e f : Edge n}

variable {c r u v w : Fin n} {g : Edge n}

private theorem touch (P : Pool T G E) (h : Opposing L R)
    (sL : L ⊆ E) (sR : R ⊆ E) (le : R.length=3)
    (he : e ∈ L) (hf : f ∈ R) : ∃ x, e x ∧ f x := by
  classical
  apply Classical.byContradiction
  intro no
  have out : Opposing [e] (R.erase f) := by
    constructor
    · intro a ha
      have := List.mem_singleton.mp ha
      subst a
      exact fun q => h.1 _ he (List.mem_of_mem_erase q)
    intro a ha x ax
    have := List.mem_singleton.mp ha
    subst a
    obtain ⟨g,hg,gx⟩ := h.2 e he _ ax
    exact ⟨g,(List.mem_erase_of_ne (fun ne : g = f => no ⟨x,ax,ne ▸ gx⟩)).mpr hg,gx⟩
  have := out.lower P (by simpa using sL he) (fun _ h => sR (List.mem_of_mem_erase h)) List.mem_cons_self
  rw [List.length_erase_of_mem hf,le] at this
  omega

private theorem branches (P : Pool T G E) (rem : Remote [e,f,g])
    (nd : [e,f,g].Nodup) {j : Edge n} (hj : j ∈ E)
    (ex : e x) (fy : f y) (gz : g z) (jx : j x) (jy : j y) (jz : j z) :
    ArmAt T G j x y z := by
  have s : e≠f ∧ e≠g ∧ f≠g := by simpa [and_assoc] using nd
  have xy : x ≠ y := fun eq => s.1 (rem _ (by simp) _ (by simp) x ex (eq.symm ▸ fy))
  have xz : x ≠ z := fun eq => s.2.1 (rem _ (by simp) _ (by simp) x ex (eq.symm ▸ gz))
  have yz : y ≠ z := fun eq => s.2.2 (rem _ (by simp) _ (by simp) y fy (eq.symm ▸ gz))
  obtain ⟨a,A⟩ := ((P.mem _).mp hj).through jx jy xy
  have h := (A.mark z).mp jz
  have az : a=z := by grind
  subst a
  exact A

private theorem list3 {A : Type} (s : List A) (h : s.length=3) : ∃ a b c, s=[a,b,c] := by
  cases s with
  | nil => simp at h
  | cons a s => cases s with
    | nil => simp at h
    | cons b s => cases s with
      | nil => simp at h
      | cons c s =>
        have e : s=[] := by simpa using h
        exact ⟨a,b,c,by rw [e]⟩

private theorem spokes (P : Pool T G E) (h : Opposing L R)
    (sL : L ⊆ E) (sR : R ⊆ E) (ll : L.length=3) (rl : R.length=3)
    (ln : L.Nodup) (rn : R.Nodup)
    (vn : V.Nodup) (vl : V.length=9)
    (l : ∀ x, x ∈ V ↔ ∃ e ∈ L, e x) (r : ∀ x, x ∈ V ↔ ∃ f ∈ R, f x) :
    ∃ D, D.length=4 ∧ ChartOn T (List.finRange t) V D ∧ Block T (List.finRange t) V 5 := by
  obtain ⟨i,j,k,il⟩ := list3 L ll
  obtain ⟨c,d,e,cl⟩ := list3 R rl
  subst L R
  have left := Remote.of_full P sL vn (fun x m => (l _).mp m) (by omega)
  have right := Remote.of_full P sR vn (fun x m => (r _).mp m) (by omega)
  have cross {e f : Edge n} := touch (e:=e) (f:=f) P h sL sR rl
  obtain ⟨x,ix,cx⟩ := cross (e:=i) (f:=c) (by simp) (by simp)
  obtain ⟨a,ia,da⟩ := cross (e:=i) (f:=d) (by simp) (by simp)
  obtain ⟨p,ip,ep⟩ := cross (e:=i) (f:=e) (by simp) (by simp)
  obtain ⟨b,jb,cb⟩ := cross (e:=j) (f:=c) (by simp) (by simp)
  obtain ⟨y,jy,dy⟩ := cross (e:=j) (f:=d) (by simp) (by simp)
  obtain ⟨q,jq,eq⟩ := cross (e:=j) (f:=e) (by simp) (by simp)
  obtain ⟨w,kw,cw⟩ := cross (e:=k) (f:=c) (by simp) (by simp)
  obtain ⟨v,kv,dv⟩ := cross (e:=k) (f:=d) (by simp) (by simp)
  obtain ⟨u,ku,eu⟩ := cross (e:=k) (f:=e) (by simp) (by simp)
  have A := branches P right rn (sL (by simp : i ∈ [i,j,k])) cx da ep ix ia ip
  have B := branches P right rn (sL (by simp : j ∈ [i,j,k])) cb dy eq jb jy jq
  have C := branches P right rn (sL (by simp : k ∈ [i,j,k])) cw dv eu kw kv ku
  have D := branches P left ln (sR (by simp : c ∈ [c,d,e])) ix jb kw cx cb cw
  have H := branches P left ln (sR (by simp : d ∈ [c,d,e])) ia jy kv da dy dv
  have F := branches P left ln (sR (by simp : e ∈ [c,d,e])) ip jq ku ep eq eu
  have cov : ∀ z ∈ V, z=x ∨ z=a ∨ z=p ∨ z=b ∨ z=y ∨ z=q ∨ z=w ∨ z=v ∨ z=u := by
    intro z hz
    obtain ⟨f,hf,fz⟩ := (l z).mp hz
    simp at hf
    rcases hf with rfl|rfl|rfl
    · have := (A.mark z).mp fz;grind
    · have := (B.mark z).mp fz;grind
    have := (C.mark z).mp fz;grind
  exact ⟨[x,a,b,y],rfl,box_chart A.line B.line D.line H.line F.line cov,
    box_price A.line B.line D.line H.line F.line cov⟩

theorem Tight.expensive_grid (P : Pool T G E) (cc : Connected T G)
    (live : ∀ x ∈ G, ¬Silent T x)
    (Z : Tight T G k) (sz : G.length=2*k+1) (excess : k+1<E.length) :
    ∃ d, Block T (List.finRange t) G d ∧ d < Anchor.bin k := by
  obtain ⟨h,⟨e,he,pos⟩,plus,minus⟩ := Z.circle P cc.nd (by omega)
  let L := keep E (fun e => 0 < h e)
  let R := keep E (fun e => h e < 0)
  have sL : L ⊆ E := List.filter_sublist.subset
  have sR : R ⊆ E := List.filter_sublist.subset
  have nl : L.Nodup := List.filter_sublist.nodup P.nd
  have nr : R.Nodup := List.filter_sublist.nodup P.nd
  have a : Opposing L R := by
    constructor
    · intro f p r
      have p := (kept.mp p).2
      have r := (kept.mp r).2
      grind
    intro f hf x fx
    obtain ⟨g,hg,c,gx⟩ := plus _ (sL hf) (kept.mp hf).2 _ fx
    exact ⟨_,kept.mpr ⟨hg,c⟩,gx⟩
  have b : Opposing R L := by
    constructor
    · intro f p r;exact a.1 _ r p
    intro f hf x fx
    obtain ⟨g,hg,c,gx⟩ := minus _ (sR hf) (kept.mp hf).2 _ fx
    exact ⟨_,kept.mpr ⟨hg,c⟩,gx⟩
  have cap := (Z.connected_surplus cc (by omega) P).2.1 (by omega)
  obtain ⟨ll,rr,V,sub,nd,vl,l,r⟩ := a.size b P cc live sL sR nl nr (kept.mpr ⟨he,pos⟩) (by omega)
  obtain ⟨D,dl,chart,block⟩ := spokes P a sL sR ll rr nl nr nd vl l r
  exact cc.extend_saving live (by omega) nd sub (by omega) chart block (by rw [dl];decide) (by omega)

end Erasure.Star
#print axioms Erasure.Star.Tight.expensive_grid
