import PrivateWard

/-!
# Full-square extensions: eight finite cases

The case number is the position of the label to which both remaining
columns attach. In each case there are eleven possible readings.
Code 3 cannot be isolated without using the ninth column in both
private pairs. All lookups and tests below reduce in the kernel.
-/
namespace Erasure.Star.Ten
open Latin

def Wide (d : Nat) :=
  ∃ C : List Nat, Prevent 11 C ∧
    ∀ x a b y r u w v f g : Bool,
      one x a r → one b y u → one x b w → one a y v →
      one ([r,u,w,v,x,a,b,y].getD d false) f g →
      (r = true ∧ u = true → f = false) →
      ∃ j : Fin 11, C.map (fun X => X.testBit j.val) = [x,a,b,y,r,u,w,v,f,g]

set_option maxHeartbeats 5000000 in
theorem wide0 : Wide 0 := by
  refine ⟨[1360,680,138,273,7,1636,549,1094,120,1920],⟨[(2047,3)],120,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide1 : Wide 1 := by
  refine ⟨[274,137,1224,816,1636,7,549,1094,120,1920],⟨[(2047,3)],120,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide2 : Wide 2 := by
  refine ⟨[1360,138,680,273,549,1094,7,1636,120,1920],⟨[(2047,3)],120,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide3 : Wide 3 := by
  refine ⟨[274,1224,137,816,549,1094,1636,7,120,1920],⟨[(2047,3)],120,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide4 : Wide 4 := by
  refine ⟨[3,340,612,137,1704,1298,1432,1570,60,1984],⟨[(2047,3)],60,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide5 : Wide 5 := by
  refine ⟨[612,3,273,204,1432,1570,1162,1840,60,1984],⟨[(2047,3)],60,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide6 : Wide 6 := by
  refine ⟨[612,273,3,204,1162,1840,1432,1570,60,1984],⟨[(2047,3)],60,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

set_option maxHeartbeats 5000000 in
theorem wide7 : Wide 7 := by
  refine ⟨[545,204,340,3,1298,1704,1162,1840,60,1984],⟨[(2047,3)],60,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold one
    decide +kernel

theorem wide (d : Nat) (hd : d < 8) : Wide d := by
  have p : d = 0 ∨ d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 ∨ d = 5 ∨ d = 6 ∨ d = 7 := by omega
  rcases p with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact wide0
  · exact wide1
  · exact wide2
  · exact wide3
  · exact wide4
  · exact wide5
  · exact wide6
  · exact wide7

end Erasure.Star.Ten
#print axioms Erasure.Star.Ten.wide
