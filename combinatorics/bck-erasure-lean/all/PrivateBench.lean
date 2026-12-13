import PrivateMask

/-!
# The 21 nine-column boards

The two new lines attach at one of the first three and one of
the first seven labels. Each case checks the obstruction masks,
their cover and the lookup table, all by kernel reduction.
-/

namespace Erasure.Star.Board

set_option maxHeartbeats 6000000 in
theorem board0_0 : Solved 0 0 := by
  refine ⟨14,[1,5412,10970,3218,13164,910,15472,126,16256],⟨[(79,3),(3248,11),(13058,9),(796,3),(12481,13),(13352,12),(2658,6),(1667,7),(6532,8),(10576,13),(4149,5),(1228,3),(2825,9),(8342,1),(346,3),(11267,11),(9796,13),(10888,9),(752,6),(2435,7),(1107,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_1 : Solved 0 1 := by
  refine ⟨13,[264,7,7920,2642,5285,1585,6342,248,7936],⟨[(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5637,10),(6436,12),(1228,7),(4186,6)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_2 : Solved 0 2 := by
  refine ⟨11,[144,1888,15,517,1386,291,1612,112,1920],⟨[(47,1),(1984,10)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_3 : Solved 0 3 := by
  refine ⟨13,[264,2642,5285,7,7920,1585,6342,248,7936],⟨[(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5637,10),(6436,12),(1228,7),(4186,6)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_4 : Solved 0 4 := by
  refine ⟨11,[144,517,1386,1888,15,291,1612,112,1920],⟨[(47,1),(1984,10)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_5 : Solved 0 5 := by
  refine ⟨12,[136,1314,2645,785,3174,7,3952,120,3968],⟨[(87,2),(3488,10),(569,4),(620,6),(2825,9),(916,9)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board0_6 : Solved 0 6 := by
  refine ⟨12,[272,1093,2730,547,3276,3808,15,240,3840],⟨[(47,1),(3776,11),(248,7),(3608,11),(1233,6),(2849,9),(79,2)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_0 : Solved 1 0 := by
  refine ⟨13,[3,388,7800,2728,5460,1561,6242,124,8064],⟨[(185,3),(4930,12),(3596,9),(1126,6),(6532,8),(1809,10),(2154,5),(5265,10),(1928,9),(2134,6),(4125,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_1 : Solved 1 1 := by
  refine ⟨14,[2340,3,14040,4681,9362,1820,14560,252,16128],⟨[(302,2),(6721,12),(9364,4),(1250,7),(8969,9),(14354,13),(4552,6),(2213,5),(1624,3),(11552,11),(5394,10),(8390,7),(12833,12),(4125,3),(2660,5),(2258,7),(3593,9),(11524,8),(436,2),(8297,6),(2724,5),(309,2),(410,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_2 : Solved 1 2 := by
  refine ⟨11,[1632,400,15,133,282,547,1100,112,1920],⟨[(167,0),(920,8),(299,1)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_3 : Solved 1 3 := by
  refine ⟨13,[2640,265,5286,7,5544,1586,6340,248,7936],⟨[(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_4 : Solved 1 4 := by
  refine ⟨12,[1320,129,2646,2768,7,794,3172,120,3968],⟨[(218,4),(3361,10),(527,1),(916,9),(3652,11)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_5 : Solved 1 5 := by
  refine ⟨12,[529,392,3174,1186,2380,7,3696,120,3968],⟨[(167,1),(3400,11),(569,4),(1730,10),(908,8),(372,6)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board1_6 : Solved 1 6 := by
  refine ⟨12,[529,392,3174,1186,2380,3696,7,120,3968],⟨[(167,1),(3400,11),(569,4),(1730,10),(908,8),(372,6)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_0 : Solved 2 0 := by
  refine ⟨11,[3,1840,204,580,1464,273,1570,60,1984],⟨[(158,3),(1361,8),(173,3)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_1 : Solved 2 1 := by
  refine ⟨11,[1632,7,408,138,277,545,1094,120,1920],⟨[(186,3),(327,2),(316,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_2 : Solved 2 2 := by
  refine ⟨11,[340,1704,3,513,1194,204,1840,60,1984],⟨[(93,2),(1442,10)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_3 : Solved 2 3 := by
  refine ⟨12,[1320,2642,133,3,2772,792,3170,124,3968],⟨[(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_4 : Solved 2 4 := by
  refine ⟨10,[432,518,73,584,7,146,804,56,960],⟨[(186,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_5 : Solved 2 5 := by
  refine ⟨11,[273,1570,204,580,1194,3,1840,60,1984],⟨[(158,3),(1361,8),(173,3)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 6000000 in
theorem board2_6 : Solved 2 6 := by
  refine ⟨11,[545,1094,408,138,1364,1632,7,120,1920],⟨[(186,3),(327,2),(316,4)],?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · unfold Lookup Latin.one
    decide +kernel

theorem certified (v w : Nat) (a : v < 3) (b : w < 7) : Solved v w := by
  have first : v = 0 ∨ v = 1 ∨ v = 2 := by omega
  have next : w = 0 ∨ w = 1 ∨ w = 2 ∨ w = 3 ∨ w = 4 ∨ w = 5 ∨ w = 6 := by omega
  rcases first with rfl|rfl|rfl <;> rcases next with rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact board0_0
  · exact board0_1
  · exact board0_2
  · exact board0_3
  · exact board0_4
  · exact board0_5
  · exact board0_6
  · exact board1_0
  · exact board1_1
  · exact board1_2
  · exact board1_3
  · exact board1_4
  · exact board1_5
  · exact board1_6
  · exact board2_0
  · exact board2_1
  · exact board2_2
  · exact board2_3
  · exact board2_4
  · exact board2_5
  · exact board2_6

end Erasure.Star.Board

#print axioms Erasure.Star.Board.certified
