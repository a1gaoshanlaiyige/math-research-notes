import PrivateScale
/-!
Check the extended boards by unordered pairs. Each row reduces only
a short suffix. Serial elaboration keeps the peak space bounded.
-/

set_option Elab.async false
namespace Erasure.Star.Board

set_option maxHeartbeats 4000000 in
private theorem plus0_0_0 :
    ([1,5412,10970,3218,13164,910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 1) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_1 :
    ([5412,10970,3218,13164,910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 5412) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_2 :
    ([10970,3218,13164,910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 10970) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_3 :
    ([3218,13164,910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 3218) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_4 :
    ([13164,910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 13164) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_5 :
    ([910,15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 910) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_6 :
    ([15472,126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 15472) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_7 :
    ([126,16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 126) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_0_8 :
    ([16256] : List Nat).all (checkOne 14 [1,5412,10970,3218,13164,910,15472,126,16256] [(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)] 16256) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_0 : SolvedPlus 0 0 := by
  refine ⟨14,[1,5412,10970,3218,13164,910,15472,126,16256],⟨[(151,1),(8552,6),(5665,12),(2634,3),(11648,11),(4884,8),(1228,3),(14345,13),(2354,4),(1107,4),(4324,5),(8963,9),(11312,11),(1698,7),(625,6),(13318,12),(2348,2),(2825,9),(3265,11),(4250,1),(1468,2),(5592,6)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_0_0,plus0_0_1,plus0_0_2,plus0_0_3,plus0_0_4,plus0_0_5,plus0_0_6,plus0_0_7,plus0_0_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_0 :
    ([264,7,7920,2642,5285,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 264) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_1 :
    ([7,7920,2642,5285,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_2 :
    ([7920,2642,5285,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7920) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_3 :
    ([2642,5285,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 2642) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_4 :
    ([5285,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 5285) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_5 :
    ([1585,6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 1585) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_6 :
    ([6342,248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 6342) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_7 :
    ([248,7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 248) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_1_8 :
    ([7936] : List Nat).all (checkOne 13 [264,7,7920,2642,5285,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7936) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_1 : SolvedPlus 0 1 := by
  refine ⟨13,[264,7,7920,2642,5285,1585,6342,248,7936],⟨[(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_1_0,plus0_1_1,plus0_1_2,plus0_1_3,plus0_1_4,plus0_1_5,plus0_1_6,plus0_1_7,plus0_1_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_0 :
    ([144,1888,15,517,1386,291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 144) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_1 :
    ([1888,15,517,1386,291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1888) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_2 :
    ([15,517,1386,291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 15) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_3 :
    ([517,1386,291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 517) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_4 :
    ([1386,291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1386) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_5 :
    ([291,1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 291) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_6 :
    ([1612,112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1612) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_7 :
    ([112,1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 112) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_2_8 :
    ([1920] : List Nat).all (checkOne 11 [144,1888,15,517,1386,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1920) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_2 : SolvedPlus 0 2 := by
  refine ⟨11,[144,1888,15,517,1386,291,1612,112,1920],⟨[(171,1),(1140,6),(206,3)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_2_0,plus0_2_1,plus0_2_2,plus0_2_3,plus0_2_4,plus0_2_5,plus0_2_6,plus0_2_7,plus0_2_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_0 :
    ([264,2642,5285,7,7920,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 264) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_1 :
    ([2642,5285,7,7920,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 2642) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_2 :
    ([5285,7,7920,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 5285) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_3 :
    ([7,7920,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_4 :
    ([7920,1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7920) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_5 :
    ([1585,6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 1585) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_6 :
    ([6342,248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 6342) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_7 :
    ([248,7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 248) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_3_8 :
    ([7936] : List Nat).all (checkOne 13 [264,2642,5285,7,7920,1585,6342,248,7936] [(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)] 7936) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_3 : SolvedPlus 0 3 := by
  refine ⟨13,[264,2642,5285,7,7920,1585,6342,248,7936],⟨[(151,2),(5728,10),(2140,6),(2946,11),(3361,10),(4297,7),(570,4),(5444,12),(681,5),(2833,9),(3248,5),(2154,6)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_3_0,plus0_3_1,plus0_3_2,plus0_3_3,plus0_3_4,plus0_3_5,plus0_3_6,plus0_3_7,plus0_3_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_0 :
    ([144,517,1386,1888,15,291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 144) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_1 :
    ([517,1386,1888,15,291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 517) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_2 :
    ([1386,1888,15,291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1386) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_3 :
    ([1888,15,291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1888) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_4 :
    ([15,291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 15) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_5 :
    ([291,1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 291) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_6 :
    ([1612,112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1612) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_7 :
    ([112,1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 112) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_4_8 :
    ([1920] : List Nat).all (checkOne 11 [144,517,1386,1888,15,291,1612,112,1920] [(171,1),(1140,6),(206,3)] 1920) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_4 : SolvedPlus 0 4 := by
  refine ⟨11,[144,517,1386,1888,15,291,1612,112,1920],⟨[(171,1),(1140,6),(206,3)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_4_0,plus0_4_1,plus0_4_2,plus0_4_3,plus0_4_4,plus0_4_5,plus0_4_6,plus0_4_7,plus0_4_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_0 :
    ([136,1314,2645,785,3174,7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 136) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_1 :
    ([1314,2645,785,3174,7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 1314) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_2 :
    ([2645,785,3174,7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 2645) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_3 :
    ([785,3174,7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 785) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_4 :
    ([3174,7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 3174) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_5 :
    ([7,3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_6 :
    ([3952,120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 3952) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_7 :
    ([120,3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_5_8 :
    ([3968] : List Nat).all (checkOne 12 [136,1314,2645,785,3174,7,3952,120,3968] [(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)] 3968) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_5 : SolvedPlus 0 5 := by
  refine ⟨12,[136,1314,2645,785,3174,7,3952,120,3968],⟨[(199,2),(2864,9),(1082,5),(3596,11),(345,4),(362,5)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_5_0,plus0_5_1,plus0_5_2,plus0_5_3,plus0_5_4,plus0_5_5,plus0_5_6,plus0_5_7,plus0_5_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_0 :
    ([272,1093,2730,547,3276,3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 272) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_1 :
    ([1093,2730,547,3276,3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 1093) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_2 :
    ([2730,547,3276,3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 2730) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_3 :
    ([547,3276,3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 547) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_4 :
    ([3276,3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 3276) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_5 :
    ([3808,15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 3808) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_6 :
    ([15,240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 15) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_7 :
    ([240,3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 240) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus0_6_8 :
    ([3840] : List Nat).all (checkOne 12 [272,1093,2730,547,3276,3808,15,240,3840] [(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)] 3840) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus0_6 : SolvedPlus 0 6 := by
  refine ⟨12,[272,1093,2730,547,3276,3808,15,240,3840],⟨[(107,1),(2948,11),(1053,2),(626,5),(3458,11),(233,7)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus0_6_0,plus0_6_1,plus0_6_2,plus0_6_3,plus0_6_4,plus0_6_5,plus0_6_6,plus0_6_7,plus0_6_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_0 :
    ([3,388,7800,2728,5460,1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_1 :
    ([388,7800,2728,5460,1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 388) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_2 :
    ([7800,2728,5460,1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 7800) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_3 :
    ([2728,5460,1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 2728) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_4 :
    ([5460,1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 5460) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_5 :
    ([1561,6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 1561) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_6 :
    ([6242,124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 6242) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_7 :
    ([124,8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 124) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_0_8 :
    ([8064] : List Nat).all (checkOne 13 [3,388,7800,2728,5460,1561,6242,124,8064] [(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)] 8064) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_0 : SolvedPlus 1 0 := by
  refine ⟨13,[3,388,7800,2728,5460,1561,6242,124,8064],⟨[(185,3),(4930,12),(7174,12),(3656,9),(4485,8),(597,4),(3234,11),(3345,10),(234,5),(4516,8),(4125,4)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_0_0,plus1_0_1,plus1_0_2,plus1_0_3,plus1_0_4,plus1_0_5,plus1_0_6,plus1_0_7,plus1_0_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_0 :
    ([2340,3,14040,4681,9362,1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 2340) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_1 :
    ([3,14040,4681,9362,1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_2 :
    ([14040,4681,9362,1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 14040) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_3 :
    ([4681,9362,1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 4681) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_4 :
    ([9362,1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 9362) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_5 :
    ([1820,14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 1820) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_6 :
    ([14560,252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 14560) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_7 :
    ([252,16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 252) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_1_8 :
    ([16128] : List Nat).all (checkOne 14 [2340,3,14040,4681,9362,1820,14560,252,16128] [(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)] 16128) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_1 : SolvedPlus 1 1 := by
  refine ⟨14,[2340,3,14040,4681,9362,1820,14560,252,16128],⟨[(302,2),(6785,12),(9808,10),(1173,4),(12609,12),(2258,7),(13346,13),(2636,3),(569,3),(1922,10),(10544,11),(3333,8),(5320,6),(8222,4),(8297,6),(4209,6),(4904,9),(2660,5),(662,4),(5394,10),(11396,13)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_1_0,plus1_1_1,plus1_1_2,plus1_1_3,plus1_1_4,plus1_1_5,plus1_1_6,plus1_1_7,plus1_1_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_0 :
    ([1632,400,15,133,282,547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 1632) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_1 :
    ([400,15,133,282,547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 400) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_2 :
    ([15,133,282,547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 15) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_3 :
    ([133,282,547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 133) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_4 :
    ([282,547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 282) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_5 :
    ([547,1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 547) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_6 :
    ([1100,112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 1100) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_7 :
    ([112,1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 112) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_2_8 :
    ([1920] : List Nat).all (checkOne 11 [1632,400,15,133,282,547,1100,112,1920] [(167,0),(920,8),(299,1)] 1920) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_2 : SolvedPlus 1 2 := by
  refine ⟨11,[1632,400,15,133,282,547,1100,112,1920],⟨[(167,0),(920,8),(299,1)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_2_0,plus1_2_1,plus1_2_2,plus1_2_3,plus1_2_4,plus1_2_5,plus1_2_6,plus1_2_7,plus1_2_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_0 :
    ([2640,265,5286,7,5544,1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 2640) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_1 :
    ([265,5286,7,5544,1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 265) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_2 :
    ([5286,7,5544,1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 5286) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_3 :
    ([7,5544,1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_4 :
    ([5544,1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 5544) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_5 :
    ([1586,6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 1586) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_6 :
    ([6340,248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 6340) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_7 :
    ([248,7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 248) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_3_8 :
    ([7936] : List Nat).all (checkOne 13 [2640,265,5286,7,5544,1586,6340,248,7936] [(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)] 7936) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_3 : SolvedPlus 1 3 := by
  refine ⟨13,[2640,265,5286,7,5544,1586,6340,248,7936],⟨[(361,3),(3728,9),(4167,2),(4154,5),(1828,10),(6530,12),(2140,6),(1228,7),(409,3),(484,7),(5394,10),(682,5)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_3_0,plus1_3_1,plus1_3_2,plus1_3_3,plus1_3_4,plus1_3_5,plus1_3_6,plus1_3_7,plus1_3_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_0 :
    ([1320,129,2646,2768,7,794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 1320) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_1 :
    ([129,2646,2768,7,794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 129) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_2 :
    ([2646,2768,7,794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 2646) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_3 :
    ([2768,7,794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 2768) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_4 :
    ([7,794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_5 :
    ([794,3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 794) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_6 :
    ([3172,120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 3172) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_7 :
    ([120,3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_4_8 :
    ([3968] : List Nat).all (checkOne 12 [1320,129,2646,2768,7,794,3172,120,3968] [(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)] 3968) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_4 : SolvedPlus 1 4 := by
  refine ⟨12,[1320,129,2646,2768,7,794,3172,120,3968],⟨[(218,4),(3361,10),(527,1),(916,9),(1640,5),(244,6)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_4_0,plus1_4_1,plus1_4_2,plus1_4_3,plus1_4_4,plus1_4_5,plus1_4_6,plus1_4_7,plus1_4_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_0 :
    ([529,392,3174,1186,2380,7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 529) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_1 :
    ([392,3174,1186,2380,7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 392) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_2 :
    ([3174,1186,2380,7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3174) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_3 :
    ([1186,2380,7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 1186) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_4 :
    ([2380,7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 2380) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_5 :
    ([7,3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_6 :
    ([3696,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3696) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_7 :
    ([120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_5_8 :
    ([3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,7,3696,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3968) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_5 : SolvedPlus 1 5 := by
  refine ⟨12,[529,392,3174,1186,2380,7,3696,120,3968],⟨[(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_5_0,plus1_5_1,plus1_5_2,plus1_5_3,plus1_5_4,plus1_5_5,plus1_5_6,plus1_5_7,plus1_5_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_0 :
    ([529,392,3174,1186,2380,3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 529) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_1 :
    ([392,3174,1186,2380,3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 392) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_2 :
    ([3174,1186,2380,3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3174) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_3 :
    ([1186,2380,3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 1186) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_4 :
    ([2380,3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 2380) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_5 :
    ([3696,7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3696) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_6 :
    ([7,120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_7 :
    ([120,3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus1_6_8 :
    ([3968] : List Nat).all (checkOne 12 [529,392,3174,1186,2380,3696,7,120,3968] [(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)] 3968) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus1_6 : SolvedPlus 1 6 := by
  refine ⟨12,[529,392,3174,1186,2380,3696,7,120,3968],⟨[(167,1),(1116,6),(2882,11),(569,4),(908,8),(3233,10)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus1_6_0,plus1_6_1,plus1_6_2,plus1_6_3,plus1_6_4,plus1_6_5,plus1_6_6,plus1_6_7,plus1_6_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_0 :
    ([3,1840,204,580,1464,273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_1 :
    ([1840,204,580,1464,273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 1840) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_2 :
    ([204,580,1464,273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 204) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_3 :
    ([580,1464,273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 580) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_4 :
    ([1464,273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 1464) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_5 :
    ([273,1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 273) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_6 :
    ([1570,60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 1570) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_7 :
    ([60,1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 60) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_0_8 :
    ([1984] : List Nat).all (checkOne 11 [3,1840,204,580,1464,273,1570,60,1984] [(158,3),(1361,8),(173,3)] 1984) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_0 : SolvedPlus 2 0 := by
  refine ⟨11,[3,1840,204,580,1464,273,1570,60,1984],⟨[(158,3),(1361,8),(173,3)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_0_0,plus2_0_1,plus2_0_2,plus2_0_3,plus2_0_4,plus2_0_5,plus2_0_6,plus2_0_7,plus2_0_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_0 :
    ([1632,7,408,138,277,545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 1632) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_1 :
    ([7,408,138,277,545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_2 :
    ([408,138,277,545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 408) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_3 :
    ([138,277,545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 138) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_4 :
    ([277,545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 277) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_5 :
    ([545,1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 545) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_6 :
    ([1094,120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 1094) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_7 :
    ([120,1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_1_8 :
    ([1920] : List Nat).all (checkOne 11 [1632,7,408,138,277,545,1094,120,1920] [(186,3),(327,2),(316,4)] 1920) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_1 : SolvedPlus 2 1 := by
  refine ⟨11,[1632,7,408,138,277,545,1094,120,1920],⟨[(186,3),(327,2),(316,4)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_1_0,plus2_1_1,plus2_1_2,plus2_1_3,plus2_1_4,plus2_1_5,plus2_1_6,plus2_1_7,plus2_1_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_0 :
    ([340,1704,3,513,1194,204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 340) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_1 :
    ([1704,3,513,1194,204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 1704) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_2 :
    ([3,513,1194,204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_3 :
    ([513,1194,204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 513) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_4 :
    ([1194,204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 1194) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_5 :
    ([204,1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 204) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_6 :
    ([1840,60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 1840) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_7 :
    ([60,1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 60) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_2_8 :
    ([1984] : List Nat).all (checkOne 11 [340,1704,3,513,1194,204,1840,60,1984] [(93,2),(1954,10)] 1984) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_2 : SolvedPlus 2 2 := by
  refine ⟨11,[340,1704,3,513,1194,204,1840,60,1984],⟨[(93,2),(1954,10)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_2_0,plus2_2_1,plus2_2_2,plus2_2_3,plus2_2_4,plus2_2_5,plus2_2_6,plus2_2_7,plus2_2_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_0 :
    ([1320,2642,133,3,2772,792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 1320) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_1 :
    ([2642,133,3,2772,792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 2642) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_2 :
    ([133,3,2772,792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 133) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_3 :
    ([3,2772,792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_4 :
    ([2772,792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 2772) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_5 :
    ([792,3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 792) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_6 :
    ([3170,124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 3170) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_7 :
    ([124,3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 124) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_3_8 :
    ([3968] : List Nat).all (checkOne 12 [1320,2642,133,3,2772,792,3170,124,3968] [(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)] 3968) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_3 : SolvedPlus 2 3 := by
  refine ⟨12,[1320,2642,133,3,2772,792,3170,124,3968],⟨[(181,2),(1864,8),(2126,6),(2722,11),(2833,9),(242,6)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_3_0,plus2_3_1,plus2_3_2,plus2_3_3,plus2_3_4,plus2_3_5,plus2_3_6,plus2_3_7,plus2_3_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_0 :
    ([432,518,73,584,7,146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 432) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_1 :
    ([518,73,584,7,146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 518) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_2 :
    ([73,584,7,146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 73) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_3 :
    ([584,7,146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 584) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_4 :
    ([7,146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_5 :
    ([146,804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 146) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_6 :
    ([804,56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 804) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_7 :
    ([56,960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 56) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_4_8 :
    ([960] : List Nat).all (checkOne 10 [432,518,73,584,7,146,804,56,960] [(186,4)] 960) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_4 : SolvedPlus 2 4 := by
  refine ⟨10,[432,518,73,584,7,146,804,56,960],⟨[(186,4)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_4_0,plus2_4_1,plus2_4_2,plus2_4_3,plus2_4_4,plus2_4_5,plus2_4_6,plus2_4_7,plus2_4_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_0 :
    ([273,1570,204,580,1194,3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 273) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_1 :
    ([1570,204,580,1194,3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 1570) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_2 :
    ([204,580,1194,3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 204) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_3 :
    ([580,1194,3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 580) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_4 :
    ([1194,3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 1194) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_5 :
    ([3,1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 3) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_6 :
    ([1840,60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 1840) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_7 :
    ([60,1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 60) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_5_8 :
    ([1984] : List Nat).all (checkOne 11 [273,1570,204,580,1194,3,1840,60,1984] [(158,3),(1361,8),(173,3)] 1984) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_5 : SolvedPlus 2 5 := by
  refine ⟨11,[273,1570,204,580,1194,3,1840,60,1984],⟨[(158,3),(1361,8),(173,3)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_5_0,plus2_5_1,plus2_5_2,plus2_5_3,plus2_5_4,plus2_5_5,plus2_5_6,plus2_5_7,plus2_5_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_0 :
    ([545,1094,408,138,1364,1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 545) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_1 :
    ([1094,408,138,1364,1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 1094) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_2 :
    ([408,138,1364,1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 408) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_3 :
    ([138,1364,1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 138) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_4 :
    ([1364,1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 1364) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_5 :
    ([1632,7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 1632) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_6 :
    ([7,120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 7) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_7 :
    ([120,1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 120) := by decide +kernel

set_option maxHeartbeats 4000000 in
private theorem plus2_6_8 :
    ([1920] : List Nat).all (checkOne 11 [545,1094,408,138,1364,1632,7,120,1920] [(186,3),(327,2),(316,4)] 1920) := by decide +kernel

set_option maxHeartbeats 6000000 in
theorem plus2_6 : SolvedPlus 2 6 := by
  refine ⟨11,[545,1094,408,138,1364,1632,7,120,1920],⟨[(186,3),(327,2),(316,4)],?_,?_,?_⟩,?_⟩
  · decide +kernel
  · decide +kernel
  · simp only [extended,walk,plus2_6_0,plus2_6_1,plus2_6_2,plus2_6_3,plus2_6_4,plus2_6_5,plus2_6_6,plus2_6_7,plus2_6_8,Bool.true_and]
  · unfold Lookup Latin.one
    decide +kernel

theorem certifiedPlus (v w : Nat) (a : v < 3) (b : w < 7) : SolvedPlus v w := by
  have first : v = 0 ∨ v = 1 ∨ v = 2 := by omega
  have next : w = 0 ∨ w = 1 ∨ w = 2 ∨ w = 3 ∨ w = 4 ∨ w = 5 ∨ w = 6 := by omega
  rcases first with rfl|rfl|rfl <;> rcases next with rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact plus0_0
  · exact plus0_1
  · exact plus0_2
  · exact plus0_3
  · exact plus0_4
  · exact plus0_5
  · exact plus0_6
  · exact plus1_0
  · exact plus1_1
  · exact plus1_2
  · exact plus1_3
  · exact plus1_4
  · exact plus1_5
  · exact plus1_6
  · exact plus2_0
  · exact plus2_1
  · exact plus2_2
  · exact plus2_3
  · exact plus2_4
  · exact plus2_5
  · exact plus2_6

end Erasure.Star.Board

#print axioms Erasure.Star.Board.certifiedPlus
