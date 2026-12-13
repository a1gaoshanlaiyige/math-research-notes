# 105 与 210 阶圆分格：同为次数 12，为什么要换一个点？

105 次根的凸包有一个不可分解的次数 12 格点。再把每个根的相反数加入凸包后，这个点可以写成 **9 个根的和**。要在扩大的凸包中得到次数 12 的不可分解格点，可以换用下面的第二张表。

这里证明两个具体见证，不检验 1 到 11 次的所有格点，不据此断言 12 是最小次数。

## 1. 两个见证

取本原 210 次单位根 $\xi$，令 $\zeta=-\xi=\xi^{106}$，则 $\zeta$ 是本原 105 次单位根。记 $A=\mathcal O_{\mathbb Q(\xi)}=\mathbb Z[\zeta]$。通过 $\iota(x)=1\otimes x$ 把 $A$ 嵌入 $48$ 维实向量空间 $\mathbb R\otimes_{\mathbb Z}A$。在此空间取实凸包

```math
P=\operatorname{conv}_{\mathbb R}\{\iota(x): x^{105}=1\},\qquad
S=\operatorname{conv}_{\mathbb R}\{\iota(x): x^{210}=1\}
=\operatorname{conv}_{\mathbb R}(P\cup(-P)).
```

两处取的都是所有相应的单位根，不限于本原根。以下每张指数表有 24 项：

```text
P: 21 42 57 72 93 9 45 66 60 75 90 35 77 8 29 11 26 41 28 49 85 22 16 31
S: 168 78 93 150 66 87 54 69 14 134 149 200 116 137 68 83 94 88 40 166 187 55 181 202
```

**定理。** 令 $2h_P=\sum_{e\in P\text{ 表}}\zeta^e$，$2h_S=\sum_{e\in S\text{ 表}}\xi^e$。两点都在整数格内。对于 $(T,h)=(P,h_P)$ 或 $(S,h_S)$，有 $h\in12T$，而 $a,b>0$ 为正整数、$a+b=12$ 时，不存在 $x\in aT\cap A$ 和 $y\in bT\cap A$ 满足 $h=x+y$。特别地，把一个加数与其余 11 个分开，利用凸性就得到：各自的点都不是 12 个本多面体中格点的和。这里允许加数重复，也不要求加数是顶点。

注意它们不是同一个点。记 $g_T(h)=\min\{t\ge0:h\in tT\}$。这是包含该点所需的最小实放大倍数，未必是对称范数。精确值如下：

```math
\begin{array}{c|rr}
& g_P & g_S\\\hline
h_P & 12&9\\
h_S & 16&12
\end{array}
```

尤其 $h_P$ 放到带符号模型中不但失去不可分解性，而且直接能写成 $\xi$ 的 9 个幂的和，指数为 $126,140,8,134,16,15,135,101,7$。由于 $0\in S$，再补三个零格点即可得到 12 项分解。反过来，$h_S$ 甚至不在 $12P$ 中。

## 2. 选点规则与坐标

点的选择来自 [first-holes-105-and-210 §3](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/main/cyclotomic/first-holes-105-and-210.md) 的七层正号构造和它引用的 [first-hole §4](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/blob/main/cyclotomic/first-hole.md) 带符号构造。沿用先前张量模型的坐标顺序 $(3,7,5)$，把原文的 $(a,c,z)$ 记成 $(a,z,c)$；带符号情形给两条重色零纤维均指定 $(+,+,-)$。原文中先选择公共参考层再相减，得到同一点，因为沿 7 轴的几何级数之和为零。下方只使用 24 个点的半和，本证书不依赖原文的任何全局搜索、分母界或逐层极小值。

令 $C_{azc}=v_{3,a}\otimes v_{7,z}\otimes v_{5,c}$，其中 $v_{p,j}$ 是前 $p-1$ 个标准基列或其负和（末列）；从 0 编号，按字典序排列。标准基 $(i,j,k)$ 送到 $\zeta^{35i+15j+21k}$。每轴非平凡根几何和等于零，故相同公式对所有列成立；按模 3、7、5 分别看，指数模 105 恰不重不漏。由圆分整数环的整数幂基定理（Mathlib 4.26.0 的 [integralPowerBasis](https://github.com/leanprover-community/mathlib4/blob/v4.26.0/Mathlib/NumberTheory/NumberField/Cyclotomic/Basic.lean#L843-L858)），这些像张成整个整数环。两端的自由秩都是 48，故这是整格同构。对 $e=35a+15z+21c\bmod 105$，因为 $\zeta=\xi^{106}$，$C_{azc}$ 和 $-C_{azc}$ 分别对应 $\xi$ 的 $106e$ 次幂和 $106e+105$ 次幂（模 210）。

## 3. 用评分和二倍左逆排除分解

对每组 24 个列向量，以 $B$ 记其 $48\times24$ 矩阵。以下都是精确的有限算术，附一个仅依赖 Python 标准库的复算证书：

- $B\mathbf1$ 逐坐标为偶数；所以半和 $h$ 是整点且 $h/12$ 是 24 列的平均。
- 评分 $E$ 在标记列恰等于 3，所有其余列至多 2。因而 $E(h)=36$，而 $h\in tT$ 蕴含 $36\le 3t$，故 $g_T(h)=12$。
- 取脚本中的 24 个行号 $R$，方阵 $B_R$ 的行列式分别为 $-2,+2$。把 $2B_R^{-1}$ 的第 $j$ 列放在第 $R_j$ 个位置，其余列补零，得到 $24\times48$ 整矩阵 $U$。可验 $UB=2I$，所有行的模 2 余数相同；非零元数分别为 143、100，元的绝对值至多 2。

若 $x+y=h$ 如上，$E(x)\le 3a$ 和 $E(y)\le3b$ 均取等，故二者均须由标记列非负表示：$x=B\lambda, y=B\mu$，系数分别和为 $a,b$。由 $UB=2I$ 得 $\lambda+\mu=\tfrac12\mathbf1$；而 $2\lambda=Ux$ 是整向量，所有坐标模 2 相同。由 $\mu\ge 0$，每个坐标又只能为 0 或 1，故 $\lambda$ 全零或全为一半，矛盾。

表中非对角项的下界由另外两个整系数线性评分给出：脚本中的 `YS` 在 $S$ 上的最大值为 1，在 $h_P$ 处为 9；`YP` 在 $P$ 上的最大值为 1，在 $h_S$ 处为 16。上界分别使用上述 9 根和，以及另一份可重复的 32 个正列的半和。后者不能直接由逐个改写负号得出：此处有 9 个负号，各用两个 105 次根替换会得到 33 项。实际 32 项的 $\zeta$ 指数是：

```text
63 78 9 45 66 102 12 54 48 14 29 23 17 95 11 47
68 104 58 79 52 94 67 88 40 61 97 97 13 13 34 34
```

## 4. 不依赖 Lean 的完整算术复算

把下面代码保存为 `check.py`，用 `python3 -B check.py` 运行。只使用 Python 3.9 以上标准库。输出包括两张指数表、两个 48 维点及 9 根表示。前两组报告中的行列式和非零元数应为 `-2, 143` 和 `2, 100`。

```python
from itertools import product
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Do not use -O")
EP = [-3,3,3,-5,-5,0,3,0,-4,-5,3,3,3,3,-4,0,3,0,1,0,3,0,-2,0,
      3,-3,3,2,2,-2,-6,3,2,2,-1,-1,0,-6,2,2,-5,3,0,0,-3,3,0,-2]
ES = [-2,-2,2,3,1,-1,-2,3,-1,2,0,-3,3,3,-3,-1,-1,-1,2,-2,-2,-2,2,-1,
      0,0,-2,-1,-2,-1,2,-2,1,-2,2,2,-2,-1,2,2,3,3,-3,-1,-1,-1,1,3]
RP = [0,1,2,3,4,6,8,10,11,12,13,16,20,24,25,26,28,29,30,31,33,37,41,45]
RS = [0,3,7,11,12,13,14,15,17,19,23,25,29,33,37,38,39,40,41,42,44,45,46,47]
L = [(2,(0,1,2)),(1,(0,2)),(0,(1,)),(-1,(1,))]+[(-1,())]*3
def pos(a,z,c):
    i,J = L[z]
    return int((a==c and a<=1) ^ (a==i) ^ (c in J))
def sgn(a,z,c):
    j = [0,0,0,1,2][c]
    k = [0,0,0,1,2,3,3][z]
    if a+1 != j^k: return 0
    v = [1,1,-1,1,1]
    if k==3: return v[c]*(1 if z==5 else -1)
    if j==0: return v[c]
    if k==0: return v[z]
    return 1
def axis(p,j,i): return -1 if j==p-1 else int(i==j)
def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))
def vsum(U): return [sum(x) for x in zip(*U)]
def eye(n): return [[int(i==j) for j in range(n)] for i in range(n)]
def inverse(M):
    n=len(M)
    A=[list(map(Q,r+s)) for r,s in zip(M,eye(n))]
    d=Q(1)
    for k in range(n):
        j=next(j for j in range(k,n) if A[j][k])
        if j!=k:
            A[k],A[j]=A[j],A[k]; d=-d
        t=A[k][k]; d*=t
        A[k]=[x/t for x in A[k]]
        for i in range(n):
            if i!=k:
                a=A[i][k]
                A[i]=[x-a*y for x,y in zip(A[i],A[k])]
    assert [row[:n] for row in A]==eye(n)
    return d,[row[n:] for row in A]

T=list(product(range(3),range(7),range(5)))
basis=list(product(range(2),range(6),range(4)))
C=[[axis(3,a,i)*axis(7,z,j)*axis(5,c,k) for i,j,k in basis] for a,z,c in T]
D=C+[[-x for x in v] for v in C]
P=[(35*a+15*z+21*c)%105 for a,z,c in T]
S=[(106*i+f)%210 for f in (0,105) for i in P]
assert sorted(P)==list(range(105)) and sorted(S)==list(range(210))
def check(cols, rule, E, R, exp):
    idx=[j+105*(rule(*v)<0) for j,v in enumerate(T) if rule(*v)!=0]
    scores=[dot(E,v) for v in cols]
    assert max(scores)==3 and sorted(idx)==[j for j,v in enumerate(scores) if v==3]
    assert max(s for s in scores if s<3)==2
    assert len(idx)==len(R)==len(set(R))==24
    marked=[cols[j] for j in idx]
    twice=vsum(marked)
    assert all(x%2==0 for x in twice)
    h=[x//2 for x in twice]
    assert dot(E,h)==36
    det,M=inverse([[v[i] for v in marked] for i in R])
    assert abs(det)==2
    U=[[0]*48 for _ in range(24)]
    for a,row in enumerate(M):
        for i,x in zip(R,row):
            u=2*x
            assert u.denominator==1 and abs(u)<=2
            U[a][i]=int(u)
    assert all(dot(x,y)==2*int(i==j) for i,x in enumerate(U) for j,y in enumerate(marked))
    assert all((x-y)%2==0 for row in U for x,y in zip(row,U[0]))
    assert all(dot(row,h)==1 for row in U)
    return (idx,h,U,[exp[j] for j in idx],int(det))
CP=check(C,pos,EP,RP,P)
CS=check(D,sgn,ES,RS,S)
nine=[1,35,43,44,81,110,115,156,177]
assert CP[1]==vsum([D[j] for j in nine])
YP=[0,-1,-1,1,1,-2,1,1,1,-1,1,-2,1,1,-2,0,-2,1,1,0,-2,1,1,-1,
    -1,0,1,-1,-1,1,-2,1,0,0,1,1,0,-1,1,1,1,1,-2,-1,1,-2,1,1]
YS=[-1,1,0,0,-1,1,0,0,-1,0,1,-1,1,0,0,-1,1,0,-1,1,0,-1,1,1,
    1,0,1,-1,0,-1,-1,1,1,-1,0,1,0,-1,-1,1,0,1,0,-1,-1,1,0,0]
thirtytwo=[3,8,14,15,16,22,27,29,33,39,44,48,52,55,56,62,63,69,83,84,87,89,92,93,95,96,102,102,103,103,104,104]
assert len(thirtytwo)==32 and vsum([C[j] for j in thirtytwo])==[2*x for x in CS[1]]
assert max(dot(YP,v) for v in C)==1 and dot(YP,CS[1])==16
assert max(dot(YS,v) for v in D)==1 and dot(YS,CP[1])==9
if __name__=="__main__":
    for l,(idx,h,U,pw,d) in ((105,CP),(210,CS)):
        print(l,"det",d,"nonzero",sum(x!=0 for r in U for x in r))
        print("indices",idx)
        print("powers",pw)
        print("coordinates",h)
    print("positive point as nine signed powers",[S[j] for j in nine])
```

复算只用整数和精确有理数。评分是预先给出的 48 个整数，读者不需要复现寻找评分的过程。

## 5. Lean 证明的精确入口

这里的实凸包定义用 `ι` 把整数环嵌入其与 $\mathbb R$ 的张量积。`TwelveAudit.concrete` 是两个不同整数环中的成对结论。`TwelveAudit.cross` 通过 `Signed210.integralIso` 把第一个点送到第二个整数环，再比较同一格中的放大倍数。`ExactCost n x t` 表示使 $x$ 落在全部 $n$ 次根的凸包的放大像中的最小非负实数是 $t$。

以下摘录自 `lean/Audit12.lean`，依赖完整源码。Lean 使用标准本原根；任意本原根下的结论也可直接使用 §2 的坐标证明。

```lean
import Twelve

noncomputable section
set_option autoImplicit false

open NumberField Tensor105 Cyclo105 Twelve
open scoped TensorProduct

namespace TwelveAudit

/-- A literal real-hull statement. This is not a claim of minimality. -/
theorem concrete :
    let Prop12 := fun {A : Type} [CommRing A] (n : ℕ) (z : A) =>
      let ι : A →ₗ[ℤ] (ℝ ⊗[ℤ] A) := TensorProduct.mk ℤ ℝ A 1
      let P := convexHull ℝ (ι '' {u : A | u ^ n = 1})
      let D := fun (k : ℝ) (x : A) => ∃ y ∈ P, k • y = ι x
      Function.Injective ι ∧ IsLeast {s : ℝ | 0 ≤ s ∧ D s z} 12 ∧
      (∀ a b : ℕ, 0 < a → 0 < b → a+b = 12 →
        ∀ x y : A, D a x → D b y → x+y ≠ z) ∧
      (∀ xs : List A, xs.length = 12 → (∀ x ∈ xs, D 1 x) → xs.sum ≠ z)
    (∃ h : 𝓞 (CyclotomicField 105 ℚ),
      2*h = ∑ i : Fin 24, root105_primitive.toInteger ^ Positive.powers[i].val ∧
      Prop12 105 h) ∧
    (∃ h : 𝓞 (CyclotomicField 210 ℚ),
      2*h = ∑ i : Fin 24, Signed210.root210_primitive.toInteger ^ Signed.powers[i].val ∧
      Prop12 210 h) :=
  ⟨⟨hp,formulaP,Cyclo105.integer_embedding,positive12⟩,
    ⟨hs,formulaS,Signed210.integer_embedding,signed12⟩⟩

/-- Keep the two original points separate, and compare in the same ring. -/
theorem cross :
    ExactCost 210 (Signed210.integralIso hp) 9 ∧
    ExactCost 105 hs 16 ∧
    ∃ w : Fin 9 → Signed210.O210, (∀ i, (w i)^210 = 1) ∧
        (∑ i, w i) = Signed210.integralIso hp :=
  ⟨positive_as_signed, signed_as_positive, nine_steps⟩

end TwelveAudit
```

还有三个核验入口：`TwelveAudit.marked_tables` 检查七层翻转、异或与定向规则，`TwelveAudit.distinct_tables` 检查两表分别无重复，`TwelveAudit.exact_nine` 固定第一个点在第二个整数环中的 9 项指数。两个 `finite` 声明验证各自的有限数据。内核直接检查代入的整数矩阵关系，不依赖 Python 求逆程序的正确性。

**复验条件。** 本页自带的 §4 脚本可单独运行。Lean 源与完整构建脚本另行保留，未随本页同步。完整源码入口为 `lean/Audit12.lean`，构建脚本 `verify.py` 会依次核对清单、复算 §4、重建数据文件并在临时目录顺序编译八份源码，最后检查七项公理报告。

**实际范围。** 本次使用 Lean 与 Mathlib 4.26.0。三个既有模块 `Tensor105`、`Cyclo105`、`Signed210` 核对源文件后沿用已验证的编译缓存。五个新模块全部以 `--trust=0 --threads=1` 逐份通过，未另行执行包含三个旧依赖的全量重编译。七项公理报告仅用到 `propext`、`Classical.choice`、`Quot.sound` 的子集，无新增公理、`sorry` 或 `native_decide`。上述结果不包含外部同行评审或首创性判断。

| 冻结源码 | SHA-256 |
|---|---|
| `lean/Audit12.lean` | `6cfa5666caf5b67bc4950823f6a427f8043e3a43bc75b5c6a6a741f416cd89c0` |
| `lean/Base12.lean` | `ed0fdeb98d04581bd769a43274a73266ff8f6eb5986a8ed554a79d9ba8de7059` |
| `lean/Cyclo105.lean` | `347da64ea7a890bde5a3d30fffaa79c2713305f54b4c3179fd156987884ccb6b` |
| `lean/Positive12.lean` | `55224b9c09f3dbb7632f18850178030a22e3a06c28086a08fc65e0a4262022e6` |
| `lean/Signed12.lean` | `4dc921bc3e5f0392fc67a9c7383479809268e37f6dbd67263e69d2736b13618f` |
| `lean/Signed210.lean` | `345fb4ce0204c5dec10890570585372e7b73052def8bb257e089fc8e9b94a53b` |
| `lean/Tensor105.lean` | `20c71b86dbbc5e4d4026a52b62db4e37aee6b7c03d0ee8de25ed04e87c695ff1` |
| `lean/Twelve.lean` | `885d34c61d6011a6f75be166a965295dc503639af8713ed96df6f99834e87687` |
