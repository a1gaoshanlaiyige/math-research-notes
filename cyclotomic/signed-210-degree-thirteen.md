# 210 阶圆分格：加入所有负列后，次数 13 的见证仍不可分解

取本原 210 次单位根 $\xi$，记 $A=\mathcal O_{\mathbb Q(\xi)}$。通过 $\iota(x)=1\otimes x$ 把 $A$ 看成 $\mathbb R\otimes_{\mathbb Z}A$ 中的格。令

```math
P=\operatorname{conv}_{\mathbb R}\{\iota(x): x\in A,\ x^{210}=1\}.
```

这是 **48 维**实向量空间里的凸包，取的是全部 210 次单位根，不仅是本原根，也不是在复平面上作图。

## 1. 显式结论

取下列 26 个指数：

```text
126 42 120 30 24 144 138 48 98 134 44 80 200
 26 152 146 62 154 148 58 136 52 46 172 40 160
```

**定理。** 由 $2h=\sum_e\xi^e$ 确定的元素 $h$ 属于 $A$，且 $\iota(h)\in13P$。对每对正整数 $a+b=13$，不存在 $x,y\in A$ 满足

```math
x+y=h,\qquad \iota(x)\in aP,\qquad \iota(y)\in bP.
```

所以 $h$ 也不能写成 $P$ 中 13 个格点之和。允许重复，也允许取非顶点格点。

这里的 13 是这个固定见证的次数。定理**不判定最小次数**，也不主张一般阶数的通式。

## 2. 为什么是同一个整数格、不同的凸包

需要分清三件事。

1. **多项式。** 取负在本原 105 次根与本原 210 次根之间给出双射：105 是奇数；若 $\xi$ 的阶为 210，则 $-\xi=\xi^{106}=(\xi^2)^{53}$，而 $\gcd(53,105)=1$。由于 $\varphi(105)=48$ 为偶数，$\Phi_{210}(X)=\Phi_{105}(-X)$，没有额外的负号。
2. **整数格。** 令 $\zeta=-\xi$。在共同环境中 $\mathbb Q(\zeta)=\mathbb Q(\xi)$，整数环相同。Lean 的两个标准圆分域是分别构造的类型；代码给出域同构和整环同构，指定 $\zeta_{105}\mapsto-\xi$，而非仅证明秩相等。
3. **根集合。** $x^{210}=1$ 等价于 $x^{105}=1$ 或 $(-x)^{105}=1$。在特征零，两类不交。若 $P_0$ 是 105 次根的凸包，则 $P=\operatorname{conv}(P_0\cup(-P_0))$。整环相同，并不能保证凸包扩大后仍然不可分解。

## 3. 证明：一个相差 12 的评分和一个行列式

以下给出一份不需要运行 Lean 的独立证明。末尾的短脚本只复算其中的有限算术。

**整数坐标。** 每个 $p\in\{3,7,5\}$ 取 $p$ 个列向量 $v_{p,j}\in\mathbb Z^{p-1}$，从 0 编号，前 $p-1$ 个为标准基，末列为标准基的负和。用字典序排列

```math
c_{abc}=v_{3,a}\otimes v_{7,b}\otimes v_{5,c},\quad
0\le a<3,\quad 0\le b<7,\quad 0\le c<5.
```

把 48 个标准基向量 $(i,j,k)$ 送往 $\zeta^{35i+15j+21k}$，其中 $0\le i<2,0\le j<6,0\le k<4$。三个非平凡单位根各自的几何级数为零，故 $c_{abc}$ 恰好送往 $\zeta^{35a+15b+21c}$。按模 3、7、5 分别查看，105 个指数不重不漏。由圆分整数环的整数幂基定理（Mathlib 4.26.0 的 [integralPowerBasis](https://github.com/leanprover-community/mathlib4/blob/v4.26.0/Mathlib/NumberTheory/NumberField/Cyclotomic/Basic.lean#L843-L858)），这些像张成整个 $A$。两端都是秩 48 的自由阿贝尔群，满射就是同构。原列对应 $\xi$ 的全部偶次幂，负列对应全部奇次幂。

**有限数据。** 令 $E$ 为下面脚本给出的 48 个整数定义的线性评分，$I$ 为所有得分 128 的原列的下标集。按下列顺序核对：

- 原列最高为 128，恰有 26 列达到；新增的所有负列最高只有 **116**。按原列顺序，$I$ 对应的指数就是 §1 的表。
- 这 26 列的和逐坐标为偶数，故半和 $h$ 确是格点。$\iota(h)/13$ 是这 26 个点的平均值，$E(h)=1664=13\cdot128$。
- 记 $C$ 为这 26 列组成的 $48\times26$ 矩阵。取脚本中行号 $R$ 得到方阵 $S=C[R,:]$，则 $\det S=2$。

**回到同一张面。** 把评分实线性延拓，仍记为 $E$。对每个 $z\in P$ 有 $E(z)\le128$；等号时所用凸组合的每个正权项必须都得 128 分，因此只能取 $I$ 中的列。若定理中的分解成立，则 $E(x)\le128a$ 与 $E(y)\le128b$ 相加后恰取等，两项各自取等。故存在非负实向量 $\alpha,\beta$，使得

```math
x=C\alpha,\quad y=C\beta,\quad
\sum_i\alpha_i=a,\quad \sum_i\beta_i=b.
```

$S$ 可逆，所以 $\alpha+\beta=\tfrac12\mathbf1$。特别地，每个 $\alpha_i$ 都在 $[0,1/2]$。

**只剩两个余类。** 由 $x$ 整得 $S\alpha\in\mathbb Z^{26}$。群 $S^{-1}\mathbb Z^{26}/\mathbb Z^{26}$ 的阶为 $|\det S|=2$，其中 $\tfrac12\mathbf1$ 给出非零余类，因为 $S\mathbf1$ 逐项为偶数。因此 $\alpha$ 的所有坐标要么都为整数，要么都属于 $1/2+\mathbb Z$。结合区间限制，$\alpha$ 只可能是零向量或 $\tfrac12\mathbf1$，与 $a,b>0$ 矛盾。若存在 13 个一次格点的表示，则把首项与后 12 项分开，后 12 项的平均仍在凸包中，同样矛盾。

## 4. 只复制这一段即可复算

Python 3 标准库；没有第三方依赖、浮点数或外部数据文件。输出为 `26 116 2`，分别是面上列数、新增负列最高分与所选子式的行列式。

```python
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O")

def axis(p, a, i):
    return -1 if a == p-1 else int(a == i)

def det(rows):
    a = [list(map(Q, row)) for row in rows]
    n = len(a)
    d = Q(1)
    for k in range(n):
        j = next(j for j in range(k,n) if a[j][k])
        if k != j:
            a[k], a[j] = a[j], a[k]
            d = -d
        d *= a[k][k]
        for j in range(k+1,n):
            t = a[j][k] / a[k][k]
            a[j] = [x-t*y for x,y in zip(a[j],a[k])]
    return d

E = [-24,128,128,-116,128,34,34,-98,128,34,34,-98,
     -58,-49,-49,28,-58,-49,-49,28,-58,-49,-49,128,
     12,-64,-64,128,-64,-17,-17,-30,-64,-17,-17,-30,
     128,-79,-79,62,128,-79,-79,62,-70,128,128,-96]
R = [1,2,4,7,8,12,16,17,18,19,20,23,24,25,26,27,28,31,
     32,35,36,37,38,40,45,46]
exponents = [126,42,120,30,24,144,138,48,98,134,44,80,200,
             26,152,146,62,154,148,58,136,52,46,172,40,160]
basis = list(product(range(2),range(6),range(4)))
labels = list(product(range(3),range(7),range(5)))
C = [[axis(3,a,i)*axis(7,b,j)*axis(5,c,k) for i,j,k in basis]
     for a,b,c in labels]
powers = [106*(35*a + 15*b + 21*c) % 210 for a,b,c in labels]
assert len(E)==48 and sorted(powers)==list(range(0,210,2))
scores = [sum(x*y for x,y in zip(E,v)) for v in C]
scores += [-x for x in scores]
assert max(scores)==128 and max(scores[105:])==116
I = [j for j,x in enumerate(scores) if x==128]
assert len(I)==len(R)==26 and [powers[j] for j in I]==exponents
twice = [sum(C[j][r] for j in I) for r in range(48)]
assert all(t%2==0 for t in twice)
assert sum(e*(t//2) for e,t in zip(E,twice))==1664
D = det([[C[j][r] for j in I] for r in R])
assert abs(D)==2
print(len(I),max(scores[105:]),D)
```

## 5. Lean 证明对应到哪里

Lean 证明采用另一种等价的整数步骤：旧证书显式给出 $U=2S^{-1}$，检查 $US=2I_{26}$ 和 $U$ 各行模 2 相同。因而 $2\alpha=U(S\alpha)$ 是整数向量，各坐标同奇偶。新增的核心引理 `Signed210.signed_face` 以及 `return_to_face` 对真实实凸包和任何正次数成立，`carry` 把假设分解送回 105 阶已经排除的情形。上面的 Python 行列式验证不作为 Lean 前提。

最终入口是 `Audit210.lean` 的下列声明。这里 `powers210` 是 §1 原表；`formula_pow` 证明它与整环同构下的旧见证相符，`exponents_distinct` 证明 26 个指数互异。

```lean
import Signed210

noncomputable section
set_option autoImplicit false
open NumberField
open scoped TensorProduct

namespace Signed210Audit

theorem concrete :
    let A := 𝓞 (CyclotomicField 210 ℚ)
    let ι : A →ₗ[ℤ] (ℝ ⊗[ℤ] A) := TensorProduct.mk ℤ ℝ A 1
    let P := convexHull ℝ (ι '' {x : A | x ^ 210 = 1})
    let D := fun (k : ℕ) (z : A) => ∃ y ∈ P, (k:ℝ) • y = ι z
    Function.Injective ι ∧
    ∃ z : A, (2 * z = ∑ i : Fin 26, Signed210.root210_primitive.toInteger ^
                                         Signed210.powers210[i].val) ∧
    D 13 z ∧
    (∀ a b : ℕ, 0 < a → 0 < b → a+b = 13 →
      ∀ x y : A, D a x → D b y → x+y ≠ z) ∧
    (∀ xs : List A, xs.length = 13 → (∀ x ∈ xs, D 1 x) → xs.sum ≠ z) :=
  ⟨Signed210.integer_embedding, Signed210.witness210, Signed210.formula_pow,
    Signed210.degree13⟩

end Signed210Audit
```

这段入口依赖完整的源码目录，不是单独复制就能编译的无依赖代码。Lean 定理取标准的本原根；换取任意本原根也可由圆分域自同构传递，§3 的整数坐标证明则直接适用于任取的本原根。

**复验入口。** 在含 `Tensor105.lean`、`Cyclo105.lean`、`Signed210.lean`、`Audit210.lean` 和 `verify.py` 的完整目录中，使用 Lean 与 Mathlib 4.26.0、Python 3.9 以上：

```sh
lake update
lake exe cache get Mathlib.NumberTheory.NumberField.Cyclotomic.Basic Mathlib.Analysis.Convex.Combination Mathlib.LinearAlgebra.TensorProduct.Tower
lake env python3 verify.py --negative
```

默认从临时目录重新编译四个本地源文件。负对照要求 Lean 拒绝“旧列编号 3 的负列得分至多 115”，实际为 116。

**实际核验范围。** 旧的两个 105 模块沿用此前已编译核验、源文件 SHA-256 一致的本地缓存；新增两个模块在 Lean 4.26.0 下使用 `--trust=0 --threads=1` 编译并通过解压复验。7 项公理检查和负对照均通过。主定理仅报告 `propext`、`Classical.choice` 和 `Quot.sound`；无新增公理、`sorry` 或 `native_decide`。这是形式证明及内部复算，不是外部同行评审或首创性判断。

| 冻结源码 | SHA-256 |
|---|---|
| Tensor105.lean | `20c71b86dbbc5e4d4026a52b62db4e37aee6b7c03d0ee8de25ed04e87c695ff1` |
| Cyclo105.lean | `347da64ea7a890bde5a3d30fffaa79c2713305f54b4c3179fd156987884ccb6b` |
| Signed210.lean | `345fb4ce0204c5dec10890570585372e7b73052def8bb257e089fc8e9b94a53b` |
| Audit210.lean | `bf823bfdedaa1be7250beb29ae90a25fff078020979bae66f575775abd0213ef` |
