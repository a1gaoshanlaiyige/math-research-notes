# The leading constant for one finite flat transfer

> **导读**　只允许根理想的 $D$ 次幂为零的有限底环；先保留所有换底，再加一张任意秩的有限平坦推前。第一层 Frobenius 算子何时一定可以读出？答案的首项是 $\sqrt{12p}$，而且上下界只差两个整数单位。
>
> 单算一个幂零矩阵的 Witt 迹还不够，因为推前的源和靶必须同时满足厚度限制。关键是消去每一阶时都换一个截断长度：降一阶幂零长度，正好由外面多出的一个根理想因子付账。这是未经同行评议的研究稿。

## 1. Statement

Use a finite field $k$ of characteristic $p$ and smooth commutative formal Lie groups $G/k$. Test on the radicals $I_A$ of finite commutative $k$-algebras with $I_A^D=0$, retaining all pullbacks on $H_G(A)=G[I_A]$. In the range $2\le D\le p$, pullbacks alone see the tangent spaces and their $k$-linear maps. A **sufficient transfer** is one finite flat map of these algebras such that requiring compatibility also with its additive pushforward gives exactly the maps intertwining the residual Cartier operator $F$, for every pair of groups. A transfer is **invisible** if it imposes no extra condition for any pair. For formal Jacobians the tests are relative $K_0$ of the curves and genuine finite flat pushforward.

For primes $p\ge211$ put

```math
\begin{split}
 L(H)&=3\lfloor p/H\rfloor+1+\mathbf1_{2(p\bmod H)>H},\\
 E_p&=\min_{6\le H<p,\ H\text{ integral}}\big(H+L(H)\big).
 \end{split}                                                     \tag{1}
```

**Theorem.** Every transfer with $D<E_p-2$ is invisible. There is a sufficient transfer with $D=E_p$ between finite free local test algebras with unchanged residue field. Thus for the least sufficient thickness $D_p$,

```math
E_p-2\le D_p\le E_p,\qquad D_p=\sqrt{12p}+O(1).            \tag{2}
```

No rank constraint is put on the lower bound. At a minimizing $H$ the construction has rank $H+L(H)H(H-1)/2$. We do not decide in general which of the three integer possibilities in (2) occurs.

Here is the comparison input, with the same conventions as in [*Square-root thickness*, §§1–2](square-root-thickness-for-one-finite-flat-transfer.md). A non-invisible transfer requires, on some local component after a finite separable extension splitting the residue fields, multiplication by an element of $I_B$ whose matrix $X$ over $A$ has

```math
S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}
                                    \ne0.
```

This is the integral polynomial evaluated in the given ring. Conversely, a witness of this kind on a local component over the given field is sufficient, because the higher Witt digits vanish in the indicated thickness range. For a formal group the extra equation reads off precisely commutation with $F$; see also [*Cubic transfers*, §§1–3](cubic-transfers-recover-frobenius.md). We use no assumption that every particular pair of formal groups needs this information.

For $6\le H<p$, one has $|L(H)-3p/H|\le1$. Thus $\sqrt{12p}-1\le E_p\le\sqrt{12p}+2$ by taking $H=\lceil\sqrt{3p}\rceil$ for the upper bound. In particular $E_p<p$.

## 2. Upper bound, saving the last radical power

Use the commutative realization in [*Exact radical depth*, Theorem A and §9](exact-radical-depth-of-a-nilpotent-witt-trace.md), abbreviated [R]. For $L=L(H)$ it gives $A$ with $\mathfrak n^{L+1}=0,\ \mathfrak n=I_A$, a free module $M$ of rank $LH(H-1)/2$, and $X^H=0$ on $M$ with $S(X)\ne0$. The special fibre uses Jordan blocks of lengths **at most $H-1$**. In particular

```math
X^{H-1}M\subseteq\mathfrak n M.
```

Take $C=A[x]/x^H$, with $x$ acting by $X$, and $B=C\ltimes M$, a square-zero extension. Write $J=(\mathfrak n,x)\subset C$. Then $J^{H+L}=0$ and $J^{H+L-1} M=0$: the only term to check in the latter is $\mathfrak n^L X^{H-1}M$, which vanishes by the inclusion above. Consequently $I_B^{H+L}=0$. Multiplication by $x$ adds a shift block and preserves the nonzero value. Taking a minimizing $H$ proves the upper bound.

## 3. What the fixed-length calculation says about representatives

We isolate the precise feature of [R] we will use. It is stronger than the order of a particular trace in a quotient by commutators. We recall the notation so the distinction is explicit.

Fix $6\le H<p$. Take all colors $1\le i<H$, representing the chains $P_i=k[x]/x^i$ with shift $J$. For the block from $P_j$ to $P_i$ take **all** last-vector jumps

```math
x^{j-1}\longmapsto x^u,\qquad 0\le u<\min(i,j).       \tag{3}
```

Use a variable of weight $i-u$ for each, in matrix multiplication order, forming the perturbation $Y$. They are noncommuting arrows with matching block indices. Let $Z_H$ be the sum of matrix traces of the mixed length-$p$ necklaces in $J,Y$, one per orbit. We always work modulo words of length at least $p$ in the arrows. Weight is $p$ by cancellation along a closed path. The value on a block representation, after the remaining trace over the multiplicity spaces, is $S(J+Y)$ when the coefficients lie in an ideal with $p$-th power zero.

Call a jump forbidden at $H$ if $u<i+j-H$; the rest are allowed. For $X=J+Y$, take the scalar entries of $X^H(1_j)$ at $x^b$ in the $i$-th chain. We will use two types of equations.

* Each forbidden jump is the linear part of such an entry, with $b=u+H-j<i$.
* For $\max(i-j,0)\le b<\min(i,H-j)$ the entry has no linear part. Its quadratic part, on setting forbidden jumps to zero, is the corresponding relation (5) of [R]. Indeed a path goes through two jumps with exponents $u',u$ and intermediate length $k$, ending at exponent $u+u'+H-k-j$. The allowed range makes both jumps possible.

Use the slice $U_H$ of [R, §§3–4]. Its variables are allowed jumps $v$; substitute $Y=v+c(v)$, with correction of order at least two in the forbidden jumps' matrix positions. This choice of complement in [R] is valid: the forbidden jump representatives map bijectively under $d_1$ to its image. In this slice $X^H=0$, and the associated graded has exactly the quadratic relations just listed.

**Representative lemma.** Suppose $2\le l\le p-2$ and $W$ is a cyclic word sum of weight $p$ in (3), of order at least $l$ in the jumps. Suppose that upon the slice substitution its class in $U_H/[U_H,U_H]$ equals that of $Z_H$. If $l\ne L(H)$, its degree-$l$ part, restricted to allowed jumps, is zero modulo the quadratic relations and cyclic rotation.

**Proof.** The degree-$l$ part after substitution is precisely the restriction in the statement. If nonzero modulo those relations and rotations, it has a nonzero pairing with a rotation-invariant sum of cyclic tensors of allowed jumps annihilated by all adjacent products in the skew polynomial algebra of [R, §2].

The open-cut identity (7) of [R] still holds for this tensor test. Indeed conjugate by $1+h\theta$ with a free marker of square-zero occurrence, then restore the slice as in [R, §5]. The cyclic class of the substituted $W$ is invariant because it equals that of $Z_H$. Its variation at order $l$, counting only the old arrows, uses only the linear variation of each slot in its degree-$l$ part. With one marker the words are open paths, so the associated graded for the ordinary algebra, proved in [R, §4], suffices to test the two end products. This argument does **not** require the associated graded to commute with taking the cyclic quotient.

Now [R, §§6–8] apply without change: the tensor gives a nonzero cyclic homology class of chain degree $l-1$, polynomial degree $l$, and path degree $lH-2p$. The twisted three-step resolution there forces $l=L(H)$, a contradiction. This proves the lemma. In particular no assumption that $l$ is the first surviving order in the actual cyclic quotient was needed.

## 4. Decreasing the truncation length while raising the order

Suppose a non-invisible transfer exists with $D<E_p-2$, and take a witness $X$ as in §1. Let $h$ be its largest Jordan length modulo $\mathfrak n=I_A$, and put $t=D-h$. We have

```math
\mathfrak n^{t+1}=0,\qquad
  \mathfrak n^a X^b=0\ \ (a+b\ge D),\qquad p\le ht .           \tag{4}
```

For the first statement, $x^{h-1}$ is nonzero in the special fibre for the element $x\in I_B$ giving multiplication $X$. Thus it extends to an $A$-basis and is killed by $\mathfrak n^{D-h+1}$. The second follows from $x,\mathfrak n\subset I_B$, with $\mathfrak n$ viewed by its image. For the last, in a Jordan lift $J+Y'$ every cyclic walk of length $p$ contributing to $S$ needs at least $\lceil p/h\rceil$ radical entries, since $J^h=0$. The pure perturbation term vanishes by $\mathfrak n^p=0$.

In particular $D<\sqrt{12p}<p$ and $h\ge p/D>\sqrt{p/12}\ge4$. Also $2\le t\le p-2$. Conjugate the matrix once so that its perturbation uses just (3), taking arbitrary multiplicities for the different lengths. This needs no nilpotence length beyond (4): the representatives (3) give a complement to the image of $[J,-]$ by [R, (3)]. Remove the image successively in the powers of $\mathfrak n$. The second condition of (4) is unchanged by this conjugation.

For each order $l=2,\ldots,t$ set

```math
H_l=D-l+2 .                          \tag{5}
```

Thus $h+2\le H_l\le D<p$. At stage $l$ use the universal jumps (3) on **all** colors $i<H_l$. The particular matrix is obtained by allowing zero multiplicity for missing colors. We maintain a cyclic expression $W$ of weight $p$ and order at least $l$ with two properties:

* Its evaluation and multiplicity trace on the particular matrix still equal $S(X)$.
* On substituting the slice at $H_l$ it represents $Z_{H_l}$ modulo commutators.

Initially use $Z_D$. Its linear part is zero since $p>D$. At stage $l$ one has $H_l+l=D+2<E_p$, hence $l<L(H_l)$. By the representative lemma its degree-$l$ part is a linear combination of the following, up to cyclic rotation:

1. words containing at least one forbidden jump at $H_l$;
2. a quadratic relation at $H_l$ multiplied by $l-2$ other arrows.

Indeed restrict to the allowed letters and lift the resulting expression in the quadratic ideal; what is left has a forbidden letter. All operations may be taken at weight $p$, since the relations are homogeneous for that weight.

First subtract the expressions of type 2, replacing each quadratic relation by the **entire** corresponding entry of $X^{H_l}(1_j)$. This has no term of degree less than two, and at degree two any extra terms contain a forbidden letter. Then remove the remaining expressions of type 1 by replacing a chosen forbidden letter in each by the entire entry with that linear part. The new expression has order at least $l+1$.

The first property is preserved because every subtracted term is, after cyclic rotation, an entry of $X^{H_l}$ multiplied by at least $l-2$ radical factors:

```math
(l-2)+H_l=D .
```

The second property is preserved not only at the present slice but upon passing to the next one. Drop the color $H_l-1$ by setting all words visiting it to zero. This does not affect the evaluation since that color exceeds $h$. The original necklace sum restricts to the necklace sum for the remaining colors. Each correction made so far is still an entry of a matrix power $X^{H_i}$, $i\le l$, times outside arrows on the restricted colors, or vanishes when an outside index is dropped. All the powers vanish in the new slice because $H_i\ge H_{l+1}$. Equivalently, before applying any slice, the expression differs from the original sum only by the recorded power corrections and commutators. This is why one need not identify two different slices as filtered algebras.

After the last step the value on the particular matrix belongs to $\mathfrak n^{t+1}=0$, contrary to $S(X)\ne0$. This proves (2).

The two units of slack in (2) have a concrete origin: the first-order obstructions in the slice are quadratic relations, so at order $l$ only $l-2$ **outside** radical factors are assured. Counting the two letters inside the relation as additional outside factors would not be justified by (4).
