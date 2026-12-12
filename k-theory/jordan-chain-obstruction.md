# A Jordan-chain obstruction to detecting Frobenius by one transfer

> **中文导读。** 取任意秩的有限平坦映射，要求两个底环的根理想的 $D$ 次幂都为零。若沿它推前能在原有的换底测试之外增加信息，则在第一层必有 $D\ge\sqrt{8p}-1$，第二层必有 $D\ge 3p-1$。证法不把所有 Jordan 链混作一种长度：给每条链的末端各加一个变量。把所有变量从零平移到一，最高次单项式不变，但长度权从上界的一边移到另一边。本文为研究稿，未经同行评议。

## 1. A bound in every layer

Fix a prime $p$, $r\ge1$, $m=p^{r-1}$, and $m<D\le pm$.
Over a finite field $k$ of characteristic $p$, evaluate smooth commutative formal Lie groups $G$ on the radicals of all finite commutative $k$-algebras $A$ with
$(\operatorname{rad} A)^D=0$. Retain all pullbacks. A finite free algebra map $A\to B$, with the same bound on both algebras, is **visible** if requiring compatibility with its additive transfer restricts the natural homomorphisms for some pair of formal groups. For formal Jacobians these are the relative $K_0$ groups of the curves, with ordinary finite flat direct image. We allow arbitrary ranks, also locally constant ranks by treating components separately.

**Theorem 1.** For a visible transfer there is an integer $1\le l<p$ such that

```math
D+1\ \ge\ ml+\left\lceil\frac{2p}{l}\right\rceil .
 \tag{1}
```

In particular $D\ge\lceil\sqrt{8pm}\rceil-1$. In the first layer the minimum thickness therefore lies in

```math
[\,\sqrt{8p}-1,\quad 4\sqrt p+O(1)\,]
```

for large $p$, using the construction in [*Square-root thickness*, Theorem A](square-root-thickness-for-one-finite-flat-transfer.md). At $r=2$, (1) yields $D\ge 3p-1$, since the minimum of $l+2/l$ over positive integers is 3. For $r\ge3$ one has $D\ge m+2p-1$. This last assertion does **not** replace the growing small-gap obstruction of [*One finite flat transfer*, Theorem B](finite-flat-transfer-and-nonliftable-rings.md) for fixed $p$ and large $r$.

The proof applies to each Witt digit separately. If the digit of index $j\ge1$ survives the test below, replace $p$ in the numerator of (1) by $p^j$ and retain $l<p$. We give the algebraic statement and proof, and then refine it when the chain lengths are close. In particular, for equal lengths the first-layer constant $\sqrt8$ can be replaced by $3.15367\ldots$.

## 2. The two degree budgets

After a finite separable scalar extension we can separate local components of $A,B$ with a common residue field. Indeed radical powers extend under this base change: the extended radical is nilpotent with reduced quotient. Transfer from a product is the sum of the transfers; a failure before extension remains a failure after extension by injectivity on formal-group points and naturality of the maps tested.

Write $\mathfrak n=\operatorname{rad} A$ on a local component of positive rank, $x\in\operatorname{rad}B$, and $X$ for multiplication by $x$ over $A$. Use the Witt coordinates $S_j(X)$ of the sum of the Teichmüller lifts of its formal roots. These are integral polynomials evaluated before reduction. The only formal-group input we need is the criterion in [*One finite flat transfer*, §2](finite-flat-transfer-and-nonliftable-rings.md): visibility implies that on some such component

```math
S_j(X)^m\ne0
                   \quad\text{for some }x,\ j\ge1. \tag{2}
```

From here on we work solely with matrices.

Let $h_1,\ldots,h_c$ be the sizes of the Jordan blocks of $X\bmod \mathfrak n$, and $h=\max_i h_i$. Then

```math
\mathfrak n^{D-h+1}=0,\qquad
    \mathfrak n^a X^s=0\quad(a+s\ge D). \tag{3}
```

Indeed $x^{h-1}$ is nonzero modulo $\mathfrak n B$, hence extends to an $A$-basis; it is killed by $\mathfrak n^{D-h+1}$. The second relation holds since $x$ and $\mathfrak n$ map into the radical of $B$.

Choose lifts $u_i$ of the initial vectors of the chains. Use the basis $X^b u_i$, $0\le b<h_i$. There are relations

```math
X^{h_i}u_i=\sum_{a,b}q_{ab;i} X^b u_a,\qquad q_{ab;i}\in\mathfrak n .
```

Define matrices in a new variable $z$ by

```math
Q_{ai}(z)=\sum_{b=0}^{h_a-1} q_{ab;i} z^{h_a-b},
 \qquad H(z)=(1-Q(z))^{-1}.
```

The inverse is polynomial by (3). We have

```math
\det(1-zX)=\det(1-Q(z)),\qquad
   [z^s]H_{ai}=(X^{s+h_i-1})_{(a,h_a-1),(i,0)} . \tag{4}
```

For the first identity, write $X=J+UV$ where $J$ is the chain shift, $V$ extracts the last coordinate of each chain and the columns of $U$ are the displayed remainders. Then $zV(1-zJ)^{-1}U=Q$; factor $1-zJ$ out of the determinant. For the second identity, start at the last position in chain $i$. A step using $q_{ab;i}$, followed by ordinary shifts to the end of chain $a$, has length $h_a-b$. Paths ending at a last position are uniquely concatenations of these segments, including the empty path. Starting instead at $(i,0)$ costs $h_i-1$ initial shifts.

Thus $Q_{ai}$ has degree at most the **row** length $h_a$, whereas the inverse has a bound in terms of the **column** length:

```math
\mathfrak n^v [z^s] H_{ai}=0
                   \quad\text{if }v+s+h_i-1\ge D . \tag{5}
```

We will keep both bounds for the very same monomial.

## 3. A polynomial in the ends of the chains

Write $\widehat Q,\widehat H$ for $Q,H$ with the $m$-power Frobenius applied to **coefficients only**, not to $z$. Thus $\widehat H=(1-\widehat Q)^{-1}$. Put $n=p^j$, and use one variable $T_i$ per chain and $T=\operatorname{diag}(T_i)$. Consider

```math
P(T)=[z^n]\sum_{l=1}^{p-1}
                      \frac{\operatorname{tr}((\widehat Q(z)T)^l)}{l}.
 \tag{6}
```

All the denominators are units. Every matrix entry of $\widehat Q$ lies in $\mathfrak n^m[z]$ and $\mathfrak n^{mp}=0$. In particular $\deg P\le\lfloor(D-h)/m\rfloor<p$.

We claim $P(1)=S_j(X)^m$, writing 1 for the tuple of ones. To verify this, first use independent integral variables for the remainder coefficients q without applying Frobenius. Over the rationals the coefficient of $z^{p^j}$ in $-\log\det(1-zX)$ is

```math
\frac{\operatorname{tr}(X^{p^j})}{p^j}
                 =S_j(X)+\sum_{i<j}p^{i-j}S_i(X)^{p^{j-i}}.
```

Every $S_i$ has zero constant term in q, by nilpotence of $J$. Thus through ordinary q-degree $p-1$ the integral polynomial $S_j$ agrees exactly with (6) at 1 without the hats, by (4) and the trace expansion of the logarithm. Now reduce modulo $p$ and substitute $q^m$ entrywise. Terms of degree at least $p$ vanish. The resulting value of the integral polynomial is $S_j(X)^m$, proving the claim.

Translation by 1 gives a second expansion:

```math
P(1+T)-P(1)=[z^n]\sum_{l=1}^{p-1}
          \frac{\operatorname{tr}(((\widehat H-1)T)^l)}{l}. \tag{7}
```

Indeed $1-\widehat Q(1+T)=(1-\widehat Q)(1-(\widehat H-1)T)$. Use the determinant and the truncated logarithm on the nilpotent ideal $\mathfrak n^m$. The trace and product rules here follow by truncating the rational formal identities through degree $p-1$ in the entries before reduction, so no division by $p$ is implicit.

For a multi-index $\nu$ of total degree $l>0$ put $w(\nu)=\sum h_i\nu_i$.
From (6), a nonzero coefficient of $T^\nu$ in $P(T)$ requires

```math
n\le w(\nu). \tag{8}
```

Indeed the rows in a closed matrix walk are the same multiset as the columns carrying the variables. In (7), a nonzero coefficient in the translated polynomial requires

```math
n\le l(D+1-ml)-w(\nu). \tag{9}
```

To see this choose a nonzero product in the coefficient expansion. For a factor $([z^s]H_{ai})^m$, reserve one of its m copies and put the other $ml-1$ factors in $\mathfrak n$, since every entry of $H-1$ is radical-valued. By (5), $s\le D+1-ml-h_i$. Sum over the columns.

By (2) and $P(0)=0$, choose any nonzero coefficient of highest total degree. That same coefficient is unchanged by translation. Adding (8) and (9) gives

```math
2n\le l(D+1-ml),
```

which proves (1) and its digit-wise refinement. In fact the argument works at every nonconstant monomial maximal under coordinatewise divisibility.

## 4. Concentrated chain lengths

Write $h_-=\min_i h_i$, $h_+=\max_i h_i$, with the same witness x as in (2). There is the further estimate

```math
D+1\ \ge\ h_-+
       \sqrt{\,4mn+\bigl(m\lceil n/h_+\rceil-m\bigr)^2\,}.
 \tag{10}
```

Indeed $f(t)=P(t,\ldots,t)$ has degree $l<p$, with $f(0)=0$, $f(1)\ne0$. Put $a=\lceil n/h_+\rceil$ and let b be the least positive exponent occurring in $f(1+t)-f(1)$. By (8), the order at zero is at least a. Since $l<p$, the derivative is nonzero and has roots of multiplicity at least $a-1,b-1$ at zero and one. With coefficients in A, divide by the monic product, or apply a residue-field-linear functional not killing $f(1)$. Thus $l-b\ge a-1$. Both b and l occur in the translated polynomial. By (9) they are in the real interval

```math
y(D+1-h_--my)\ge n.
```

The diameter of this interval is $\sqrt{(D+1-h_-)^2-4mn}/m$, proving (10).

For instance, in the first layer,

```math
D\ \ge\ c\sqrt p-(h_+-h_-)-2,\qquad
       c=\min_{x>0}\{x+\sqrt{4+x^{-2}}\}=3.15367\ldots. \tag{11}
```

Take $n\ge p$ in (10) and use that $u\mapsto\sqrt{4p+u^2}$ is 1-Lipschitz. The minimum occurs at the unique positive root of $4x^6+x^4=1$. Thus a putative sequence attaining the unrestricted constant $\sqrt8$ would require that the chain lengths for every detecting element spread by at least $(c-\sqrt8-o(1))\sqrt p$. We do not claim either constant optimal.
