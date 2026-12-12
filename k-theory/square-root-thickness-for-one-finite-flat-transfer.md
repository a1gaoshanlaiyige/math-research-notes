# Square-root thickness for one finite flat transfer

> **导读**　把有限底环的根理想记为 $I$，只准使用 $I^D=0$ 的环。取一条曲线在这些底环上的相对 $K_0$，保留全部换底，再允许一张有限平坦推前。要读出第一层 Frobenius，$D$ 至少要多大？
>
> 本文确定了增长阶：**特征 $p$ 的平方根**。任意秩的下界为 $(5/2-o(1))\sqrt p$，构造的上界为 $(4+o(1))\sqrt p$。两个常数之间仍有差距。证明先算一道循环字母题的精确门槛，再把非交换微分形式上的迹装入交换有限代数。本文是未经同行评议的研究稿。

## 1. The question and the bounds

Let $k$ be a finite field of characteristic $p$. Test smooth commutative formal Lie groups $G/k$ on all finite commutative $k$-algebras $A$ with

```math
I_A^D=0,\qquad I_A=\operatorname{rad}A,\qquad 2\le D\le p.
```

Use $H_G(A)=G[I_A]$, all pullbacks, and one additive transfer from $B$ to $A$ for a finite free algebra $A\to B$ with **both** rings satisfying the bound. There is no rank restriction. For formal Jacobians these are the kernels of reduction on ordinary $K_0$ of the curves and the actual finite flat pushforward.

Write $M=M(G)$ for the module of $p$-typical curves and $V\gamma(T)=\gamma(T^p)$. Pullbacks alone give as natural homomorphisms exactly the $k$-linear maps on $M/VM$. A transfer is **sufficient** if the resulting homomorphisms, for every pair $G,G'$, are precisely the linear maps intertwining the residual Cartier operator $F$. It is **invisible** if it imposes no additional condition on any pair. We are not asserting that every individual pair needs a transfer.

**Theorem A.** Every non-invisible transfer satisfies

```math
D\ \ge\ 2\sqrt p-1+\frac{p}{2\sqrt p-1}.                \tag{1}
```

For $3\le h<p$, put

```math
s=2\lfloor p/h\rfloor+1,\qquad D=2h+s+1.
```

If $D\le p$, a single sufficient transfer of rank $h(s+2)$ exists with this bound. It can be defined over $\mathbf F_p$, with local rings and unchanged residue field. In particular, taking $h=\lfloor\sqrt p\rfloor$, for all sufficiently large primes the minimum $D_p$ satisfies

```math
\tfrac52\sqrt p-O(1)\ \le\ D_p\ \le\ 4\sqrt p+O(1).
                                                               \tag{2}
```

The upper example is not required to be monogenic. It improves the first-layer exponent in [*A common denominator for transfer tests*](a-common-denominator-for-transfer-tests.md), not its rank estimate. The lower bound improves the first-layer constant in [*A sublinear nilpotence bound*](sublinear-nilpotence-for-one-transfer.md).

Here is the input from [*Cubic transfers*, §§1–3](cubic-transfers-recover-frobenius.md) and [*One finite flat transfer*, §§1–3](finite-flat-transfer-and-nonliftable-rings.md). For $x\in I_B$, let $X$ denote multiplication by $x$ over $A$, and $S_j(X)$ the Witt coordinates of the sum of the Teichmüller lifts of its formal characteristic roots. In particular

```math
S_1(X)=\big(\operatorname{tr}(X^p)-
                                 (\operatorname{tr}X)^p\big)/p.
                                                               \tag{3}
```

This is an integral polynomial before reduction. If all $S_j,\ j\ge1$, vanish for all $x$, the transfer is invisible. If for one $x$ only the first of these survives, the transfer is sufficient. In fact under our bound $D\le p$ the higher ones always vanish, by §2. The underlying problem about (3), including the explicit construction, uses no formal-group comparison.

## 2. A matrix pencil and the lower bound

We may separate local components and extend the finite residue field to split them. This preserves the radical powers and detects nonzero elements. A product contributes by Witt addition; if on every component all the positive coordinates vanish, cross terms in Witt addition have degree at least $p$ in $I_A$, so they also vanish. Work therefore with local rings and a common residue field. Write $\mathfrak n=I_A$, take $x\in I_B$, and let $h$ be the nilpotency index of its multiplication matrix on $B/\mathfrak n B$. The vector $x^{h-1}$ belongs to some basis over $A$, since its reduction is nonzero. Thus

```math
\mathfrak n^{t+1}=0,\quad t=D-h,\qquad
       \mathfrak n^j X^{D-j}=0\quad(0\le j\le D).
                                                               \tag{4}
```

Choose a basis so that $X=J+Y$, with $J$ a constant nilpotent Jordan matrix of index $h$, and $Y$ over $\mathfrak n$. In every principal minor of size $i$, each cycle has at most $h-1$ consecutive $J$-entries, so the elementary symmetric function $e_i$ belongs to $\mathfrak n^{\lceil i/h\rceil}$. As $S_j$ has weight $p^j$ for $\operatorname{wt}(e_i)=i$, it vanishes whenever $p^j>ht$, in particular for $j\ge2$.

Assume $S_1(X)\ne0$. Consider

```math
P(T)=\operatorname{tr}\big(Y(J+TY)^{p-1}\big).
```

Its degree is at most $t-1$ and $\int_0^1P(T)\,dT=S_1(X)$; throughout, integration of degree $<p-1$ means coefficientwise division by $1,\ldots,p-1$. To see the identity, differentiate (3) over the integral polynomial ring, retaining only homogeneous $Y$-degrees $1,\ldots,t$. The omitted pure $Y$-degree $p$ vanishes by (4), and $\operatorname{tr}J=0$. In particular $P\ne0$.

At zero, a term with $j$ occurrences of $Y$, counting the first, requires $p\le jh$. At one, expand using $X+(T-1)Y$; the $j$ intervening strings of $X$'s each have length $<D-j$ by (4). Indeed all $j$ radical entries can be brought next to any one string in the commutative coefficient ring. Thus $p\le j(D-j)$. Let $b$ be the least positive integer with $b(D-b)\ge p$; such an integer must exist. The orders of $P$ at zero and one sum to at most its degree, so

```math
D+1\ge h+\lceil p/h\rceil+b\ge2\sqrt p+b .
```

For vector-valued polynomials one may apply any linear functional not killing $P$. Now $D\ge2\sqrt p$ and $b\ge(D-\sqrt{D^2-4p})/2$; the larger root of $z(D-z)=p$ is at least $2\sqrt p-1$. This proves (1).

## 3. A sharp cyclic calculation

Let $3\le h<p$, and write

```math
p=nh+r,\qquad 1\le r<h,\qquad s=2n+1<p .
```

In the free associative algebra on $a,v$ take the quotient by

```math
a^h=(a+v)^h=0
```

and by all words having more than $t$ letters $v$, with $t<p$. Use its vector space of cyclic words, that is, its quotient by the **linear span** of commutators. Let $Z$ be the sum of one representative of every cyclic orbit of length-$p$ words in $a,v$ containing both letters, with coefficient one.

**Theorem B.** The image of $Z$ is nonzero precisely for $t\ge s$.

Indeed, in the cyclic quotient,

```math
Z=\int_0^1 \big[v(a+Tv)^{p-1}\big]\,dT.               \tag{5}
```

Every mixed word has orbit of size $p$; a necklace with $j$ marks $v$ occurs $j$ times in the integrand with exponent $j-1$. Write $U=a+Tv$. Both $U^h|_{T=0}$ and $U^h|_{T=1}$ vanish; subtracting the linear interpolant of the two values gives

```math
U^h=\sum_{i=2}^h(T^i-T)
              \sum_{\substack{\text{length }h\\ i\text{ marks}}}
                                  \text{word}.
```

Consequently $vU^{p-1}=v(U^h)^nU^{r-1}$ has at least $s$ marks. This proves the vanishing. To prove sharpness it is enough to treat $t=s$.

Use the universal **noncommutative** differential forms of $R=k[u]/u^h$, with $u$ and $du$ both of internal weight one. In form degree $j$ these are $\Omega^j=R\otimes\bar R^{\otimes j}$, where $\bar R=(u)$, in notation $a_0\,da_1\cdots da_j$. The derivation $d$ satisfies the graded Leibniz rule. The next section proves the following specific trace assertion:

```math
\begin{gathered}
 \omega=\sum_{i+j+l=h-2}u^i\,du\,u^j\,du\,u^l,\\
 \text{there is a closed graded trace }\tau
   \text{ supported in form degree }s\text{ and weight }p,\\
                \tau(u^{r-1}\omega^n\,du)=1.                  \tag{6}
 \end{gathered}
```

Closed means $\tau d=0$.

On forms modulo degrees $>s$, use the Fedosov product, as in [Cuntz and Quillen, *Algebra extensions and nonsingularity*](https://doi.org/10.1090/S0894-0347-1995-1303029-0):

```math
\alpha\circ\beta=\alpha\beta-
                    (-1)^{|\alpha|}d\alpha\,d\beta .
```

No characteristic-zero comparison is needed. Associativity follows on expanding by the Leibniz rule. The maps $b\mapsto b\pm db$ from $R$ are multiplicative, and $\tau$ is an ordinary trace for this product: the correction is exact, and the form degrees of a contributing ordinary product sum to an odd number. Send

```math
a\longmapsto u-du,\qquad v\longmapsto2du .
```

This respects the two nilpotence conditions and kills words with more than $s$ marks. The degree-two part of $U^{\circ h}$ is $4T(T-1)\omega$: use the displayed interpolation formula, in which only two marks contribute and all remaining letters may be replaced by $u$ with ordinary multiplication. The lower parts vanish. Also $\omega$ commutes with $u$, by cancellation of the two extreme sums using $d(u^h)=0$. Thus (5) has trace

```math
2\cdot4^n \int_0^1 T^n(T-1)^n\,dT
           =2\cdot4^n(-1)^n\frac{(n!)^2}{(2n+1)!}\ne0 .         \tag{7}
```

This proves Theorem B subject to (6).

## 4. Why the trace exists in characteristic $p$

Here are chain-level details, including where the prime enters. Use normalized Hochschild chains $C_j=\Omega^j$ with the usual Hochschild boundary $b$, so

```math
b(\alpha\,df)=(-1)^{|\alpha|}[\alpha,f].
```

Write $HH_j$ for their homology, temporarily considering only internal weight $p$.

**Two one-dimensional groups.** The periodic free $R^e$-resolution of $R$ alternates the multiplications

```math
u_1-u_2,\qquad \sum_{i=0}^{h-1}u_1^i u_2^{h-1-i}
```

starting with the first differential. Indeed the products vanish, the cokernel of the first has dimension $h$, and the image of the second has dimension $h$ by multiplication by $1,u_1,\ldots,u_1^{h-1}$. Its generators in degrees $2l,2l+1$ have weights $lh,lh+1$. After tensoring with $R$ the maps are zero and $hu^{h-1}$. Hence in weight $p=nh+r$,

```math
HH_j=0\ (j<2n),\qquad \dim HH_{2n}=\dim HH_{2n+1}=1.
```

Representatives are

```math
w=u^r\omega^n,\qquad y=u^{r-1}\omega^n\,du.
```

The second is a cycle by $[u,\omega]=0$. For the first, use

```math
\omega=\sum_{i=0}^{h-2}u^i\,du\,d(u^{h-1-i}).
```

Applying $b$ to the last factor gives a multiple of $u^r\omega^{n-1}u^{h-1}du=0$, by the differential of $u^h$.

For the dual tests let

```math
c(u^i,u^j)=
 \begin{cases}u^{i+j-h}& i+j\ge h,\\ 0 & i+j<h,\end{cases}
 \qquad D(u^i)=i u^{i-1}.
```

Here $0\le i,j<h$, and $D(1)=0$. The carry $c$ is a Hochschild two-cocycle with values in $R$: it is the multiplication defect for the degree-$<h$ section of $k[u]/u^{2h}\to R$, divided by $u^h$. Take $D$ with values in $R/(u^{h-1})$, so it is a derivation. Pair a chain with the cup products

```math
[u^r]\,c^{\smile n},\qquad
             T=[u^{r-1}]\,(c^{\smile n}\smile D),               \tag{8}
```

multiplying in the initial chain entry before taking the coefficient. These are Hochschild cocycles since the coefficients are symmetric bimodules. They take values $1,1$ on $w,y$, respectively: expand $\omega^n$ from the right, moving each initial $u^i$ past the earlier copies of $\omega$. In the resulting tensor the successive pairs are $(u,u^{h-1-i_j})$; only $i_j=0$ for every $j$ contributes.

**The Connes boundary is zero in this weight.** In $Bw$ the normalized operator inserts a leading 1 and sums over the $2n+1$ rotations, all with positive sign. Before rotation the exponents are

```math
r+\sum i_j,\quad 1,h-1-i_1,\quad\ldots,\quad 1,h-1-i_n,
                 \qquad r+\sum i_j<h .
```

Evaluate (8) according to which entry meets $D$. If it is the initial entry, all $i_j=0$, giving $r$. For any of the $n$ entries equal to 1 in the indicated pairs, the other pairs must carry, forcing $i_1,\ldots,i_{n-1}=0$, with $i_n$ ranging from $0$ to $h-1-r$; contribution $h-r$. For the entry $h-1-i_j$, the initial exponent must be $h-1$ and every other $i_l$ must vanish. This contributes $r$. Thus

```math
T(Bw)=r+n(h-r)+nr=p=0\quad\text{in }k.
                                                               \tag{9}
```

Since $T$ detects $HH_{2n+1}$, the asserted vanishing follows.

**Closing the trace.** We explain why it suffices to kill the homological $B$ in (9); a bare Hochschild cocycle need not be closed. Put $U_j=\bar R^{\otimes(j+1)}$, with signed cyclic rotation $\lambda_j$ (last entry first, sign $(-1)^j$), norm $N_j=\sum_{i=0}^j\lambda_j^i$, and $L_j=U_j/(1-\lambda_j)U_j$ with cyclic quotient differential induced by $b$. In positive weight

```math
C_j=U_j\oplus U_{j-1},\qquad
 b(u,z)=(bu+(1-\lambda_{j-1})z,-b'z),
```

where $b'$ omits the wrap-around multiplication, and $U_{-1}=0$. The omitted first factor in the second summand is 1. The projection $\rho:C\to L$ sends $(u,z)\mapsto[u]$. In the degrees used below, the kernel of $\rho$ has the homology of $L$ shifted up by one, by the map

```math
[z]\longmapsto (0,N_{j-1}z).
```

Indeed $b'N=Nb$ with consecutive indices. In degrees $j\le s$, the norm on $U_{j-1}$ identifies coinvariants and invariants since $j<p$. After removing this shifted copy the two rows cancel via $1-\lambda:U_{j-1}/\ker(1-\lambda)\to(1-\lambda)U_{j-1}$, an isomorphism. Equivalently, for cycles in the kernel in degrees through $s-1$, eliminate the first component by a boundary from the second row, leaving a norm; the same elimination checks boundaries. No averaging in length $p$ is involved.

The exact sequence for $\rho$ now gives, inductively, $H_j(L)=0$ for $j<2n$ and surjectivity $HH_{2n}\to H_{2n}(L)$. If $x\in d\Omega^{s-1}\cap\ker b$ in degree $s$, write $x=(0,z)$. Then $z$ is invariant and $b'z=0$; hence $z=N_{s-1}z'$ with $[z']$ a cycle of $L_{s-1}$. Lifting its class to $HH_{s-1}$ shows that $x$ represents a $B$-image, since on normalized chains $B(u,v)=(0,N_{s-1}u)$. By (9) it is a boundary.

It follows that $y$ remains nonzero modulo $\operatorname{im} b+d\Omega^{s-1}$: otherwise its exact-form term would be a cycle and so a boundary. Choose a linear functional killing this sum, taking $y$ to 1, and extend by zero in all other degrees and weights. This is the desired $\tau$. It commutes with degree-zero entries by the boundary formula; it commutes with $df$ across even forms by differentiating the commutator with $f$ and using closedness. These generators prove the graded trace rule and finish (6).

## 5. Encoding necklaces by a commutative algebra

Take $c=s<p$, and $h$ generic $c$-by-$c$ matrices $Q_1,\ldots,Q_h$ of **commuting** indeterminates. Give an entry of $Q_j$ weight $j$ and ordinary degree 1. Set

```math
Q(z)=\sum_{j=1}^h Q_j z^j,\qquad
 (1-Q(z))^{-1}=\sum_{j\ge0}H_j z^j.
```

Form the commutative quotient $A$ by

* all monomials of weight $>p$ or ordinary degree $>s$;
* the entries of $H_j$ for $h<j\le p$.

This is finite local with residue $k$ and $I_A^{s+1}=0$. We will prove

```math
[z^p]\sum_{l=1}^s
                         \frac{\operatorname{tr}(Q(z)^l)}{l}
                                  \ne 0\quad\text{in }A .       \tag{10}
```

For a subset $S$ of the $p$ positions of a circle, let $c_S$ be the trace from (6)–(7) of the word with letters $v$ at $S$ and $a$ elsewhere, evaluated by $a\mapsto u-du,\ v\mapsto2du$. We need the following properties:

```math
\begin{array}{ll}
 \text{(i)} & c_S\text{ is rotation invariant, and vanishes if }
       |S|>s\text{ or there is a run of }h\text{ unmarked positions};\\
 \text{(ii)} & \displaystyle
       \sum_{U\subseteq J}c_{S\cup U}=0
       \quad(J\text{ an interval of length }\ge h,\ S\cap J=\varnothing);\\
 \text{(iii)} & \displaystyle \sum_{[S]}c_S\ne0,
 \end{array}                                                    \tag{11}
```

where the last sum takes one subset in each mixed orbit. The second identity inserts $a+v$ along $J$. The last is (7).

Define a linear functional on monomials, zero off weight $p$ or in degrees $>s$. Think of $(Q_j)_{\alpha\beta}$ as an arrow from $\alpha$ to $\beta$ of length $j$. Give the monomial value zero unless its multiset of arrows forms a single simple directed cycle, with all visited vertices distinct before returning. For a cycle of $l$ arrows, mark the vertices at cyclic distances the indicated lengths on a circle of size $p$. Give it value

```math
\frac{c_S}{(c)_l},\qquad
                 (c)_l=c(c-1)\cdots(c-l+1).
```

The denominator is a unit and no choice of starting point matters.

To check a relation multiply $(H_j)_{\alpha\beta}$, $j>h$, by any monomial of complementary weight. If the complement has $b>0$ arrows it must be a simple directed path from $\beta$ to $\alpha$; otherwise no term can contribute. If $b=0$ we need $\alpha=\beta$ as a single anchored vertex. For $l-b$ arrows in the variable part of the path there are exactly $(c-b-1)_{l-b-1}$ ways of filling the internal labels, so the factor on division by $(c)_l$ is $1/(c)_{b+1}$, independent of the subdivision. We need only $b<s$. The variable path has $j-1\ge h$ internal positions. Summing over subdivisions is precisely (11)(ii), with the endpoints and outside marks held fixed. Missing subdivisions with a gap $>h$ or too many marks have coefficient zero by (i). This includes $j=p$ with coincident endpoints. Hence the functional descends.

On the left of (10) the labelings of an ordered list of $l$ steps give the factor $(c)_l$. A mixed necklace appears $l$ times as an ordered list starting at a mark, since its period is $p$. The factor $1/l$ therefore gives exactly (11)(iii), proving (10).

## 6. The actual finite free map

Let $M_0$ be the module presented over $A[x]$ by the columns of

```math
P(x)=x^h(1-Q(1/x)).
```

The leading coefficient is the identity, so division gives a free $A$-basis $x^a e_i$, $0\le a<h,\ 1\le i\le c$. Denote the action of $x$ by $X$. By the defining relations, $H(z)=(1-Q(z))^{-1}$ is polynomial of degree $\le h$. Hence $P(x)x^hH(1/x)=x^{2h}$ times the identity, and $X^{2h}=0$. The block companion determinant gives

```math
\det(1-zX)=\det(1-Q(z)).
```

One can eliminate the first $h-1$ block rows of $1-zX$ with unit pivots, leaving the last block $1-Q(z)$.

The coordinate $S_1(X)$ is (10). Indeed $-[z^p]\log\det(1-zX)=\operatorname{tr}(X^p)/p$ over the rationals, and $\operatorname{tr}X=\operatorname{tr}Q_1$. In (3) the ordinary degree-$p$ part is the integral polynomial $S_1(Q_1)$, killed by our degree bound. All smaller degrees have only unit denominators after expanding the logarithm, giving exactly (10). Thus no division by $p$ in $A$ has been made.

Finally put

```math
C=A[x]/x^{2h},\qquad B=C\ltimes M_0
```

with $M_0$ a square-zero ideal via the indicated $C$-action. This is a commutative finite free $A$-algebra of rank $2h+hc$. The radical of $C$ is killed in power $s+2h$, so that of $B$ is killed in power $s+2h+1$. Multiplication by $x$ has the additional shift block on $C$, contributing only zero roots. Its first Witt coordinate is nonzero by (10), and all higher ones vanish by §2. This proves Theorem A.

For $p$ sufficiently large the bound in (2) is below $p/2$. By [*One finite flat transfer*, Theorem B](finite-flat-transfer-and-nonliftable-rings.md), neither ring in this construction then embeds in a product of finite algebras flatly liftable to $\mathbf Z/p^2$. The matrix calculation used to build the rings takes place over the prime field; the formal groups being tested play no part in that construction.
