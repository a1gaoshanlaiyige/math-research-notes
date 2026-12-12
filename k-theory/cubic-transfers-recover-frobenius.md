# When a cubic transfer recovers the missing Frobenius

> **导读**　把一条曲线放到有限的无穷小底环上，记录它的整数 $K_0$，并记住所有换底映射。现在容许反向走一步：沿一条有限平坦映射把向量丛推回来。二次映射没有增加信息；三次映射却能补出截断后丢失的最后一层 Frobenius。
>
> 本文计算了这一步第一次起效的**精确幂零界**，包括特征 2 和 3。比如一对五元域上的亏格五曲线，只用换底时要到根理想的第 26 次幂才第一次分开；加一条秩三推前，界降到 24。这里比较的是整张图，不是只比较单独一个群。本文为未经同行评议的研究稿。

## 1. Result

Fix a finite field $k$ of characteristic $p$. Let $\mathcal A_D$ consist of the finite commutative $k$-algebras $A$ with
$(\operatorname{rad}A)^D=0$, with **all** algebra maps. An additional arrow for a finite locally free $A\to B$ is the additive transfer from the value at $B$ to the value at $A$. Both ends must be in $\mathcal A_D$. Rank bounds are local on the base.

For a smooth commutative formal Lie group $G/k$ of finite dimension, write

```math
H_G(A)=G[\operatorname{rad}A],\qquad M_r(G)=M(G)/V^r M(G).
```

Here $H_G$ denotes formal points, and $M$ is the module of $p$-typical curves, with $V\gamma(T)=\gamma(T^p)$, $VF=FV=p$. We use the actual formal-group sum along a finite flat algebra, defined in §2. For $G$ the formal Jacobian it is exactly the transfer on the relative part of ordinary $K_0$.

Fix $r\ge1$ with $m=p^{r-1}<D\le N=p^r$. Define

```math
E=
 \begin{cases}
 \lfloor N/8\rfloor & p=2,\\
 (N-3)/6 & p=3,\\
 \lfloor(N-3)/6\rfloor & p\ge5,\ r\le \nu,\\
 (N-p^{r-\nu})/6 & p\ge5,\ r>\nu ,
 \end{cases}
 \qquad \nu=\operatorname{ord}_{(\mathbf Z/3)^\times}(p)\ \ (p\ge5).
 \tag{1}
```

Put $D_*=N+2-E$. Write $W=W(k)$.

**Theorem A.** The additive natural transformations $H_G\to H_{G'}$ on $\mathcal A_D$ preserving every transfer of rank at most three are exactly

```math
\begin{cases}
 \operatorname{Hom}_{W,V}(M_r(G),M_r(G')) & D<D_*,\\
 \operatorname{Hom}_{W,V,F}(M_r(G),M_r(G')) & D\ge D_*.
 \end{cases}
 \tag{2}
```

With only ranks one and two the first line holds throughout. In the second range, a **single** free cubic algebra, independent of the two groups, suffices in addition to pullbacks. Its transfer then forces compatibility with transfers of **every** rank.

The second range occurs precisely at the prime powers $N\ge16$. At $N=16,17,25,27,32,49,125$, the respective thresholds $D_*$ are $16,17,24,25,30,44,107$. The assertion describes the morphisms, not just isomorphism classes. Of course an extra condition on a particular Hom set might be vacuous. We give sharp examples for isomorphisms in §8. We do not claim the same lower bound when transfers of rank four or more are allowed.

The two relevant earlier facts are [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), abbreviated [B], and [*Sharp Verschiebung cutoffs*, §§2, 5](linear-verschiebung-rigidity-and-two-pullbacks.md), abbreviated [V]. In particular [B, (2)] gives the first line of (2) for pullbacks alone. Indeed the order-$(D-1)$ laws, called buds, are tested by polynomial rings truncated at total degree $D$, first in one tuple and then in two. An arbitrary element of $H_G(A)$ is obtained by substitution from the first universal tuple. We use [B, (3)–(4)] with the conventions of [Yang, §2.2](https://arxiv.org/pdf/2611.41437#page=4).

## 2. Traces and genuine pushforwards

We spell out the transfer, including the case where splitting the characteristic polynomial would take us **outside** the allowed nilpotence bound. Suppose $A$ local, $B$ free of rank $d\ge1$. In $B^{\otimes_A d}$, pull a point back along each of the $d$ tensor inclusions and add the results. The coordinates are invariant, and nilpotent. Apply the determinant homomorphism

```math
(B^{\otimes_A d})^{\mathfrak S_d}\longrightarrow A.
```

This is the symmetric tensor version of the [Ferrand norm](https://www.numdam.org/item/10.24033/bsmf.2319.pdf). Directly, choose an $A$-basis $b_i$ and send the coefficients of $v^{\otimes d}$, $v=\sum_i T_i b_i$, to the corresponding coefficients of the determinant of multiplication by $v$. The former coefficients are the orbit-sum basis. The rule for a pure power holds after any scalar extension, so comparison for two generic elements and their product proves multiplicativity, and also basis independence. This defines an additive map independently of formal coordinates. Take sums for products of source algebras and work separately over each component of the base. Additivity over such products also follows by separating the tensor factors by their idempotents: the determinant polynomial is the product of the component determinants.

Take $x\in\operatorname{rad}B$ and the formal roots $\alpha_i$ of the characteristic polynomial of multiplication by $x$. Write $S_j$ for the $j$-th Witt coordinate of $\sum_i[\alpha_i]$, numbered from zero. The elementary symmetric functions have weights $1,\ldots,d$, so $S_j$ has weight $p^j$. Evaluate these integral symmetric polynomials in the characteristic coefficients before taking any residue. In particular

```math
S_0=\operatorname{tr}(x),\qquad
 S_1=\frac{\sum_i\alpha_i^p-(\sum_i\alpha_i)^p}{p}.
```

All the $S_j$ are in $\operatorname{rad} A$, as is seen after reduction. For a $p$-typical curve $\gamma$ the transfer is

```math
\operatorname{Tr}_{B/A}\gamma(x)
                 =\sum_{j\ge0}(F^j\gamma)(S_j).
 \tag{3}
```

Indeed apply the Teichmüller addition identity [B, (4)] to the copies of $x$ in the tensor ring. Their elementary symmetric polynomials go to the specified coefficients by taking the determinant of $1+Tx$. All sums terminate on nilpotents.

For a smooth projective geometrically connected curve $X/k$, put

```math
K_X^\circ(A)=\ker(K_0(X_A)\to K_0(X_{A_{\rm red}})).
```

Rank and determinant identify this with $H_{\widehat{J_X}}(A)$; see [*One infinitesimal test*, §7](universal-infinitesimal-probes-and-newton-inversion.md). A point $\gamma(x)$ is represented by the difference of a line bundle and the trivial line. To check transfer we can extend the field to obtain a rational point, since on Jacobian points this base change is injective; use the [rigidified Picard functor](https://stacks.math.columbia.edu/tag/0B9U). The determinant of its pushforward is the norm of the line bundle. Explicitly, take the bundle of $\gamma(T)$ over $X_{k[T]/T^D}$. It is trivial on an affine open cover lifted from $X$, by reduction and affine nilpotent lifting. Substitute $x$ in its transition functions. On pushing forward, the new transitions are determinants of multiplication by those functions, since one divides by the determinant for the trivial bundle. These are exactly the determinant homomorphism applied to the product of the $d$ tensor copies of each transition function; compare the [finite locally free norm](https://stacks.math.columbia.edu/tag/0BD2). The product line over the invariant ring is defined by these symmetric transitions. Pulling it to the tensor ring gives the formal sum there; the map on formal points from the invariant ring is injective, since the ring inclusion already is. Thus (3) is the ordinary $K_0$ pushforward on these differences. They generate the relative group because a tangent basis of typical curves is a formal coordinate system.

## 3. The single obstruction

Let $b:M_r(G)\to M_r(G')$ commute with $W,V$. Denote the associated natural transformation by $h$. For each $\gamma$, choose a typical lift $\delta$ of $b\gamma$. Then $h(\gamma(x))=\delta(x)$ by [B]. For every $j\ge1$,

```math
b(F^j\gamma)-F^j\delta\ \in\
                            V^{r-1} M(G')/V^r M(G').
 \tag{4}
```

For $j=1$ apply $V$ and use its injectivity before truncation. The general case follows since $F$ preserves the $V$-filtration. In particular compatibility with $F$ suffices for all transfers by (3).

The error term (4) on $S_j$ is an ordinary curve evaluated at $S_j^m$, its tangent vector recording the entire class in (4). A nonzero tangent gives a nonzero value at any nonzero nilpotent argument: in one coordinate the series is the argument times a unit. Ranks one and two give no obstruction. For a quadratic algebra the two roots can be taken to be $x$ and $\operatorname{tr}(x)-x$ in $B$ by Cayley–Hamilton. Thus $S_j^m=0$ for $j\ge1$ by total degree at least $N$ in the radical, and $A\to B$ is injective.

For a cubic write the characteristic polynomial

```math
T^3-lT^2-aT-b_3 .
```

The three coefficients belong to $\operatorname{rad}A$. Moreover $b_3=x^3-lx^2-ax$ has radical order at least two in $B$. Thus every monomial of weight at least $2N$ vanishes, since each factor has order at least half its weight. In particular $S_j^m=0$ for $j\ge2$. Consequently (3) forces the missing compatibility with $F$ as soon as **one** cubic test has $S_1^m\ne0$. Conversely if they all vanish, there is no extra condition.

If $p\ne3$, we may center $x$ by subtracting $c=\operatorname{tr}(x)/3$ without changing $S_1^m$. Indeed the change in the integral polynomial $S_1$ is a linear combination of $c^p$ and terms $c^{p-i}\operatorname{tr}(x^i)$, $1\le i<p$: use the binomial formula and $\operatorname{tr}(x)=3c$. Their $m$-th powers vanish by $c^{m(p-i)}x^{mi}=0$ in $B$ and the equality of the $m$-th power of a trace with the trace of the $m$-th power. We do not use centering at $p=3$.

## 4. Reduction to a weighted cubic algebra

It suffices to test a monogenic cubic $B=A[x]$, with $x$ nilpotent. Here are the details of the reduction; it is important not to assume that every cubic algebra is monogenic. Work over local $A$, extending the coefficient field if necessary to split all residue extensions. Such an extension is faithful and preserves radical powers. Split special fibres with several points lift to products, with lower ranks already handled; the additivity of the transfer suffices here.

If the local special fibre has radical generated by one element, a lift $u$ generates over $A$ by Nakayama. For arbitrary $x$ in the radical use $x+t u$ over a purely transcendental coefficient extension. It generates there, and an identity for $S_1^m$ descends by specializing the polynomial in $t$ at zero. All the vanishing arguments below hold over arbitrary fields of the indicated characteristic. Centering preserves generation when used.

In the remaining case the special fibre is a length-three algebra with square-zero radical of dimension two. Lift a basis of this radical to $u,v$. The coefficients of $u^2,uv,v^2$ on $1,u,v$ are all in $\mathfrak m_A$; their constant coefficients are even in $\mathfrak m_A^2$, by comparing the two linear coefficients in $u^2v=u(uv)$ and $uv^2=(uv)v$ modulo $\mathfrak m_A^2$. Thus for any element of the radical the multiplication matrix, in blocks of sizes $1,2$, has orders at least
$\left(\begin{smallmatrix}1&2\\0&1\end{smallmatrix}\right)$.
The $i$-th characteristic coefficient belongs to $\mathfrak m_A^i$, and $S_1^m=0$.

For a monogenic cubic put $b=b_3$ from now on, and write

```math
H_i=[Z^i](1-lZ-aZ^2-bZ^3)^{-1},\qquad H_i=0\quad (i<0).
```

Use weights $1,2,3$ for $l,a,b$, setting $l=0$ for a centered cubic. Start with the polynomial ring on these coefficients. Quotient by all monomials of weight $>N$ and by

```math
l^h a^i b^j H_s,\qquad h+i+j+s\ge D-2,\quad
                  h,i,j,s\ge0 .
 \tag{5}
```

Call the result $A_D$, and set $B_D=A_D[T]/(T^3-lT^2-aT-b)$ with $x=T$. Use this construction for $D\ge3$; for $D=2$ no local special fibre with generator of index three can occur.

These rings are local, $B_D$ is free of rank three and both radicals have $D$-th power zero. Indeed for $\lambda$ taking the coefficient of $x^2$ in the free basis, $\lambda(x^{s+2})=H_s$. The pairing $\lambda(uv)$ is perfect, by its matrix with ones on the anti-diagonal and zeros above that anti-diagonal. Every radical monomial of total degree at least $D$ has zero pairing with $1,x,x^2$ by (5). The claim for $A_D$ follows by inclusion. Conversely (5) is necessary for any monogenic test, by applying $\lambda$ to the corresponding zero products. The additional cutoff $>N$ does not affect detection of $S_1^m$ in weight $N$; the relations are homogeneous. Thus vanishing in this universal weight is equivalent to vanishing in all such tests.

Put $e=N+2-D$. In weight $N$ with $l=0$, the subspace of relations is precisely

```math
{\cal R}(N,e)=
 \left\langle a^i H_{N-2i}:0\le i\le e\right\rangle
 \ \subset k[a,b]_N .
 \tag{6}
```

In fact (5) in this weight reads $i+2j\le e$, and one eliminates $b$ successively by $bH_s=H_{s+3}-aH_{s+1}$. In particular $b^jH_{N-3j}$ also lies in (6) for $j\le e$ with $3j\le N$, by expanding the same identity $j$ times. We use ${\cal R}(n,e)$ for the analogous space in any weight $n$. If $l$ is retained, weight $N$ with a prefactor $l^h$ has the **same** cost condition $i+2j\le e$, in residual weight $n=N-h$. Its leading terms modulo $l^{h+1}$ therefore contain $l^h{\cal R}(n,e)$.

We will prove that $S_1^m$ survives exactly for $e\le E$. For nonvanishing it always suffices to use the centered test, even at 3. For vanishing it suffices to work at the first excluded cost $e=E+1$, since (6) increases with $e$; if this cost is below two we are just using a subset of the forced relations.

## 5. The alternating test in characteristic at least five

Substitute

```math
z=-x-y,\qquad a=x^2+xy+y^2,\qquad b=xyz,\qquad
 \Delta=(x-y)(x-z)(y-z).
```

This embeds $k[a,b]$ in $k[x,y]$: $x,y$ are integral over the two generators. For $e\ge1,\ 2e-2<N,\ 2e\le N$, and $f\in k[a,b]_N$, we claim

```math
f\in{\cal R}(N,e)\quad\Longleftrightarrow\quad
           b^{2e-2}\Delta f=0\text{ in }k[x,y]/(x^N,y^N).
 \tag{7}
```

The forward direction works in all characteristics: use $z^N=-x^N-y^N$ and the partial fractions identity

```math
\Delta H_s=\sum_{\rm cyc}(y-z)x^{s+2}.
 \tag{8}
```

For the converse, set $k_0=2e-2$. Write $b^{k_0}\Delta f=\sum x^N G_x$, with the sum over $x,y,z$, each $G_x$ homogeneous of degree $6e-3$. By signed averaging over $\mathfrak S_3$, arrange that the list of coefficients is alternating under permutations of the labels.

Modulo $y^{k_0}$, one has $G_x=G_z$, since $x^N$ is regular modulo $y^{k_0}$. Thus $G_x$ is alternating under $x\leftrightarrow z$ there. In the coordinates $x-z,y$, the exponents of $y$ are consequently even. Subtract the same alternating polynomial from all three coefficients to make $G_x$ zero modulo $y^{k_0}$. This is possible without affecting the sum: $x^N+y^N+z^N=0$, and

```math
\Delta b^{2j}a^{3e-3-3j},\qquad 0\le j\le e-2,
```

have successive nonzero leading orders $2j$ in $y$. This step is empty at $e=1$. By symmetry, the adjusted $G_x$ is divisible by $(yz)^{k_0}(y-z)$. The quotient is symmetric in $y,z$, of degree $2e$, so is a linear combination of $x^{2e-2i}a^i$ for $0\le i\le e$. Substitute in the sum and divide by $b^{k_0}\Delta$. Formula (8) gives exactly (6). This proves (7).

For the rest of this section $p\ge5$. The polynomial $f=S_1^m$ after the substitution is the reduction of

```math
\frac{x^N+y^N-(x+y)^N}{p}.
```

Indeed raising an integral congruence modulo $p$ to the $p$-th power gives one modulo $p^2$; or expand $((x+y)^m)^p$ after replacing $(x+y)^m$ by $x^m+y^m$. Set $t=x/y$, and

```math
D(t)=(t-1)(2t+1)(t+2)=-2-3t+3t^2+2t^3.
```

After removing the factor $t^{2e-2}$ from the dehomogenization in (7), the exponents to check are precisely

```math
4e\le j\le N-2e+1
 \tag{9}
```

in $(1+t)^{2e-2}D(t) f(t,1)$.

**Vanishing at $e=E+1$.** If $r\le\nu$, then $N=6e+1$ or $6e-1$. The alternating class in (7) is respectively two degrees or zero degrees below the socle. The top class $x^{N-1}y^{N-1}$ is invariant: under $x,y$ interchange this is clear and under $y\mapsto -x-y$ it follows since $N$ is odd. The product pairing into the socle is perfect by complementary monomials. No alternating polynomial in degree zero or two exists, since each must vanish on the three distinct reflection lines and be divisible by $\Delta$. Averaging the complementary factor proves the desired vanishing.

If $r>\nu$, put $Q=p^\nu$, $s=p^{r-\nu}$, so $6E=N-s$. At $e=E+1$ the exponents in $(1+t)^{2e-2} f(t,1)$ are multiples of $s$, as $s\mid m$ and $s\mid 2E$. But (9) runs from $4E+4$ through $4E+s-1$. Multiplication by a cubic cannot reach this interval.

**Survival at $e=E$ when $E\ge2$.** Test $j=4e+1$, in (9), and put $L=N+2e+1$. The terms $1,t^N$ in the numerator of $f$ cannot contribute. Thus the coefficient in question is the reduction of

```math
-\frac{1}{p}\binom Lj
 \frac{(2j-L)\big(2(L-1)(L-2)+j(L-j)\big)}{L(L-1)(L-2)} .
 \tag{10}
```

This follows by multiplying $(1+t)^{L-3}$ by the four terms of $D(t)$. The two numerator factors in the fraction are
$6e+1-N$ and $2N^2+(12e-1)N-6e$. We verify that the expression has valuation zero.

* If $r>\nu$, the fraction is a unit: only the second factor and $L-1$ have positive valuation, both $v_p(s)$. Write $a_0=(Q-1)/3$. We have $L=(Q+a_0)s+1,\ j=2a_0s+1$. There is one carry on adding $2a_0$ and $Q-a_0$ in base $p$, so the binomial coefficient has valuation one. For $Q=p$ this is immediate. For $Q=p^2,\ p=3b_0+2$, the two numbers are $(2b_0+1)p+b_0$ and $(2b_0+1)p+b_0+1$.
* If $r=1$, one has $p\ge17$ here. We have $6e=p-5$ or $p-7$, giving a unit fraction; $j,L-j<p\le L<2p$ gives one carry.
* For $r=\nu=2$, write $p=3b_0+2$ as above. Now $6e=N-7,\ L=4a_0,\ j=2a_0-3$. For $p\ge11$ the fraction is a unit and moving three from $2a_0$ to the other copy of $2a_0$ leaves one carry. For $p=5$ one has $L=32,\ j=13$; there are two carries and the fraction has valuation $-1$.

This proves both directions at $p\ge5$.

## 6. Characteristic two

Here $f=S_1^m=a^m$. For $N\ge16$, at $e=N/8$ use the forward direction of (7). Modulo $x^N,y^N$ the value of $a^m$ is $x^m y^m$. Since $D(t)=t+t^2$ in this characteristic, the surviving monomial at $x$-exponent $m+2e-1=6e-1$ has coefficient one, and both exponents are below $N$.

For vanishing at $e=N/8+1$, let $N\ge8$, and write $R_i(n)=b^i H_{n-3i}$. The identity

```math
\frac1{1-aZ^2-bZ^3}
       =\frac{1+aZ^2+bZ^3}{(1-aZ^2-bZ^3)^2}
```

gives $H_{2u}=H_u^2+aH_{u-1}^2$, $H_{2u+3}=b H_u^2$. For powers $m\ge4$ of two, $H_{m-3}=0$: this starts with $H_1=0$ and follows by the odd identity. Hence

```math
R_0(m)^2=R_0(N)+R_2(N),\qquad
 R_i(m)^2=R_{2i-1}(N)\quad(i\ge1,\ 3i\le m).
 \tag{11}
```

For the first equality the two $a$-terms cancel by $H_{m-1}+bH_{m-4}=aH_{m-3}=0$. Start with $a^2=H_4$ and square repeatedly. At $N=8$ the largest needed index is 2, then the recurrence on the largest permitted index is $j\mapsto2j-1$, giving $N/8+1$. These rows all belong to (6). For $N=4$ use $a^2=H_4$ directly, and $N=2$ has no monogenic test of this kind.

## 7. Characteristic three, including nonzero trace

In a centered test $S_1=b$, so $f=b^m$. Since $x-y=y-z=z-x$, one can divide (8) by the common difference **before** reducing modulo $x^N,y^N$. Thus (6) is annihilated modulo these powers by $b^{2e-2}(x-y)^2$. At $e=(m-1)/2\ge2$, its product with $f$ is

```math
b^{2m-3}(x-y)^2 .
```

This survives: after stripping the factor $(xy)^{2m-3}$, the coefficient at $t^{m-3}$ in $(1+t^m)(1+t)^{m-3}(t-1)^2$ is one, as $m-3$ is divisible by three. The full exponents are $3m-6,3m-1$.

For vanishing we prove more, precisely to avoid centering when division by three is unavailable:

```math
e=(m+1)/2\quad\Longrightarrow\quad
       {\cal R}(n,e)=k[a,b]_n\quad\text{for every }0\le n\le3m .
 \tag{12}
```

This implies vanishing in the uncentered ring as well, by filtering weight $N$ by powers of $l$ as at the end of §4. Indeed one eliminates successive leading terms until every monomial is gone.

For $n\le3e$, the rows $b^jH_{n-3j}$ with $0\le3j\le n,\ j\equiv n\bmod 2$ are triangular with leading term $b^ja^{(n-3j)/2}$. Suppose $n>3e$ and set $h=3m-n$, so $0\le h<3m/2$. A linear functional with coefficients $c_j$ on this same monomial basis annihilates (6) if and only if

```math
[T^{-n-3+2i}]\,g(T^3-T)=0\quad(0\le i\le e),\qquad
         g(u)=\sum_j c_j u^{-j-1},
 \tag{13}
```

expanding at infinity. In fact the contribution for each $j$ is
$\binom{(n-j)/2-i}{j}$, the coefficient in $a^i H_{n-2i}$. Only one parity of exponents occurs. Define $P(T)$ as $T^{3m}$ times the portion of this Laurent series in exponents strictly above the gap (13). Then

```math
\deg P\le3m-3,\qquad T^{m+h}\mid P,\qquad
             T^{3m}g(T^3-T)-P(T)=O(T^{h-5})
 \tag{14}
```

at infinity. Indeed the first allowed exponent above the gap is $-n-1+2e=-n+m$; the first below it is $-n-5$.

Translation by 1 fixes $u=T^3-T$ and adds 1 to $T^{3m}$. Therefore $\deg(P(T+1)-P(T))\le h-5$ if $h\ge5$, and the difference is zero otherwise. Use the unique expansion

```math
P=A(u)+T B(u)+T^2 C(u).
```

The difference is $B(u)+(2T+1)C(u)$; highest degrees in distinct residue classes modulo three cannot cancel. Hence

```math
\deg A\le m-1,\qquad
           3\deg B\le h-5,\qquad 3\deg C\le h-6.
 \tag{15}
```

Negative degree bounds mean zero. In the invariant case $T^{m+h}\mid A(u)$ already gives $A=0$, since $u$ has order one at zero. We may thus take $h\ge5$.

In the local coordinate $u$ at zero,

```math
T=-\sum_{j\ge0}u^{3^j}\equiv -L(u)-u^m
           \pmod {u^{m+h}},\qquad
       L(u)=\sum_{3^j<m}u^{3^j}.
```

Here $m+h<3m$. Substitution into the divisibility in (14) gives

```math
A-LB+L^2C+u^m(-B+2LC)+u^{2m}C=0\bmod u^{m+h}.
 \tag{16}
```

If $h\le m$, the first three terms have degree $<m$ by (15). Thus $-B+2LC=0\bmod u^h$, equivalently $B(T^3-T)+2T C(T^3-T)=0\bmod T^h$. This last polynomial has degree at most $h-5$, so $B=C=0$.

If $m<h<3m/2$, all terms in (16) before $u^{2m}C$ have degree $<2m$. Hence $u^{h-m}\mid C$. Were $C\ne0$, the degree of $u^m L C$ would be $m+m/3+\deg C$, strictly greater than those of $A,LB,L^2 C,u^m B$, since $m/3+h-m>h/3$. It is still less than $2m$, contradicting (16). Then $C=0$ and $B=0$ by comparing $u^m B$ with $A-LB$. This proves $P=0$.

Finally every nonzero $g$ has highest Laurent exponent in $g(T^3-T)$ at least $-n-3$, so (13) and $P=0$ force $g=0$. This proves (12), and finishes the proof of Theorem A.

## 8. Two consequences for curves

**A genus-five test over the prime field.** Let $C,D'$ denote the two curves over $\mathbf F_5$ of [*The first failure of pointwise absolute $K_0$ is in genus five*](genus-five-absolute-k0-minimum.md), abbreviated [A]. Their absolute $K_0$ lambda-rings agree naturally on $\mathcal A_{25}$ for all pullbacks. With all pullbacks and transfers of rank at most three, they agree on $\mathcal A_{23}$ and disagree on $\mathcal A_{24}$, even additively. One cubic transfer suffices for the disagreement.

Here $m=5,\ N=25,\ E=3$, and in (5) we may set $l=0$. The nonzero obstruction is particularly simple: $S_1=ab$ and $S_1^5=a^5b^5$. A direct verification in weight 25 uses the basis $a^{11}b,a^8 b^3,a^5 b^5,a^2 b^7$ and the rows $a^iH_{25-2i}$, $0\le i\le3$. Those rows are $(2,0,2,1),(1,0,1,3),(0,4,1,1),(4,1,1,0)$ modulo five. The covector $(0,4,1,3)$ kills all four and takes value one on the obstruction. Compatibility would recover $M/V^2 M$ with both $F,V$. On $Q=M/VM$ the maps $H=F\bmod V$ and $D_0=V^{-1}F^3$ are then known. As in [A, §6], the composite

```math
Q/\ker H^2 \xrightarrow{D_0}(\ker H\cap HQ)/H^2Q
                   \xrightarrow{Hw\mapsto D_0 w} H^2Q
```

is $2H^2$ for one curve and $3H^2$ for the other, an impossibility under an intertwiner. Absolute compatibility implies relative compatibility by taking kernels of reduction. The pullback-only first disagreement is on $\mathcal A_{26}$ by [A].

For the positive statement it remains to check that the reduced part does not introduce an earlier obstruction. For these curves a rational point splits the degree. The reduced Jacobian points over the algebraic closure have been identified equivariantly in [A, (17)]. The canonical coefficient fields and rank and degree give the remaining splitting [A, (18)]. A constant class over a local source has, after finite separable extension splitting the residue fields, transfer the sum over its conjugates with multiplicities the ranks of the corresponding local factors. Indeed a constant bundle on each factor is pulled up from the base, and the algebra of the factor is free over that local base. The formula descends by injectivity on Jacobian points. Thus the reduced comparison respects **all** transfers. The relative part agrees through $\mathcal A_{23}$ by Theorem A, using the bud isomorphism of [A]. The resulting maps preserve lambda-operations as in [A, §5].

**The exact geometric cutoff with cubic transfers.** Fix $g\ge2$ and put $N=p^{2g-1}$. Among principally polarized abelian varieties of dimension $g$ over finite fields of characteristic $p$, the first uniform $D$ at which the formal point diagram with all pullbacks and transfers of rank at most three determines the geometric $p$-divisible group, without polarization, is

```math
\min(N+1,N+2-E).
 \tag{17}
```

The same exact threshold holds for the absolute $K_0$ diagram of smooth projective geometrically connected curves in genera two and three. In all genera $g\ge2$ it gives an upper bound for curves.

Indeed in the improved range we have $M/V^{2g-1}M$ with **both** operators. This suffices geometrically by [V, Theorem C], since the connected part has codimension at most $g$; the étale part follows by principal polarization as in [V, Corollary B]. At $N+1$ one already has the pullback-only criterion [B, §1]. In the reverse direction choose the pair of supersingular principally polarized varieties from [B, §§3–7], over a common finite field. Their order-$(N-1)$ buds agree and their geometric groups differ. At one less than (17), one is still in $m<D\le N$ with $D<D_*$, so Theorem A gives compatibility with every cubic transfer. Restrict to smaller $D$ if needed. For $g=2,3$ choose the Jacobian realizations of [B, §7]. The same verification on the constant summands just given applies, now using the equivariant point isomorphisms supplied by the two supersingular isogenies. Hence the lower examples preserve even the absolute lambda-ring diagrams. No assertion about reconstructing polarizations is involved.
