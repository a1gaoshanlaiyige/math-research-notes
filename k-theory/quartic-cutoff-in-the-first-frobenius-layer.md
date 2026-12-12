# The exact quartic cutoff in the first Frobenius layer

> **导读**　用不超过四阶的有限平坦推前，最早要把两端的幂零厚度加到多少，才能读出第一层 Frobenius？答案是 $p+4-\lfloor(p+1)/4\rfloor$。达到这个数只需一条单生成推前；再少一层，哪怕允许所有秩不超过四的推前也无效。难点在下界。我们把它化成两片三角格点与原点的分离问题。分离多项式由一个有限导数公式给出；它在原点模 $p$ 不消失，来自同一递推的低端和高端。本文为未经同行评议的研究稿。

## 1. The statement

Take a finite field $k$ of characteristic $p$. Test smooth commutative formal Lie groups $G$ on all finite commutative $k$-algebras $A$ satisfying $(\operatorname{rad} A)^D=0$, by the abelian groups $G[\operatorname{rad} A]$. Keep all pullbacks. Additionally allow additive transfers along finite locally free maps between these algebras. The rank bound is local on the base; the same thickness bound $D$ applies at both ends.

In the first layer $2\le D\le p$, additive maps natural for pullbacks are precisely the $k$-linear maps on tangent spaces. Write $F$ for the residual Cartier operator on $M/VM$, with $M$ the module of $p$-typical curves. For formal Jacobians the data being tested are relative $K_0$ with actual finite flat direct images, by [*Cubic transfers*, §§1–3](cubic-transfers-recover-frobenius.md).

**Theorem.** Put

```math
e=\lfloor(p+1)/4\rfloor,\qquad D_4=p+4-e.
                                                        \tag{1}
```

For $2\le D\le p$ the maps also respecting every transfer of rank at most four are

* all tangent-space maps if $D<D_4$;
* exactly the tangent-space maps intertwining $F$ if $D\ge D_4$.

In the second range a **single free quartic**, monogenic with local source and target, suffices. Its construction is independent of $G$ and defined over the prime field. The second range occurs exactly for $p\ge17$.

For example:

| $p$ | 17 | 19 | 23 | 29 | 31 | 101 |
|---|---:|---:|---:|---:|---:|---:|
| rank at most three | 17 | 19 | 22 | 27 | 29 | 87 |
| rank at most four | 17 | 18 | 21 | 26 | 27 | 80 |

Thus the leading cost decreases from $5p/6$ to $3p/4$. This is a result for bounded rank in the first layer, not a formula for higher powers of $p$.

## 2. Reduction to quartic rows

The transfer criterion of [*Square-root thickness*, §§1–2](square-root-thickness-for-one-finite-flat-transfer.md) says that it suffices to find a radical element $x$ whose multiplication matrix $L$ satisfies

```math
S(L)=\frac{\operatorname{tr}(L^p)
                          -(\operatorname{tr} L)^p}{p}\ne0.
                                                        \tag{2}
```

One forms the integral polynomial before reducing. If all these values vanish, the transfer gives no new condition. No higher Witt coordinate is needed here.

We record first the upper bound. For $p\ge17$ use [*One finite flat transfer*, §§4–5](finite-flat-transfer-and-nonliftable-rings.md), with $N=p,\ d=4,\ u=2,\ D=D_4$. Its tableau test asks for $2p-1$ boxes in four rows and $2D_4-p-7=p+1-2e$ columns. The area is at least $2p-1$ in either residue class. The four beta numbers are distinct and less than $p$, so the tableau count has valuation exactly one: only $(2p-1)!$ contributes. This gives the stated quartic.

For the lower bound we may assume $p\ge7$. For $p=2,3,5$ the condition in [*Sublinear nilpotence*, Theorem B](sublinear-nilpotence-for-one-transfer.md) rules out a split local special component of length four: on a monogenic special component of length $h$ one needs $p\le h(D-h)$, and otherwise $p\le(h-1)(D-h)$. Here the special nilpotence index is four in the monogenic case and at most three otherwise. All ranks at most three are settled by [*Cubic transfers*, Theorem A](cubic-transfers-recover-frobenius.md), since $p+2-\lfloor(p-3)/6\rfloor\ge D_4$ for $p\ge7$ (or the cubic range is empty). We need only treat a single split local quartic component: finite scalar extension preserves radical powers and splits special points, and the transfer on a product is the sum of its component transfers.

Write $A$ for the local base, $\mathfrak n$ for its radical, and $B$ for the free quartic over it. We can take $\operatorname{tr} L=0$ by subtracting a scalar in $\mathfrak n$. Indeed the changes in (2) are combinations of scalar multiples of $c^p,c^{p-i}\operatorname{tr}(x^i),c^{p-i}(\operatorname{tr}x)^i$ with $c\in\mathfrak n,\ 1\le i<p$; all vanish by the thickness bound, taking the scalar inside the trace in the middle term. Set

```math
\det(1-zL)=1-az^2-bz^3-cz^4,\qquad
    H_s=[z^s](1-az^2-bz^3-cz^4)^{-1}.
```

Then

```math
S=[z^p]\big(-\log(1-az^2-bz^3-cz^4)\big)
                                                        \tag{3}
```

is (2), with all denominators prime to $p$. We use weights $2,3,4$ on $a,b,c$.

If the special fibre is monogenic, assume $x$ generates, by adding a generic multiple of a generator and specializing. Polynomial identities for such generic choices suffice, since one may extend the finite ground field arbitrarily. Centering preserves generation. The coefficient of $x^3$ in $x^{s+3}$ is $H_s$, by recurrence. Thus the following weight-$p$ rows vanish when $D<D_4$:

```math
a^i b^j H_{p-2i-3j},\qquad i+2j\le e.
                                                        \tag{4}
```

Indeed the product before taking the coefficient has radical degree $p+3-i-2j\ge D$.

If the special fibre is not monogenic its radical has nilpotence index $h\le3$. For $h=2$ the bound $p\le(h-1)(D-h)$ fails. For $h=3$ we may take $1,x,x^2$ independent modulo $\mathfrak n$, by polarization and the same generic argument. Now $a\in\mathfrak n,\ b,c\in\mathfrak n^2$, and $\mathfrak n^l H_s=0$ for $l+s\ge D-2$. Here is a reminder of the proof from [*The first useful transfer*, §4](first-useful-transfer-on-the-genus-five-pair.md). Extend the chain by $y$ independent of $x$ in the special tangent space. The determinant linearization at the special matrix has no term above $z^3$; at $z^3$ it uses only the constant coordinate of $x^3$, since the square of the special matrix kills its radical. This coordinate vanishes modulo $\mathfrak n^2$ by comparing $x^3y=x(x^2y)$ in $\mathfrak n B/\mathfrak n^2 B$ and projecting to the special tangent space. The $x^2$-coordinate of $x^{s+2}$ is $H_s-uH_{s-1}$, by the resolvent cofactor with $u$ the $y,y$ entry, in $\mathfrak n$. Multiplying by $\mathfrak n^l$ and inducting proves the assertion, with $H_{-1}=0$. In place of (4) we therefore have the vanishing rows

```math
a^i b^j H_{p-2i-3j},\qquad i+j\le e-1.
                                                        \tag{5}
```

## 3. Two triangles of points

Write $p=4e+\epsilon,\ \epsilon=\pm1$. Index the columns by

```math
a^u b^v c^w,\qquad 2u+3v+4w=p,\qquad t=u+v+w .
```

Thus $v=4t-p-2u$ and $e\le t\le(p-1)/2$. Call this set of points $(t,u)$ the real grid $R$, meaning the actual columns rather than the auxiliary points below. Use $z_{\underline i}$ for a falling factorial and $(z)_i$ for a rising factorial.

Normalize each column by multiplying by $u!v!w!/(t-d)!$, with $d=e$ in (4), $d=e-1$ in (5). The target (3) and the rows become evaluations of

```math
A_d(t)=(t-1)_{\underline{d-1}},\qquad
  R_{ij}(t,u)=u_{\underline i}(4t-2u)_{\underline j}
                    (t-i-j)_{\underline{d-i-j}} .
                                                        \tag{6}
```

This follows from the multinomial coefficients, using $v\equiv4t-2u\bmod p$. None of the factorials used to normalize is zero.

**Row lemma.** In (5) the row polynomials span exactly the polynomials of degree at most $d$ vanishing at $O=(0,0)$. In (4) the span is the polynomials of degree at most $e$ vanishing at $O$ and on

```math
B:\quad 0\le t<e,\quad 0\le u\le 2t+1-e .
                                                        \tag{7}
```

Indeed all the indicated vanishings hold: on $B$, to avoid the last falling factorial one needs $i+j>t$, which implies $i\ge2t+2-e>u$. There is just one linear dependence among the indicated rows in either case. To see this, in a dependence take $t=l-1$ successively for $l=d,d-1,\ldots,2$. After higher levels have been removed only $i+j=l$ remains. The relevant polynomials are, up to the same nonzero factor,

```math
u_{\underline{l-j}}(4l-4-2u)_{\underline j}.
```

Evaluate at $u=l-j$ in decreasing order of the admitted $j$. The diagonal is $(l-j)!(2l+2j-4)_{\underline j}\ne0$. The levels 0 and 1 have rank two by $2u+(4t-2u)=4t$. Finally, putting

```math
X=e-1-t,\qquad Y=2t-u-e+1
```

identifies $B$ with $X,Y\ge0,\ 2X+Y\le e-1$. Its evaluations are independent by the triangular binomial basis $\binom Xi\binom Yj$ indexed by that lower set. The additional evaluation at $O$ is independent by $A_e$. The count is exact: the number of excluded pairs $i+j\le e,\ i+2j>e$ is $|B|$ (use $X=e-i-j,\ Y=i$). This proves the lemma.

Case (5) is now immediate. The possible $v$'s are positive odd integers at most $p/3$, at most $e-1$ values for $p\ge7$. The polynomial

```math
A_d(t)-A_d(0)\prod_{\nu}\left(1-\frac{4t-2u}{\nu}\right)
```

over these values vanishes at $O$, and equals the target on $R$. Thus (5) kills (3).

For (4) we need a polynomial $Q$ of degree at most $e$ vanishing on $B\cup R$ with $Q(O)\ne0$. Then $A_e(t)-A_e(0)Q/Q(O)$ has precisely the required evaluations. We construct and verify this separator in the next two sections.

## 4. The separator

Set $\beta=e+2$ for $\epsilon=1$, and $\beta=e+1$ for $\epsilon=-1$. In the new coordinates,

```math
\begin{array}{c|c|c|c}
          &X&Y&\text{constraints}\\ \hline
 R,\ \epsilon=1 & -e-1+J+K & e+2+J & 3J+2K\le2e-1\\
 R,\ \epsilon=-1& -e+J+K   & e+1+J & 3J+2K\le2e-2\\
 O & e-1 & 1-e &
\end{array}
```

where $J=(v-1)/2,\ K=w$ are nonnegative integers on $R$.

For $0\le a\le e$, take the polynomial

```math
P_a(z)=\frac{z^{e+3/2}(1+z)^{-\beta}}{(-e-1/2)_a}
       \left(\frac{d}{dz}\right)^a
          \left[z^{a-e-3/2}(1+z)^{a+\beta}\right].
```

The product rule shows that the half-powers cancel, the degree is at most $a$ and the constant is 1. Put

```math
Q(X,Y)=[z^e](1+z)^Y\sum_{a=0}^e
   \binom Xa\frac{4^a(e+1/2)_{\underline a}}{(\beta+1)_a}\,
                       z^a P_a(z).                       \tag{8}
```

The denominators in these formulas are units at $p$. The terms of (8) are multiples of $\binom Xa\binom Y{e-a-j}$ with $0\le j\le a$. Thus the degree is at most $e$, and each term vanishes on $B$, since $2a+e-a-j\ge e$.

Write $J=Y-\beta$. Formal integration by parts gives

```math
Q=\sum_{\ell=0}^e\binom J\ell\sum_{a=0}^{e-\ell}
       \binom Xa\,4^a\frac{(\ell+3/2)_a}{(\beta+1)_a}
                         \binom{a+\beta}{e-a-\ell}.       \tag{9}
```

Indeed write the coefficient as a residue with factor $z^{-e-1}$; the $a$ derivatives move onto $z^{a+1/2}(1+z)^J$. For the term $z^\ell$ in the last factor this gives $(\ell+3/2)_a$, and the signs cancel. This argument can be performed over the rationals and reduced afterwards.

On $R$ it suffices to take $0\le\ell\le J$. Write $n=e-\ell$. Dividing the inner sum by $\binom\beta n$ gives

```math
\sum_{a=0}^n
   \frac{(-X)_a(-n)_a(\ell+3/2)_a}
        {a!\,((\beta-n+1)/2)_a((\beta-n+2)/2)_a}.
                                                        \tag{10}
```

This is just the product formula for factorials, pairing consecutive factors. One of the two lower parameters is $L=\ell+3/2-h$, and denote the other by $\gamma$. The values are

```math
\begin{array}{c|c|c|c}
    & h & \gamma & \gamma+n-h-1\\ \hline
 \epsilon=1 & \lfloor\ell/2\rfloor & 2+\lfloor\ell/2\rfloor & e+1-\ell\\
 \epsilon=-1 & \lceil\ell/2\rceil & 1+\lceil\ell/2\rceil & e-\ell .
\end{array}
```

The ratio $(L+h)_a/(L)_a=(L+a)_h/(L)_h$ is a polynomial in $a$ of degree $h$. Expand it in the basis $a_{\underline j}$, $0\le j\le h$. For each such term, shifting $a$ by $j$ and using the finite binomial identity

```math
\sum_{b=0}^s(-1)^b\binom sb\frac{(x)_b}{(y)_b}
                         =\frac{(y-x)_s}{(y)_s}
```

gives the factor $(\gamma+X)_{n-j}$. The identity follows by Pascal induction. Here $\gamma\le-X\le\gamma+n-h-1$: at $\ell=J$ these are exactly the bounds from $K$, and decreasing $\ell$ widens the interval. Thus every term vanishes. This proves $Q|_R=0$.

## 5. Why the value at the origin cannot vanish

The two residue classes of primes now give the same calculation. At $O$ we have $X=e-1,\ J\equiv-1/2,\ e+\beta\equiv3/2\bmod p$. Define

```math
A=1-t(1+x),\quad B=1-\frac{t(1+x)^2}{4x},\quad
    U(t)=\frac{t}{1-t}\operatorname{CT}_x\,x^{-1}\sqrt{B/A}
           =\sum_{n\ge0} U_n t^n .                        \tag{11}
```

The square root has constant coefficient 1 in $t$; each coefficient is a Laurent polynomial in $x$. We claim

```math
Q(O)\equiv-\frac38\,
              \frac{4^e(e-1)!\,\beta!}{(e+\beta)!}\,U_e
                                                    \pmod p . \tag{12}
```

To verify this, in (9) use
$(\ell+3/2)_a=a![w^a](1+w)^{a+\ell+1/2}$.
The sum at fixed $a$, apart from $4^a X_{\underline a}/(\beta+1)_a$, is

```math
[z^{e-a}w^a](1+z)^{a+\beta}(1+w)^{a+1/2}
                        (1+z(1+w))^J .
```

Make the substitution $w=y/(1-y)$; the coefficient rule introduces $(1-y)^{a-1}$. With $J=-1/2$ modulo $p$ the $y$-factors are now $(1-y)^{-1}(1+z-y)^{-1/2}$. Thus the displayed expression reduces to

```math
\sum_{i=0}^a \frac{(1/2)_i}{i!}
                   \binom{a+\beta-1/2-i}{e-a}.
```

Put $b=e-a$, so $b\ge1$ since $X=e-1$. Factoring out $4^e(e-1)!\beta!/(e+\beta)!$ from $Q(O)$, the remaining sum modulo $p$ is

```math
\sum_{\substack{b\ge1,\ i\ge0\\ b+i\le e}}
          \frac{(-3/2)_b}{4^b(b-1)!}
          \frac{(1/2)_i}{i!}\binom{2b+i-2}{b}.
```

Indeed the two signs from the falling factorial of $e+\beta$ and $\binom{1-b-i}b$ cancel. Extracting the binomial coefficient from $(1+x)^{2b+i-2}$ gives exactly $-3U_e/8$, proving (12).

**A recurrence certificate.** For $n\ge1$ we have

```math
12n(n+2)U_{n+2}-(28n^2+48n+11)U_{n+1}
                     +(4n+3)(4n+5)U_n=0.                \tag{13}
```

Here are details allowing this step to be checked without guessing the recurrence. Write $\theta=t\partial_t,\ Z=4xB,\ f=t x^{-1}\sqrt{B/A}/(1-t)$. The following rational certificate has rows indexed by $j=0,\ldots,4$, columns by $i=0,\ldots,5$:

```math
C=\begin{pmatrix}
   0&-6&8&18&-30&10\\
   48&-136&72&92&-120&40\\
   0&-42&68&82&-156&60\\
   0&0&12&8&-72&40\\
   0&0&0&0&-6&10
   \end{pmatrix},
   \qquad R=\frac{\sum C_{ji}x^jt^i}{(1-t)AZ}.
```

Specifically

```math
\big(12\theta(\theta-2)-t(28\theta^2-8\theta-9)
                    +t^2(4\theta+3)(4\theta+5)\big)f
                    = x\partial_x(R f).
```

This is a polynomial check after division by $f$ and clearing denominators: use $\theta f/f=1/(1-t)+(1/A-4x/Z)/2$ and $x\partial_x f/f=-3/2+(x Z_x/Z-x A_x/A)/2$. The right side has zero constant term in $x$. Taking the coefficient of $t^{n+2}$ gives (13).

**The far end of the series.** If $U_e$ were zero modulo $p$, (13) at $n=e-1$ would force $U_{e+1}=0$ as well: one of $4e-1,4e+1$ is $p$. Successive applications would then give

```math
U_e=\cdots=U_{p-1}=0 \pmod p.
```

But write $l=(p-1)/2$. Up to degree $p-1$, (11) gives

```math
(1-t)U(t)\equiv t\,\operatorname{CT}_x
                         x^{-1}A^l B^{l+1}\pmod{p,t^p}.
```

Compute the coefficient of degree $p-e-1$ in that constant term, hence of degree $p-e$ on the left. With $h+i=e+1$, according as $h$ and $i$ constant factors were chosen in the two powers, it is up to common sign

```math
\sum_{h+i=e+1}
     \binom lh\binom{l+1}i\,4^{i-l-1}
             \binom{3l+2-h-2i}{l+2-i}.                   \tag{14}
```

When the last upper argument is at least $p$, its excess over $p$ is $l+1-h-2i<l+2-i<p$, so this term vanishes modulo $p$. For $p=4e+1$ only $h=0$ survives, with upper argument $p-1$, giving a unit. For $p=4e-1$ only $h=0,1$ survive, with upper arguments $p-2,p-1$; together they give

```math
(-1)^e 4^{-e}\binom{2e}e(2e+1)
```

up to the same common sign. This is again a unit. Since $e+1\le p-e\le p-1$, either answer contradicts the proposed block of zero coefficients. This proves $U_e\ne0$, hence (12) gives $Q(O)\ne0$.

By the row lemma, the target (3) is therefore in the span of the forced rows (4). Along with (5), this excludes all quartics below (1). The tableau construction at (1) completes the proof.
