# The first failure of pointwise absolute $K_0$ is in genus five

> **导读**　两条定义在五元域上的光滑曲线，逐一换到任意有限底环后，向量丛的 $K_0$ 总是同构，连乘法和外幂也分不出。对每个固定的底环，这个同构还能贯穿它的整个有限 étale 扩张塔，包括拉回和转移。两边的 zeta 函数完全相同，然而雅可比簇的几何 5 阶群概形不同。亏格五是这种现象第一次可能发生的地方。
>
> 分界可以小到一个系数。从常数项算起，只留 25 项时，所有底环之间的拉回都能同时匹配；留 26 项时，连一个圆盘上的一次换元都可能分辨它们。如果只允许可逆操作，两个换元就够。这并不与上面的 étale 结论矛盾：底环自身的换元通常不是**固定该底环**的态射。本文是未经同行评议的研究稿。

## 1. Two curves with the same zeta function

Put $k=\mathbf F_5$. Consider the smooth projective trigonal curves $C,D$ defined by the following binary cubics over the $x$-line, in the finite fiber coordinate $y$:

```math
a(x)y^3+b(x)y^2+c(x)y+d(x)=0.
 \tag{1}
```

The entries below are digit strings, **constant term first**, so that $301=3+x^2$. They are not decimal integers.

```math
\begin{array}{c|rrrr}
           &a&b&c&d\\ \hline
 C&301&1100&04221&101314\\
 D&010&1001&13011&132214
 \end{array}
 \tag{2}
```

At $x=\infty$ use $x'=1/x,\ y'=y/x$, and multiply (1) by $x^{-5}$. Include the point at infinity in the fiber coordinate in both charts.

**Theorem.**

1. Both curves have genus five, and both have zeta function

```math
\frac{1+75T^5+3125T^{10}}{(1-T)(1-5T)} .
 \tag{3}
```

   For every finite commutative $k$-algebra $R$, the ordinary integral lambda-rings $K_0(C_R)$ and $K_0(D_R)$ are isomorphic, preserving rank and degree. In fact for **each fixed** $R$ the isomorphism can be made simultaneously over all finite étale $R$-algebras, respecting all pullbacks and additive transfers there.
2. The geometric group schemes $J_C[5],J_D[5]$ are not isomorphic. Five is the minimum genus for a pair over a common finite field in any characteristic $p$ with pointwise isomorphic absolute $K_0$ groups but nonisomorphic geometric $J[p]$.
3. The isomorphisms of lambda-rings can be made natural for **all pullbacks** between finite commutative $k$-algebras with $(\operatorname{rad}R)^{25}=0$. On $k[T]/T^{26}$ there is no additive isomorphism intertwining $T\mapsto T^5$. Even requiring only two **automorphisms** of a single test ring to be respected separates the examples: take $\mathbf F_{125}[T]/T^{26}$, the scaling $T\mapsto uT$ for a generator $u$ of $\mathbf F_{125}^\times$, and $T\mapsto T/(1-T)$ accompanied by $z\mapsto z^5$ on coefficients.

The quantifier over fixed $R$ in part 1 matters: the two extra automorphisms in part 3 are $k$-linear but not $R$-linear. This note builds on three earlier results:

* [Relative minimum](genus-five-relative-k0-minimum.md), abbreviated [R], proves the lower bound and the two-slope calculation for a different pair whose reduced point groups do **not** agree.
* [One infinitesimal test](universal-infinitesimal-probes-and-newton-inversion.md), abbreviated [I], relates integral Frobenius elementary divisors to pointwise relative $K_0$.
* [Pointwise tests and one pullback](pointwise-k0-and-one-pullback.md), abbreviated [P], supplies the finite étale tower lemma.

The key to an absolute example is to meet the two-slope condition of [R] and at the same time arrange **integral** Frobenius conjugacy away from the characteristic. Equality of zeta functions alone need not supply that conjugacy.

## 2. Geometry and point counts

Write $u_0=ay,\ v_0=ay^2+by$; in this section and the next denote them by $u,v$. On the affine $x$-line the algebra of the triple cover is free on $1,u,v$, with

```math
u^2=av-bu,\qquad uv=-ad-cu,\qquad v^2=-bd-du-cv .
 \tag{4}
```

These relations can also be used as the definition: they hold by substitution after inverting $a$, so associativity holds on the free algebra. They glue by $u'=x^{-3}u,\ v'=x^{-4}v$. The trace discriminant is

```math
\Delta=b^2c^2-4ac^3-4b^3d-27a^2d^2+18abcd
```

as a section of $\mathcal O(14)$. In the convention of (2), its affine values are

```math
C:\ 341313341412104,\qquad D:\ 23124432334341 .
```

Each is relatively prime to its derivative by Euclidean division. The degrees are 14 and 13, respectively, giving in the latter case one further simple zero at infinity.

This proves smoothness, even after extension of the constants to an algebraic closure. Indeed at any point of the base the discriminant valuation is at most one; a nontrivial index in the integral closure over the base DVR would contribute at least two. The integral closure is finite since this is a generically separable finite cover of a smooth curve. The resulting normal curve is regular. The direct image of its structure sheaf is

```math
\mathcal O\oplus\mathcal O(-3)\oplus\mathcal O(-4).
```

Consequently the curve is geometrically connected and $h^1(\mathcal O)=2+3=5$.

For clarity here is the entire point-count procedure. Over $L=\mathbf F_{5^i}$, at each $x\in L$ and at $x=\infty$ evaluate the four coefficients (at infinity take the coefficients of degrees $2,3,4,5$). Add one if $a=0$, and add one for each $y\in L$ satisfying (1). For $a=0$ this agrees directly with (4): if $b\ne0$ the branch $u=-b$ gives one point and $u=0$ gives the affine quadratic; if $a=b=0$ then $c\ne0$ by simplicity of the discriminant and there are two points. Division by $a$ alone would miss points.

For $i=2,3,4,5$ one can take, respectively, the following defining polynomials, irreducible by trial division through degree two (through degree one for $i\le3$):

```math
Z^2+Z+2,\quad Z^3+3Z+2,\quad
          Z^4+Z^2+2Z+2,\quad Z^5+4Z+2 .
```

The resulting counts on **each** curve are

```math
6,\quad26,\quad126,\quad626,\quad3501.
 \tag{5}
```

Thus the first five coefficients after the constant term in the zeta numerator are $0,0,0,0,75$, by exponentiating $\sum_i(\#X(\mathbf F_{5^i})-5^i-1)T^i/i$. The functional equation gives (3).

## 3. The two different $5$-kernels

We give the de Rham calculation, including enough data to reproduce the non-Hasse–Witt part. Work over the prime field. Write $M$ for the contravariant Dieudonné lattice of the Jacobian, and bars for reduction modulo 5. By [Oda, §5](https://www.numdam.org/article/ASENS_1969_4_2_1_63_0.pdf) and [Moonen, §3.1](https://arxiv.org/pdf/2202.08050#page=8), $\bar M$ is the first de Rham cohomology of the curve, with Hodge subspace $\ker\bar F=\operatorname{im}\bar V$. Write $Q_0=H^1(\mathcal O)$ for its quotient, and identify the Hodge subspace with $Q_0^\vee$. The alternating pairing has $\bar F,\bar V$ adjoint. We use the bases

```math
\begin{split}
 Q_0:\quad & x^{-1}u,\ x^{-2}u,\ x^{-1}v,\ x^{-2}v,\ x^{-3}v ,\\
 Q_0^\vee:\quad &(y,xy,1,x,x^2)\,dx/f_y,\qquad
        f_y=3ay^2+2by+c=3v-by+c .
 \end{split}
 \tag{6}
```

The first line consists of Čech classes for the two base charts. To check the second, the trace of $w/f_y$ on the generic fiber is the coefficient of $y^2$ in the reduced quadratic representative of $w$, divided by $a$, by interpolation. In particular $y/f_y,1/f_y$ pair with $u,v$ by the identity matrix and vanish against $1$. They are in the trace dual of (4), hence give regular differentials after multiplying by $dx$, by finite duality. Alternatively, in the reciprocal fiber coordinate $t=1/y$, on the curve $dx/f_y=-t\,dx/(t^3 f(x,1/t))_t$, so both forms are regular also at fiber infinity. The transition at $x=\infty$ gives the degree limits in (6). The Čech residue pairing thus gives the stated dual bases up to a common harmless sign.

Let $H$ be Frobenius on $Q_0$ and $K:\ker H\to Q_0^\vee$ be induced by $\bar F$ on lifts. For a column $w$ of (6) compute $w^5$ using (4), as a Laurent expression on $1,u,v$. Its middle terms at the five indicated powers give the column of $H$. Denote by $w_+$ the part of $w^5$ with nonnegative powers on all three generators. The negative terms other than the middle terms extend over the other chart. In a combination in $\ker H$ the middle terms cancel, so $-d w_+$ gives the required form by the Čech description of Frobenius. A simultaneous change of sign has no effect on the argument.

For explicit matrix entries use coefficients of $y,xy,1,x,x^2$ in $-f_y\,d w_+/dx$, with expressions reduced on $y,1,v$. Outside $\ker H$ this just defines a convenient extension of $K$. Here is a differentiation table; primes indicate differentiation in $x$, and the last two rows are obtained by implicit differentiation of (1):

```math
\begin{array}{c|rrr}
      &y&1&v\\ \hline
 u f_y & b^2-2ac& -3ad&-b\\
 v f_y & bc-3ad&-2bd&-2c\\
 f_y u'&bb'-ca'-ac'&-2da'-ad'&-b'\\
 f_y v'&bc'-a'd-2ad'&-b'd-bd'&-2c'
\end{array}
 \tag{7}
```

Rows of the resulting matrices are again digit strings:

```math
\begin{array}{c|cc|cc}
 &H_C&K_C&H_D&K_D\\ \hline
 1&00144&44013&43113&24203\\
 2&00322&03441&10033&02414\\
 3&03032&12002&42132&01403\\
 4&31201&02223&03043&20120\\
 5&40210&30114&21341&42000
 \end{array}
 \tag{8}
```

To avoid confusion between functions and vectors, from now on $v,z$ denote the two **column vectors** in the next display. For the indicated $X,Y\in Q_0$, the columns $X,HX,H^2X,Y,HY$ are a basis, $H^3=0,\ H^2Y=0$, and

```math
\begin{array}{c|cc}
       & C&D\\ \hline
 X&10000&20400\\
 Y&11021&01203\\
 v=KH^2X&14242&40321\\
 z=KHY&03121&40424\\
 KH^2&vv^t&4vz^t
 \end{array}
 \tag{9}
```

It follows that $\operatorname{im}\bar F^3$ is the line of $v$. By adjointness $\operatorname{im}\bar V^3$ is the same line on $C$ and the different line of $z$ on $D$. This proves the geometric distinction, without reference to a chosen polarization in the invariant.

The normalization needed for the integral calculation is as follows. For suitable lifts $x_0,y_0$ of Jordan generators in $\bar M$,

```math
\bar F^3x_0=-\bar V^j x_0,\qquad
 \bar F^2 y_0=-\bar V^l y_0,\qquad
 (j,l)=(3,2)\ \text{on }C,\quad(2,3)\ \text{on }D .
 \tag{10}
```

For the exponent-three $\bar V$ equality use (9) directly: $v^t X=1$ on $C$, and $4v^tY=1$ on $D$. For the exponent-two equality, test first against $w\in\ker H^2$. One needs $w^t z=Y^t K H w$ on $C$ and $w^t v=X^t K H w$ on $D$, both immediate on $HX,H^2X,Y,HY$. The possible error lies in $\operatorname{im}\bar V^3$. On $C$ add a multiple of $\bar F x_0$ to $y_0$; on $D$ add a multiple of $\bar V y_0$ to $x_0$. These operations cancel the errors, since $\bar F\bar V=\bar V\bar F=0$, and preserve the Jordan basis property. This gives (10).

## 4. All the integral Frobenius powers

We include the two-slope argument of [R, §§4–5] specialized to (3). Put $p=5$. The polynomial of Frobenius is

```math
W(Z)=Z^{10}+75Z^5+3125.
 \tag{11}
```

We use the usual equality of the zeta numerator with the reciprocal Frobenius polynomial on the Jacobian. On the Dieudonné lattice one can even start with the annihilating polynomial: the two slopes $2/5,3/5$ of (11) require degrees divisible by five and $\operatorname{ord}_5(\det F)=5$. Both slopes must occur. Here Frobenius is linear over $W(\mathbf F_5)=\mathbf Z_5$. Each slope has multiplicity five and corresponds to a totally ramified degree-five field. Thus $M[1/p]$ is a pair of lines over those two fields. Normalize the projections of $M$ to have minimum valuation zero separately. Denote the integral valuation tails by $P_i,Q_i$; here $p$ has value 5 on both. Each graded piece has dimension one over $\mathbf F_5$, and $F,V$ increase valuations by $(2,3),(3,2)$, respectively. On the first factor,

```math
F^5/p^2\equiv -75/25=2\bmod\mathfrak m,
 \tag{12}
```

where $\mathfrak m$ is its maximal ideal.

Lift $x_0,y_0$ to $x,y\in M$, so

```math
F^3x=-V^j x+pR_1,\qquad F^2y=-V^l y+pR_2,\qquad
 \binom{R_1}{R_2}\equiv
 \begin{pmatrix} a_0&b_0\\c_0&d_0\end{pmatrix}\binom{x}{y}\pmod{FM+VM}.
 \tag{13}
```

The sources $x,y$ form a basis modulo $FM+VM$. Terms of $FM+VM$ have both valuations at least two.

Write $\nu_i$ for the two valuations. Since $4<3l$, the second equation forces $\nu_1(y)\ge1$. Hence $\nu_1(x)=0$; the first gives $\nu_1(R_1)\ge1$, so $a_0=0$. If that valuation were at least two, applying $F^2$ to the first equation would give $F^5x\equiv-{\bf1}_{j=2}p^2x\bmod P_{11}$, contradicting (12). Thus $\nu_1(R_1)=\nu_1(y)=1,\ b_0\ne0$, and $\nu_1(R_2)=0,\ c_0\ne0$. The same computation, retaining $b_0p F^2 y\equiv b_0c_0p^2x\bmod P_{11}$, gives

```math
b_0c_0=2+{\bf1}_{j=2}\quad\text{in }\mathbf F_5 .
 \tag{14}
```

On the second factor, for $C$ one has $\nu_2(R_1)=1+\nu_2(x)$, forcing $\nu_2(y)>0$ and then $(\nu_2(x),\nu_2(y))=(0,1)$. For $D$ one has $5+\nu_2(R_1)=4+\nu_2(x)$, forcing the pair $(1,0)$. These calculations use $a_0=0,\ b_0\ne0$ and minimum zero, and exclude vanishing projections by the same argument.

Now

```math
P_2\oplus Q_2\subset M\subset P_0\oplus Q_0
 \tag{15}
```

and the image modulo the left-hand side is the graph of an isomorphism of the two length-two quotients. Indeed $Fx$ and either $Vx$ on $C$ or $Vy$ on $D$ give both leading directions at simultaneous grade two. At grade three use $Fy,Vy$ on $C$. On $D$ both $Fy,Vx$ have valuations $(3,3)$. If their leading pairs were proportional, for some unit $\lambda$ one would have $py-\lambda V^2x\in P_7\oplus Q_6$ by applying $V$. Taking second coordinates in (13) then forces $b_0\lambda=1\bmod p$ in the first equation, which cancels the entire grade six of its first component, impossible. Thus both directions occur at grade three as well. Apply $F$ to the first leading direction and $V$ to the second to advance two grades, and use completeness. The graph claim follows from the valuations of $x,y$.

This gives the common list of elementary divisors in the form

```math
\operatorname{length}_{\mathbf Z_5} M/(F^m M+5^t M)
                   =\min(5m,\ 10t,\ 2m+5t-2),\qquad m,t\ge1 .
 \tag{16}
```

If $2m+2\le5t$, erase the first component of $5^tM$ using pure elements of $F^mM$; the length is $5m-(3m+2-5t)_+$. If $3m\ge5t+2$, erase the second component of $F^mM$ using pure elements of $5^t M$; the result is $10t-(5t+2-2m)_+$. The only remaining pair is $(2,1)$, with length $10-\operatorname{rank}H=7$.

## 5. Recovering the absolute comparison

First consider the points killed by reduction. By [I, Theorem A and §7], (16) determines their group for every finite local test ring. It is the same for the two curves. By [P, §6, finite étale tower lemma], for **each** fixed ring $R$ the isomorphisms of these relative groups may be chosen simultaneously and equivariantly over all finite étale $R$-algebras. This lemma includes extension degrees divisible by the characteristic; one cannot simply average over such Galois groups.

For the reduced points we prove an integral assertion at **every** prime $\ell\ne5$. On the Tate module write $\pi$ for the endomorphism raising coordinates to the fifth power. Its characteristic polynomial (11) is squarefree. The subalgebra generated by $\pi^5$ has defining polynomial

```math
U^2+75U+3125,
             \qquad \operatorname{disc}=-625\cdot11.
```

Equivalently its roots are $25(-3\pm\sqrt{-11})/2$. Since $25$ is a unit, this order is the full ring of integers of $\mathbf Q(\sqrt{-11})$ tensored with $\mathbf Z_\ell$. Adjoining $\pi$ by $Z^5=U$ is finite étale over that order, since $5$ and $U$ are units. The degree is correct because the minimal polynomial is all of (11). Consequently

```math
\mathbf Z_\ell[\pi]=\mathbf Z_\ell[Z]/W(Z)
```

is a product of discrete valuation rings, including at $\ell=2,11$. Each factor of the rational algebra acts with rank one by the squarefree characteristic polynomial. Every stable Tate lattice is therefore free of rank one over this same product. This is integral Frobenius conjugacy, not just isogeny. There are no geometric $5$-primary points by the slopes. Passing from Tate lattices to their rational spans modulo the lattices gives

```math
J_C(\bar k)\simeq J_D(\bar k)
             \quad\text{equivariantly for }\operatorname{Gal}(\bar k/k).
 \tag{17}
```

Choose rational points on both curves using (5). For a finite local $R$ with residue $\kappa$, the canonical coefficient field splits the Jacobian coordinate of

```math
K_0(X_R)\simeq\mathbf Z^2\oplus J_X(R),\qquad
     J_X(R)=J_X(\kappa)\oplus\ker[J_X(R)\to J_X(\kappa)] .
 \tag{18}
```

The two integers are rank and degree, the other identification uses determinant; see [I, §7] and [P, §2]. The rank-zero ideal has square zero and the lambda-operations are determined by line elements and integers. Use the identity on the two integers, (17) on the reduced coordinate, and the relative isomorphisms above. These choices preserve the lambda-ring structure and work on the finite étale diagram. Additive transfers are respected since after passage to a finite étale splitting ring they are sums over the sheets, and pullback to a faithfully flat splitting ring is injective here by (18). Products handle all finite rings. This proves part 1.

Conversely, knowing every absolute group determines every relative group up to isomorphism: for each local $R$ cancel the known factor $K_0(X_\kappa)$ in (18), using cancellation of finitely generated abelian groups. This uses the abstract groups at $R,\kappa$, not any chosen reduction map. The genus is recovered on dual numbers. By [R, §2] the data determine $J_X[p]$ geometrically in genus at most four, in every characteristic. Together with (9) this proves part 2.

## 6. Which arrows make the difference?

We recall [the truncated Cartier description of buds, §2](sharp-buds-for-supersingular-abelian-varieties.md) and [the single-disk extraction lemma, §2](linear-verschiebung-rigidity-and-two-pullbacks.md). Here all slopes are positive, and by principal polarization over the prime field the covariant module of formal curves identifies with our $M$. For nilpotence order at most 25 the relevant quotient is $M/V^2 M$ with $V$. It depends only on the Jordan form of $H$: in a basis lifted from $Q_0=M/VM$, the presentation is

```math
Ve_i=f_i,\quad Vf_i=5f_i=0,\quad
             5e_i=\sum_j H_{ji}f_j .
```

These relations suffice by order. By (9) the Jordan forms agree. Hence the order-24 buds are isomorphic over $k$, giving a single natural isomorphism on the relative groups for $(\operatorname{rad}R)^{25}=0$. The coefficient field splitting is natural for maps of finite local $k$-algebras; together with (17) and (18) this gives the stated naturality for all pullbacks, also for products.

At length 26, $T\mapsto T^5$ recovers the quotient $M/V^3 M$ with $V$ by the extraction lemma. The relative group itself is the kernel of the third iterate of this pullback on absolute $K_0$. As in [R, §6], $Vw=5u$ recovers $F$ modulo $V^2 M$. Thus on $Q_0$ one knows $H$ and

```math
D_0=V^{-1} F^3 .
```

Indeed $F^3 M\subset VM$ and $F^3(VM)\subset V^2M$; divide the output in $VM/V^2M$ by $V$. From (13), on the adjusted Jordan generators,

```math
D_0 X=b_0 HY+\eta H^2X,\qquad
 D_0 Y=c_0 H^2X,\qquad D_0(HQ_0)=0
```

for some $\eta$. The intrinsic maps

```math
Q_0/\ker H^2 \ \longrightarrow\
      (\ker H\cap HQ_0)/H^2Q_0\ \longrightarrow\ H^2Q_0
```

are induced by $D_0$ and $Hw\mapsto D_0 w$, respectively. Their composite is $b_0c_0$ times $H^2$. By (14), the scalar is 2 on $C$, 3 on $D$.

Finally take $N=25,\ \kappa=\mathbf F_{125}$ in [*Two automorphisms of one disk recover every map of formal group buds*, §§1–5](two-automorphisms-recover-all-bud-maps.md). The size condition there holds because $124>5\cdot24$. The two marked automorphisms of the theorem recover the order-25 bud **over $\mathbf F_5$** and therefore the same distinct $V^3$-quotients. This last comparison deliberately lets a coefficient automorphism act on a larger residue field. It proves part 3.
