# The exact arithmetic maximum on the tetrahedral branch
## A two-adic lifting lemma and a loss of three or four

*Research manuscript. Proposed proof, not externally refereed.*

> **导读**　只知道首项是 $2b^2$ 还会漏掉两层限制。第一，连续最优点处的三维向量不本原，必须至少退一步。第二，退到真正的整数最优点后，原来构造四次单位根时预留的固定余量没有了。这里把算术构造改成只要求一个二进矩阵条件，恰好够到整数最优点。在同一组正密度特征上，$b$ 为奇数退 $b+4$，为偶数退 $b+3$。

### 1. Result

Use the notation of [Three relations](three-relations.md) [T] and [The exact quadratic laws](three-relations-exact.md) [E]. We consider ordinary geometrically simple abelian varieties with angle defect three. The characteristic is fixed; the size of the field may vary. Write $J_t$ for the source power needed to generate the rational Tate classes on all powers after a degree-t extension, with the operations of [T]. Type I is the regular tetrahedral case of [E, §1], so $g=12b$. We retain the positive-density set of characteristics constructed in [A fourth-root phase](fourth-root-at-the-tetrahedral-maximum.md) [A, §5], **without shrinking it**.

**Theorem.** For all sufficiently large b, in these characteristics the maximum of $J_t$ in type I at every odd t is

```math
2b^2-b-3-\mathbf1_{b\ {\rm odd}}. \tag{1}
```

This is a universal upper bound for type I in every characteristic. The examples attaining it admit a principal polarization. The threshold for b is independent of p.

In particular for all sufficiently large **odd** b in the indicated characteristics the unrestricted maximum in dimension $12b$ is

```math
\begin{cases}
 2b^2-b-4,&t\text{ odd},\\
 \lfloor(4b^2-2b+1)/3\rfloor,&t\text{ even}.
 \end{cases} \tag{2}
```

Indeed type II requires even b and the remaining cases have at most linear cost by [T]. For even t the phase order in type I is at most two; the strict gaps and phase-free examples in [E, §§1–3] then give the second line. We do not use (1) to bound type II.

### 2. A lifting lemma with no reserved space in the box

Write $G=A_4$ in the signed permutation realization of [A]. The sign changes are $V_4=\{1,s_1,s_2,s_3\}$, where $s_i$ fixes its own axis and negates the others. Put $s=s_3$; let r be the cyclic permutation of the three axes and $C=1+r+r^2$. Write $\rho$ for the natural representation, extended to the group ring. The involution $\ast$ inverts each group element. Use $y^D=\prod_g g(y)^{D_g}$ for multiplicative action.

Suppose given integers $0\le d_h\le b$ for $h\in G$, and put

```math
d=\sum_h d_h h,\qquad M=\rho(d).
```

Assume the following conditions:

* some $d_h$ is strictly inside its interval, and $\sum_h(2d_h-b)h$ is invertible on the representations of $G/V_4$;
* M has two equal first rows, rank two, all entries odd, and the gcd of its two-rowed minors is two;
* the right kernel of M has a generator with no zero coordinate.

**Lemma.** If $b\ge3$, these data, possibly after replacing $d_h$ by $b-d_{s h}$, can be realized with phase order four, in every characteristic specified in §1, by a principally polarized variety of the asserted type.

Here is the input from [A, §§3–5]. Its fixed CM field $K$ has group $G\times\langle\text{bar}\rangle$, roots of unity $\mu_4$, and a fixed anti-invariant divisor A. There are norm-one elements $D_0,U_0$ of K and $\nu\ge0$ with

```math
\begin{gathered}
 d_0=C+(1+s)(3-C),\quad Z_0=C(s_1-s_2),\\
 \operatorname{div}D_0=d_0^\ast A,\quad D_0^{Z_0}=\pm i,\quad
 \operatorname{div}U_0=2^\nu A,\qquad
 M_0=\rho(d_0)=
 \begin{pmatrix}1&1&1\\1&1&1\\-1&-1&5\end{pmatrix}.
 \end{gathered} \tag{3}
```

For each p in the set there is a prime $\mathfrak P$ over p, split completely over the rationals, with
$\mathfrak P-\bar{\mathfrak P}=A+\operatorname{div}v_0$
for $v_0$ of norm one; choose a Gaussian prime $\pi$ below it.

We need one further observation from the construction. For $N_4=\sum_{h\in V_4}h$, there is a norm-one element Y of K with

```math
\operatorname{div}Y=N_4 A,\qquad
                     hY/Y\in\{1,-1\}\quad(h\in V_4). \tag{4}
```

Indeed the element u of [A, (3)–(4)] in the binary lift has divisor $(1+s)A$, and $\widetilde s u=\pm i u$. Put $Y=u\widetilde s_1(u)$. The central sign negates both factors, so Y descends to K. The two lifts $\widetilde s,\widetilde s_1$ anticommute in the quaternion group, meaning that exchanging them introduces the central sign. Thus s fixes Y, and $s_1$ negates it. This gives (4).

Write the rows of M as $u',u',w'$. The vector of residues

```math
(u'_i-w'_i)/2\bmod2
```

is nonconstant. Otherwise all ratios $w'_i/u'_i$ modulo four are equal, forcing every two-rowed minor to be divisible by four. Negating $w'$ complements this binary vector. This change is precisely $d_h\mapsto b-d_{s h}$, since it sends M to $-sM$. It preserves the first condition of the lemma and the right kernel. We can therefore assume the residue has two nonzero entries.

The rows of $M_0^\top$ on suppressing the repeated coordinate are $(1,-1),(1,-1),(1,5)$. Their span over $\mathbf Z_2$ is the whole lattice of pairs of equal parity: the last two have determinant six. Choose a cyclic permutation $P=\rho(r^j)$ aligning their residue pattern $(1,1,0)$ with that of M. Every row of $M^\top-P M_0^\top$ is now twice a vector in this span, with the repeated coordinate restored. Hence there is an integral matrix V congruent to P modulo two with

```math
M^\top\equiv V M_0^\top\bmod 2^{\nu+3}.
```

Lift V to $R\in\mathbf Z[G]$. Indeed every twice-matrix-unit occurs as the sum of two sign representatives with the same cyclic permutation. We deduce

```math
d^\ast=R d_0^\ast+N_4 B+2^{\nu+1}D',\qquad B,D'\in\mathbf Z[G]. \tag{5}
```

To check this, for each cyclic permutation the four sign coefficients in $d^\ast-Rd_0^\ast$ have all three signed sums zero modulo $2^{\nu+3}$. Adding or subtracting two such sums shows that any two coefficients agree modulo $2^{\nu+2}$. Subtract their common representative on that fibre. This proves (5), even with an extra factor of two to spare.

Let X be a primitive right kernel of M. Define the integral group-ring element

```math
Z=\sum_{h\in G}\tfrac12(1,1,1)\rho(h)X\,h .
```

Indeed X has two odd coordinates, since M is all odd and X primitive. By [T, (5)] or by taking the coefficient at h directly, $Zd^\ast=0$. Moreover

```math
ZR\equiv Z_0\bmod2 . \tag{6}
```

The coefficients of $ZR$ are given by the same formula as Z with $V^\top X$ in place of X. This vector is primitive at two and killed modulo eight by $M_0$. Its third coordinate is therefore zero modulo four, and its first two are opposite and odd modulo four. The column $(1,-1,0)^\top$ gives exactly $Z_0$, proving (6).

Use the element

```math
D=\bar\pi^b\,D_0^R\,Y^B\,U_0^{2D'}\,v_0^{d^\ast}.
```

Since $N_4$ is central, (3)–(5) give $D\bar D=p^b$ and
$\operatorname{div}(D/\bar\pi^b)=d^\ast(\mathfrak P-\bar{\mathfrak P})$.
Thus D is integral with $v_{\mathfrak P}(hD)=d_h$. Applying Z, the factors involving $\pi,v_0$ disappear, and $Y^{ZB}$ is only a sign: Z has coefficient sum zero separately on every $V_4$-coset, and so does $ZB$. Use (4). By (6), apart from that sign, the quotient of $D^Z$ by $D_0^{Z_0}$ is a square of a norm-one element of K. It has zero divisor and so is a square in $\mu_4$. This proves $D^Z=\pm i$.

Apply [Two relations, §5](two-relations.md) with base prime p and field exponent sufficiently large and congruent to one modulo four, as in [A, §6]. The required middle valuation condition is automatic by splitting. The signed group ring has exactly the natural rank-two block and the invertible quotient blocks by hypothesis. Thus the defect is exactly three and the signed coordinate orbit has full size: its generator X has no zero coordinate, while a nontrivial cyclic shift cannot preserve its absolute entries since two are odd and one even. By [T, (6)] the phase has order exactly four. This proves the lemma.

### 3. Sharp upper bound

The strict gaps of [T, §§6–7] leave only order four, with gcd of minors two, primitive left kernel of maximum coordinate modulus one, and all entries of M odd. Indeed binary rank two precludes order four in type I, binary rank zero forces gcd at least four, and a product of gcd and left height at least four gives at most $5(2b)^2/16$ by [T, (8)–(9)]. In binary rank one the left kernel has two odd entries and the gcd is even. For order at most two the leading bound is $(2b)^2/3$.

Up to row signs and cyclic shifts we may therefore take the rows to be $u',u',w'$, and our primitive column is $\pm(u'\times w')/2$. By [T, (6)] it suffices to bound the sum J of its two largest absolute entries. Each triple $(u'_i,u'_{i+1},w'_{i+2})$, with indices cyclic, has the sum of any two absolute values at most $N=2b$ by [E, §2]. In particular the resulting constraints are symmetric in the three columns.

Choose the first two coordinates of the cross product as the two to be added in absolute value, and adjust column signs and order so that $u'=(x,y,z)$ with $x\ge y$ and all three positive odd. Put

```math
\begin{aligned}
 |w'_1|&=N-\max(y,z)-2t_1,\\
 |w'_2|&=N-\max(x,z)-2t_2,\\
 |w'_3|&=N-x-2t_3 .
 \end{aligned}
```

The $t_i$ are nonnegative integers. The triangle bound
$2J\le(x+y)|w'_3|+z(|w'_1|+|w'_2|)$
becomes, with $u_+=\max(u,0)$,

```math
\begin{aligned}
 2b^2-J\ \ge\ &(x-b)^2+(z-b)^2
      +\tfrac{x-y}{2}(N-x)
      +\tfrac{(x-z)_++(y-z)_+}{2}\,z\\
      &+(x+y)t_3+z(t_1+t_2). \tag{7}
 \end{aligned}
```

All terms are nonnegative. It suffices to consider loss at most $b+4$, whence $x,z=b+O(\sqrt b)$ and $x-y=O(1)$. The integer

```math
\frac{x-y}{2}+\frac{(x-z)_++(y-z)_+}{2}+2t_3+t_1+t_2
```

is thus at most one for large b, since each unit costs at least $b-O(\sqrt b)$. All six absolute entries are now $b+O(\sqrt b)$, so both cross-product terms must attain their triangle bounds: a cancellation would lose order $b^2$. In particular $w'_1,w'_2$ have the same sign, opposite to $w'_3$.

If the integer is zero, we have $x=y\le z$ and $w'_1=w'_2$, making the primitive column proportional to $(1,-1,0)^\top$, impossible at this size. For value one there are just two possibilities:

1. $x=y\le z$ and $t_1+t_2=1,\ t_3=0$;
2. $x=y+2\le z$ and all $t_i=0$.

Indeed when $x=y>z$ the second term in the integer is at least two. In the first case $x=z$ would make all three coordinates of the half-cross-product divisible by x, since x is odd. In the second case $x=z$ would do the same with $N-x$, from the common modulus of the entries of $w'$. Thus $z>x$.

Write $a=x-b,\ c=z-b$. Then $c\ge a+2,\ a+c\le0$, and both have parity opposite to b. The right side of (7) is respectively

```math
b+a^2+c^2+c,\qquad b+a^2+c^2-a .
```

For odd b, a is even and at most $-2$, so the loss is at least $b+4$. For even b the odd a is at most $-1$. If $a=-1$ then $c=1$; otherwise $a^2\ge9$. The loss is at least $b+3$, proving the upper bound.

### 4. No slack in the construction

Let $\epsilon=1$ for even b and zero for odd b. Put

```math
x=b-2+\epsilon,\qquad z=b+\epsilon,\qquad
 u'=(x,x,z),\qquad w'=(N-z-2,N-z,-(N-x)).
```

In the order of sign triples $+++,+--,-+-,--+$ take the three coefficient lists for the cyclic supports of [E, §2] to be

```math
(x,b,b,0),\quad (b,1,2,1-\epsilon),\quad
                               (b,1,0,1-\epsilon).
```

They give the displayed M, and their sums minus $2b$ are
$x,\ -b+4-\epsilon,\ -x$.
For large b the sums so centered are nonconstant with nonzero total, proving the quotient invertibility, and the box has some strict interior entries.

Put $G_0=(x(N-x)+z(N-z))/2$. The half-cross-product is

```math
(-G_0,\ G_0-z,\ x)^\top.
```

It is primitive since x and z are odd and differ by two. Thus the lemma applies and the largest two absolute coordinates give $J_t=2G_0-z$ for odd t. Substitution yields exactly (1).
