# Lifting the missing phase through a real quadratic field
## The sharp arithmetic Tate source bound in dimensions three modulo four

维数为 4k+3 时，直接给两个韦伊数乘单位根，只能让关系的相位变化一个平方。这里引入实二次域，在一个分歧素点补出缺少的非平方相位。文末列出特征 2、5、7 的可手算例子。

The companion results [Two factors change the scale](mixed-abelian-characteristic.md) and [Geometric Tate sources and a sharp ordinary two-factor example](geometric-abelian-ordinary.md) distinguish arithmetic and geometric generation. Over a specified finite field, $J(X)$ denotes the smallest positive j such that the arithmetic rational $\ell$-adic Tate classes on powers up through j generate those on all powers by linear combinations, cup products, and homomorphism pullbacks and pushforwards defined over that field. The coefficient prime $\ell$ differs from the characteristic p. There is no restriction on intermediate powers or depth and no input of arbitrary correspondences.

Write $w=w(p)$ for the maximum number of roots of unity in an imaginary quadratic field split at p. It equals six for $p\equiv1\bmod3$, four if this fails but $p\equiv1\bmod4$, and two otherwise.

**Theorem.** For every p and $g=2B+1$ with odd $B\ge3$, there is a principally polarized product of two geometrically simple nonisogenous factors over a field $\mathbf F_Q$ of characteristic p, of dimensions 1 and $2B$, with biquadratic Frobenius splitting field, for which

```math
J(X_{\mathbf F_{Q^t}})=
               \frac{w}{\gcd(w,t)}(g-3)\qquad(t\ge1).                       \tag{1}
```

In particular, combined with [Two factors change the scale](mixed-abelian-characteristic.md), the maximum over all base fields of characteristic p and all abelian varieties of dimension at most $D\ge10^5$ with abelian splitting field is **exactly** $w(D-3)$ whenever $D\not\equiv1\bmod4$. For the remaining dimensions these results give $w(D-4)$ through $w(D-3)$, inclusive.

The obstacle in the imaginary quadratic construction is that, with even large dimension $2B$, twisting the two factors by roots of unity changes the even primitive relation only by a square. We produce a nonsquare phase by controlling the relative norm at one ramified prime. A separate choice at two keeps the construction valid in residue characteristic two.

### 1. A quadratic lifting lemma

Take $F=\mathbf Q(s)$ where $s^2=-\eta$. For $w=6$ use $\eta=3$; for $w=4$ use $\eta=1$ and $s=i$; for $w=2$ choose a prime $\eta>3$ congruent to $-1\bmod 8p$ by Dirichlet's theorem. In the last case too p splits, including at two. Write $\mathfrak p$ for one p-prime of F and put

```math
\xi=\begin{cases}s,&\eta>1,\\1+i,&\eta=1,\end{cases}\qquad
 \rho=\begin{cases}2,&p=2,\\1,&p\ne2.\end{cases}
```

Thus $\xi$ generates the unique prime of F above its ramified rational prime r, where $r=\eta$ or 2, respectively.

We claim there exist a real quadratic field E split at p and r, a power $(\gamma)=\mathfrak p^f$, and an element $u\in K=FE$ such that

```math
u\bar u=1,\qquad
 (u)=(\overline{\mathfrak P}/\mathfrak P)^f,\qquad
 N_{K/F}u=\frac{\bar\xi}{\xi}\frac{\bar\gamma}{\gamma}                       \tag{2}
```

for a single prime $\mathfrak P$ above $\mathfrak p$. Bars stand for complex conjugation.

Begin with a generator of any principal positive power of $\mathfrak p$ and take positive powers of that generator, allowing a further change of sign. Their complex arguments are dense modulo $2\pi$: otherwise the quotient of the generator by its conjugate would be a root of unity, contrary to its divisor. The absolute values tend to infinity. For $\gamma=x+ys$ write

```math
\rho\xi\gamma=A+Cs,\qquad
 b=\begin{cases}1,&p\ne2,\ \eta>1,\\2,&\text{otherwise},\end{cases}
 \qquad a=2C/b,\qquad T=a+bs,\qquad d=a^2-\eta b^2-4A .
```

Thus $T^2-d=4\rho\xi\gamma$. Both a and d are integers. More explicitly:

* For odd p and $\eta>1$, $a=2x$, $A=-\eta y$, with $2x,2y\in\mathbf Z$.
* For $p=2$, $a=2x,\ A=-2\eta y$. Here $2x$ is odd since $\gamma+\bar\gamma$ is a unit modulo $\mathfrak p$, and $2y$ is also odd by integrality in F.
* For $s=i$, $a=x+y,\ A=x-y$ are both odd, since $x^2+y^2$ is odd.

In every case a and A are independent real linear forms in x and y. By the density just noted we may ensure that $|a|$ is large and $1/16<|A/a|<1/8$, say. Hence

```math
0<|d-a^2|<2|a|-1
```

for either choice of sign on $\gamma$, so d is positive and not a square. For odd p choose that sign to ensure $T$ is a unit at $\mathfrak p$: the two choices sum to $2bs$, a unit there. For $p=2$ the element T is already a unit at both p-primes.

Let $E=\mathbf Q(\sqrt d)$ and $v=(T+\sqrt d)/2$. The equation

```math
v^2-Tv+\rho\xi\gamma=0                                 \tag{3}
```

gives integrality and $N_{K/F}v=\rho\xi\gamma$. At $\mathfrak p$ the polynomial has two distinct roots modulo the prime, namely zero and the nonzero reduction of T. By Hensel's lemma, p splits completely in K and at exactly one of the two primes above $\mathfrak p$ the valuation of v is $f+v_p(\rho)$. To check splitting at r when $\eta>1$, reduce d modulo $\eta$: it is $a^2$, nonzero since $a=2x$ and $\gamma$ is a unit at $(s)$. In the Gaussian case $d=a^2-4-4A\equiv1\bmod8$, proving splitting at two. In particular all primes above r are fixed by complex conjugation, since $K/E$ is ramified there.

For odd p, (3) now gives (2) with $u=\bar v/v$. Indeed there is no further prime support away from p and r. For $p=2$ the rational factor $\rho=2$ also contributes valuation one over $\bar{\mathfrak p}$; we must verify it cancels on the correct branch. At a fixed choice of $\sqrt d$ in the two-adic field,

```math
T-\bar T=4s .
```

Thus $v=(T+\sqrt d)/2$ and $\bar v=(\bar T+\sqrt d)/2$ have the same reduction mod two on that branch. Both have exactly one nonunit branch, with valuations $f+1$ and one, respectively, by (3) and its conjugate. This proves the claimed cancellation and finishes (2).

### 2. The two Weil numbers

Put $Q=p^{fB}$ and choose $\epsilon$ a primitive w-th root of unity in F. Let $e=1$ for $w=6$, and $e=0$ otherwise. Use

```math
\alpha=\epsilon^e\gamma^B,\qquad
                 \beta=\epsilon^e\gamma^B u .
```

Both are integral Weil Q-numbers by (2). At the two primes above $\mathfrak p$ their slopes are respectively $(1,1)$ and $(1-1/B,1)$, with complementary slopes at the conjugates. In K the prime with slope $1-1/B$ for $\beta$ is unique since $B\ge3$. Its trivial stabilizer shows that all positive powers of $\beta$ generate K; those of $\alpha$ generate F. They cannot become conjugate after any extension.

Since p splits completely, the multiplicities required by [Honda–Tate, Remark 2.3](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) are exactly one and B, respectively, unchanged over extensions. Hence the two simple factors are geometrically simple of dimensions one and $2B$. By [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) they have principally polarized representatives over the stated field: both $F/\mathbf Q$ and $K/E$ ramify at finite places. We take their product. The second factor is not ordinary.

### 3. The first signed generator

Choose orientations $\alpha,\beta,\sigma\beta$, where $\sigma$ generates ${\rm Gal}(K/F)$. By the signed-count criterion in [Two factors change the scale](mixed-abelian-characteristic.md), §2, J is the least positive j such that the exact signed lattice is generated with coordinates bounded respectively by $j,Bj,Bj$. For clarity, the lattice consists of vectors of even sum with normalized product one, using $\alpha/\sqrt Q,\beta/\sqrt Q,\sigma\beta/\sqrt Q$. Opposite-root count differences add under cup products and are preserved by homomorphism pullbacks and pushforwards. Conversely [Tate's theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) supplies full blockwise placement in the linear span of pullbacks after extending coefficients. Indeed the Hom lattice is Zariski dense in its span and pullback is polynomial on exterior powers. One places the wedges disjointly, fills balanced opposite pairs up to whole extra top wedges, then projects off these copies. This realizes the signed lattice calculus.

The valuation equations for an exact vector are

```math
x+(1-2/B)y_1+y_2=x+y_1+(1-2/B)y_2=0.
```

As B is odd, their integral kernel has primitive generator

```math
z=(2B-2,-B,-B).
```

Its sum is even. By (2),

```math
\theta(z)=
 \frac{\alpha^{2B-2}Q}{N_{K/F}(\beta)^B}
            =\epsilon^{-2e}\left(\frac{\xi}{\bar\xi}\right)^B .           \tag{4}
```

In the case $w=6$ this is $-\epsilon^{-2}=\epsilon$. For $w=4$ it is $i^B$, and for $w=2$ it equals $-1$. All have exact order w. On a degree-t extension the same primitive generator has phase $\theta(z)^t$, so the first exact vector is $(w/\gcd(w,t))z$. Its weighted width gives (1), proving the theorem. ∎

### 4. Three small norm certificates

The angular approximation only proves existence. Here are direct choices for (3), each usable for every odd $B\ge3$. It suffices that p split in F, so $\eta=7$ is convenient at two.

| $p$ | $s^2$ | $\gamma$ | $f$ | T | d |
|---:|---:|:---|---:|:---|---:|
| 2 | −7 | $(-1+3s)/2$ | 4 | $-1+2s$ | 57 |
| 5 | −1 | $-3-4s$ | 2 | $-7+2s$ | 41 |
| 7 | −3 | $-10+9s$ | 3 | $-20+s$ | 505 |

The norms of $\gamma$ are 16, 25 and 343. Each trace is prime to p, so only one prime above p occurs in the divisor of $\gamma$. T is a unit at that prime: at five and seven use $s\equiv-2\bmod\mathfrak p$; at two use the odd constant term. In each row $T^2-d=4\rho\xi\gamma$, d is positive nonsquare, and the ramified rational prime of F splits in $\mathbf Q(\sqrt d)$. For $B=3$ the resulting dimension-seven examples have J equal to 8, 16 and 24, respectively.
