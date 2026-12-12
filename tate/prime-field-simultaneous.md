# The sharp arithmetic bound over prime fields
## Simultaneous ordinary examples for a positive-density set of primes

先规定有限的维数范围，再选特征。一个希尔伯特类域中的素理想条件，就能同时让整个列表中的普通主极化例子在同一素域上取等，甚至共用同一条椭圆曲线。这里不是对每个预先给定的素数作断言。

For an abelian variety X over a finite field of characteristic p let $J(X)$ be the least positive integer j such that the arithmetic Tate classes in rational $\ell$-adic cohomology, $\ell\ne p$, on powers through j generate those on every self-power by linear combinations, cup products and homomorphism pullbacks and pushforwards over the base field. There is no restriction on intermediate powers or depth, and arbitrary correspondences are not inputs. Write $w(p)=6$ when $p\equiv1\bmod3$, $w(p)=4$ when $p\not\equiv1\bmod3$ and $p\equiv1\bmod4$, and $w(p)=2$ otherwise.

**Theorem.** Fix an integer $T\ge4$ and $w\in\{2,4,6\}$. There is a set of rational primes of positive Dirichlet density for each of which $w(p)=w$ and the following statement holds **simultaneously** for all $4\le g\le T$. Over the prime field $\mathbf F_p$ there is an ordinary principally polarized product

```math
X_g=A\times Y_{g-1}
```

where A is the same elliptic curve for the whole list, each $Y_{g-1}$ is geometrically simple of dimension $g-1$, the Frobenius splitting group of the product is $C_2\times C_{g-1}$, and

```math
J((X_g)_{\mathbf F_{p^t}})
                    =\frac{w}{\gcd(w,t)}(g-3)\qquad(t\ge1).                 \tag{1}
```

In particular for **every integer** $D\ge10^5$, maximizing over abelian splitting fields and dimensions at most D, and allowing the characteristic to vary within a given w-stratum, gives exactly $w(D-3)$. This remains true if one restricts to ordinary principally polarized products over prime fields. The upper bound here is that of [Two factors change the scale](mixed-abelian-characteristic.md).

The order of the quantifiers matters. The positive-density prime set depends on the finite list bound T and on w. We do not draw a conclusion for arbitrary prescribed p from this construction, or for one p working in infinitely many dimensions.

### 1. A prescribed ramified ideal

Choose an imaginary quadratic field F with exactly w roots of unity, a rational prime r ramified in it, and a generator $\xi$ of the unique prime over r as follows.

| w | F | r | $\xi$ | $\xi/\bar\xi$ |
|---:|:---|---:|:---|:---|
| 6 | $\mathbf Q(\sqrt{-3})$ | 3 | $\sqrt{-3}$ | $-1$ |
| 4 | $\mathbf Q(i)$ | 2 | $1+i$ | $i$ |
| 2 | $\mathbf Q(\sqrt{-7})$ | 7 | $\sqrt{-7}$ | $-1$ |

Set $L=\operatorname{lcm}(3,4,\ldots,T-1)$, interpreting the one-term list as $L=3$. Choose a prime $\lambda\notin\{2,3,7\}$ splitting completely in $\mathbf Q(\mu_{2L},r^{1/L})$ by [Chebotarev's density theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173). The cyclic extension E of degree L inside $\mathbf Q(\mu_\lambda)$ is totally real because $-1$ is an L-th power modulo $\lambda$; r splits completely because it too is an L-th power. Put $K=FE$, abelian of degree $2L$. Let $\mathfrak R$ be a prime of K over $(\xi)$. Then $\mathfrak R$ is fixed by complex conjugation and has residue degree one over F.

Let M be the Hilbert class field of K. It is Galois over the rationals by the uniqueness of the maximal unramified abelian extension of K, since K is Galois. Under the [Artin isomorphism](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168), let $\sigma\in{\rm Gal}(M/K)$ correspond to the class $[\mathfrak R]^{-1}$, using the arithmetic Frobenius convention. Use also the auxiliary field B and automorphism $\tau$:

```math
(B,\tau)=
 \begin{cases}
  (\mathbf Q,1),&w=6,\\
  (\mathbf Q(\mu_3),\text{complex conjugation}),&w=4,\\
  (\mathbf Q(\mu_{12}),\text{complex conjugation}),&w=2.
 \end{cases}
```

In the second case M is unramified over three, whereas B ramifies there. In the third case M is unramified at both two and three, whereas every nontrivial subfield of B ramifies at one of them. Thus $M\cap B=\mathbf Q$.

Apply Chebotarev in $MB/\mathbf Q$ to the conjugacy class of $(\sigma,\tau)$, omitting the finitely many exceptional small and ramified primes. The density is at least

```math
\frac{1}{2L\,|\operatorname{Cl}(K)|\,[B:\mathbf Q]}>0.
```

For each such p choose a prime in MB with this very Frobenius representative. The rational prime p splits completely in K, and its restriction $\mathfrak P$ in K has class $[\mathfrak R]^{-1}$. Indeed the Frobenius in M over $\mathfrak P$ is $\sigma$ because the residue degree over the rationals is one. The restrictions to F and B give precisely $w(p)=w$: splitting in $\mathbf Q(\sqrt{-3})$ gives $p\equiv1\bmod3$; the Gaussian row gives $p\equiv1\bmod4$, $p\equiv-1\bmod3$; and in the last row $p\equiv-1\bmod12$.

Choose v with $(v)=\mathfrak P\mathfrak R$, and define

```math
\gamma=N_{K/F}(v)/\xi,\qquad
         (\gamma)=\mathfrak p=\mathfrak P\cap F,\qquad
         \gamma\bar\gamma=p.                                             \tag{2}
```

### 2. Passing down the whole list

For every $3\le m\le T-1$ let $E_m\subset E$ have degree m, $K_m=F E_m$, $H_m={\rm Gal}(K_m/F)$, and

```math
v_m=N_{K/K_m}v,\qquad u_m=\bar v_m/v_m .
```

All the relevant residue degrees are one. Hence, writing $\mathfrak P_m=\mathfrak P\cap K_m$, conjugation cancels the ramified ideal and leaves

```math
(u_m)=\overline{\mathfrak P}_m/\mathfrak P_m,\qquad
 u_m\bar u_m=1,\qquad
 N_{K_m/F}u_m=\frac{\bar\xi}{\xi}\frac{\bar\gamma}{\gamma}.                \tag{3}
```

In particular the ramified factor in the norm is **not** raised to a power depending on m.

Let $\epsilon$ be a primitive w-th root in F. Set $e=1$ for six and zero otherwise. Use the Weil numbers

```math
\alpha=\epsilon^e\gamma,\qquad
                    \beta_m=\epsilon^e\gamma\,u_m .
```

They are integral, with products with their complex conjugates equal to p. On the m primes above $\mathfrak p$ the slopes of $\alpha$ are all one and those of $\beta_m$ are all one except for a single zero. On the other side the slopes are complementary. The exceptional zero separates all translates under $H_m$; a translate after complex conjugation cannot fix the pattern since $m>2$. These statements persist for every positive power. Thus $\alpha$ and $\beta_m$ generate F and $K_m$, respectively, also after taking powers, and their conjugate sets never meet.

By the [ordinary Honda–Tate correspondence](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) these give geometrically simple ordinary factors of dimensions one and m with root multiplicities one. The fields $F/\mathbf Q$ and $K_m/E_m$ are ramified above r, so [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives principally polarized representatives over the prime field. Use the same A corresponding to $\alpha$ throughout.

### 3. Computation of J

The signed-count criterion in [Two factors change the scale](mixed-abelian-characteristic.md), §2, reduces the question to generating the even integral vectors with normalized product one, measuring their sup norm as all multiplicities are one. Choose the representatives $\alpha$ and $h\beta_m$ for $h\in H_m$. The valuation equations are

```math
x+\sum_{h\in H_m} y_h-2y_j=0\qquad(j\in H_m),
```

up to reindexing. Their primitive solution $z=(m-2;-1,\ldots,-1)$ has even sum. By (3) its phase is

```math
\frac{\alpha^{m-2}p}{N_{K_m/F}\beta_m}
                                    =\epsilon^{-2e}\xi/\bar\xi .
```

This has exact order w in every row of the table. On a degree-t extension the labels remain distinct and the phase is raised to t, yielding the lattice generated by $wz/\gcd(w,t)$. Its width is (1) with $g=m+1$. ∎

### 4. The role of the ramified prime

If one had instead chosen $\mathfrak P$ principal and omitted $\mathfrak R$, the ratio $\bar\xi/\xi$ in (3) and its reciprocal in the phase computation would be absent. The common twist contributes just a square; for even m even separate twists by roots of unity in F on the two factors could contribute only squares since both m and $m-2$ are even. The extra ramified prime is invisible in the divisor of $u_m$ yet leaves exactly the missing nonsquare in its relative norm.
