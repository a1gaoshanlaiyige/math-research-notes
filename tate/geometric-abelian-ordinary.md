# Geometric Tate sources and a sharp ordinary two-factor example

**Exact answer in every dimension for abelian splitting fields**

> **导读**　允许把基域换成有限扩张后，算术问题中的单位根因子会消失。几何起始幂的最优上界变成 $\max(1,g-3)$，并且在每一维、每个特征都能达到。§3 构造的两个普通因子的乘积也说明，同一例子的算术门槛可以随扩张次数精确变化。
>
> 本文使用配套论文中带符号计数与格生成的等价性，是未经同行评议的研究稿。

Companion to [*Two factors change the scale*](mixed-abelian-characteristic.md), §§2–5. We use precisely the same unrestricted-depth operations: linear combinations, cup products and pullbacks and pushforwards along homomorphisms of self-powers, on rational $\ell$-adic cohomology, $\ell\ne p$. In the geometric version we take all Tate classes fixed after some finite extension (with the appropriate twist), and all geometric homomorphisms. The least positive starting power bound giving every such class on every self-power is $J_{\mathrm{geom}}(X)$. No algebraicity of arbitrary Tate classes is assumed.

**Theorem.** Let $X/\mathbf F_Q$ have dimension $g\ge1$ and abelian Frobenius splitting field. Then

```math
J_{\mathrm{geom}}(X)\le\max(1,g-3). \tag{1}
```

Equality is attained in each dimension and each characteristic, allowing the size of the ground field to vary. For $g\ge5$ it is attained by an **ordinary principally polarized product of an elliptic curve and a geometrically simple $(g-1)$-fold**, with abelian splitting field. Moreover, for every even $g\ge6$ a twist in the Weil-number construction gives such an ordinary product with

```math
J(X_{\mathbf F_{Q^t}})=
                 \frac{w(p)}{\gcd(w(p),t)}(g-3),\qquad t\ge1, \tag{2}
```

where J is the arithmetic threshold over the indicated field and
$w(p)=6$ if $p\equiv1\bmod3$, $4$ if not but $p\equiv1\bmod4$, and $2$ otherwise. Thus for all even $g\ge10^5$, the sharp general arithmetic bound from the companion theorem is attained already by ordinary principally polarized products.

## 1. A single extension suffices

Let $\mathcal A$ be the finitely generated multiplicative group of all normalized roots $\alpha/\sqrt Q$. Replace the base by an extension of even degree divisible by the exponent of its torsion subgroup. The new group of normalized roots is torsion-free. Consequently all geometric Tate classes in all powers are already arithmetic on this extension, by exterior eigenvalue counts. This follows simultaneously in all powers, not by choosing separate field extensions for separate powers. Frobenius is semisimple, and distinct new roots remain distinct under every positive power. Thus extension of the base no longer enlarges the rational span of homomorphisms, by [Tate's theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1): every geometric homomorphism is defined over some finite extension, and the centralizer in cohomology is unchanged. Alternatively arithmetic generators suffice for our upper bound, and for the lower bound geometric maps still preserve every label after this extension. The new splitting field is a subfield of the original abelian field.

Henceforth relabel $Q,K,G$ after that replacement. The only possible real root is $\sqrt Q$, of even multiplicity. As in §§2–3 of the companion paper, use the nonreal orbits $V_i=G/H_i$ of size $N_i$, multiplicities $b_i$, contributions $g_i=b_iN_i/2$, odd slope functions $F_i(v)=2v_p((-v)\alpha_i)/v_p(Q)-1$, antisymmetric signed vectors $z_i$ in one oriented coordinate per conjugate pair, and a real coordinate if present. The generating criterion is now simply the even subgroup of the integer kernel

```math
\sum_i\sum_{v\in V_i}z_i(v)F_i(h-v)=0\quad(h\in G). \tag{3}
```

Indeed vanishing of these valuations gives a root-of-unity phase by Kronecker, hence phase one. Width means the largest absolute oriented coordinate divided by its actual multiplicity; the desired least integer bound is on the widths of additive generators, with minimum one.

Every nonreal $F_i$ has trivial translation stabilizer on $V_i$. Otherwise two distinct roots have a quotient with zero valuations, hence a root of unity by Kronecker, impossible. This also proves $F_i\ne0$. In particular the decomposition group at p acts trivially on every $V_i$, so the nonreal root fields split at p. By the [Honda–Tate polynomial criterion, Remark 2.3](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5), $b_i F_i$ has integer entries of parity $b_i$. In particular when $b_i=1$ every entry of $F_i$ is a sign. Trivial stabilizer also means the support of $\widehat F_i$ generates the full character group of $V_i$.

## 2. Row bounds and the small dimensions

Recall the rational spanning family of the companion paper. Writing $t_i=|\operatorname{supp}\widehat F_i|\ge1$, the internal part for orbit i has a rational basis of $N_i/2-t_i$ vectors of entries $0,\pm1$, by the primitive cyclic differences construction. Keep the real coordinate separately. For two orbits sharing an active character take their common effective quotient U (quotient of G by the intersection of all common active character kernels), of even order n. Let

```math
A_i(u)=b_i\sum_{v\mapsto u}F_i(v),\quad
 D_i=b_iN_i/n=2g_i/n,\quad |A_i|\le D_i,\quad A_i\equiv D_i\bmod2.
```

The pair moves have i,j coordinates $b_i A_j,-b_j A_i$, inflated to the respective orbits, and their translates. They are even and solve (3) by convolution. For a given pair there are at most $n/2$ required translates: their normalized total absolute entry at any i-coordinate is at most $g_j$, and their individual width there is at most $2g_j/n$. These moves and the internal and real letters span over $\mathbf Q$ by taking each Fourier projection separately.

For $n=2$, if $|A_j|=D_j$, then $F_j$ is the inflated sign on U and necessarily $V_j=U$ by trivial stabilizer. Divide the pair move by $b_j$: the i-entries become signed $b_i$, and on j the entries are $\pm A_i$. The parity is still even because $A_i\equiv g_i\bmod2$. If the other side also attains equality, both sign functions are identical up to translation, so some two distinct roots in the different orbits have a root-of-unity quotient, impossible. After the division the normalized row totals cannot increase. For every $n=2$ pair these rules give individual width on i at most 1 when j is pure, and at most $g_j-2$ otherwise, by parity. For $n\ge4$, $g_j\le g-n/2$, so the individual bound is $(g-2)/2$ or less. Consequently every pair move has width at most $\max(1,g-3)$, including $g\le4$.

Choose a rational basis from this family. The normalized sum of absolute entries in any fixed row of i is at most

```math
g-g_i+\frac{N_i/2-t_i}{b_i}\ \le\ g-b_i. \tag{4}
```

The last inequality uses $g_i=b_i N_i/2$, $N_i/2\ge1$, $t_i\ge1$. To generate the even lattice, include the even basis letters and pairs of odd ones with either sign, repetitions allowed. Only internal or real letters can be odd, so this costs width at most two. For an even integer target write its rational expansion in our basis and round each coefficient to a nearest integer. If the rounded sum is odd, change an odd letter's coefficient to the closest integer of the other parity, at distance at most one from the original coefficient. The remainder is integral and even. By (4), at any nonreal row its normalized size is at most

```math
(g-b_i+1/b_i)/2. \tag{5}
```

At a real row it is at most one. Include all possible such remainders. For $g\ge5$, (5) is at most $g-3$ if $b_i\ge2$, and for $b_i=1$ use integrality and $\lfloor g/2\rfloor\le g-3$. This proves (1) in this range.

If $g\le4$, there is no odd internal basis letter. For $N_i=2,4$ the active characters must generate the full character group, which forces $t_i=N_i/2$ (a singleton rational character orbit has order two at most). For $N_i=6$, $b_i=1$, the group is cyclic of order six, and a primitive conjugate pair is required for generation among odd characters. The quadratic character is active too: its pairing with the sign function is twice a sum of three signs, never zero. For $N_i=8$, $t_i\ge3$ since a rationally stable set of one or two characters cannot generate an order-eight group: it consists of at most two quadratic characters or one inverse pair of order at most six with order dividing eight, hence at most four. The only possible residual internal block is a single order-two character, even as a signed vector since there are four oriented pairs. This exhausts the possibilities. If present, the real row requires only $2e$, of width at most one. The rational rounding on nonreal rows thus needs no adjustment, and (4) divided by two is at most one for $b_i\ge2$ and has integer part at most one for $b_i=1$. This proves (1) in all dimensions.

## 3. The ordinary lower example

When $g\le4$ the minimum one already gives equality, for instance on powers of any ordinary elliptic curve over a suitable finite extension. Suppose $g\ge5$ and put $m=g-1$. Choose F imaginary quadratic split at p with $w=w(p)$ roots of unity. For w equal to six or four take $\mathbf Q(\sqrt{-3})$ or $\mathbf Q(i)$, respectively. For two take $\mathbf Q(\sqrt{-\eta})$ with an auxiliary prime $\eta\equiv-1\bmod 8p$, including when $p=2$.

There is a real cyclic extension E of $\mathbf Q$ of degree m split completely at p and unramified at the primes dividing the discriminant of F. Indeed take a fresh prime $\lambda$ splitting completely in $\mathbf Q(\mu_{2m},p^{1/m})$ by Chebotarev and the degree-m subfield of $\mathbf Q(\mu_\lambda)$. Then $-1$ and p are m-th powers modulo $\lambda$, which proves both required splitting conditions. Set $K=FE$, with $\operatorname{Gal}(K/F)=H$ cyclic of order m. Complex conjugation c fixes E and $K/E$ is ramified at a finite prime, since the ramification of F persists after unramified base change.

Choose a prime $\mathfrak P\mid p$ in K and $f\ge1$ such that $(\delta)=\mathfrak P^f$. With $\mathfrak p=\mathfrak P\cap F$, put

```math
a=N_{K/F}\delta,\qquad (a)=\mathfrak p^f,\qquad
        Q=a\bar a=p^f,\qquad \beta_0=a\bar\delta/\delta .
```

For $\epsilon$ a primitive w-th root in F and integers u and v let

```math
\alpha=\epsilon^u a,\qquad
                 \beta=\epsilon^{-v}\beta_0. \tag{6}
```

Both are integral Weil Q-numbers: the ideal of $\beta$ is obtained from that of a by replacing the single factor $\mathfrak P^f$ by $\overline{\mathfrak P}^{\,f}$, and $\beta\bar\beta=Q$. Thus both are ordinary. The distinguished flipped label has trivial stabilizer under H, and no translate of the complement agrees with it since $m>2$. The conjugates of $\beta$ are distinguished by their valuations even after taking arbitrary positive powers. Those of $\alpha$ are likewise distinct and disjoint from them. The fields generated by every positive power are respectively F and K. The [Honda–Tate criterion](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives geometrically simple nonisogenous factors of dimensions 1 and m, both of multiplicity one, since all slopes are zero or one. Both have principally polarized representatives over the specified field by [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2), using finite ramification in $F/\mathbf Q$ and $K/E$.

Orient the roots by taking $\alpha$ and the m elements $\tau\beta$, $\tau\in H$. The valuation equations are

```math
x+\sum_{\tau\in H} y_\tau-2 y_\sigma=0\qquad(\sigma\in H)
```

up to reindexing. Thus the integral valuation kernel has primitive generator $z=(m-2;-1,\dots,-1)$. Its sum is even and

```math
\prod_{\tau\in H}\tau\beta_0=a^m\bar a/a=a^{m-2}Q,\qquad
   \theta(z)=\epsilon^{(m-2)u+mv}. \tag{7}
```

For $u=v=0$ this proves $J_{\mathrm{geom}}=J=m-2=g-3$ over the original field and every extension. If m is odd take $(m-2)u+mv=1$ by Bézout, yielding (2). Distinct labels after all positive powers ensure that no new geometric homomorphism can bypass this count calculation. ∎

**Example.** In dimension $6$ and characteristic $7$, choose $m=5$, $u=2$, $v=-1$ in (6). Formula (2) gives thresholds $18,9,6,3$ over extensions of degrees $1,2,3,6$ respectively. The geometric value is $3$. This ordinary example has the same thresholds as the last example of the companion paper, but the two constructions have different Newton slopes.

**Interpretation.** Ordinary and principally polarized are compatible with the full arithmetic leading constant. The small quadratic-field construction of the companion paper needs a large denominator slope; the one here trades that denominator for a cyclic degree-m extension. In either setting there is only one primitive signed relation. Its width $g-3$ survives every extension while its residual phase can cost a further factor of two, four or six over the initial field.
