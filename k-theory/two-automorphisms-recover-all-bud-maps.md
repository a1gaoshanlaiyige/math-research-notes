# Two automorphisms of one disk recover every map of formal group buds

> **导读**　只取一个截断多项式环，问它上面的形式群点是什么阿贝尔群，并标记两个真正可逆的换元。选好剩余域后，所得数据不仅确定截断加法律的同构类，连它们之间的每一条同态都能原样恢复。第二个换元在倒数坐标上只是平移，再对系数作一次伽罗瓦变换。
>
> 这也解释为什么逐个底环看 $K_0$，和要求同构同时尊重底环自身的对称性，是两个不同的问题。本文是未经同行评议的研究稿。

## 1. A fully faithful evaluation

Let $k=\mathbf F_q$ have characteristic $p$. For a smooth commutative formal Lie group $G/k$ of finite dimension, write $G[I]$ for its group of points in a nilpotent $k$-algebra $I$. An order-$N$ bud is the group law modulo monomials of total degree $>N$; maps are pointed series preserving addition to that order. We consider buds of such formal groups, not arbitrary laws with no specified extension.

Fix $N\ge1$, and a finite extension $\kappa/k$ of degree prime to $p$. Put $Q=|\kappa|=p^f$ and assume

```math
Q-1>\max\left(N,\ p^{\lfloor f/2\rfloor}\max_{1\le u\le N,\ p\nmid u}u\right).
 \tag{1}
```

For example $Q>(N+1)^2$ suffices. Take a generator $a$ of $\kappa^\times$. On the finite $k$-algebra $R=\kappa[T]/T^{N+1}$ use two automorphisms:

```math
\begin{array}{c|cc}
    &z\in\kappa&T\\ \hline
 A & z&aT\\
 B & z^q&T/(1-T).
 \end{array}
 \tag{2}
```

Let $E_N(G)=G[(T)\subset R]$, with the two induced operators. The notation includes the choice of $\kappa,a$.

**Theorem.** Evaluation is fully faithful:

```math
\operatorname{Hom}_k(\operatorname{bud}_N G,\operatorname{bud}_N G')
   \ \xrightarrow{\ \sim\ }\
 \operatorname{Hom}_{A,B}(E_N(G),E_N(G')) .
 \tag{3}
```

On the right take ordinary homomorphisms of abelian groups intertwining the indicated operators. No linearity over a field or Witt ring is imposed. In particular an isomorphism on the right is induced by a unique isomorphism of buds. The two automorphisms need not commute.

The extension in (1) is part of the measuring apparatus: no information from points over any other test algebra is needed. The proof uses [*Sharp Verschiebung cutoffs and two pullbacks on a single disk*, §2](linear-verschiebung-rigidity-and-two-pullbacks.md), denoted [V], and [*How many terms of a formal group law determine a supersingular abelian variety's $p$-divisible group?*, §2](sharp-buds-for-supersingular-abelian-varieties.md), denoted [B]. We use the latter only for the general statement on buds, not its examples.

## 2. Separating the summands

Set $p^{r-1}\le N<p^r$. Write $M$ for the module of $p$-typical curves of $G_\kappa$, and $M_s=M/V^sM$. We use covariant Cartier conventions:

```math
V\gamma(T)=\gamma(T^p),\quad [b]\gamma(T)=\gamma(bT),\quad
 VF=FV=p,\quad Vc=\sigma^{-1}(c)V,\quad Fc=\sigma(c)F
```

for $b\in\kappa,\ c\in W(\kappa)$, with $\sigma$ Witt Frobenius. See [Yang, §2.2](https://arxiv.org/pdf/2611.41437#page=4). All sums of curves use the formal group law. By [V, (2)] or the lowest-coefficient argument of [B, §2],

```math
E_N(G)=\bigoplus_{1\le u\le N,\ p\nmid u} M_{h_u},
 \qquad h_u=\min\{s:up^s>N\},
 \qquad (\gamma_u)_u\longmapsto\sum_u\gamma_u(T^u).
 \tag{4}
```

In particular $h_1=r$, the group is killed by $p^r$, and $A$ is $[a]^u$ on the indicated summand. Denote by $\pi_u$ the projections, identifying the summands with the displayed quotients of the same $M$.

Every $\pi_u$ is an integral polynomial in $A$ on this group. In fact $a^u$ has Frobenius orbit of length $f$, and these orbits are disjoint: in any congruence $p^i u\equiv v\bmod Q-1$, exchange $u,v$ if necessary to take $0\le i\le\lfloor f/2\rfloor$. By (1) this is an equality of integers, forcing $i=0$ and $u=v$. The polynomials

```math
\prod_{i=0}^{f-1}(Z-[a]^{up^i})
```

are in $\mathbf Z_p[Z]$, annihilate their respective summands, and are pairwise relatively prime modulo $p$. Apply the Chinese remainder theorem modulo $p^r$. Also $W(\kappa)/p^r$ is generated over $\mathbf Z/p^r$ by $[a]^u$, by reduction modulo $p$ and successive approximation. Thus every intertwiner in (3) is block diagonal, with $W(\kappa)$-linear blocks $b_u$.

Let $U$ fix coefficients and send $T$ to $T/(1-T)$, and let $\delta$ raise coefficients to $q$, fixing $T$. These commuting substitutions have coprime orders: $U^j(T)=T/(1-jT)$, and $\delta$ has order $[\kappa:k]$. Thus both are powers of $B$. The intertwiners commute with each of them.

## 3. The fractional linear substitution

For each admissible $u$, consider $L_u=\pi_u U|_{M_r}:M_r\to M_{h_u}$. We need only two facts about its universal coefficients:

```math
L_u(\gamma)=
     \sum_{0\le n<h_u} V^n\gamma
     +\sum_{\substack{0\le n<h_u\\ j\ge1,\ p^j<up^n}}
             c_{unj} V^n F^j\gamma,\qquad c_{unj}\in\mathbf Z_p.
 \tag{5}
```

In this notation all operators on the right are applied to a lift to $M$, followed by passage to $M_{h_u}$. They are well-defined because $F$ preserves each $V^rM$.

To check (5), substitute $T+T^2+\cdots+T^N$ into $\gamma$. For monomials $x_\nu$, use the addition identity of [B, (4)] in the form

```math
\gamma\left(\sum_\nu x_\nu\right)=
 \sum_\nu\gamma(x_\nu)
 -\sum_{j\ge1}(F^j\gamma)(S_j(x_\nu)).
 \tag{6}
```

Here $S_j$ is the $j$-th Witt coordinate of $\sum_\nu [x_\nu]$, homogeneous of degree $p^j$ and with no pure power of a single variable. Thus every monomial in the first correction at index $j$ has degree **strictly greater** than $p^j$: only one input monomial has degree one. Expand the arguments of the correction terms by the same identity. If their monomials have degrees $>p^j$, the next correction at index $l$ has degrees $>p^{j+l}$. Consequently the recursion stops, modulo $T^{N+1}$, and only the initial sum contributes terms without an $F$. Collect a term at degree $up^n$ by writing $(F^j\gamma)(bT^{up^n})=(V^n[b]F^j\gamma)(T^u)$. All $b$ here lie in $\mathbf F_p$, so their Teichmüller representatives are central. This proves (5), including its strict inequality, uniformly for all $G$.

For $u=1$, the correction terms have $0<j<n$; thus $V^n F^j=p^j V^{n-j}$. We obtain

```math
L_1-1=d_1 V+d_2 V^2+\cdots+d_{r-1} V^{r-1},
 \qquad d_1\equiv1\pmod p\quad(r\ge2).
 \tag{7}
```

This polynomial has a compositional inverse modulo degree $r$, over $\mathbf Z_p$. Therefore $b_1$ commutes with $V$. For $r=1$ that condition is empty. Crucially, no inseparable ring map was included in (2).

We also recover every projection $M_r\to M_{h_u}$ under the identifications (4). Consider the average

```math
J_u=\frac1{Q-1}\sum_{\lambda\in\kappa^\times}
       [\lambda^{-1}]\, L_u\,[\lambda].
 \tag{8}
```

Both scalar actions are available by §2. A term $V^nF^j$ in (5) acquires the character $[\lambda]^{p^{j-n}-1}$, with negative Frobenius indices interpreted cyclically. By (1), $0\le n,j<f$; only $n=j$ survive. For the first sum this means $n=0$; in the second sum the surviving terms are scalars $p^j$ times the natural quotient. Thus $J_u$ is the natural quotient multiplied by a universal element of $1+p\mathbf Z_p$. In particular $b_u$ is necessarily the quotient of $b_1$ and no other choice is possible.

## 4. Descending the map

The module $M_r^\delta$ is the truncated curve module over $k$. This follows directly by testing the coefficients of the curves in (4), or by uniqueness of the expansion in $V^i[b]\gamma_j$ for a set of $p$-typical curves $\gamma_j$ lifting a tangent basis over $k$. That expansion also shows that $M_r^\delta$ spans $M_r$ over $W(\kappa)$, since $V^i[b]=[\sigma^{-i}b]V^i$.

By (7) the restriction of $b_1$ to the fixed subgroup is $W(k),V$-linear. By [B, Proposition (2)] it comes from a unique homomorphism of buds over $k$. Evaluation of that homomorphism agrees with $b_1$ by scalar extension and then with every $b_u$ by (8). Conversely a homomorphism of buds commutes with the two substitutions, by their $k$-linearity and the fact that $(T)^{N+1}=0$. This proves (3).

**Can one automorphism give full faithfulness?** For $r\ge2$, no, except when $r=p=2$ and $k=\mathbf F_2$. This assertion allows an arbitrary finite commutative $k$-algebra $D$, with radical $I$ satisfying $I^{N+1}=0$, and asks for full faithfulness of $G\mapsto G[I]$ with one marked $k$-algebra automorphism.

Indeed let $d=[k:\mathbf F_p]$. For the additive formal group the endomorphisms of the bud have $\mathbf F_p$-dimension $rd$, by the additive monomials $X^{p^j}$ with $j<r$ (use the binomial theorem). Faithfulness requires $I^{p^{r-1}}\ne0$ to detect the last monomial, hence $\dim_k I\ge p^{r-1}$ by strict descent of nonzero powers. The centralizer of one linear operator on $I$ has dimension at least $\dim_{\mathbf F_p} I$, as is immediate from its cyclic blocks over $\mathbf F_p$. Thus $p^{r-1}\le r$, leaving only $r=p=2$ with $\dim_k I=2$.

In this case precisely one local factor is nonreduced. It has residue $k$ and is $k[T]/T^3$, by the two nonzero one-dimensional radical layers. On $I$ the operator is triangular over $k$ with diagonal $b,b^2$ for $b\in k^\times$. For $b\ne1$ the two diagonal blocks are distinct over $k$ but conjugate over $\mathbf F_2$, giving extra commuting maps between them and centralizer dimension $>2d$. For $b=1$ all Jordan blocks over $\mathbf F_2$ have size at most two, so if $d>1$ there are again extra off-diagonal commuting maps. Conversely over $\mathbf F_2$, on this disk, $T\mapsto T+T^2$ acts as $1+V$ on $M_2$ by (6). This suffices by [B, (2)], also at $N=3$ since the order-two and order-three Hom formulas coincide. For $r=1$ a scalar generator on the dual numbers over $k$ suffices, by the same formula.

## 5. Consequences for $K_0$

Let $X/k$ be a smooth projective geometrically connected curve of genus $g\ge1$, with Jacobian $J$. On the **absolute** integral abelian group $K_0(X_R)$ take just the two pullbacks in (2). The group in (3) for the formal completion of $J$ is internally recovered as

```math
(A-1)K_0(X_R).
 \tag{9}
```

Indeed the action on the residue group $K_0(X_\kappa)$ is trivial for $A$. The kernel of reduction consists of formal Jacobian points, by determinant and the formal Picard functor as in [V, Corollary B]. On this kernel $A-1$ is invertible by (1) and (4). The group (9) is stable under $B$ by the kernel description.

It follows that the two **automorphisms** alone recover the geometric $p$-divisible group at $N=p^{2g-1}$, and the arithmetic $J[p^m]$ at $N=p^{m(g+1)}$, by (3), [B, (2)] and [V, Corollary B]. For $g=2,3$ the first threshold is sharp even allowing arbitrary systems of pullbacks among all test algebras of the smaller nilpotence bound, by [B, §1, part 3 of the theorem]. The sharpness here is about the order of nilpotence, not the cardinality of the residue field.
