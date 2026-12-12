# Sharp Verschiebung cutoffs and two pullbacks on a single disk

> **导读**　设曲线定义在有限域上。只看每个有限底环上 $K_0$ 的同构类型，可能连雅可比簇的几何 $p$ 阶部分也分不清。现在只选一个底环 $k[T]/T^D$，却保留两张箭头：把 $T$ 换成 $T^p$，以及把 $T$ 换成 $aT$，其中 $a$ 生成常数域。对亏格 $g\ge1$，取 $D=p^{2g-1}+1$ 就能恢复整个几何 $p$ 可除群的同构类型，不带极化。
>
> 证明的关键是一个线性长度的整格判别定理。它对所有余维有界的连通 $p$ 可除群给出最优统一界。这个最优性没有限定在雅可比簇内。最后给出两条亏格二曲线，说明若只用来自素域的箭头，即使换遍所有有限底环也会丢失信息。本文未经同行评议。

## 1. What the two maps determine

Let $k=\mathbf F_q$ have characteristic $p$, choose a nonzero generator $a$ of $k$ over $\mathbf F_p$, and let

```math
R_D=k[T]/(T^D),\qquad A:T\longmapsto aT,\qquad B:T\longmapsto T^p .
```

Both substitutions fix $k$. If $k=\mathbf F_p$, take $a=1$; no marking of $A$ is needed then.

For a connected Barsotti–Tate group $G$ let $d$ be its dimension, $h$ its height, and $c=h-d$ its codimension. Use the formal points

```math
H_D(G)=\ker\{G(R_D)\longrightarrow G(k)\}.
```

The data are just this finite abelian group with the two indicated endomorphisms, up to simultaneous isomorphism.

**Theorem A.** Fix a positive integer $C$, assume $c\le C$, and take $D=p^{r-1}+1$.

1. For $r=2C$, the data determine the isomorphism class of $G_{\bar k}$.
2. For $r=n(C+1)+1$, they determine $G[p^n]$ already over $k$, for every $n\ge1$.
3. The two disk lengths are each best possible uniformly over finite fields of the given characteristic and connected groups of codimension at most $C$, with no bound on $d$.

Here and below, “determine” means that isomorphic input data imply isomorphic outputs. An isomorphism of input data need not be the restriction of an isomorphism of the groups.

**Corollary B.** If $X/k$ is a smooth projective geometrically connected curve of genus $g\ge1$ with Jacobian $J$, apply the two pullbacks to the ordinary integral group

```math
K_0(X_{R_D}).
```

This determines the geometric $p$-divisible group of $J$ at $r=2g$, and $J[p^n]$ over $k$ at $r=n(g+1)+1$. The results concern unpolarized group schemes. We make no assertion of optimality within the Jacobian locus.

Indeed $B^r$ on the ring is the constant-term projection. The kernel of its pullback on $K_0$ is the relative group. By determinant and the formal Picard functor, it is $H_D(J[p^\infty]^0)$, naturally for both substitutions. See [*One infinitesimal test for the point groups of a Barsotti–Tate group*, §7](universal-infinitesimal-probes-and-newton-inversion.md); no rational point on $X$ is needed. Here the dimension is $g$ and the codimension is at most $g$. Over perfect fields the reduced subgroup splits off the étale part. By the principal polarization of $J$, this étale part is isomorphic to the étale quotient of the dual of the connected part: the dual of the original étale summand is connected. The same argument works at each finite level.

The new issue in the proof is the difference between cutting a lattice by $V^r$ and cutting it by $p^n$. The sharp geometric cutoff for the latter problem is due to [Lau, Nicole and Vasiu, Theorem 1.3, Corollary 1.4 and Proposition 9.16](https://arxiv.org/pdf/0912.0506#page=3). Passing through an ordinary $p$-power truncation can cost a factor $C+1$ in the exponent $r$. We instead solve an intertwining equation directly on slope lattices. Section 5 also gives a sharp cutoff if both Dieudonné operators are retained on the algebraic truncation.

## 2. Exact extraction of a truncated Cartier module

Put $W=W(k)$, write $\sigma$ for Witt Frobenius and $\theta=\sigma^{-1}$. Let $M$ be the covariant module of $p$-typical curves of the formal group of $G$. We use the following conventions:

```math
V\gamma(T)=\gamma(T^p),\qquad [a]\gamma(T)=\gamma(aT),\qquad
 Vb=\theta(b)V,\qquad F=pV^{-1},\qquad M/VM=\operatorname{Lie}G .
 \tag{1}
```

Here $[a]$ is the Teichmüller lift, and $b\in W$. The module is free of rank $h$ over $W$; $V$ is injective and topologically nilpotent, $pM\subset VM$. For the curve conventions see [Yang, §2.2, Theorem 2.1 and its preliminaries](https://arxiv.org/pdf/2611.41437#page=4), following Cartier and Zink. For the comparison with the **contravariant** Dieudonné module $D_{\rm ctr}$, one can use the convention

```math
M\simeq \sigma^* D_{\rm ctr}(G^\vee)
```

of [Mondal and Reinecke, Theorem 5.3.3 and Remark 6.3.5](https://www.math.purdue.edu/~mondalsh/papers/unipotent-homotopy-theory.pdf#page=77). Both the twist and duality are reversible. In particular $M/p^n M$ with $F,V$ gives $G[p^n]$, and conversely, by [Dieudonné theory](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=77).

For $1\le u<D$ prime to $p$, put $h_u=\min\{j:up^j\ge D\}$. Then

```math
(H_D;A,B)\simeq
             \bigoplus_{u}\big(M/V^{h_u}M;\,[a]^u,V\big).
 \tag{2}
```

The map adds the curves $\gamma_u(T^u)$ in the group law. A nonzero class in $V^iM/V^{h_u}M$, nonzero modulo $V^{i+1}M$, starts at degree $up^i$ by the tangent assertion in (1). These exponents cannot coincide for different pairs $(u,i)$, so the first nonzero term cannot cancel. There are $q^{d(D-1)}$ elements on both sides since $\sum h_u=D-1$ and the formal group is smooth. The substitutions act as stated. This argument does not require division by $u$.

**Extraction lemma.** At $D=p^{r-1}+1$, the data in (2) are equivalent, as isomorphism invariants, to

```math
(M/V^rM;\ W,V).
 \tag{3}
```

For the inverse direction, take the image of $B^{r-j}$ for $1\le j\le r$. Via $V^{r-j}$, its summands have lengths $h_u-r+j$ in the $V$-filtration, omitting nonpositive lengths, and the first operator is multiplication by $[a]^{u p^{r-j}}$. The $u=1$ summand has length $j$; all the others are shorter, since $u=1$ is the unique index of length $r$. Thus by induction the other summands are known with both operators. Cancel them using Krull–Schmidt for finite-length modules over the free associative ring on the two operators. The remaining first operator is $[a]^{p^{r-j}}$, from which we obtain $[a]$ by raising it to an inverse exponent modulo $q-1$ (trivial if $q=2$). The additive group and $[a]$ recover the $W$-action: the quotient is killed by $p^j$, and the image of $\mathbf Z[[a]]$, meaning the subring generated by this one Teichmüller element, is all of $W/p^j$ by successive lifting from $k$. This proves the lemma. Conversely all shorter quotients in (2) are intrinsic to (3).

## 3. The arithmetic cutoff

On $M/pM$ the nilpotent semilinear operator $V$ has rank $c$. Its images strictly decrease until zero, so

```math
V^{c+1}M\subset pM,\qquad V^{n(C+1)}M\subset p^nM .
 \tag{4}
```

Consequently (3) at $r=n(C+1)+1$ gives $M/p^n M$ with $V$. To compute $Fx$, lift $x$ to (3) and solve $Vy=px$ there. Solutions exist, and two differ by an element of $V^{r-1}M/V^rM$, zero modulo $p^n$. The answer is independent of the lift of $x$, since $F$ exists on $M$ and preserves $p^n M$. This proves Theorem A(2).

The one extra step in $r$ is necessary. Take $h=C+1$, $d=1$, $k=\mathbf F_{p^h}$, and define a $\theta$-semilinear operator on the basis $e_0,\dots,e_{h-1}$ by

```math
Ve_i=e_{i+1}\ (i<h-1),\qquad Ve_{h-1}=p\,u e_0,
                   \qquad u\in W^\times .
```

This is a connected Dieudonné lattice in (1), with $V^h M=pM$. Choose $u,u'$ identical modulo $p^{n-1}$ and different modulo $p^n$. Such units exist even for $p=2,n=1$ because $h\ge2$. The $V$-only quotients at length $nh$ are identical.

An isomorphism $f$ modulo $p^n$ commuting with $V,F$ would have $fe_0=\sum x_i e_i$ with $x_0$ a unit, by reduction modulo $V$. The last coefficient of $fe_{h-1}$ is $\theta^{h-1}(x_0)$, since $V^{h-1}e_i$ for $i>0$ has no last coordinate. Compare the last coefficients of $fFe_0$ and $F'fe_0$. They give

```math
\theta^{-1}(u^{-1})\,\theta^{h-1}(x_0)
                          =\theta^{-1}((u')^{-1}x_0).
```

Since $\theta^h=1$ this contradicts the choice of units. By (2) the example works simultaneously on every smaller disk.

## 4. An integral slope estimate

We now work over an algebraically closed field of characteristic $p$, again with Witt ring $W$. The next two sections are statements about lattices. The symbol $M$ denotes any finite free $W$-module with $V,F$ as in (1), $pM\subset VM\subset M$ and $V$ topologically nilpotent. In particular $d=\operatorname{length}(M/VM)$. Write $\lambda_i$ for the $V$-slopes, with multiplicity. They lie in $(0,1]$ and sum to $d$.

By [Dieudonné–Manin, in the standard form of Kedlaya, Definition 3.1 and Theorem 3.2](https://arxiv.org/pdf/1606.01321#page=5), applied with inverse Frobenius, there are rational slope spaces $N_\lambda\subset M[1/p]$. Take a common multiple $l$ of the denominators and put

```math
R=W[\varpi],\qquad \varpi^l=p,\quad
          \theta(\varpi)=\varpi,\quad p^\alpha=\varpi^{l\alpha}
                           \quad(\alpha\in l^{-1}\mathbf Z).
```

The valuation is normalized by $v(p)=1$. On each extended slope space use coordinates in which $V=p^\lambda\theta$. Indeed on a cyclic block of length $b$ and slope $a/b$, rescale the consecutive basis vectors by $p^{-ia/b}$, $0\le i<b$, to get $p^{a/b}$ times a cyclic shift with coefficient automorphism $\theta$. This shift has a fixed basis: take vectors of consecutive $\theta$-conjugates of lifts of an $\mathbf F_p$-basis of $\mathbf F_{p^b}$. Their Moore determinant is a unit. We use these coordinates only to prove estimates.

Set $M_R=M\otimes_W R$. With $\operatorname{pr}_\lambda$ denoting the slope projections define

```math
U_\lambda=\sum_{n\in\mathbf Z}p^{-n\lambda} V^n
                         \operatorname{pr}_\lambda M_R,\qquad
 U=\bigoplus_\lambda U_\lambda,\qquad
 C_M(\lambda)=\sum_i\min(\lambda,\lambda_i)-d\lambda.
 \tag{5}
```

The sum defining $U_\lambda$ is a full lattice, since the normalized iterates are bounded in the chosen coordinates. It is stable in both directions under $p^{-\lambda}V$. Also

```math
M_R\subset U,\qquad
       0\le C_M(\lambda)\le \min\{c\lambda,d(1-\lambda)\}.
```

For the lower inequality use $\min(\lambda,\lambda_i)\ge\lambda\lambda_i$. All these lattices are graded by $\mathbf Z/l$ in the **original** rational spaces with scalars decomposed as $\bigoplus_{i=0}^{l-1}\varpi^iW[1/p]$. This follows directly from (5), since the projections and $V$ preserve degree and monomials shift it.

**Slope lemma.** For every slope,

```math
p^{C_M(\lambda)}U_\lambda
                      \subset FM_R+p^\lambda M_R\subset M_R .
 \tag{6}
```

*Proof.* Test the first inclusion against a linear functional $y$ in the dual lattice of $FM_R+p^\lambda M_R$. Thus $v(yM_R)\ge-\lambda$, $v(yFM_R)\ge0$. For $x\in M_R$ put $z_n=y(V^n x)$ for all integers $n$. Then

```math
v(z_n)\ge\min(n,-\lambda),
```

using $V^{-j}M_R=p^{-j}F^jM_R\subset p^{-j}FM_R$ for $j\ge1$.

Eliminate the coordinates outside $\lambda$, one at a time. For an outside coordinate $i$ of slope $\mu$, replace the current sequence by

```math
z_{n+1}-b\theta(z_n),\qquad
                         b=p^\mu y_i/\theta(y_i)
```

using the **current** row, or any $b$ of valuation $\mu$ if $y_i=0$. The row becomes $(p^{\lambda_j}y_j-b\theta(y_j))_j$. This eliminates the chosen coordinate without reviving a previous zero. A bound $\min(n+A,-\lambda)$ becomes $\min(n+A+\mu,-\lambda)$, since $0<\mu\le1$.

On the selected $\lambda$-block, divide the updated row by $p^{\min(\lambda,\mu)}$. It generates the same lattice of all $\theta$-iterates as the old block row. Indeed its two coefficients have exactly one unit; modulo $\varpi$ in the old orbit lattice, all its iterates give unit multiples of all the old iterates, possibly shifted by one. Apply Nakayama. The scalars extracted at successive steps are $\theta$-fixed.

Write $m$ for the multiplicity of $\lambda$, $A=d-m\lambda$, and $H=\sum_{\lambda_i\ne\lambda}\min(\lambda,\lambda_i)$. The remaining row is $p^H y'$ on the selected block. Hence

```math
v(y'\theta^n x_\lambda)
                     \ge \min(n+A,-\lambda)-n\lambda-H .
```

For $n=-d+j$, $0\le j<m$, the right side is

```math
-C_M(\lambda)+
        \min\{j(1-\lambda),(m-j-1)\lambda\}\ge-C_M(\lambda).
```

Any $m$ consecutive iterates of $x_\lambda$ generate its full orbit lattice. In fact, on reduction in that lattice, the span of consecutive iterates either strictly grows or is already invariant under the bijective semilinear shift in both directions. Its dimension is at most $m$, so Nakayama applies. The bound therefore holds for all $n$, then for every $\theta$-iterate of $y'$, and hence for the original block row of $y$. By (5) this is precisely the required dual inequality. $\square$

## 5. Lifting a Verschiebung truncation

**Theorem C.** Consider the lattices of §4 with $c\le C$.

* The isomorphism type of the $W$-module $M/V^{2C}M$ with $V$ determines $M$ with $F,V$, for $C\ge1$.
* If $F$ is retained too, length $2C-1$ suffices.
* For $C\ge2$ these bounds are both sharp uniformly in $d$. For $C=1$ the first bound is sharp and the second uses only length one.

Here $F$ on the shorter quotient is **additional** data; it is not obtained by dividing by $V$ on that quotient.

*Proof for $C\ge2$.* Take $r=2C-\epsilon$, where $\epsilon=0$ for the first assertion and $\epsilon=1$ for the second. Let the two given objects be indexed by 1 and 2. An isomorphism of truncations gives equality of $d$'s by taking the quotient by $V$, and equality of ranks by reducing modulo $p$, since $r\ge C+1$ and (4) holds. Lift it to a $W$-linear map $f:M_1\to M_2$. It is an isomorphism by reduction modulo $p$ and carries $V_1^r M_1$ onto $V_2^r M_2$ by the equal indices. Thus $f^{-1}$ lifts the inverse isomorphism.

On rational linear maps put $\Phi(f)=V_2^{-1} fV_1$. The hypothesis gives

```math
(1-\Phi)f=V_2^{r-1} b,\qquad b(M_1)\subset M_2.
 \tag{7}
```

The map $b$ is semilinear for $\theta^{-(r-1)}$. When $\epsilon=1$, we also have $b(F_1M_1)\subset V_2M_2$, since

```math
((1-\Phi)f) F_1=fF_1-F_2 f .
```

Use the same extensions of scalars and $\theta$ as in §4. Put $f'=\Phi^C f$. The sum

```math
f-f'=\sum_{i=0}^{C-1}V_2^{r-1-i} b V_1^i
```

is integral. Applying the same argument to the inverse shows that $f'$ is an integral isomorphism. Its error is

```math
Y=(1-\Phi)f'=V_2^{r-1-C}b V_1^C .
```

For a source slope $\lambda$ and target slope $\mu$, the corresponding block sends $U_{1,\lambda}$ into $p^t U_{2,\mu}$, with

```math
t=(r-1-C)\mu+C\lambda-C_{M_1}(\lambda)
                         +\epsilon\min(\lambda,\mu).
 \tag{8}
```

Indeed (6) costs $C_{M_1}(\lambda)$ in the source. When $F$ is retained, $b$ sends the sum in the middle of (6) into $V_2 M_{2,R}+p^\lambda M_{2,R}$. On projecting to the target block this gains $\min(\lambda,\mu)$.

Solve $x-\Phi x=Y$ blockwise. On the block of maps $U_{1,\lambda}\to U_{2,\mu}$, $\Phi$ is $p^{\lambda-\mu}$ times a semilinear lattice automorphism. If $\lambda>\mu$, sum the nonnegative iterates of $Y$; if $\lambda<\mu$, sum the negative iterates with a minus sign, gaining $\mu-\lambda$ already in the first term. For equal slopes, after removing $p^t$, solve successively modulo each power of $\varpi$. The residual equation on a vector space over the algebraically closed residue field is $z-L z^{(p)}=w$ for an invertible matrix $L$. The additive polynomial map has identity differential, hence open image; an open subgroup of the connected vector group is the whole group. Completeness gives a solution. In all cases $x$ sends the source block to depth at least

```math
t'=t+\max(\mu-\lambda,0)\ \ge\ (C-1)\mu>0 .
 \tag{9}
```

Here $C_{M_1}(\lambda)\le C\lambda$; in the shorter case the two gains in (8) and (9) add to exactly $\mu$.

By (6) on the target, $x$ sends $M_{1,R}$ into $M_{2,R}$ up to a valuation loss **strictly less than one**: for $\mu<1$ use $t'-C_{M_2}(\mu)\ge-\mu>-1$, and for $\mu=1$ use $C_{M_2}(1)=0$. Take the degree-zero part $x_0$ in the original rational coordinates. It is integral on $M_1$ since its valuation there is now integral. This projection commutes with $\Phi$ and leaves $Y$ unchanged. It also preserves the inclusion $x_0 U_1\subset\varpi U_2$: apply degree projection on each homogeneous input using the grading following (5).

Consequently $g=f'-x_0$ is integral and intertwines $V$. It carries $U_1$ into $U_2$, since an intertwiner respects slope spaces and all the normalized iterates in (5). Thus $f'$ also carries $U_1$ into $U_2$. Apply the argument to $f^{-1}$ to see that $f'$ is an isomorphism on these two lattices. Modulo $\varpi$ on them $g$ agrees with $f'$, so it too is an isomorphism there. The rational endomorphism $(f')^{-1}g$ therefore has unit determinant. As it preserves $M_1$, it is an automorphism of $M_1$. This proves that $g$ is an isomorphism on the original lattices. It intertwines $F=pV^{-1}$ as well. $\square$

*The case $C=1$.* From length two with $V$ recover $F$ modulo $V$ by solving $Vy=px$, as in §3. In length one with $F$ this operator is already given. Its stable rank on $M/VM$ is the height of the multiplicative summand: the latter has invertible $F$, while $F$ is nilpotent modulo $p$ on the remaining summand. This follows also by applying the reduced-connected splitting to the dual group. The multiplicative summand is determined by that rank over an algebraically closed field.

If any summand remains, it has codimension one and neither it nor its dual has an étale part. Its height $h'$ is its dimension plus one. On its reduction modulo $p$ the nilpotent $F$ has rank $h'-1$, so a basis is $z,Fz,\ldots,F^{h'-1}z$. The map $V$ kills all but the first vector and sends it to a nonzero multiple of the last. Rescaling $z$ normalizes this scalar over the algebraically closed field. This unique reduction determines the group by [Lau–Nicole–Vasiu, Corollary 1.4](https://arxiv.org/pdf/0912.0506#page=3) in codimension one. Length one with $V$ alone cannot even distinguish a one-dimensional connected group of height one from one of height two. This proves the assertions for $C=1$.

## 6. Why the uniform geometric bounds cannot be lowered

Here is a change of lifts that compares the two kinds of truncation in the direction needed for lower bounds.

**Lemma.** If $M_1/p^mM_1$ and $M_2/p^mM_2$ are isomorphic with $F,V$, $m\ge1$, the $V$-only quotients of length $m+1$ are isomorphic. The quotients of length $m$ with both operators are also isomorphic.

*Proof.* Lift the given isomorphism to a $W$-linear isomorphism $f$. Set $B_0=(fV_1-V_2f)/p^m$. It maps $M_1$ into $M_2$, and

```math
B_0 F_1=V_2(F_2 f-f F_1)/p^m .
```

Thus $B_0\bmod V_2$ kills $F_1M_1$. As $V_1(F_1M_1)=pM_1$, the rule $V_1 z\mapsto-B_0 z\bmod V_2$ defines a linear map

```math
V_1 M_1/pM_1\longrightarrow M_2/V_2 M_2 .
```

The two semilinearities cancel. Extend it to $M_1/pM_1$ and lift to a linear map $b:M_1\to M_2$. With $f_*=f+p^m b$ we get

```math
(f_*V_1-V_2 f_*)M_1\subset p^m V_2 M_2
                                      \subset V_2^{m+1}M_2 .
 \tag{10}
```

Iteration and equal indices show that $f_*$ induces the first isomorphism. For the second, both commutators of the original lift take values in $p^m M_2\subset V_2^m M_2$, so the same argument applies. $\square$

Now take $C\ge2$, $d\ge2C^2-C$, and work over $\overline{\mathbf F}_p$. We have

```math
\left\lfloor \frac{2Cd}{C+d}\right\rfloor=2C-1 .
```

By [Lau–Nicole–Vasiu, Corollary 1.4 and Proposition 9.16](https://arxiv.org/pdf/0912.0506#page=45), there is an isoclinic $p$-divisible group of dimension $d$ and codimension $C$ whose isomorphism number is $2C-1$. It is connected, and by the definition of that number there is a nonisomorphic group with the same truncation at $p^{2C-2}$. The latter also is connected, as one sees already on $p$-torsion. Apply the lemma at $m=2C-2$. This proves both lower bounds of Theorem C.

For clarity, these examples and their indicated truncated isomorphisms exist over a common finite field after descent. In a standard rational Dieudonné–Manin basis the standard lattice $S$ and operators descend to a finite field. Each desired lattice lies between $p^aS$ and $p^{-a}S$ for some $a$; the intervening submodule is specified by finitely many vectors of truncated Witt coordinates. Enlarge the finite field to contain these coordinates. Stability under $F,V$ can be checked after the faithfully flat extension of Witt rings. The isomorphisms of the indicated finite quotients likewise use only finitely many coordinates. This descent does not create a geometric isomorphism.

Together with (2), these examples rule out **every** smaller $D$ in Theorem A(1): for $D\le p^{2C-1}$ one only sees lengths at most $2C-1$. Theorem C and the extraction lemma prove the upper bound. The arithmetic argument of §3 proves the remaining part of Theorem A.

## 7. The missing scalar: a genus-two example

One might try retaining only $B$ on disks of all sizes over a nonprime field. Even this fails for Jacobians. More strongly, there are curves over the same finite extension $k/\mathbf F_3$ with nonisomorphic geometric $3$-divisible groups of their Jacobians for which the two functors

```math
R_0\longmapsto K_0\bigl(X_{k\otimes_{\mathbf F_3}R_0}\bigr)
```

on **all finite $\mathbf F_3$-algebras** are naturally isomorphic as lambda-rings. Thus one cannot replace the scalar marking in Theorem A by any diagram of tests defined over the prime field.

Take the elliptic curve $E:y^2=x^3-x$ over $\mathbf F_3$. It has four rational points and Frobenius $\pi$ satisfying $\pi^2=-3$. The curve is supersingular. On the contravariant module $N_0$ of $E^2$ over $\overline{\mathbf F}_3$, choose a basis $e_1,e_2,f_1,f_2$ from $\mathbf F_3$ with

```math
F e_i=f_i,\qquad F f_i=-3 e_i .
```

Indeed choose a vector surviving $F$ modulo 3 in each height-two factor; $F$ is nilpotent of rank one there and its square over $\mathbf F_3$ is $-3$. Write

```math
N_x=F N_0+W(e_1+[x]e_2),
              \qquad x\in\overline{\mathbf F}_3 .
 \tag{11}
```

These are sublattices stable under $F,V$ since $V N_0=F N_0$. Each has quotient the length-one module with both operators zero, so by contravariance it describes $E^2/H_x$ for an $\alpha_3$ subgroup $H_x$. All but one line in the family of such subgroups occur in (11). Indeed maps to the simple module are the linear functionals on $N_0/FN_0$, up to scalar, and the lines are their kernels. The twist by coefficient Frobenius sends $N_x$ to $N_{x^3}$.

We recall why smooth genus-two curves realize almost all these quotients. Use the construction of [Moret-Bailly, as stated by Pieper, Lemma 4.2 and Theorem 4.3](https://link.springer.com/article/10.1007/s40993-022-00330-z). For this one needs a polarization on $E^2$ with kernel $E^2[\pi]$. Let $i$ act by $(x,y)\mapsto(-x,\sqrt{-1}\,y)$, and set $v=\pi(1+i)$. Then $i^\vee=-i$ and $v^\vee v=6$. Relative to the product polarization use the positive definite Hermitian matrix

```math
\begin{pmatrix}3&v\\v^\vee&3\end{pmatrix}.
```

Its kernel has order 9: eliminating the first row and column over the rational endomorphism algebra gives diagonal entries $3,1$ by unipotent triangular transformations, which have degree one. Both off-diagonal entries kill $E[\pi]$, since $1+i$ preserves the Frobenius kernel and $\pi^\vee=-\pi$. Hence the kernel is exactly $E^2[\pi]$. The construction now gives a principal polarization on each quotient and a smooth genus-two theta curve for all but finitely many lines. Its Jacobian is the polarized quotient by the genus-two theta divisor description.

Choose such an $x$ of degree $>4$ over $\mathbf F_9$. Since $x^9\ne x$, we have the intrinsic recovery of the outer lattice

```math
N_x+3^{-1} F^2 N_x=N_0 .
 \tag{12}
```

Indeed $3^{-1}F^2$ acts by minus the ninth power on the residue coordinates, so the two lines span the full plane. An isomorphism $N_x\to N_{x^3}$ would therefore extend to an automorphism of $N_0$ commuting with $F$ and $3^{-1}F^2$. Modulo $F N_0$ it would give an element of $\operatorname{GL}_2(\mathbf F_9)$ sending the line $(1,x)$ to $(1,x^3)$. This gives a nonzero polynomial over $\mathbf F_9$ of degree at most four vanishing at $x$, a contradiction.

Descend the chosen theta curve $X$, the quotient and the identification of its Jacobian to a finite field $k$. Compare $X$ with its coefficient-Frobenius twist $X^{(3)}$. The geometric $3$-divisible groups are different by (12). On $k\otimes_{\mathbf F_3}R_0$, however, the scalar automorphism $\sigma\otimes1$ identifies the two base-changed curves as abstract schemes, naturally in $R_0$. This gives the asserted lambda-ring isomorphisms, even with all pullbacks in $R_0$. In particular every disk substitution $T\mapsto T^3$ is respected. The extra substitution $T\mapsto aT$ over $k$ is exactly where this symmetry need no longer hold.
