# How many terms of a formal group law determine a supersingular abelian variety's $p$-divisible group?

> **导读**　把一个阿贝尔簇在原点附近的加法律写成多元幂级数，只记总次数不超过 $N$ 的部分，允许换坐标。何时能恢复它的几何 $p$ 可除群？对维数 $g\ge2$ 的主极化阿贝尔簇，统一的最小次数恰为 $p^{2g-1}$。即使限定为超奇、$a$ 数为一，界也不能再降。
>
> 亏格二、三时，下界能由真实曲线实现。对每个有限底环，只要它的根理想升到 $p^{2g-1}$ 次为零，两条曲线的 $K_0$ 不仅逐环相同，而且可以同时相容于所有拉回。把一元测试盘的长度增加一，就能分开它们。本文是未经同行评议的研究稿。

## 1. Statement

Work in characteristic $p>0$. An **order-$N$ bud** of a commutative formal Lie group is the group law modulo terms of total degree $>N$, with coordinate changes taken to that same order. We forget polarizations when comparing formal groups and $p$-divisible groups.

**Theorem.** Let $g\ge2$ and put $L=p^{2g-1}$.

1. Among $g$-dimensional principally polarized abelian varieties over finite fields of characteristic $p$, the order-$L$ bud determines the geometric $p$-divisible group.
2. This is sharp in every characteristic. Over a common finite field there exist two supersingular principally polarized $g$-folds with $a$-number one whose order-$(L-1)$ buds are isomorphic but whose geometric $p$-divisible groups are not isomorphic.
3. For $g=2,3$ the examples can be taken to be Jacobians of smooth projective curves. After a common finite extension $k$, the ordinary integral $K_0$ lambda-rings of the two curves after base change to finite commutative $k$-algebras $R$ are **naturally isomorphic for all pullbacks** on the full subcategory

```math
(\operatorname{rad}R)^L=0 .
 \tag{1}
```

   Yet on the disk $k[T]/T^{L+1}$ the two groups cannot be identified compatibly with the two pullbacks $T\mapsto aT$ and $T\mapsto T^p$, for any nonzero generator $a$ of $k/\mathbf F_p$.

The threshold is on **total degree**. It is not the length of a truncation by a power of multiplication by $p$. The proof uses the upper bound from [*Sharp Verschiebung cutoffs and two pullbacks on a single disk*](linear-verschiebung-rigidity-and-two-pullbacks.md), cited as [V]. Its lower bound for connected groups of bounded codimension used unbounded dimension. Here we keep dimension and codimension both equal to $g$, and construct perfect alternating forms on the two lattices.

## 2. Buds and the one-operator Cartier truncation

Let $k$ be perfect. Use the $p$-typical curve module $M$, $W=W(k)$, $F,V$, and $\theta=\sigma^{-1}$ as in [V, §2]. We allow any smooth commutative formal Lie group of finite dimension in this section. We write

```math
M_r=M/V^rM,\qquad p^{r-1}\le N<p^r .
```

A homomorphism of buds means a pointed series to order $N$ preserving the law to that order.

**Proposition.** For formal Lie groups $G,G'$ with modules $M,M'$, there is a natural identification

```math
\operatorname{Hom}(\operatorname{bud}_N G,\operatorname{bud}_N G')
      \simeq \operatorname{Hom}_{W,V}(M_r,M'_r).
 \tag{2}
```

The operator $F$ is not prescribed on the right. Modulo $V^{r-1}$ its compatibility already follows from $VF=p$ and injectivity of $V$ before truncation.

Here are details, including the endpoint of the degree bound. Choose $p$-typical curves $\gamma_i$ lifting a basis of $M/VM$. The map $(x_i)\mapsto\sum_i\gamma_i(x_i)$ is a coordinate system since its tangent map is an isomorphism. Every $p$-typical curve has a unique expansion in terms $V^s[b]\gamma_i$ over pairs $(s,i)$, acting as $\gamma_i(bT^{p^s})$. Use [Cartier's curve theorem, in Yang, §2.2](https://arxiv.org/pdf/2611.41437#page=4).

On the disk modulo $T^{N+1}$, the curves of the form $M_r$ can be recognized without a basis. Decompose an arbitrary curve into $p$-typical curves evaluated at $T^u$ for $p\nmid u$, as in [V, (2)]. For an infinite field the same decomposition follows by successively killing the lowest degree, using the tangent map. For each prime $\ell\ne p$, sum the curve at $\zeta T$ over $\zeta^\ell=1$ after adjoining the roots to $k$. On an index $u$ this sum is multiplication by $\ell$ if $\ell\mid u$, and zero otherwise, by the sum of Teichmüller roots. The common kernel is exactly the $u=1$ summand. Thus a homomorphism of buds preserves $M_r$ and commutes with $V$ and scalar substitutions, hence with $W$. The action only uses finite Witt precision since $p^r M_r=0$.

Conversely take a map $b$ on the right of (2). Lift $b(\gamma_i)$ to $p$-typical curves $\delta_i$ of $G'$. The only possible coordinate map is

```math
\sum_i\gamma_i(x_i)\longmapsto
                         \sum_i\delta_i(x_i).
 \tag{3}
```

Lifts do not matter below degree $p^r$. We verify additivity. The following identity on one curve is the addition of Teichmüller Witt vectors:

```math
\sum_{\nu}\gamma(x_\nu)=
             \gamma\left(\sum_\nu x_\nu\right)
                  +\sum_{j\ge1}(F^j\gamma)(S_j(x_\nu)).
 \tag{4}
```

Here $S_j$ is coordinate $j$ of $\sum_\nu[x_\nu]$, homogeneous of degree $p^j$, with no pure monomial when $j>0$. To see the formula, work first with extra variable $T$ over the polynomial coefficient ring. Apply $\sum_\nu [x_\nu]$ to $\gamma$, using the Cartier-ring identity that Witt Verschiebung to power $j$ of $[S_j]$ acts as $V^j[S_j]F^j$. Evaluating the resulting curves at $T=1$ in the ideal-adic completion gives (4); equivalently substitute $x_\nu T$ throughout and compare homogeneous degrees. The identity of operators follows from the defining relations in the cited §2.2.

For every $j\ge1$, $b(F^j\gamma_i)$ agrees with $F^j\delta_i$ modulo $V^{r-1}$. Indeed this holds for $j=1$ by applying $V$, and $F$ preserves the $V$-filtration. Expand the correction terms on the right of (4) in the chosen curves. Terms with $s\ge r-1$ now have degree at least $p^{j+s}\ge p^r$; they disappear. All remaining substitutions from a given $\gamma_i$ are valid on the target side with $\gamma_i$ replaced by $\delta_i$, because the expansions agree via $b$ modulo $V^{r-1}$. Independence of the $\delta_i$ is not required.

For precision about collection, combine all arguments of each $\gamma_i$ at once by (4). At the start of a round keep one argument per $i$ and additional arguments of order at least $v$, initially $v=1$. Every new correction has order at least $v+1$, since every monomial in a higher Witt addition coordinate involves two distinct arguments. Repeating terminates to order $N$. This identical procedure on the two sides proves (3) is additive and sends the evaluation of any $p$-typical expansion to its image under $b$. This proves (2).

In particular an isomorphism modulo $V^r$ with $V$ alone gives an isomorphism of formal point functors on **all** nilpotent ideals $I$ of $k$-algebras with $I^{N+1}=0$, natural in the algebra and ideal. Conversely one can test maps of these functors on polynomial algebras cut off in total degree $N$, first with one tuple of variables and then with two, to recover precisely the homomorphisms of buds.

For a principally polarized abelian variety of dimension $g$, the connected part has codimension at most $g$. Taking $N=L$ gives $r=2g$. The first assertion of our theorem follows from [V, Theorem C], with the étale summand restored as in [V, Corollary B].

## 3. A supersingular cyclic lattice

We now work over $k=\overline{\mathbf F}_p$; finite-field descent is in §7. Put $T=\theta^2$ on Witt coordinates, $m=\lfloor g/2\rfloor$, and let $S$ have two copies of $W^g$, denoted by $e(v)$ and $f(w)$. Set

```math
V e(v)=f(\theta v),\quad V f(w)=p e(\theta w),
                \qquad F=pV^{-1},\qquad \Sigma=p^{-1}V^2 .
 \tag{5}
```

Thus $\Sigma$ is $T$ on both sets of coordinates. Take $l\in W^g$, put $L_j=T^j l$ for $j\in\mathbf Z$, and require any $g$ consecutive $L_j$'s to be a basis. We will construct suitable choices in §4.

Let $M$ be generated by $e(l)$ under $W,F,V$. As $FV=VF=p$, it is the sum of the two lattices generated by

```math
p^{|j|} e(L_j),\qquad
          p^{b(j)} f(\theta L_j),\qquad
           b(j)=\max(j,-j-1),\qquad j\in\mathbf Z .
 \tag{6}
```

In each half choose the $g$ cheapest consecutive indices, breaking ties at the positive endpoint. In the first half take $1-m,\ldots,m$ if $g=2m$ and $-m,\ldots,m$ if $g=2m+1$. In the second half take $-m,\ldots,m-1$ if $g=2m$ and $-m,\ldots,m$ if $g=2m+1$. These give bases, since all omitted generators cost at least as much as the maximum of the chosen costs. In particular

```math
p^m S\subset M\subset S,\qquad
 \operatorname{length}(S/M)=
 \begin{cases}2m^2-m,&g=2m,\\2m^2+m,&g=2m+1.\end{cases}
 \tag{7}
```

The image of $M$ in the first half modulo $p$ is just the line $kl$. The cyclic generator gives $a=\dim_k M/(FM+VM)=1$: this dimension is at most one and cannot be zero because both operators are nilpotent modulo $p$ and their mixed products vanish there. The height is $2g$ and the dimension $g$, by (5).

Here are the desired forms and the one nonvanishing condition needed for a deformation. Write $J$ for an alternating form in the even case and $H$ for a matrix in the odd case.

* If $g=2m$, take $J$ unimodular and $T$-fixed, with $J(l,L_j)=0$ for $0\le j<m$ and $J(l,L_m)$ a unit. Put $\beta(v)=J(l,v)$. For $m\ge2$ also require $\beta(L_{3m-1})$ to be a unit.
* If $g=2m+1$, take $H$ invertible with $\theta(H)=-H^{\mathsf t}$, and put $\beta(w)=l^{\mathsf t}Hw$. Require $\beta(\theta L_j)=0$ for $0\le j<m$, $\beta(\theta L_m)=1$, and $\beta(\theta L_{3m})$ a unit.

Use the following alternating forms on $S[1/p]$:

```math
\begin{array}{ll}
 g=2m:&
 \langle e(v),e(w)\rangle=p^{-m}J(v,w),\
 \langle f(v),f(w)\rangle=p^{1-m}\theta(J)(v,w),\
 \langle e(v),f(w)\rangle=0;\\[2mm]
 g=2m+1:&
 \langle e(v),f(w)\rangle=p^{-m}v^{\mathsf t}Hw,\
 \langle e(v),e(w)\rangle=\langle f(v),f(w)\rangle=0 .
 \end{array}
 \tag{8}
```

In both cases $\langle Vx,Vy\rangle=p\,\theta\langle x,y\rangle$. The forms are perfect on $M$. To see integrality for even $g$, $J(L_i,L_j)$ vanishes if $|j-i|<m$. Use $|j-i|\le |i|+|j|$ and $|j-i|\le b(i)+b(j)+1$ in (6). For odd $g$, the quantity $l^{\mathsf t}H\theta L_j$ vanishes for $-m\le j<m$: the negative terms follow from the skew relation. Its value at $-m-1$ is a unit. Use $b(j-i)\le |i|+b(j)$ for the mixed term. Finally the determinant valuations of (8) on $S$ are $g(1-2m)$ and $-2mg$, respectively. Each cancels twice the length in (7).

## 4. Constructing the vectors in every characteristic

We give the linear algebra explicitly. It is convenient to replace the coordinate operator $T$ temporarily by an arbitrary bijective $T$-semilinear shift $Q$ on a free $W$-lattice of rank $g$, and to write $L_i=Q^i l$. A fixed basis puts $Q$ back into the form $T$. Here and later the fixed-basis fact is used for a matrix times $\theta^2$. In the residue field, the equations for a fixed vector have the form $x^{(p^2)}=A x$ with $A$ invertible. The resulting étale algebra has dimension $p^{2g}$, by reduction of monomials using the pairwise coprime leading terms $x_i^{p^2}$. Its points are an $\mathbf F_{p^2}$-space of dimension $g$, whose basis is linearly independent over $k$ by applying the shift to a shortest dependence normalized to have first coefficient one. Lift a fixed basis successively modulo $p^s$; at each step the inhomogeneous equations are solvable by the same monomial reduction and étaleness. This also shows that a shift congruent to $T$ modulo $p^b$, $b\ge1$, admits a fixed basis congruent to the standard one modulo $p^b$.

**Even $g=2m\ge4$.** Begin with a basis $L_0,\dots,L_{g-1}$. Choose $d_j$ for $1\le j\le g-1$, with $d_m=d_{g-1}=1$ and all others zero. Define the alternating form by $J(L_i,L_j)=T^i d_{j-i}$ for $i<j$. The two halves of this basis are isotropic and the pairing between them is triangular with diagonal one. Define $QL_i=L_{i+1}$ for $i<g-1$. Choose $QL_{g-1}$ to satisfy

```math
J(L_i,QL_{g-1})=T J(L_{i-1},L_{g-1})
                               \quad (1\le i<g).
```

The solutions are $v+t L_m$, $t\in W$: the displayed linear functionals are independent and span a direct summand by perfection, and their common kernel is generated by $L_m$. This makes $Q$ a semilinear isometry, in particular invertible.

We can arrange $J(L_0,L_{3m-1})$ to be a unit. In

```math
Q^{m-1}(v+tL_m)=Q^{m-1}v+(T^{m-1}t)L_{2m-1}
```

the first term involves only $t,Tt,\ldots,T^{m-2}t$, since the shift matrix uses $t$ only in its last column. Pair with $L_0$ and reduce modulo $p$. As a polynomial in the residue of $T^{m-1}t$, the last term has coefficient one in degree one, while every dependence from the first term has exponents divisible by $p^2$. Thus some choice works. Pass to a fixed basis for $Q$; the transformed form is $T$-fixed, as required.

**Even $g=2$.** In the original coordinates take $l=(1,[x])$ with $x\in\mathbf F_{p^6}\setminus\mathbf F_{p^2}$. The lines $L_0,L_1,L_2$ are pairwise distinct modulo $p$, and $L_3=L_0$. Use the standard alternating determinant form. Its value $\beta(L_1)$ is a unit.

**Odd $g=2m+1$.** Start with a basis $L_0,\dots,L_{2m}$ and write $B(v,w)=v^{\mathsf t}H\theta(w)$. Set $d_m=1,d_{2m}=t$ and all other $d_j$, $0\le j\le2m$, equal to zero. Prescribe

```math
B(L_i,L_j)=
 \begin{cases}
          T^i d_{j-i},& j\ge i,\\
          -\theta T^j d_{i-j-1},& j<i .
 \end{cases}
```

The only entries are ones in positions $j=i+m$, minus ones in positions $i=j+m+1$, and $t$ in position $(0,2m)$. This matrix is unimodular. Define the semilinear shift by $QL_i=L_{i+1}$ for $i<2m$ and

```math
QL_{2m}=-L_0+tL_m+(\theta t)L_{m+1}.
```

Then $B(Qu,v)=-\theta B(v,u)$, as follows on basis vectors, with the last row having entries $-\theta t,-1$ in columns $0,m$. Thus in a $Q$-fixed basis $\theta H=-H^{\mathsf t}$. Moreover

```math
B(L_0,L_{3m})=
                         (\theta^{2m-1}t)d_{2m-1}
                             +(\theta^{2m}t)d_{2m}.
```

For $m>1$ take $t=1$; for $m=1$ choose $t$ with $\theta t+(\theta^2t)t\ne0\bmod p$, possible over the infinite residue field. This completes the construction.

## 5. A perturbation invisible on short buds

With $z=\theta L_{g-1}$, one has $V^{2g-1}e(l)=p^{g-1} f(z)$. Choose $\xi\in W$ below and put $Z=z\,\theta(\beta)$, the rank-one matrix formed from the column $z$ and the row of conjugated coefficients of $\beta$. We change exactly one block of (5):

```math
\begin{array}{ll}
  g=2m:&V' e(v)=f\big((1+p^{m-1}\xi Z)\theta v\big),
                 \qquad V'f(w)=p e(\theta w);\\
  g=2m+1:&V'e(v)=f(\theta v),\qquad
          V'f(w)=p e(\theta w)+p^m \xi f(Z\theta w).
 \end{array}
 \tag{9}
```

For $g=2$ exclude the one residue making $1+\xi Z$ singular. The operator $V'$ has the same determinant valuation as $V$. From (6), the functional $\beta$ on the changed source half takes values in $p^mW$ on $M$; all the cheaper positions are killed. Thus

```math
(V'-V)M\subset W V^{2g-1}e(l)\subset V^{2g-1}M .
 \tag{10}
```

It follows that $V'M=VM$ by equal indices, so $F'=p(V')^{-1}$ preserves $M$. Iterating (10) gives $(V')^jM=V^jM$ for $1\le j\le 2g-1$. By (4) of [V], $V^{2g-1}M\subset pM$, so $V'$ is topologically nilpotent. Also $(F'-F)M\subset V^{2g-2}M$, by applying $V'$. The $a$-number stays one. The two lattices give identical right-hand objects of (2) for $r=2g-1$.

### 5.1. Detecting the difference

Put $\Sigma'=(V')^2/p$. Choose a positive integer $s\ge 2g-1$ with $L_s\equiv L_0\bmod p^m$. Such an $s$ exists because the finitely many Witt coordinates are algebraic over a finite field. Then $\Sigma^s M=M$, by (6) and (7). We will arrange

```math
(\Sigma')^s M\not\subset M .
 \tag{11}
```

This distinguishes the lattices even without a form, since $\Sigma$ and $\Sigma'$ are intrinsic. In genus two take $s=3$.

For even $g\ge4$ the first half is stable under $\Sigma'$, with

```math
\Sigma'e(v)=e\bigl(Tv+p^{m-1}(\theta\xi)L_g\, T(\beta(v))\bigr).
```

Modulo $p^m S$ two perturbations in the expansion vanish since $m\ge2$. Test the difference $((\Sigma')^s-\Sigma^s)e(l)$ by $\beta$ on that half and divide by $p^{m-1}$. The reduction is

```math
\sum_{j=0}^{s-1}
          T^{s-1-j}\big((\theta\xi)\,T(\beta(L_j))\big)
                         \beta(L_{g+s-1-j})\pmod p.
 \tag{12}
```

At $j=3m-1$ the last factor is $\beta(L_{-m})\bmod p$, a unit, and the first coefficient is a unit by construction. This index is below $s$. The distinct iterates of $\theta$ on $\xi$ are linearly independent as functions on $k$: after a common change of variable they are distinct monomials of $p$-power degrees. Hence the residue of $\xi$ can be chosen to make (12) nonzero. Since $\beta$ on that half of $M$ takes values in $p^m W$, this proves (11).

When $g=2$, $\Sigma'$ on the first half carries $L_0$ to $L_1$, $L_1$ to a unit multiple of $L_2$, and $L_2$ to

```math
L_0+(\theta\xi)L_2\,T(\beta(L_2)).
```

Choose $\xi$ nonzero modulo $p$, avoiding the singular value. The last vector is off the line $kL_0$ modulo $p$, giving (11).

For odd $g$, modulo $p^mS$ we have

```math
\Sigma'e(v)=e(Tv)+p^{m-1}\xi f(z)\,\theta(\beta(\theta v)),\qquad
 \Sigma'f(w)\equiv f(Tw).
```

Indeed the two errors on the second half have factors $p^m$ and $p^{2m-1}$, respectively. So this computation works even for $m=1$. Test the second half as before; the result after division is

```math
\sum_{j=0}^{s-1} T^{s-1-j}\big(\xi\,\theta(\beta(\theta L_j))\big)
                    \beta(\theta L_{g+s-2-j})\pmod p .
 \tag{13}
```

At $j=3m$ the last factor comes from index $-m-1$, and both coefficients are units. This index too is below $s$. The same argument proves (11).

### 5.2. Retaining principal quasi-polarizability

The original form need not be preserved by $V'$. Instead we conjugate the new operator to the original operator on $S$ and pull back the original form. In even dimension an intertwiner $X V'=V X$ is

```math
X=\operatorname{diag}(A,\theta^{-1}A),\qquad
                  T A=A\,\theta(1+p^{m-1}\xi Z).
```

The matrix $A$ is invertible and can be chosen congruent to the identity modulo $p^{m-1}$, by the fixed-basis argument of §4 applied to rows. For $m=1$ there is no congruence requirement.

In odd dimension use

```math
X=\begin{pmatrix} A&p\theta D\\D&\theta A\end{pmatrix},
 \qquad
 T A=A+p^m(\theta D)\xi Z,\qquad
 T D=D+p^{m-1}(\theta A)\xi Z .
 \tag{14}
```

One checks $XV'=VX$ on the two halves. Write $A=1+p^m A_1,\ D=p^{m-1}D_1$. After division the equations are

```math
T A_1-A_1=p^{m-1}(\theta D_1)\xi Z,\qquad
   T D_1-D_1=(1+p^m\theta A_1)\xi Z .
```

Solve a digit at a time, first for $D_1$ and then for $A_1$, since $T-1$ on the residue field is surjective. This gives an invertible $X$.

The pulled-back form $X^*\langle\, ,\,\rangle$ and (8) differ by an integral form on $M$. In fact, in either parity the difference is integral on $S$ except possibly for a denominator $p$ in the first-half by first-half block, by the indicated congruences on $X$. For odd $g$, in particular, the mixed block has corrections divisible by $p^m$ before the common denominator $p^m$, since $pD^{\mathsf t}H^{\mathsf t}\theta D$ has valuation at least $2m-1$. The exceptional block causes no problem: the first-half projection of $M$ modulo $p$ is just a line, on which any alternating form vanishes. The determinant is unchanged up to a unit since $X$ is invertible on $S$. Thus the new pairing too is perfect on $M$, and compatible with $V'$. In particular both groups are supersingular.

## 6. Realization by principally polarized abelian varieties

We include the realization argument to avoid a surjectivity assumption about families of Dieudonné modules. Use the covariant module (1) of [V] throughout, so isogenies act by inclusions of lattices. The compatibility with duality is the ordinary Dieudonné one: the dual operator adjoint to $V$ is $F$ up to semilinearity, giving $\langle Vx,Vy\rangle=p\theta\langle x,y\rangle$. The fixed coefficient twist in [V, §2] preserves these formulas. See [Pink, §§26 and 28](https://people.math.ethz.ch/~pink/ftp/FGS/CompleteNotes.pdf#page=68) and [Mondal–Reinecke, Theorem 5.3.3](https://www.math.purdue.edu/~mondalsh/papers/unipotent-homotopy-theory.pdf#page=59).

Let $E/k$ be a supersingular elliptic curve and $P$ the lattice of $E^g$ with product polarization, using $k=\overline{\mathbf F}_p$ as in §3. Such curves exist in every characteristic, for instance by the [Deuring–Eichler mass formula](https://amihatsch.github.io/ref/EC.pdf#page=67) for $p\ge5$; for $p=2,3$ take $y^2+y=x^3$ and $y^2=x^3-x$, respectively, both of trace zero over the prime field.

**Rational isometry.** In slope one-half all nondegenerate alternating forms satisfying the displayed compatibility are mutually isometric by maps commuting with $V$, for fixed height. Indeed $\Sigma=V^2/p$ admits a fixed basis in the rational space by Dieudonné–Manin, or by (5) after the conjugations of §5.2. Its fixed space is over $K_2=W(\mathbf F_{p^2})[1/p]$, with nondegenerate restricted pairing, and $V^2=p$ there. The form $(v,w)\mapsto\langle v,Vw\rangle$ on this space is nondegenerate skew-Hermitian for $\theta|_{K_2}$. Some $v$ has $\langle v,Vv\rangle\ne0$: otherwise apply the vanishing to $v+a w$ for all $a\in K_2$ and use the nontrivial conjugation to force the whole form to vanish. Split off the plane spanned by $v,Vv$, whose orthogonal complement is $V$-stable. Its nonzero pairing entry has trace zero. Any other such entry differs by a factor in $\mathbf Q_p^\times$. Replacing $v$ by $Vv$ multiplies that entry by $-p$; replacing it by $av$ multiplies it by the norm of $a$. The unramified quadratic norm contains all units, by the residue norm and the surjective residue trace on each successive unit quotient. Thus all planes are isometric, proving the assertion also at $p=2$.

By rational isometry place either of our self-dual lattices, denoted $M_*$, in $P[1/p]$. Choose $a$ large enough that

```math
P\subset P'=p^{-a}M_*\subset p^{-2a}P .
```

The inclusion is realized by a quotient $q:E^g\to Y$: take the subgroup of $E^g[p^{2a}]$ corresponding in covariant theory to $p^{2a}P'/p^{2a}P$. Indeed factoring multiplication by $p^{2a}$ through this quotient gives exactly the displayed intermediate lattice. As unpolarized modules $P'$ and $M_*$ are isomorphic.

For the product polarization $\lambda_0$, the rational homomorphism

```math
\lambda=(q^{-1})^\vee\,p^{2a}\lambda_0\,q^{-1}
```

has only $p$-power denominators. On $P'$ its associated form is the old rational pairing multiplied by $p^{2a}$, which is perfect since $M_*$ is self-dual. Therefore $\lambda$ is integral on the $p$-divisible group. It is an honest homomorphism of abelian varieties: if $p^b\lambda$ is integral, its restriction to $Y[p^b]$ vanishes by that integral $p$-divisible map, so it factors through multiplication by $p^b$. Hence $\lambda$ is a symmetric isogeny, and is a polarization since its pullback is one, by [Moonen, Proposition 11.25(ii)](https://www.math.ru.nl/~bmoonen/BookAV/PolWp.pdf#page=11). Its degree is a power of $p$ by the pullback identity, and prime to $p$ by perfection. It is principal.

## 7. Descent and the curve conclusion

Both polarized varieties, their quotient maps and all the needed finite algebraic data descend to a common finite field after enlargement. In particular, an isomorphism of the buds of order $L-1$ exists there: by (10) and (2) there is one over the algebraic closure, and it involves only finitely many coordinates. Nonisomorphism of the two $p$-divisible groups holds over the algebraic closure itself by (11).

An abelian variety in our construction cannot be a product of positive-dimensional abelian varieties: any factor would be supersingular and contribute at least one to the $a$-number. Thus for $g=2,3$ the [Oort–Ueno theorem](https://ir.cwi.nl/pub/27912) gives smooth genus-$g$ curves with those polarized Jacobians. Indeed the reducible compact-type case would give a product from its positive-genus components. Enlarge the common field $k$ further to define the curves and the identifications and to obtain one rational point on each.

For a finite commutative $k$-algebra $R$, write $I=\operatorname{rad}R$. The projection $R\to R/I$ has a unique $k$-algebra section, functorial in $R$, because $R/I$ is finite étale over $k$. Thus the point group of each Jacobian splits naturally into its points over $R/I$ and its formal points on $I$. The former are identified on the two sides by the quotient maps from $E^g$: a $p$-isogeny of supersingular varieties is an isomorphism on points over all finite fields, since it is bijective on geometric points and equivariant. For the latter groups, (1) lets us use the same bud isomorphism at once on all $I$.

Finally rank, degree and the Jacobian coordinates identify $K_0$ over each local factor with $\mathbf Z^2\oplus J(R_{\rm loc})$, naturally for maps of local factors. The chosen rational point splits degree. This description, including its lambda-ring structure and its extension to products, is justified in [*One infinitesimal test*, §7](universal-infinitesimal-probes-and-newton-inversion.md). Thus we obtain the claimed natural lambda-ring isomorphisms on (1). At length $L+1$ the two specified pullbacks distinguish the pair by [V, Corollary B], since their geometric $p$-divisible groups differ. This proves all parts of the theorem.
