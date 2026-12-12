# Two groups of order $p^3$: the same first variation, different prices

**中文导读。** 取任意奇素数 $p$。两个非交换的 $p^3$ 阶群，逐腿切成矩阵时连奇异值都一样，复表示的次数也完全相同。对应的全球张量价格在零点有相同右导数。可是对每个 $\lambda\ge1$，等边价格都能分开它们。差异只在 $p$ 处，别处不能抵消。证明不用求出真正的最优度量：一侧用两个截断变量强迫下界，另一侧用权为 $1,1,2$ 的三个变量试出上界，再用严格凸性把它们分开。末节给出群阶 $27$ 时只需整数乘幂的证书。

*Internal research note. The price is the fixed-star functional, not a claim about every planar spectral functional. No priority claim is made.*

## 1. Comparison

Let $p$ be an odd prime. Use the groups
$$
\begin{aligned}
 H&=\langle x,y,z\mid x^p=y^p=z^p=1,\ z\text{ central},\ yx=xyz\rangle,\\
 M&=\langle x,y\mid x^{p^2}=y^p=1,\ yxy^{-1}=x^{1+p}\rangle.
\end{aligned}
$$
The normal forms $x^iy^jz^k$ and $x^iy^j$ are unique: these are semidirect products with the displayed action of $y$ on the abelian subgroup of index $p$. They both have order $n=p^3$; the first has exponent $p$ since $p\mid\binom p2$, and the second has exponent $p^2$.

Put $T_G=\sum_{abc=1}e_a\otimes e_b\otimes e_c$ in the group bases. The unit equilateral price at a place of $\mathbb Q$ and its global excess are
$$
\begin{aligned}
 \Phi_v(G;\lambda)&=\inf_{g_i}\left\{
 \lambda\log F_v((g_1\otimes g_2\otimes g_3)T_G)
 +\frac12\sum_{i=1}^3\log\sum_j s_j(g_i^{-1})^{2\lambda}
 \right\},\\
 E_\lambda(G)&=\sum_v\big(\Phi_v(G;\lambda)-\tfrac32\log n\big).
\end{aligned}                                                           \tag{1}
$$
Here $\lambda>0$, $g_i$ are invertible over the algebraic closure of the completion, $F_v$ is the Euclidean norm at infinity and the coordinate maximum norm elsewhere, and $s_j$ are singular values or Smith-factor absolute values with $|p|_p=1/p$. Use natural logarithms and set $E_0=0$.

**Theorem.** Each of the three nontrivial bipartitions of the displayed three legs has flattening rank $n$ for both groups over any field, complex singular values all $\sqrt n$, and finite Smith absolute values all one. The Plancherel distributions agree up to relabelling. In particular
$$
 E'_{0^+}(H)=E'_{0^+}(M)=\left(2-\frac1{2p}\right)\log p .
$$
Nevertheless, at every $\lambda\ge1$,
$$
 0<\Phi_p(M;\lambda)-\Phi_p(H;\lambda)=E_\lambda(M)-E_\lambda(H).        \tag{2}
$$
The assertion about cuts concerns these ordinary flattenings, without any supplementary markings or restrictions.

For the common data, the rows of a flattening have disjoint supports of size $n$ with unit entries. Each group has derived subgroup and centre of order $p$. It has $p^2$ linear characters, and $p-1$ other irreducible characters of degree $p$. Indeed in an irreducible representation the weight spaces of the abelian subgroup of index $p$ are transitively permuted by $y$. A fixed weight yields a one-dimensional representation by diagonalizing $y$; on an orbit of size $p$ one weight vector and its translates span the representation. Now use the sum of squares of degrees. The first variation in [Plancherel entropy and Sylow subgroups, Theorem 1](plancherel-and-sylow.md) is
$$
        \tfrac12\log n+\tfrac12\sum_\rho(d_\rho^2/n)\log d_\rho ,
$$
giving the stated slope. The same note, §§1–2, gives $\Phi_\infty=\tfrac32\log n+\lambda\log n$ and $\Phi_\ell=\tfrac32\log n$ at every prime $\ell\ne p$. Thus the equality in (2) is exact at every positive parameter. We give the local estimates directly below.

## 2. A top-coefficient lower bound

For $m\ge2$ define
$$
 Z_m(w)=\sum_{j=0}^{m-1}e^{-wj},\qquad
 F_m(w)=\tfrac12\big((m-1)w+3\log Z_m(w)\big).
$$
The function $F_m$ is strictly convex: its second derivative is $3/2$ times the variance for the probabilities proportional to $e^{-wj}$. Its unique minimum is at $w=\omega_m>0$, where the mean is $(m-1)/3$. There
$$
             F_m(\omega_m)=\tfrac32 h(P_m),\qquad
 P_m(j)=e^{-\omega_m j}/Z_m(\omega_m)
$$
with $h$ denoting entropy.

We use tensors as trilinear forms on three lists of inputs. A change of rows in the price changes the corresponding list by the same linear combinations. Integral changes of determinant a unit on the initial lists do not affect the finite price. On ordered group monomials we may replace the identity coefficient of a product of three inputs by the coefficient of the last monomial: multiply the last input on the right by the inverse of that group element. We may also replace each ordered group power by the corresponding power of the group element minus one. The change between these bases is integral triangular with diagonal one, so the last coefficient is unchanged.

**Lemma 1.** Suppose the reduction of an integral trilinear form has three copies of the same input list indexed by
$$
                  (i,j),\qquad 0\le i<m,\quad 0\le j<r .
$$
Assign mutually distinct additive weights $D(i,j)=\alpha i+\beta j$ with $\alpha,\beta>0$. Suppose every triple above total weight $D(m-1,r-1)$ has zero coefficient in the reduction, and every triple summing componentwise to $(m-1,r-1)$ has nonzero coefficient there. Then the finite equilateral price at every positive parameter is at least
$$
                 F_m(\omega_m)+F_r(\omega_r).                         \tag{3}
$$

**Proof.** In each leg write the trial change, up to a final isometry, as an integral change with integral inverse followed by row expansions of log sizes $u_j$. Arrange rows in decreasing order of expansion. Over the residue field put the changed input list into echelon form, in row order, using the lowest weight present as the pivot of each row after elimination of earlier pivots. This uses only unit scalings and additions of earlier rows to later ones. Lift those operations integrally. After the expansions they are still isometries, since an earlier row has at least as large an expansion. The pivot labels permute the original list. Every triple of pivots summing to $(m-1,r-1)$ still gives a unit: replacing any leading term by a higher one vanishes in the reduction.

By [Pebody, Theorem 4](https://arxiv.org/pdf/1608.05740#page=3), decreasing probability vectors on $\{0,\ldots,m-1\}$ of total mean $m-1$ admit a coupling of three entries of constant sum $m-1$. Apply this to three copies of $P_m$, and independently use $P_r$ on the second coordinate. Thus the surviving triples carry a probability law with marginals $P_m\otimes P_r$ up to permutations. This uses the integer-length statement, not a primality hypothesis on $m$ or $r$.

On each leg with marginal $\pi$, the penalty is
$$
 \tfrac12\log \sum_j e^{-2\lambda u_j}\ge
              \tfrac12h(\pi)-\lambda\sum_j\pi_j u_j.
$$
The log norm of the changed tensor is at least the expectation of the sum of the three expansions on the surviving triples. Adding proves (3). $\square$

In $M$ write $X=x-1$, $Y=y-1$ and take the coefficient of $X^{p^2-1}Y^{p-1}$. In characteristic $p$ we have
$$
          X^{p^2}=Y^p=0,\qquad
          YX=XY+X^p(1+X)(1+Y).
$$
In reordering, every correction to ordinary commutation strictly increases weight for $D(i,j)=pi+j$. Indeed commuting $Y$ past a polynomial in $X$ uses the substitution $X\mapsto X+X^p(1+X)$, and in the extra term without $Y$ the gain of at least $p(p-1)$ in weight exceeds the loss of one. The monomials are a basis and the weights are distinct. Hence every triple of componentwise top sum contributes coefficient one, and larger total weights give zero. Lemma 1 proves
$$
                      \Phi_p(M;\lambda)\ge
                      F_{p^2}(\omega_{p^2})+F_p(\omega_p).              \tag{4}
$$

## 3. A weighted upper bound

**Lemma 2.** For $u>0$ with $(p-1)u\le\lambda\log p$ one has
$$
                    \Phi_p(H;\lambda)\le 2F_p(u)+F_p(2u).              \tag{5}
$$

**Proof.** Use $X=x-1,\ Y=y-1,\ Z=z-1$, the ordered monomials $X^iY^jZ^k$, and the top coefficient, now over $\mathbb Z_p$. Give a monomial weight $i+j+2k$, with top weight $D_*=4(p-1)$. Expand a row of weight $D$ by a scalar of absolute value $\exp(uD/(2\lambda))$, using limits of smaller parameters when necessary.

A coefficient of the top term in a product of incoming weight $D$ has valuation at least
$$
                    (D-D_*)/(2(p-1)).                                  \tag{6}
$$
In fact
$$
         YX=XY+(1+X)(1+Y)Z,\qquad Z\text{ central}.
$$
Reordering by this rule never decreases weight and terminates by counting inversions among the $Y,X$ letters. In reducing $X^p,Y^p,Z^p$ the loss of weight is at most $2(p-1)$ and a factor of $p$ is gained each time by the binomial theorem. All final contributions therefore satisfy (6), including after summation.

The hypothesis on $u$ and integrality for $D\le D_*$ show that the log norm costs at most $uD_*/(2\lambda)$. The inverse Smith sums on each leg are $Z_p(u)^2Z_p(2u)$. Substitution in (1) proves (5). $\square$

## 4. Strict separation

**Lemma 3.** Put $x=\omega_{p^2}$, $y=\omega_p$, $z=px$, and $u=\min(y,z/2)$. Then
$$
          2F_p(u)+F_p(2u)< F_{p^2}(x)+F_p(y),\qquad
                       (p-1)u<\log p.                                  \tag{7}
$$

**Proof.** Splitting into two base-$p$ digits gives $F_{p^2}(w)=F_p(w)+F_p(pw)$. Differentiating at $x$ shows $x<y<z$. We will use a quantitative form of strict convexity. On the positive axis $F_p''$ is decreasing. Indeed
$$
          F_p''(w)=\tfrac38
          \left(\frac1{\sinh^2(w/2)}-\frac{p^2}{\sinh^2(pw/2)}\right).
$$
Its derivative has the claimed sign because $t^3\cosh t/\sinh^3t$ decreases for $t>0$: taking its log derivative reduces this to
$$
   t(3+2\sinh^2 t)-3\sinh t\cosh t>0.
$$
The left side starts at zero and has derivative $4\sinh t\,(t\cosh t-\sinh t)>0$.

First suppose $y\ge z/2$. Put $\theta=(y-u)/(y-x)$. For $p\ge5$ it is at most $p/(2(p-1))\le5/8$ since $y<px$. For $p=3$ it is at most $2/3$: in fact
$$
              x>2\log(10/9),\qquad y<5\log(10/9).
$$
To check these inequalities the signs of $\sum_{i=0}^{m-1}(3i-m+1)(9/10)^{ki}$ at $(m,k)=(9,2),(3,5)$ are respectively positive and negative (numerators $949696068178756,-147962396$ over $10^{k(m-1)}$). Hence $y<5x/2$ there. Now
$$
 F_p(y-d)-F_p(y)=d^2\int_0^1(1-t) F_p''(y-td)\,dt,\qquad 0\le d<y.
$$
It follows that $F_p(u)-F_p(y)\le\theta^2(F_p(x)-F_p(y))$. Since $2\theta^2<1$ we get $2F_p(u)<F_p(x)+F_p(y)$.

If $y<z/2$, we simply have $u=y$. Then $2F_p(u)<F_p(x)+F_p(y)$ and $F_p(2u)<F_p(z)$. Thus taking $u=\min(y,z/2)$ works in both cases.

The mean $(p^2-1)/3$ at $x$ is smaller than the mean $1/(e^x-1)$ of the untruncated geometric law. Therefore
$$
       (p-1)u\le \tfrac12p(p-1)x
       <\tfrac12p(p-1)\log(1+3/(p^2-1)).
$$
For $p\ge5$ this is less than $3/2<\log p$. At $p=3$ it is $3\log(11/8)<\log 3$. $\square$

Combining (4), (5) and (7) proves (2), without requiring an exact optimizer for either finite price.

## 5. An integer check at order 27

Use the decreasing probability lists $a/39$ and $b/39$, where
$$
       a=(20,12,7),\qquad b=(9,7,6,4,4,3,2,2,2).
$$
Their means are $2/3$ and $8/3$ respectively. In Lemma 1 one may use these instead of the Gibbs laws; the lower bound becomes $L=3(h(a/39)+h(b/39))/2$. In Lemma 2 take $u=\log(10/7)$, admissible already at $\lambda=1$, and call the upper bound $U$. Then
$$
 \exp(26(L-U))=
 \frac{39^{78}\,7^{104}\,(10^8)^{39}}
 {(\prod_i a_i^{a_i})(\prod_j b_j^{b_j})\,
         10^{104}(219^2\cdot17301)^{39}}
                >\frac{109}{100}.
$$
Indeed $Z_3(u)=219/100$ and $Z_3(2u)=17301/10000$. Here is an exact check:

```python
from math import prod
a = [20,12,7]
b = [9,7,6,4,4,3,2,2,2]
assert [sum(c) for c in (a,b)] == [39,39]
assert [sum(i*t for i,t in enumerate(c)) for c in (a,b)] == [26,104]
A = 39**78 * 7**104 * 10**(8*39)
B = prod(j**j for j in a+b) * 10**104 * (219**2 * 17301)**39
assert 100*A > 109*B
```

Thus even the global excess gap at order 27 is greater than $\log(109/100)/26$ at every $\lambda\ge1$.
