# One adelic number distinguishes finite abelian addition tables

**中文导读。** 对有限阿贝尔群 $G$，把 $i+j+k=0$ 的格子标成一，其他格子标成零。普通的每一道割秩都只知道群的阶；无穷位也分不出来。这里固定单位等边三角形，给长文中的改度量价格取同一个小参数。只知道群阶的上界和**一个全球余量**，就能恢复每个循环素幂因子。核心不是分解矩阵，而是证明在所有三腿混合换基中，傅里叶矩阵的整三角分解的确找到了最优的度量。后半另算出任意参数下逐位冻结的精确公式。

*Research draft. The prices in this note are the explicit fixed-star model of [S], not a uniqueness assertion about a planar spectral system. No priority or external verification is claimed.*

## 1. Statement

Write $G$ additively, $n=|G|\ge2$, and put
$$
 T_G=\sum_{i+j+k=0}e_i\otimes e_j\otimes e_k .
$$
Every nontrivial flattening has rank $n$ over every field, since its rows have disjoint nonempty supports. Thus the [ordinary Gaussian cut formula](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6494-L6516) gives identical values at all placements for groups of the same order. Even $G$ and the threefold diagonal of size $n$ are indistinguishable by these ordinary cuts.

Use the unit equilateral triangle. Write $F_v$ for the Euclidean tensor norm at infinity and the coordinate maximum at a prime. For $\lambda>0$ put
$$
 \Phi_v(T;\lambda)=\inf_{g_1,g_2,g_3}\left\{
 \lambda\log F_v((\bigotimes_i g_i)T)
 +\frac12\sum_i\log\sum_j s_j(g_i^{-1})^{2\lambda}\right\}.
 \tag{1}
$$
The three maps are invertible over $\mathbb C$ or $\overline{\mathbb Q}_p$; $s_j$ are singular values or absolute Smith factors, with $|p|_p=1/p$. We use natural logarithms. The data are rational and there is one copy of each place. Equivalently extend to a totally imaginary number field and take the normalized weighted sum. The common geometric value is $H=\tfrac32\log n$. Define
$$
 \mathcal E_\lambda(G)=\sum_{v}(\Phi_v(T_G;\lambda)-H).
$$

**Theorem 1 (single observation).** Fix an integer $N\ge2$. Among all finite abelian groups of order $2\le n\le N$, the number $\mathcal E_{1/(4N)}(G)$ determines $G$ up to isomorphism, without separately giving $n$. Only one real number is used, not a list of values indexed by the bad primes. It is understood as an exact value. An explicit separation bound is given in §4.

At any prime $p$ the Taylor germ at $0^+$ alone distinguishes the $p$-primary factors once the order is known. Theorem 2 in §5 gives the complete price curve. Theorem 1 does not require that extension.

**Inputs.** We use the local optimality criterion and flagged product lemma from [S, §§3–4], the critical metric equations there at infinity, and Pebody's theorem [P]. No global slope conjecture or adelic comparison theorem is needed. The common complex spectral and cut values alone would not give the conclusion.

The three reductions of $T_G$ at infinity have normalized Gram matrix $I/n$. Since $F_\infty(T_G)=n$, [S, (6)] gives
$$
 \Phi_\infty=H+\lambda\log n .
$$
The claimed geometric value also follows by the zero-parameter limit in [S, §2], or ordinary Fourier equivalence to a diagonal over $\mathbb C$. At $p\nmid n$ the character-table transformation and its inverse are integral after adjoining roots of unity. It gives a diagonal tensor with unit coefficients, so $\Phi_p=H$. Addition tables take direct products of groups to grouped tensor products, up to permutation of the bases. Prices therefore add by [S]. It remains to understand the cyclic factors of order $p^a$ at $p$.

## 2. Flagged tests for three elementary tables

Recall the criterion of [S]. Diagonalize the maps from the three trial norms back to the starting norms by isometries, with lengths $s_j$. The desired residual probabilities in each leg are proportional to $s_j^{2\lambda}$. Form a reference flag with smallest probabilities first, taking prefixes at strict jumps only. Normalize the transformed tensor to norm one and reduce. The trial tuple is optimal if in **every** adapted basis the remaining support carries a probability distribution with those marginals. We call this balance. A product of balanced tensors is balanced with the product probabilities, ordering by their products and merging ties. Real lengths can be used by value-group extension or limits, as in [S, §4].

Our tensor coordinates will be values of a trilinear form on three ordered lists of polynomials. With probabilities decreasing in degree, an adapted change on the tensor corresponds to replacing each **input** polynomial by a polynomial of the same degree plus lower terms, allowing nonzero diagonal rescalings.

For $m\ge2$ define
$$
 Z_m(w)=\sum_{j=0}^{m-1}e^{-wj},\qquad
 P_{m,w}(j)=e^{-wj}/Z_m(w),\qquad
 \mu_m(w)=-(\log Z_m)'(w).
$$
Write $\omega_m$ for the unique positive $w$ with $\mu_m(w)=(m-1)/3$, and put $\omega_1=0$. The mean is strictly decreasing by the variance identity. We record three tests.

1. The table supported on $i+j+k=m-1$ with nonzero coefficients there, and no entries of lower total degree, is balanced for any **strictly decreasing** common marginal of mean $(m-1)/3$. Indeed the indicated entries survive every adapted change, and [Pebody, Theorem 4](https://arxiv.org/pdf/1608.05740#page=3) supplies a coupling with that constant sum.
2. A split diagonal with all coefficients nonzero admits uniform marginals in every basis. This follows from the sum lemma of [S] on lines. Alternatively, the determinant of the matrix pencil in one leg is a product of independent linear forms. For any weights, its least-weight monomial, breaking ties by a fixed term order, costs at most the sum of the first-leg weights by the nonzero determinant of their coefficient matrix. In a contributing determinant term the other legs each occur once in each coordinate. Thus some supported cell has total weight at most the sum of the uniform mean weights. Separation proves the assertion.
3. In characteristic $p$ take the algebra $k^{\mathbb F_p}$ of functions, with basis $\binom{u}{j}$, $0\le j<p$, and form $\sum_{u\in\mathbb F_p}f(u)g(u)h(u)$. It is balanced for $P_{p,w}$ whenever $0\le w\le\omega_p$. It is split and the output sum annihilates degrees below $p-1$ but not degree $p-1$. Hence the first two tests apply. To interpolate, from a strictly decreasing geometric probability vector subtract its last entry from every entry and renormalize. The ratio to $p-1-j$ is decreasing for $j<p-1$, being proportional to the tail average of successive drops. The resulting mean is at most $(p-2)/3$, the mean for weights $p-1-j$. Subtracting a suitable smaller constant therefore reaches mean $(p-1)/3$. Mix this law with the uniform one. At $w=0$ use test 2 alone.

The same interpolation below uses this elementary observation: for $w>w'\ge0$, subtract from $P_{m,w}$ the largest possible multiple of $P_{m,w'}$ keeping every entry nonnegative. After normalization the remainder has mean at most $(m-2)/3$. Indeed its weights are proportional to
$$
 e^{-w' j}\left(e^{-(w-w')j}-e^{-(w-w')(m-1)}\right);
$$
use the same tail averages. A decreasing ratio gives the mean bound by pairing terms in the cross-multiplied inequality.

## 3. The Fourier calculation near zero

Fix $q=p^a$, a primitive $q$th root $\zeta$, and $v(p)=1$. Define
$$
 f_j(X)=\prod_{u=0}^{j-1}(X-\zeta^u),\qquad
 B(j)=v(f_j(\zeta^j)),\qquad 0\le j<q .
$$
The Newton basis is related to the monomials by an integral unipotent matrix. For the Fourier factorization by Gaussian binomials compare [Ophir–de Shalit, §4.3](https://arxiv.org/pdf/1607.03670#page=8). Here are all the facts needed. We have
$$
 \begin{aligned}
 B(j)&=\sum_{t=1}^j v(1-\zeta^t)
      =\frac{j}{p^{a-1}(p-1)}
         +\sum_{l=1}^{a-1}p^{l-a}\lfloor j/p^l\rfloor,\\
 B(j)&=\sum_{i=0}^{a-1}j_i b_i,\qquad
 b_i=p^{i-a}\left(i+\frac p{p-1}\right),\qquad j=\sum_i j_i p^i .
 \end{aligned}
 \tag{2}
$$
Indeed $v(1-\zeta^t)=p^{v_p(t)}/\varphi(q)$ by the cyclotomic norm, and summation gives (2). In particular $b_{i+1}-p b_i=p^{i+1-a}$ and $(p-1)\sum_i b_i=B(q-1)=a$.

In each leg take the integral basis change to $f_j$, then multiply row $j$ by $1/f_j(\zeta^j)$. For $0\le u<q$ set
$$
 V_{ju}=\frac{f_j(\zeta^u)}{f_j(\zeta^j)}
       ={u\brack j}_{\zeta},\qquad
 \bar V_{ju}=\binom uj\bmod p=\prod_i\binom{u_i}{j_i}\bmod p .
 \tag{3}
$$
The product expression for the Gaussian binomial gives the first identity, with zero for $j>u$. Its polynomial recursion gives integrality and specialization at $\zeta=1$ in the residue field; the digit identity follows by expanding $(1+z)^u$ there. Fourier inversion therefore makes the transformed tensor
$$
 q^{-1}\sum_{u=0}^{q-1}V_{\cdot u}^{\otimes3}.
$$
It has norm exactly $p^a$, since the reduced matrix is invertible. The normalized reduction is the grouped product of $a$ copies of test 3. The lengths back to the original norms are $p^{-B(j)}$, whose probability law factors digitwise. Thus whenever $2\lambda b_{a-1}\log p\le\omega_p$ these metrics are globally minimizing over the three local legs, even allowing nondiagonal changes. We obtain
$$
 \Phi_p(T_{C_q};\lambda)
    =\lambda a\log p+\frac32\sum_{i=0}^{a-1}
        \log Z_p(2\lambda b_i\log p).
 \tag{4}
$$
Factorization of the Fourier matrix alone gives only an upper bound here. The flag criterion, not the existence of a Smith decomposition, supplies equality.

## 4. Recovering the group from a single global number

Fix $N\ge n$ and $\lambda=1/(4N)$. For $p\mid n$ put $d_p=v_p(n)$ and $D_p=\varphi(p^{d_p})$. Every exponent $a$ in the $p$-primary decomposition satisfies $a\le d_p$ and $p d_p\le p^{d_p}\le N$. Hence
$$
 2\lambda b_{a-1}\log p
 \le \frac{\log p}{2p(p-1)}<\frac{\log 2}{p}<\omega_p .
$$
For the last inequality, in the geometric distribution at $(\log2)/p$ each pair of opposite entries has ratio less than two, so the mean is greater than $(p-1)/3$. Formula (4) applies.

For each cyclic factor $p^a$ include its $a$ numbers $b_i$ from (2) in a multiset $\mathcal B_p$. All $D_p b$ are positive integers. Set
$$
 Q_p(X)=\prod_{b\in\mathcal B_p}(1+X^{D_p b}+\cdots+X^{(p-1)D_p b}),
 \quad z_p=p^{-1/(2ND_p)} .
$$
Its degree is $D_p d_p$ and $Q_p(1)=p^{d_p}$. Summing (4), including the prime-to-$p$ factors and infinity, gives the exact formula
$$
 \mathcal E_\lambda(G)=(2\lambda-\tfrac32)\log n+
             \tfrac32\log\prod_{p\mid n}Q_p(z_p).
 \tag{5}
$$

An expansion of the product has only monomials $\prod_{p\mid n}p^{-r_p}$ with $0\le r_p\le d_p/(2N)<1/2$ and denominators dividing $2ND_p$. These distinct monomials are linearly independent over $\mathbb Q$. Indeed take a common denominator $L$ and adjoin the positive $L$th roots of the primes to $\mathbb Q(\zeta_L)$. Each monomial is an eigenvector of the relative Galois group. If two characters coincided their ratio would belong to the cyclotomic field. Being real in an abelian extension, that ratio would have only real conjugates. Its $L$th power is rational, so its square would be rational. Unique factorization would give $2(r_p-r'_p)\in\mathbb Z$ at every prime, which forces equality. Distinct eigencharacters give independence.

Here is how to read even the order, following an observation of a second reader. Exponentiate two thirds of (5). Each monomial, including the order prefactor, has the form
$$
   \frac1n\prod_{p\le N}p^{\delta_p},\qquad
   \delta_p=\frac{d_p}{3N}-r_p ,
$$
where absent primes have both terms zero. Since $d_p\le N/2$, all the offsets lie in $[-1/12,1/6]$. The same character argument, taking a common denominator across all candidate orders, proves linear independence for the distinct offset vectors. All coefficients are positive. The largest offset at prime $p$ is exactly $d_p/(3N)$, attained by the constant terms. This recovers $n$ from the unique expansion.

With the order in hand, (5) consequently determines the whole original expansion. Extracting monomials supported on a single prime recovers $Q_p$, since every other constant term is one. Its least positive exponent and that coefficient give the least integer $D_p b$ and its multiplicity. Divide out the indicated factors and repeat. Finally the largest $b$ in $\mathcal B_p$ is
$$
                   \frac{a-1}{p}+\frac1{p-1}
$$
for the largest remaining cyclic exponent $a$. Its multiplicity counts exactly those factors. Remove their full digit lists and repeat. This proves Theorem 1.

For a deliberately crude precision estimate put
$$
        M=\prod_{p\le N}\left(6N\varphi(p^{\lfloor\log_p N\rfloor})\right).
$$
Take two distinct answers of orders $n,n'$ and set $X=\exp(2\mathcal E_\lambda/3)$ for each. Multiplying $X-X'$ by $(nn')^2$ gives a nonzero algebraic integer of degree at most $M$: all prime exponents become nonnegative and the respective denominators divide the factors of $M$. Every conjugate of $X$ has modulus at most $n^{1/(3N)}<2$ by the positive expansion, and similarly for $X'$. Thus the conjugates of the scaled difference have modulus at most $4N^4$. The norm bound and the real mean-value theorem for $\tfrac32\log X$ give a separation of global numbers of at least
$$
             \frac{3}{4N^4}(4N^4)^{1-M}.
$$
This does not promise an efficient inverse algorithm. For the Taylor-germ observation it suffices to evaluate the germ at a sufficiently small common $1/(4N)$, using (4).

## 5. The whole price curve

Set $F_m(w)=\tfrac12((m-1)w+3\log Z_m(w))$. For a cyclic factor of order $q=p^a$ let $u_i=2\lambda b_i\log p$, with $b_i$ from (2).

**Theorem 2 (digit formula).** Take the first $s\in\{0,\ldots,a-1\}$ for which $p u_s\ge\omega_{p^{a-s-1}}$, and set
$$
 L=p^s,\qquad m=p^{a-s}=ph,\qquad
 w=\min(u_s,\omega_m).
$$
Then
$$
 \boxed{\displaystyle
 \Phi_p(T_{C_q};\lambda)=\sum_{i<s} F_p(u_i)+F_m(w).}
 \tag{6}
$$
In particular, the first change of formula on increasing $\lambda$ occurs when $u_{a-1}=\omega_p$. The final plateau occurs when $u_0\ge\omega_q$, and its value is $\tfrac32 h(P_{q,\omega_q})$, with $h(\cdot)$ here denoting Shannon entropy. For $a=1$ this is the [single-prime computation](cyclic-triples-zh.md).

Here are useful strict bounds. For every $b\ge2$, $\omega_b\le\log2$: for $b\ge4$ the geometric mean at $\log2$ is less than one, and $b=2,3$ are immediate. For $h\ge2$ the digit identity
$$
 \mu_{ph}(t)=\mu_p(t)+p\mu_h(pt)
$$
and $\omega_h/p\le(\log2)/p<\omega_p$ give
$$
                    \omega_h/p<\omega_{ph}<\omega_p.
 \tag{7}
$$
For $h=1$ the first inequality still holds, the second becomes equality. Thus $w\ge\omega_h/p$, and if $s>0$ then $p u_{s-1}<w$, since $p u_{s-1}<\omega_m$ and $p u_{s-1}<u_s$. Each $u_i$ with $i<s$ is below $\omega_p$.

Define a scale $R(j)$ for $0\le j<q$ by
$$
 R(l+bL)=B(l)+b\,w/(2\lambda\log p),\qquad
                 0\le l<L,\quad 0\le b<m .
 \tag{8}
$$
Both $R$ and $D=B-R$ are nonnegative and superadditive for sums below $q$. Indeed their digit weights are nonnegative and the cost of a carry in each is nonnegative by (2), (7) and (8). A carry into the $s$th digit when $s>0$ is strictly costly for $R$. The values of $R(j)$ strictly increase with $j$.

Use the cyclic algebra $X^q=1$ and read the coefficient of $X^{q-1}$ in a product of three inputs; this just permutes one original leg. It is also the coefficient of $f_{q-1}$. Scale the polynomial inputs to
$$
 E_j=f_j/\gamma_j,\qquad v(\gamma_j)=R(j).
$$
Choose $\gamma_j$ multiplicatively in the base-$p$ digits, with $\gamma_{l+bL}=\gamma_l\gamma_L^b$. As before real lengths can be taken in an extended value group with unchanged infimum. We show that the $E_j$ give an integral algebra whose residual top-coefficient tensor is balanced. It follows that the transformed norm is $p^{R(q-1)}$: integrality gives the upper bound and the product $1\cdot1\cdot E_{q-1}$ attains it. The lengths back are $p^{-R(j)}$, since the unscaled basis change is integral unipotent. Substitution then gives (6).

## 6. Multiplication and the residual algebra

The Newton basis satisfies
$$
 f_i f_j=\sum_{r=0}^{\min(i,j)}
   {i\brack r}_\zeta {j\brack r}_\zeta f_r(\zeta^r) f_{i+j-r},
 \tag{9}
$$
where $f_0=1$ and all terms $f_k$ with $k\ge q$ vanish in the algebra. For example prove the identity before specialization by induction on $i$: multiplication by $X-\zeta^i$ gives the recurrence $c(i+1,j,r)=c(i,j,r)+(\zeta^{i+j-r+1}-\zeta^i)c(i,j,r-1)$, and the Gaussian binomial products satisfy it. Only factorials of indices below $q$ enter denominators.

For $i+j-r<q$, the valuation of the corresponding scaled coefficient is
$$
 \begin{aligned}
 &[D(i)+D(j)-D(i-r)-D(j-r)-D(r)]\\
 &\qquad+[R(i+j-r)-R(i-r)-R(j-r)-R(r)].
 \end{aligned}
 \tag{10}
$$
Indeed $v({i\brack r}_\zeta)=B(i)-B(i-r)-B(r)$. Both brackets in (10) are nonnegative, and the first is at least $D(r)$. This proves integrality.

Write $e_j$ for the residual basis, and use the output taking the $e_{q-1}$ coefficient. It splits as a product of two top-coefficient outputs for the following two subalgebras.

* The low basis $e_l$, $0\le l<L$, is closed: an output beyond it would require a strict carry into digit $s$. Evaluation at $\zeta^u$, $0\le u<L$, identifies the low algebra with functions of $s$ base-$p$ digits. Indeed (3) gives a nonsingular matrix up to unit row factors; higher indices vanish at these points. In those coordinates its output is a nonzero multiple of summation, since the sum of $\binom{x}{j}$ over $x\in\mathbb F_p$ vanishes for $j<p-1$, not for $j=p-1$. Its tensor is therefore a product of test 3, up to diagonal factors. When $L=1$ this algebra is just the base field.
* Put $y_b=e_{bL}$, $0\le b<m$. These span the high algebra. In a product with an input divisible in index by $L$, any $r$ not divisible by $L$ gives a strict carry into digit $s$ on adding $i-r$ to $r$ (or use $j$). Thus only multiples of $L$ in (9) survive and $e_{bL}e_l=e_{bL+l}$. This proves the tensor product splitting. Products $y_b y_c$ have degree at most $b+c$ in these indices, with leading coefficient one when $b+c<m$, by the chosen scales.

For $w<u_s$ one has $D(L)>0$. All positive multiples of $L$ in (9) then disappear by (10), so the high algebra is $k[y]/y^m$ with $y_b=y^b$, over the residue field $k$. In that case $w=\omega_m$, and test 1 gives balance.

For $w=u_s$ and $h>1$, let $z=y_p$. Then
$$
 z^h=0,\qquad y_{bp+l}=z^b y_l\quad(0\le b<h,\ 0\le l<p).
 \tag{11}
$$
Indeed $D(pL)>0$ whereas $D(j)=0$ below $pL$. In a product with index $pL$ the first bracket in (10) is strictly positive for every $r>0$, so only the leading term can remain. The quotient by $z$ has the $p$-point function table of test 3, with output the top low coefficient, up to diagonal rescaling: evaluate at the $p$ roots $\zeta^{uL}$, $0\le u<p$, using (3); higher indices are zero there. If $h=1$ the high algebra itself has this description.

## 7. The mixed breakpoint

It remains to check the high tensor for $w=u_s\in[\omega_h/p,\omega_m]$. The case $h=1$ is test 3. Suppose $h>1$. Its degree-$m-1$ face is present in every adapted basis by monicity, and there are no lower entries. Thus by test 1 we have all strictly decreasing common marginals of mean $(m-1)/3$.

There is a second accessible marginal, $P_{m,w'}$ with $w'=\omega_h/p$. To prove this one must not assume that lower-degree basis changes respect the powers of $z$. Instead rescale each of the three input lists by
$$
                 y_{bp+l}\longmapsto t^{-b}y_{bp+l}.
$$
Multiply the resulting tensor by $t^{h-1}$ and pass to $t=0$. By (11) terms with the sum of the three $b$'s greater than $h-1$ already vanish; the limit is the product of the table for sum $h-1$ in those indices and the $p$-point function table on the low indices. Tests 1 and 3 and the product lemma give balance for
$$
             P_{h,\omega_h}(b)P_{p,w'}(l)=P_{m,w'}(bp+l).
$$
Here $w'<\omega_p$ by (7).

Balance of the limit implies balance of the original tensor, since these diagonal maps preserve the flags. Explicitly, for positive rational probabilities in this order, [S, §3] realizes balance as semistability after tensoring a power with fixed prefix volumes. Semistability is open by nonvanishing of an invariant. All nonzero $t$ give isomorphic flagged data, up to scalar: a flag-preserving map scales each prefix volume, and a general linear map is scalar times a special linear map over the algebraic closure. Thus balance holds before specialization. For real probabilities approximate the balanced limit by rational probabilities in its finite support-polytope intersection as in [S]. Here $w'>0$, so there is no tie on the high leg and the strict order can be retained. Pass to the limit in the original support polytopes.

Now $P_{m,w}$ has mean at least $(m-1)/3$. If $w>w'$, subtracting the maximal multiple of $P_{m,w'}$ leaves mean at most $(m-2)/3$ after normalization, by §2. An intermediate multiple gives the desired mean exactly. The remaining law is strictly decreasing: the subtracted relative proportion increases with the index. Convex combination gives balance for $P_{m,w}$ in every adapted basis. This proves the remaining high case. Combining the two algebras by [S] proves (6), including the endpoints.

As each of the successive free tails is linear in its digit weights, $F_{ph}(v)=F_p(v)+F_h(pv)$. The formulas therefore agree at every transition. In particular the initial regime (4) ends precisely at $u_{a-1}=\omega_p$: before it all costs split digitwise, and just after it the last term is frozen while the others still vary. Its second derivative drops there since $(\log Z_p)''$ is a positive variance. On the last plateau, Gibbs gives the stated entropy. These are breaks in a particular price curve, not singularities of the ordinary Gaussian functional.

## Sources

- [S] [Deterministic adelic prices on a fixed metric star](fixed-star.md), especially §§2–4. The flag product argument there uses the invariant lifting method of [S. Barez](https://hexagonmath.org/pdf/2612.01299v1#page=4).
- [P] L. Pebody, [Proof of a Conjecture of Kleinberg–Sawin–Speyer](https://arxiv.org/pdf/1608.05740#page=3), Theorem 4.
- A. Ophir and E. de Shalit, [q-binomials and non-continuity of the p-adic Fourier transform](https://arxiv.org/pdf/1607.03670#page=8), §4.3.
