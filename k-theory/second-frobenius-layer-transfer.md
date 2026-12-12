# One finite flat transfer at the second Frobenius layer

> **中文导读。** 在特征 $p$ 下，第二层的常规坐标盘要走到 $p^2$ 次，才能直接看见最后一位。若保留全部换底而再允许一次有限平坦推前，两端只须根理想的 $5p-2$ 次幂为零；反过来，任何秩都不能低于 $3p-1$。因此最薄尺度是线性的。关键困难出现在恰好 $p$ 个标记时：给循环词贴上互异标签的常用分母被 $p$ 整除。本文改为规定相邻两条边收缩后的值；唯一不能平均的情形，用幂等矩阵做插值。本文为研究稿，未经同行评议。

## 1. The cutoff

Let $k$ be any finite field of prime characteristic $p\ge5$. At thickness D, use all finite commutative $k$-algebras A with $I_A^D=0$, where $I_A$ denotes the radical. For each smooth commutative formal Lie group G of finite dimension use the groups $G[I_A]$ and all pullbacks. In the **second layer** $p<D\le p^2$, the additive natural maps are the maps on $M/V^2 M$ commuting with $W(k)$ and V, where M is the module of typical curves. An additional transfer for one finite free map $A\to B$ is called sufficient if, for every pair of such formal groups, the maps respecting that transfer are exactly those commuting also with the Cartier operator F. Both rings must satisfy the thickness bound. For formal Jacobians these are tests on relative $K_0$ with the ordinary finite flat direct image.

**Theorem 1.** The least sufficient thickness in this layer, allowing arbitrary rank, satisfies

```math
3p-1\ \le\ D_{p,2}\ \le\ 5p-2 . \tag{1}
```

The upper bound uses one map of rank $4p^2-1$, defined already over the prime field, between local rings with unchanged residue field.

The lower bound is [Jordan-chain obstruction, Theorem 1](jordan-chain-obstruction.md); it applies as soon as a transfer adds any information. In particular the order of growth in (1) is exact. We do not assert the optimal leading constant. The construction is not monogenic. The earlier [common-denominator construction](a-common-denominator-for-transfer-tests.md) gives a monogenic upper bound of order $(p^2\log p)^{2/3}$ in this layer.

We use the setup and transfer criterion of [One finite flat transfer, §§1–2](finite-flat-transfer-and-nonliftable-rings.md). For a square matrix X, let $S_j(X)$ be the Witt coordinates of the sum of the Teichmüller lifts of its formal characteristic roots, indexed from zero. In particular

```math
S_1(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p},
```

as an integral polynomial evaluated **after** carrying out the division. For sufficiency we need just one $x\in I_B$ whose multiplication matrix X satisfies

```math
S_1(X)^p\ne0,\qquad S_j(X)^p=0\quad(j\ge2). \tag{2}
```

The rest of the proof, up to this last application, is a calculation with polynomials.

## 2. A trace to be realized

Put $L=p^2,\ h=2p-1,\ c=2p-1$. The two occurrences of $2p-1$ have different roles: h bounds the lengths of jumps, and c counts available labels. We recall the following output of [Cyclic Frobenius and the trigonometric moment curve, Theorem A](cyclic-frobenius-moment-curve.md).

There are scalars $\gamma_S$ for subsets of the cyclically ordered L sites, invariant under rotation, with these properties:

1. They vanish if $|S|>p$ or if h consecutive sites are unmarked.
2. If J is an interval of at least h sites and $S\cap J=\varnothing$, then

```math
\sum_{U\subseteq J}\gamma_{S\cup U}=0. \tag{3}
```

3. For p marks with successive spacings all p, the value is 1.

Indeed take the functional on words of length L in $a,v$ from that proof, with v at the marked sites. It kills $(v)^{p+1}$, $a^h$, and $(a+v)^h$, the last giving (3). In the cyclic sum of p-fold repetitions of mixed words of length p, only the orbit with one v in the short word can contribute. Its value is nonzero, so we normalize to 1. For a cyclic list of positive spacings of sum L write $\gamma(j_1,\ldots,j_d)$ for this value; it is zero if some $j_i>h$.

Take $h$ generic $c\times c$ matrices $Q_1,\ldots,Q_h$ of **commuting** variables. Each entry of $Q_j$ has weight j and ordinary degree one. Put

```math
Q(z)=\sum_{j=1}^h Q_j z^j,\qquad
             \sum_{s\ge0}H_s z^s=(1-Q(z))^{-1}.
```

Let A be the polynomial ring over k on these entries, modulo

* all monomials of weight $>L$ or ordinary degree $>p$;
* the entries of $H_s$ for $h<s\le L$.

It is finite local with $I_A^{p+1}=0$.

**Proposition 2.** In A one has $\operatorname{tr}(Q_p^p)\ne0$.

Here and below we may pass to an algebraic closure to **test** nonvanishing. No extension of the field in the construction is necessary. The rest of §§2–5 proves the proposition.

### The simple-cycle prescription

Represent an entry $(Q_j)_{ab}$ by a directed edge from label a to label b, of length j. For a monomial of weight L and ordinary degree $d<p$, give it value zero unless its multiset of edges forms a single simple directed cycle: all d labels are distinct before returning, allowing a loop for $d=1$. On a cycle with successive edge lengths $j_1,\ldots,j_d$, give the value

```math
\frac{\gamma(j_1,\ldots,j_d)}{(c)_d},
            \qquad (c)_d=c(c-1)\cdots(c-d+1). \tag{4}
```

Every displayed denominator here is invertible, since $c\equiv-1\bmod p$. This is the labeling of [Square-root thickness, §5](square-root-thickness-for-one-finite-flat-transfer.md).

It will help to allow **blocks**: an edge may carry any nonempty ordered list of jumps, and we read the lists in order around the cycle when evaluating the numerator. The denominator counts edges, not jumps. The following contraction works on any $2\le d<p$ such edges. If one edge has head t and another has tail t, summing over t gives exactly the prescription with these two edges replaced by a single one, with their lists concatenated in traversal order. Indeed, a simple cycle on the remaining $d-1$ labels has $c-d+1$ ways to insert the new label. A nonsimple configuration cannot become simple by this insertion.

At $d=p$, $(c)_p=0$ in k. It would not suffice to work only with distinct labels even if we could divide: $\operatorname{tr}(Q_p^p)=(\operatorname{tr}Q_p)^p$ in characteristic p. What we need from degree p is the **contraction property** itself, with the answer evaluated by (4) at degree $p-1$. We construct this extension in two parts.

## 3. Prescribing contractions with distinct slots

Fix a tuple of p lengths $j_i$ between 1 and h, of sum L, first treating the slots $i=0,\ldots,p-1$ as distinct. Introduce vectors of formal variables $u_i,v_i$, with components indexed by $t=0,\ldots,c-1$. A labeled tuple of edges is identified with the monomial

```math
\prod_i u_i(a_i)v_i(b_i);
```

these monomials are a basis of the space of polynomials of degree one in each of the $2p$ separate vectors. Contracting $i\to j$ corresponds to inserting

```math
R_{ij}=\sum_t v_i(t)u_j(t),\quad i\ne j.
```

On all multiples of this polynomial in our space, prescribe a linear functional by merging the two slots and using (4), retaining $j_i,j_j$ in the merged list.

**Compatibility lemma.** The prescriptions extend simultaneously to a linear functional on the whole multilinear space.

Give each variable in slot i and component t the weight $4it-t^2$, adding the same sufficiently large constant to all weights so they are positive, and break ties by any monomial order. The leading monomial of $R_{ij}$ is $v_i(i+j)u_j(i+j)$, since the total weight is uniquely largest at $t=i+j$. These leading monomials are pairwise coprime. This is also true if the diagonal pairs $i=j$ are included.

In a fixed multilinear component, all dependencies among multiples of the off-diagonal $R_{ij}$ are generated by the two ways of writing a multiple of $R_{ij}R_{kl}$. Here is the elementary argument. In a dependency take the largest leading monomial of the summands. Two different leading terms contributing to it have product dividing it, by coprimality. Subtract a suitable multiple of the pair dependency to remove one occurrence of that monomial, creating only smaller terms apart from the matched one. Combining identical summands and iterating proves the assertion. The steps respect each separate vector degree. This argument also shows, in any multidegree, that the leading term of a nonzero member of the ideal is divisible by a designated leading monomial: remove cancellations down to its actual leading term.

A pair dependency in the multilinear component uses distinct heads and distinct tails. If the two joins form a chain of three edges or two disjoint chains, either order of merging gives precisely the same expression by the lower-degree contraction rule, with the same cyclic reading of all the original lengths. If the two joins make a closed two-cycle, the first merger leaves a loop and at least one other edge. Both prescriptions then give zero. This proves compatibility. Extend linearly on any vector-space complement.

**Nonconstant lengths.** If the tuple is not constant, the subgroup permuting equal-length slots has order $\prod_j n_j!$ with every $n_j<p$. Average the extension over this subgroup. The prescribed values are unchanged since the rules for merges are equivariant under relabeling the slots. The averaged functional now takes the same value on all labeled tuples defining a given commutative monomial. Taking one such choice per multiset of nonconstant lengths does the job.

## 4. The constant tuple and interpolation by idempotents

If all lengths coincide they are p, and averaging is not available. Use a single generic matrix X of size c. For degrees $1\le d<p$ define $D_d$ on monomials in its entries by $1/(c)_d$ on simple directed cycles and zero otherwise. Put $D_0=0$ on constants and let D denote the sum on polynomials of degree less than p. By the same contraction count,

```math
D_d\big((X^2)_{ab}M\big)=D_{d-1}(X_{ab}M)
        \quad(2\le d<p,\ \deg M=d-2,\ M\ {\rm homogeneous}). \tag{5}
```

We will extend D to degree p so that (5) still holds. The right-hand side at $d=p$ is exactly our prescribed merge, because every one of the p original jumps has length p and the regular value of $\gamma$ is 1.

**Interpolation lemma.** Over the algebraic closure of k, D on degrees less than p is a linear combination of evaluations at idempotent matrices.

It suffices by finite-dimensional duality to show that D kills each polynomial f of degree $d<p$ vanishing on all idempotents. We prove inductively that f is a sum of multiples of the entries of $X^2-X$, with each multiplier of degree at most $d-2$. In degree zero this is immediate. For positive d let $f_d$ be the leading homogeneous part.

Consider independent columns $u_i$ and rows $v_i$ for $0\le i<d$. On tuples with $v_i u_j=0$ for $i\ne j$ and $v_i u_i\ne0$, the matrices

```math
B_i=u_i v_i/(v_i u_i)
```

are pairwise orthogonal rank-one idempotents. Every subset sum is idempotent. Taking the alternating sum of f at all subset sums shows that the full polarization

```math
[t_0\cdots t_{d-1}]\,
                     f_d\Big(\sum_i t_i u_i v_i\Big) \tag{6}
```

vanishes there. Indeed lower degrees disappear, and the denominators can be cleared by multilinearity.

The ideal of off-diagonal pairings $R_{ij}=v_i u_j$ is radical and its open part where all diagonal pairings are nonzero is dense. For completeness, by the leading-term argument in §3 the initial ideal is generated by the indicated pairwise coprime squarefree monomials. A nonzero normal remainder cannot have any power in this ideal of relations, since its leading monomial to any power still avoids those generators. Nor can multiplication by the product of diagonal pairings put it in the ideal: their leading monomials are coprime to every off-diagonal one. Thus the assertion follows, or equivalently the Nullstellensatz applied on that open set gives membership of (6) in the off-diagonal ideal.

Expression (6) is multilinear in all the separate vectors. In its expression as a sum of multiples of $v_i u_j$, retain just that multidegree. Replace each pair $u_i(a)v_i(b)$ in each monomial by $X_{ab}$, linearly. On (6) this gives $d! f_d(X)$; each term with a pairing gives a multiple of an entry of $X^2$. Therefore, since $d<p$, we can write

```math
f_d=\sum_{a,b} (X^2)_{ab} g_{ab},
                    \qquad \deg g_{ab}=d-2
```

with homogeneous multipliers (for $d=1$ the right side is empty). Subtract $\sum_{a,b}(X^2-X)_{ab}g_{ab}$ and use induction. This proves the assertion on f and hence the interpolation lemma by (5).

Apply the same combination of idempotent evaluations also in degree p. Then (5) continues to hold there. In particular

```math
D_p(\operatorname{tr}X^p)=D_1(\operatorname{tr}X)=1. \tag{7}
```

Taking $X=Q_p$ gives exactly the missing constant-tuple part of the degree-p prescription. No assertion about polynomial identities of degree p on the idempotent locus was required.

## 5. The inverse-series relations

Combine §§2–4 into a functional on the polynomial ring that is zero outside weight L or above ordinary degree p. It remains to check the entries of $H_s$, $h<s\le L$, times any monomial of complementary weight. Let the monomial have b edges. If $b\ge p$ the answer is zero. In an entry $(H_s)_{\alpha\beta}$, every contributing path from $\alpha$ to $\beta$ has at least two edges since $s>h$. Merge all edges of this path into one block, summing the internal labels. The first merger uses the degree-p contraction when needed; all later mergers use (4).

The result is zero unless the complement closes this block to a simple cycle on $b+1$ labels (when $b=0$, this means $\alpha=\beta$). If so the contribution of any subdivision into admissible lengths is the cyclic coefficient of the corresponding marked sites divided by $(c)_{b+1}$. We may assume $b\le p-2$, or every path is too long. The interval of $s-1\ge h$ internal sites can be marked arbitrarily: terms with a gap above h or more than p marks have coefficient zero. Thus precisely (3) makes the sum vanish. This argument also covers $s=L$, with one fixed endpoint on the circle. The two monomial cutoffs vanish by definition.

The functional therefore descends to A after scalar extension. Its value on $\operatorname{tr}(Q_p^p)$ is one by (7). This proves Proposition 2.

## 6. The free map

Use the construction of [Square-root thickness, §6](square-root-thickness-for-one-finite-flat-transfer.md). Over A take the module $M_0$ with polynomial presentation matrix

```math
x^h(1-Q(1/x)).
```

Its columns give relations on c generators, and the identity leading coefficient gives a free A-basis of the $hc$ vectors $x^i e_j$, $0\le i<h$. Write X for the action of x. Since $(1-Q(z))^{-1}$ is a polynomial of degree at most h, multiplying the presentation matrix by the reversed inverse with the same bound gives $x^{2h}$ times the identity. Hence $X^{2h}=0$. Block companion elimination gives

```math
\det(1-zX)=\det(1-Q(z)).
```

Indeed eliminating the first $h-1$ block rows with unit pivots leaves the indicated last block.

The Witt polynomial $S_1(X)$ has weight p. Its degree-one part in the entries of the Q's is $\operatorname{tr}Q_p$: over the rationals take the linear term in the coefficient of $z^p$ in $-\log\det(1-Q(z))$; the correction $(\operatorname{tr}X)^p/p$ has degree p. This calculation takes place before imposing any relations or reducing modulo p. All other terms disappear on taking the p-th power in A. Thus

```math
S_1(X)^p=(\operatorname{tr}Q_p)^p
                             =\operatorname{tr}(Q_p^p)\ne0 .
```

The last equality of traces before the nonvanishing follows by grouping closed walks into orbits of rotation. For $j\ge2$ the weight $p^{j+1}$ gives $S_j(X)^p=0$.

Finally use

```math
C=A[x]/x^{2h},\qquad B=C\ltimes M_0 ,
```

where $M_0$ is a square-zero ideal. This B is finite free of rank $(c+2)h=4p^2-1$, local with residue k. The matrix of multiplication by x on B adds a nilpotent shift on C, leaving all the Witt coordinates unchanged. We have $I_C^{p+2h}=0$, since $I_A^{p+1}=0$. Moreover $I_C^{p+2h-1}M_0=0$: the only term to check is $I_A^p X^{2h-1} M_0$, and $X^h M_0\subset I_A M_0$ by the presentation. Since $M_0$ is square-zero, $I_B^{p+2h}=0$ and $p+2h=5p-2\le p^2$. Criterion (2) proves (1).

The obstruction at the first noninvertible factorial was a problem of making a cyclic functional compatible with commutative monomials. The interpolation argument here addresses exactly degree p. It does not give a corresponding general lift through $p^2$ marks, as would be needed for the next layer.
