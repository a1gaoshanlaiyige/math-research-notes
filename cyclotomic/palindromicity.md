# When is a cyclotomic coordinator polynomial palindromic?

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 以全体 $m$ 次单位根作为可选步长，按最短步数给圆分整数分层。增长级数的分子是回文多项式，当且仅当 $m$ 至多含两个不同的奇素因子。特别地，$105$ 阶的分子不是回文的。证明只比较词球与格点球计数的前两项，不假设两种球相等。三个奇素数带来的障碍可以在一张只用三种标记的表上看出。

## 1. The two questions

Let $m\ge2$, $\zeta_m=\exp(2\pi i/m)$, $M_m=\{\zeta_m^j:0\le j<m\}$ and $L_m=\mathbb Z[\zeta_m]$. For $a\in L_m$ let $\ell_m(a)$ be the least number of members of $M_m$ summing to $a$, with repetitions allowed and $\ell_m(0)=0$. In particular, **negative steps are not added when $m$ is odd**. All lengths are finite: the steps generate the lattice, and the negative of any step is the sum of the other steps.

Write $r=\varphi(m)$ and define the coordinator polynomial $h_m$ by

$$
 \sum_{k\ge0} S_m(k) z^k=\frac{h_m(z)}{(1-z)^r},
 \qquad S_m(k)=\#\{a\in L_m:\ell_m(a)=k\}.
$$

Let $C_m=\operatorname{conv}(M_m)$ in the $r$-dimensional space $L_m\otimes_{\mathbb Z}\mathbb R$, not in the complex plane. It contains zero in its interior, since the steps span and have sum zero. Call it reflexive if all vertices of the polar $C_m^\circ=\{u:u(v)\le1\text{ for all }v\in M_m\}$ are in the dual lattice.

**Theorem.** For every $m\ge2$ the following are equivalent:

1. $h_m$ is palindromic, with no degree specified in advance.
2. $C_m$ is reflexive.
3. At most two distinct odd primes divide $m$.

In the positive cases the degree is $r$. In all other cases there is a facet of even lattice height and

$$
                     2h_m'(1)-r h_m(1)\ \ge\ m.                 \tag{1}
$$

**Scope.** The numbering here refers to Beck and Hoşten [BH]. Their Conjecture 1 (attributed to Parker) has two parts: reduction to the squarefree part and a palindromicity assertion there. The first is their Theorem 2 and remains true. Their Theorem 3 gives the positive cases in the theorem above. Their own Conjecture 4 is the specific assertion that $h_{105}$ is **not** palindromic. The theorem proves that assertion and specifies exactly where the general palindromicity assertion fails. It does not compute all coefficients of $h_{105}$ or decide normality of $C_{105}$.

## 2. A one-sided comparison is enough

Put $W(k)=\sum_{j=0}^k S_m(j)$, $E(k)=\#(kC_m\cap L_m)$ and $h=h_m$. The series of $W$ is $h(z)/(1-z)^{r+1}$. Its numerator is a polynomial: this is the Hilbert series of the standard graded semigroup algebra on $(0,1)$ and $(v,1)$ for $v\in M_m$. Indeed the degree-$k$ basis counts distinct sums of at most $k$ steps, and the group generated has rank $r+1$. Apply the Hilbert–Serre theorem.

Multiplication by $M_m$ acts freely on nonzero elements and preserves length. Thus $S_m(k)$ is divisible by $m$ for $k>0$, and

$$
                    h(z)\equiv (1-z)^r\pmod m.                \tag{2}
$$

If $h$ is palindromic, its leading coefficient is $h(0)=1$. Reducing modulo any prime dividing $m$ now forces $\deg h=r$. In particular palindromicity would imply $2h'(1)=r h(1)$.

For a facet $F$ use its primitive outward normal $u_F\in L_m^\vee$ and write $u_F=b_F$ on $F$, with $b_F$ a positive integer. Let $A_F$ be the $(r-1)$-volume in the affine lattice of $F$, measured so a fundamental parallelepiped has volume one. Use the same convention for $V=\operatorname{vol}(C_m)$ in the full lattice. The case $m=2$ is the segment $[-1,1]$ with $h=1+z$; assume $r\ge2$ below. Decomposing into pyramids and applying Ehrhart reciprocity give

$$
 rV=\sum_F b_F A_F,\qquad
 E(k)=Vk^r+\frac12\sum_F A_F\,k^{r-1}+O(k^{r-2}).
$$

For the second identity, count boundary lattice points facet by facet to leading order, then subtract the interior count from the full count using reciprocity.

There is a fixed integer $c$ such that

$$
                    E(k-c)\le W(k)\le E(k)\qquad(k\ge c).
$$

In fact, round down the nonnegative coefficients of a representation of a lattice point in $(k-c)C_m$ with coefficient sum $k-c$. The residual lattice point belongs to the fixed bounded set $\sum_{v\in M_m}[0,1]v$. Choose $c$ to bound the lengths of all lattice points in that set. The upper bound is immediate since $0\in C_m$.

Writing $h(z)=\sum_j h_j z^j$, expand for large $k$:

$$
 W(k)=\sum_j h_j\binom{k+r-j}{r}
 =\frac{h(1)}{r!}k^r+
 \frac{(r+1)h(1)/2-h'(1)}{(r-1)!}k^{r-1}+O(k^{r-2}).
$$

The sandwich gives $h(1)=r!V$. For the next coefficient use **only** $W(k)\le E(k)$, obtaining

$$
  2h'(1)-r h(1)\ \ge\
  (r-1)!\sum_F (b_F-1)A_F.                                   \tag{3}
$$

All summands are nonnegative. If $h$ is palindromic, each $b_F=1$, precisely reflexivity since the corresponding polar vertex is $u_F/b_F$. If one $b_F>1$, all $m$ of its translates under the multiplicative action are distinct. Otherwise a nonidentity root would fix a nonzero supporting functional, whereas multiplication by that root minus the identity is invertible. The facet volumes and heights are unchanged, and $(r-1)!A_F$ is a positive integer by lattice triangulation. This proves (1) whenever reflexivity fails.

## 3. The lattice in the array description

For $n=\operatorname{rad}(m)$ and $D=m/n$, the lattice $L_m$ is the direct sum of $\zeta_m^i L_n$, $0\le i<D$. Group powers by their residue modulo $D$ and use $\varphi(m)/\varphi(n)=D$ for independence. The steps are the union of the corresponding copies of $M_n$, so lengths add across the summands. Consequently

$$
             h_m=h_n^D,\qquad C_m^\circ=(C_n^\circ)^D          \tag{4}
$$

in the direct-sum coordinates. It suffices to construct the obstruction for squarefree orders.

For squarefree $n$, label each step by a cell $s=(s_p)_{p\mid n}$ with $0\le s_p<p$; the step is $\prod_{p\mid n}\zeta_p^{s_p}$. The values $A(s)$ of a functional have sum zero along every coordinate line. Conversely these are the only conditions, **also over the integers**. Indeed, omitting the last index on each axis leaves $\prod_{p\mid n}(p-1)$ steps spanning the lattice by the separate prime relations. Thus they are a lattice basis. The omitted entries are uniquely recovered by the line sums, successively in the number of omitted indices.

It follows that the polar in these coordinates consists of the arrays

$$
     w(s)=1-A(s)\ge0,\qquad
     \sum_{s_p=0}^{p-1} w(s)=p
        \quad\text{on each line parallel to axis }p.             \tag{5}
$$

This is the constant-line-sum description of [BH, Theorem 18]. What matters here is not just a correspondence of faces: the basis argument shows that $w$ is integral precisely for a dual lattice point, and the least positive integer clearing its denominators is the same as for the functional.

## 4. A face with a parity obstruction

Take any three distinct odd primes $p_1<p_2<p_3$. On each axis distinguish one index labelled $0$, and label equal halves of the others $+$ and $-$. Call a cell forbidden if its labels are

- $000$, or
- one $0$ and two equal nonzero signs, in any order.

We show that the equations $w(s)=0$ on the forbidden cells cut out a nonempty face of (5) containing no rational point of odd common denominator. We will also arrange $w\le2$ for one point of the face.

**Why odd denominators fail.** Modulo two, the forbidden indicator is

$$
 1+\#\{\text{nonzero labels}\}
   +\#\{\text{pairs of opposite nonzero signs}\}.               \tag{6}
$$

Check by the number of nonzero labels: with three signs the last count is either zero or two. Each term on the right, expanded as a sum of indicators, ignores at least one axis. Its sum against any integral array with the prescribed line sums is therefore the same as against the constant array $1$, modulo two. The number of forbidden cells is odd, namely $1+2\sum_{j<k} m_jm_k$ with $m_j=(p_j-1)/2$. Thus an integral array cannot vanish there. If $a$ is an odd common denominator, apply the same argument to $aw$ and the constant array $a$.

**Why the face is nonempty.** Under uniform sampling of cells, the labels are independent with zero probabilities $x_i=1/p_i$ and each sign of probability $(1-x_i)/2$. We change their joint law without changing any two-label marginal. The new masses are as follows:

- Triple zero has mass zero.
- Exactly $i,j$ zero has total mass $x_i x_j$, split equally between the two remaining signs.
- Only $i$ zero has total mass $B_i=x_i(1-x_j-x_k)$, split equally between the two opposite-sign choices. Here and below $\{i,j,k\}=\{1,2,3\}$.
- On triples $\sigma\in\{-1,1\}^3$, put mass

$$
  \frac18\left(T+\sum_i B_i\sigma_j\sigma_k\right),
  \qquad T=1-\sum_i x_i+\sum_{j<k}x_jx_k.                     \tag{7}
$$

The masses sum to one. The zero events are pairwise independent with the prescribed probabilities. Simultaneous sign reversal preserves the law; for each pair $j,k$ the signed product has expectation zero, since (7) contributes $B_i$ and the case of just one zero at $i$ contributes $-B_i$. Together these facts give all the required pair marginals.

Take $w$ on each cell to be the ratio of its label triple's new mass to its original mass. Keeping pair marginals is exactly the line-sum condition, and the forbidden weights vanish. To check the bounds $0\le w\le2$, first note that the nonzero weights with two or one zero labels are respectively

$$
             \frac1{1-x_k},\qquad
             \frac{2(1-x_j-x_k)}{(1-x_j)(1-x_k)}.
$$

For the triples without zero labels, the numerators in (7), before division by eight, are either $T+\sum B_i$ or

$$
 T+B_i-B_j-B_k
 =1-2(x_j+x_k)+x_i(x_j+x_k)+3x_jx_k\ \ge\ 2/15,
$$

using that the larger of $x_j,x_k$ is at most $1/3$ and the smaller at most $1/5$. The maximum $T+\sum B_i=1-\sum_{j<k} x_jx_k$ is at most $2\prod_i(1-x_i)$: the difference is

$$
      1-2\sum_i x_i+3\sum_{j<k}x_jx_k-2x_1x_2x_3\ \ge\ 6/105 .
$$

It is decreasing in each coordinate on the box bounded above by $(1/3,1/5,1/7)$, where the lower bound is attained. This proves the claim.

**Additional primes.** We now have $-1\le A=1-w\le1$, with $A=1$ on the indicated cells. For an additional prime $s$, append an axis with slices

$$
              A,\quad -A/(s-1),\quad\ldots,\quad -A/(s-1).
$$

All lines still sum to zero and the same bounds hold. This works even for $s=2$. Iterate, retaining the prescribed cells in the first slice on each new axis. They define a nonempty face of the new polar, since each is an equality in a defining inequality. Restriction to the original three axes rules out every point of odd common denominator on that face. A nonempty face of a polytope has a vertex, and that vertex must have even denominator. By (4) the same holds for all prime powers in $m$. The corresponding facet has even height by primitivity. This proves that condition 2 implies condition 3.

## 5. The positive cases

For completeness, here is a direct argument for the known positive cases. Work first at squarefree order with two odd prime factors $p,q$. If there is also a factor $2$, it simply adds the negatives of all steps. Write a lattice point by an integral $p$-by-$q$ coefficient table $f$. All real representatives of that point are

$$
                        f_{ij}+b_i+c_j.
$$

Indeed row and column constants lie in the kernel and their space has the required dimension $p+q-1$. The gauge of the polytope is the minimum sum of entries subject to nonnegativity for odd order, or the minimum sum of absolute values without a sign constraint for even order.

Given a minimizing pair $b,c$, replace $b_i$ by $\lfloor b_i+t\rfloor$ and $c_j$ by $-\lfloor -c_j+t\rfloor$ for the **same** uniform $t\in[0,1)$. Each new entry is an adjacent integer rounding of the old one with the correct mean. Nonnegativity is preserved when required. Absolute value is affine between adjacent integers, so in either problem the expected cost is unchanged. Thus there is an integral minimizer. With just one odd prime the kernel consists of a single constant shift and the same rounding applies. Order two is immediate.

Hence the gauge equals the step length on lattice points, and by (4) and additivity of the free-sum gauge this remains true at arbitrary prime powers. In particular it is integer-valued there. This forces $b_F=1$ on each facet: a primitive normal takes value one on some lattice vector, and adding a sufficiently large positive multiple of a lattice point in the relative interior of the facet puts the vector inside the cone on that facet. There the gauge is the normal divided by $b_F$.

Consequently the interior lattice points of $kC_m$ are exactly the lattice points of $(k-1)C_m$ for positive integers $k$, and $E(k)=W(k)$. Ehrhart reciprocity in generating-function form gives

$$
       \frac{z h_m(z)}{(1-z)^{r+1}}
       =(-1)^{r+1}\frac{h_m(1/z)}{(1-1/z)^{r+1}},
$$

which is the claimed palindromicity. This completes the proof.

## Sources and distinction from earlier results

- **[BH]** M. Beck and S. Hoşten, [*Cyclotomic polytopes and growth series of cyclotomic lattices*](https://arxiv.org/pdf/math/0508136), Math. Res. Lett. 13 (2006), 607–622. Page references here are to the preprint: definition on p. 1, Conjecture 1 and Theorems 2–3 on p. 2, Theorem 18 on pp. 10–11, Conjecture 4 on p. 13 and the discussion on p. 14. The latter reports S. Sullivant's nonreflexivity computation for $105$ and explains the implication **if** normality holds. Inequality (3) avoids this additional hypothesis.
- M. G. Parker, *Conjectures on the size of constellations constructed from direct sums of PSK kernels*, LNCS 1719 (1999), 420–429. The general conjecture above is quoted in the formulation and numbering of [BH], not as a numbered statement of Parker's original article.
- G. Cornelissen, D. Hokken and B. Ringeling, [*The asymptotic Mahler measure of Gaussian periods*](https://doi.org/10.1112/plms.70198), Proc. Lond. Math. Soc. 133 (2026), e70198, [Remark 4.1.12](https://arxiv.org/pdf/2507.09303#page=18). For the distinction between combinatorial duality and lattice polarity raised there, §3 explicitly identifies the lattice for the normalization (5). No software computation of a polar or its vertices is needed.
