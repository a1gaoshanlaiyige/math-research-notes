# The positive first hole with two large primes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 上一份精确公式要求三个素数逐次拉开。这里证明：只要后两个素数都远大于最小素数，就不必再把它们彼此拉开，甚至可以只相差二。把原来的小表按两种方向各算一次，取较小者即可。关键是一次清理两个方向：绝大多数行与列的交叉区域不仅代价小，而且完全为空。

## 1. Statement

Write $C_m$ for the convex hull of the $m$th roots of unity in the real space of $\mathbb Z[\zeta_m]$. Let $\delta_m$ be the least integer $k\ge1$ such that some lattice point of $kC_m$ is not a sum of $k$ lattice points of $C_m$. Use $\infty$ if no such $k$ exists.

For three distinct odd primes $p,Q,R$, with both $Q,R\ge256p$, let $D(p;Q,R)$ be the value of the bounded rule of [S, §2], substituting $q=Q,r=R$ **regardless of their order**. This is just a definition by that short arithmetic recipe; we will not assume the theorem of [S] outside its stated range.

**Theorem.** Let $p<q<r$ be odd primes with $q\ge256p$. For all positive integers $a,b,c$,

$$
 \boxed{\displaystyle
 \delta_{p^a q^b r^c}=\min\{D(p;q,r),D(p;r,q)\}.}                 \tag{1}
$$

In particular if $p=3$ the answer is $\lceil4r/3\rceil+2q-8$. If $p\ge5$ and $q\ge p^2$, the two-layer version [S, (3)–(4)] suffices in both orientations. In all cases the number of arithmetic tests is absolutely bounded.

We prove a vanishing lemma also valid when both signs of each root are allowed. The formula (1) itself concerns only the positive model.

## 2. Tables and infinitesimal motions

Use axes $x,y,z$ of lengths $p,q,r$. A step is the product of the three corresponding roots. For a fixed lattice point, let $T$ be a real array of minimum cost $s=\sum |T_{xyz}|$ representing the point. In the positive model require $T\ge0$; in the signed model there is no sign restriction. Integral word cost is the corresponding minimum with integral entries. As recalled in [F, §§1–2]:

- Lattice points of the unit polytope are the steps and zero (signed steps if allowed). A degree-$k$ hole means $s\le k$ and integral cost $>k$.
- Over any abelian coefficient group the kernel of evaluation is the sum of the spaces of arrays missing one coordinate. The dual arrays are exactly those with zero sums on every coordinate line.
- On two axes, real and integral costs agree for lattice points. Raising prime exponents gives a direct sum of copies with additive costs of both kinds.

Choose $T$ at an extreme point of the compact convex set of optima. By linear programming duality there is a real zero-line-sum array $P$ with $P\le1$ in the positive case, $|P|\le1$ in the signed case, such that $PT=|T|$ entrywise. In particular on each line parallel to $x$ at least one entry of $T$ vanishes: otherwise the $p$ entries of $P$ there would all be $1$ in the positive model or all be $\pm1$ in the signed model, impossible since $p$ is odd.

Reduce $T$ modulo one. The kernel description gives phases

$$
 (T_{xyz})_x=A_y-B_z\quad\text{in }\ 
 \mathcal T=(\mathbb R/\mathbb Z)^p/\text{constants}.              \tag{2}
$$

Each $A_y$ is a column of the phase class of the $p$-by-$q$ slices; the class is taken modulo addition of row and column functions. The $-B_z$ play the same role with the other orientation.

Here is a rank property valid **simultaneously** in both orientations. In the $p$-by-$q$ table $A$, take the simple bipartite cycles, with alternating signs, whose pairings with $A$ vanish modulo one. Then their real span is the entire space of zero-row-sum, zero-column-sum tables. Indeed, otherwise take a real motion of $A$, not a row plus column function, annihilated by all these cycles. In each slice add a real row plus column function to this motion so that the adjusted motion vanishes wherever that slice of $T$ is zero. Such functions exist: on the graph of zero entries one may propagate them along a spanning forest, and each remaining constraint is consistent by the cycle condition. The resulting motion evaluates to zero and is nontrivial. Both sufficiently small directions are feasible with cost affine, contradicting extremality. Interchanging $y,z$ proves the other assertion.

If there is a strict gap between the real and integral costs, neither set of phases can be constant in $\mathcal T$: otherwise the two-dimensional slices in that orientation all evaluate to lattice points and can be rounded separately at no extra cost. At the first hole, including in a direct sum, every entry satisfies $|T_{xyz}|<1$, since otherwise we could subtract a step and obtain an earlier hole.

## 3. Simultaneous cleaning of two axes

**Lemma.** Suppose $q\ge256p$, $s\le5r$ and $|T|<1$ entrywise. After a common translation in (2), the numbers $m,n$ of nonzero $A_y,B_z$, respectively, satisfy

$$
                         m\le62.5,\qquad n\le62.5\,r/q .          \tag{3}
$$

If both phases are zero, the entire $x$-line of $T$ is zero.

**Proof.** Put $t_{yz}=\sum_x|T_{xyz}|$. Call $y$ good when its average of $t_{yz}$ over $z$ is at most $0.08$, and call $z$ good by the symmetric rule. The fractions of bad labels are both at most $\alpha=62.5/q$. Give $\mathcal T$ the quotient distance induced by the real $\ell^1$ norm. Translate a $y$ of least average to zero. Then the average distance of the $B_z$ from zero is at most $5/q$, and that of the $A_y$ is at most $10/q$ by the triangle inequality. For good labels we can thus take real lifts of norms at most $0.08+5/q$ and $0.08+10/q$, respectively.

On the real quotient by constants use the norm

$$
               \rho(v)=\frac1{p-1}\sum_{i<j}|v_i-v_j|.
$$

It dominates the oscillation (sum the gaps through each intermediate coordinate) and is at most $\sum_i|v_i-c|$ for any $c$. For good pairs write $u=A_y-B_z$ using our lifts, so $\operatorname{osc}(u)<0.18$. Let $E$ be the average of $\rho(u)$ on the good rectangle. Translating the two sets of good lifts by the same vector, we may assume

$$
                      \mathbb E_y\rho(A_y)+\mathbb E_z\rho(B_z)
                          \le 2E                                \tag{4}
$$

with averages restricted to good indices. Indeed subtract half the sum of the two means and apply Jensen. For independent draws and copies the inequality
$\mathbb E\rho(A-A')+\mathbb E\rho(B-B')\le2\mathbb E\rho(A-B)$ follows term by term from the scalar absolute-value inequality: the difference of right and left for two real laws is twice the integral of the squared difference of their distribution functions. This translation leaves $u$ unchanged.

On each good pair, denoting the $x$-line of the dual by $P$, we claim

$$
                 P\cdot u\ \ge\ \rho(u)-
                    \frac{2t_{yz}}{0.82}
                         \big(\rho(A_y)+\rho(B_z)\big).           \tag{5}
$$

In the signed case choose $j$ with $T_j=0$. Then $T_i\equiv u_i-u_j$ modulo one. Each disagreement with the direct real lift costs at least $0.82$ in $t_{yz}$ and loses at most twice the oscillation in comparing $P_i(u_i-u_j)$ with $|u_i-u_j|$. This proves (5). In the positive case put $U=1-P$, so $U\ge0$, $\sum U_i=p$, and $U_j>0$ implies $T_j=0$. Average the lower bound for $\sum_i(u_i-u_j)$ against the weights $U_j/p$: each negative difference again requires a wrap costing at least $0.82$. The left side of the average is $P\cdot u$.

In either convention $|P\cdot v|\le(p-1)\rho(v)$, since $P=1-U$ with $U\ge0$ of sum $p$ and $\sum_i|v_i-v_j|\le(p-1)\rho(v)$. The zero sums of $P$ in the $y,z$ directions bound the average of $P\cdot u$ from above by the contribution of the missing labels. For example fixing good $y$, the good-$z$ average of $P\cdot A_y$ is at most $(p-1)\alpha\rho(A_y)/(1-\alpha)$. Averaging (5), using the bound $0.08/(1-\alpha)$ for each conditional average of $t_{yz}$ on the good rectangle, and applying (4) gives

$$
                E\ \le\ \frac{2}{1-\alpha}
                     \left(\frac{0.16}{0.82}+(p-1)\alpha\right) E.
$$

The multiplier is less than one: use $\alpha\le62.5/(256\cdot3)$ and $(p-1)\alpha<62.5/256$. Thus $E=0$. All good labels have identical phase in (2), and translating that phase to zero gives (3). When both phases vanish the entries are congruent to each other modulo one and one is zero. The bound $|T|<1$ finishes the proof.

## 4. The positive price of a profile

Return to the positive model. Put

$$
      f(h)=h(1-h/p),\quad c_0=2f(1),\qquad
      \gamma=\begin{cases}
         2 & p=3,\\
         f(1)+f(2) & p\ge5.
      \end{cases}
$$

For $a\in\mathcal T$ put $e(a)=\#\{i<j:a_i\ne a_j\bmod1\}/p$. Every nonzero profile costs at least $f(1)$ in this statistic. Use (3). We have

$$
          s\ \ge\ r\sum_y e(A_y)+q\sum_z e(B_z)-2pmn .           \tag{6}
$$

Indeed fix a nonzero $A_y$ and sum over zero $B_z$. At each such pair,

$$
 p\sum_i T_i
 =\sum_{i<j}(T_i U_j+T_j U_i)
 =\sum_{i<j}\big(\{a_i-a_j\}U_j+\{a_j-a_i\}U_i\big),
 \qquad a=A_y ,
$$

where braces mean fractional parts. This uses $T_i\in[0,1)$ and $T_j=0$ when $U_j>0$. Summing the last expression formally over all $z$ gives $rp e(a)$ by the line sums of $U$. Each omitted $z$ costs at most $p(p-1)$ before division by $p$. Sum also in the opposite orientation, using disjoint strips. This gives (6).

The error can be made much smaller than the gap between the two relevant prices. From (3),
$2pmn\le(62.5p/q)(mr+nq)$. Therefore $s\le5r$ implies

$$
 m+nq/r\le\frac5{2/3-62.5/256}<12,
 \qquad  2pmn\le72pr/q\le0.28125r.                               \tag{7}
$$

**Profile dichotomy.** In either orientation with a strict cost gap, the profile sum is at least $c_0$. Either the phase class is that of two half-entries in distinct rows and distinct columns, or the sum is at least $\gamma$.

To prove this, work with $A$. There are at least two nonzero columns. Zero would contradict the strict gap. With just one, all integral cycles involving that column use two equal row phases there, so a nonconstant motion of its distinct phase groups would contradict §2. Three or more nonzero columns already cost $3f(1)\ge\gamma$.

With two nonzero columns first suppose both are spikes, i.e. single nonzero entries $\alpha,\beta$ modulo constants. At integral cycles the only nontrivial relations on these two parameters are $\alpha+\beta=0$ or $\alpha-\beta=0$ modulo one. Both are needed for full rank, so both entries equal $1/2$, in different rows (the same row allows only opposite signs). For $p\ge5$ a nonzero non-spike has $e\ge f(2)$: the largest pair count within phase groups of sizes at most $p-2$ is attained by sizes $p-2,2$. This proves the claim there.

For $p=3$ a non-spike has all three phases different and costs one. It remains to exclude a spike $\alpha$ in row $i$ paired with such a column $v$. Vary $\alpha$ and the two independent differences in $v$, keeping the other columns zero. Every nontrivial integral cycle relation is $v_j-v_k=\pm\alpha$ modulo one, and any relation on a pair involving $i$ must be $v_i-v_k=\alpha$: at row $i$ the two cycle entries have opposite signs. For the other pair at most one sign is possible, as $\alpha=1/2$ would permit only opposite pairs on the circle, of which three distinct points have at most one. Full rank thus requires relations on all three pairs. But the two involving $i$ would force the other phases of $v$ to coincide. This finishes the dichotomy.

## 5. Applying the two-cell rule in either direction

We record precisely which parts of [S] are used. With $Q,R\ge256p$ and arbitrary relative order:

1. **Realization.** Every retained list of [S, §2] gives an integer-degree hole at its stated ceiling. The proof of [S, §6] needs no further separation: the special slice sizes $t=(hQ-D)/p$ and their complements permit the prescribed marks since $h\le(p-1)/2$, $|D|\le2p$ and $Q\ge256p$. The forbidden entry in the larger rectangle is feasible by $Q+p\le2Q-2p$. With $\ell\le3$ special slices the two disjoint ordinary flip counts total at most $2R/p<R-\ell$, and the residual line masses are at least $R-3p$. Thus the ordinary lower bounds used there exceed $0.9$, since $(R-3p)/R-2p/(Q-2)>0.9$. The remaining endpoint argument is unchanged.
2. **Size.** By [S, §7], $D(p;Q,R)\le c_0 R+\gamma Q$. For $p\ge5$ the integral choice from $(1,2),(1,-2)$ in [S, (19)] even saves at least three; for $p=3$ the table there gives $\lceil4R/3\rceil+2Q-8$.
3. **Necessity given the two cells.** Suppose a degree-$k$ hole with coefficients below one has the phase class of two half-entries in distinct rows and columns in the $p$-by-$Q$ slices. If $k\le D(p;Q,R)$ then $k\ge D(p;Q,R)$. Indeed [S, §§4–5] give the exact cut description, (5)–(6) of that paper and interval slack at least one. This uses only coprimality and the dual line sums. The exclusions at the end of [S, §7] compare with the upper bounds from item 2 and use only $Q\ge256p$. For example each special slice of size $h$ adds at least $f(h)Q-2p-2$ to $c_0R$, and the relevant nonzero gaps between consecutive small sizes are at least $2/7$. Thus a retained list exists and its ceiling is at most $k$. The additional exclusion for $Q\ge p^2$, $p\ge5$, uses the same comparison as in [S].

In the squarefree case choose a first hole. Items 1 and 2 give $s\le\delta_{pqr}\le c_0r+\gamma q\le5r$. If neither orientation has the two cells, (6)–(7) and the dichotomy imply

$$
                  s\ge\gamma(r+q)-0.28125r>c_0r+\gamma q,
$$

since $\gamma-c_0\ge2/5$. Thus one orientation works. Item 3 proves (1). For $p=3$ the smaller answer is the one with $R=r$, since $r-q$ is a positive even integer and the increase in the ceiling of $4R/3$ is at most $2(r-q)$.

Finally take a first hole in the direct sum given by arbitrary exponents. Each copy with a strict cost gap contributes at least $c_0(r+q)-0.28125r$ by (6)–(7), with extreme optimizers chosen separately. Two such copies exceed the available upper bound $c_0r+\gamma q$, since $2c_0>\gamma$ and $c_0>0.5625$. All remaining copies have equal, hence integral, costs. Subtracting them from the degree gives a hole in the unique strict-gap copy, and a hole in a single copy always suffices for the direct sum.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §§2 and 4–7.