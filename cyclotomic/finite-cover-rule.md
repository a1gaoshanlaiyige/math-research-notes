# An absolute finite rule for the first hole with three odd prime divisors

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 三个奇素因子无论怎样接近或分离，允许任意次幂，也允许另含因子二，首次整数分解失效的次数都能用一套固定的有限规则算出。任意大素数之间只需对最小素数取两次商和余数，再作分段仿射计算。本文的核心是把三个边长可比时的大表换成固定规模的线覆盖问题：每个格子有零、一或二的需求，每条坐标线按长度收费。要找的正是实覆盖和整数覆盖之间至少相差一个单位的最早例子。规则规模极大，结论讲的是结构，不是实用运行速度。

## 1. Statement

Write $C_m$ for the convex hull of the $m$th roots of unity in the realification of the lattice $L_m=\mathbb Z[\zeta_m]$. Denote by $\delta_m$ the least positive integer $k$ such that some point in $kC_m\cap L_m$ is not a sum of $k$ points in $C_m\cap L_m$. We consider

$$
                 m=2^a p^b q^c r^d,\qquad
       3\le p<q<r\ \text{prime},\qquad a\ge0,\quad b,c,d\ge1 .
$$

At $a=0$ the model is called positive; at $a>0$ it is signed.

**Theorem 1.** There is an effectively constructible, absolute finite decision tree for $\delta_m$. In addition to the sign and the exponents clipped at 15, its inputs are the seven integers

$$
 p,\quad q,\quad r,\quad \lfloor q/p\rfloor,\quad q\bmod p,
                         \quad\lfloor r/p\rfloor,\quad r\bmod p.    \tag{1}
$$

The tests are affine inequalities and congruences with fixed integer coefficients and fixed moduli. Each output is a rational affine function of (1). Outside an effectively bounded set of triples $(p,q,r)$ the output is independent of the exponents for each sign.

In particular two divisions with remainder by a variable modulus suffice. The number of arithmetic operations is absolutely bounded on **factored** input; this neither supplies a factoring algorithm nor asserts that the absolute bound is practical. On any fixed cone $r\le Rp$ and for sufficiently large $p$, even the two divisions in (1) are unnecessary. In the positive case there, the only residual rounding will be a ceiling of a fixed rational affine function.

There are three parts to the proof:

1. A weighted line-covering problem in an **absolute** box suffices on every cone of comparable axes. It also absorbs all copies introduced by prime powers, without assuming that a fractional deficit in just one copy is large enough to produce a hole.
2. Companion results handle distant axes. We verify that their layer formulas need only (1), despite some apparent products of variables.
3. For bounded $p,q$ and unbounded $r$, a fixed alphabet of two-axis lattice points and an elementary elimination of integer counts give a finite rule.

The proof uses the results listed at the end. In particular the comparable-axes argument uses only the sparsity lemma of [J, §2], not the seven-line case analysis in that note.

### Costs and copies

A step is the product of roots indexed by coordinates $x,y,z$ on axes of lengths $p,q,r$, with either sign allowed in the signed problem. The real cost of a point in the squarefree model is the minimum $\ell^1$ norm of an array $T$ representing it, requiring $T\ge0$ in the positive problem. The integral cost restricts coefficients to integers. By [F, §§1–2] the unit polytope has just the steps and zero as lattice points: the average squared conjugate norm is one on every step and at least one on nonzero lattice points, and the norm ball is strictly convex. Thus a hole at $k$ means real cost at most $k$, integral cost greater than $k$.

There are $D=m/\operatorname{rad}(m)$ rotated lattice copies of the squarefree model, with both costs additive. A **strict** copy is one at which the integral cost strictly exceeds the real cost. We use the following facts of [F, §§1–2]:

* Each strict copy costs at least $r$ over the reals. This is the primitive-edge argument, not just a bound on integer degrees.
* Always $\delta_m\le10^4r$. In the positive model with $p\ge59$ we have $\delta_m\le11r$.
* In a first hole, every real optimum has $|T(v)|<1$ at every cell: otherwise subtract a step and lower the degree by one. Copies with equal costs can be discarded, subtracting their common integral cost; at the first degree they therefore have cost zero.

It follows already that one may replace $D$ by

$$
                          D_*=\min(D,10^4).                       \tag{2}
$$

Indeed any first hole uses at most this many strict copies; conversely, pad with zeros. No new polytope interpretation for the truncated number of copies is needed. Since $2^{14}>10^4$, (2) can be found by clipping all exponents at 15, branching over the bounded exponents and testing each prime factor up to the cap. This uses only affine tests on $p,q,r$.

## 2. Weighted line covers

Fix an integer $R\ge1$ and write $C=11R$. The following explicit bound is more than sufficient:

$$
                      K=16000C,\qquad p\ge10^{10}K^2.             \tag{3}
$$

Assume for this section that $r\le Rp$ and the sign is positive. Write $[B]=\{1,\ldots,B\}$.

Consider every nonzero demand array

$$
          d:[3C]^3\longrightarrow\{0,1,2\},\qquad
                   |d|:=\sum_v d(v)\le(3C)^2 .                   \tag{4}
$$

Here and below a demand array $d$ is unrelated to the exponent of $r$. A coordinate line has price $p,q$ or $r$ according to its direction, **not** its length in the small box. Choose a nonnegative multiple of each line, so that the three multiples through each cell sum to at least its demand. Denote the minimum total price for real multiples by $F_d$ and for integral multiples by $I_d$.

**Theorem 2.** Under (3) the exact answer, for all positive exponents, is

$$
                 \boxed{\displaystyle
                  \min_{d:\ F_d\le I_d-1}
                            \{\lceil F_d\rceil-|d|\}.}           \tag{5}
$$

One may ignore candidates above $Cp$. There are no divisibility tests on the primes in deciding feasibility of a cover or of its gap. Only the final ceiling involves a fixed-denominator rounding.

Only lines meeting a demand need be considered; multiples above two can be clipped. Thus $F_d$ is the minimum of a fixed finite list of rational linear forms in $(p,q,r)$ by listing vertices, and $I_d$ is the minimum of a fixed finite list of integral linear forms. In particular (5) involves no linear program whose dimension grows with the primes. The subtraction of **one** in the test is essential.

### 2.1. Explicit sparsity budget

Let $T$ be an optimal positive real array for a lattice point with $0\le T<1$ and cost $s\le Cp$. By [J, §2],

$$
                   T(v)=\left\{\sum_{L\ni v}\theta_L\right\},
              \qquad 0<\theta_L<1,                              \tag{6}
$$

on a bounded number of full coordinate lines; braces mean fractional part. We detail the constants for (3), using the notation and numbered estimates of that lemma.

The initial length in [J] is at most $(7\cdot20+3750)Cp$: the second marking test counts cells of mass at least $4/5$ in three directions, with density threshold $1/1000$. The added length is at most $2/0.7$ times the initial length. Hence the total length is at most $Kp$ and the number of marked lines at most $K$. The mass of the dual slack $U$ on their union is at most $Kp$, so at most $M=3000K$ unmarked lines have leakage above one thousandth of their length.

In [J, (9)] the error may be taken to be $(8K+2)E/p$. Indeed the exterior line contribution is at most $K\Lambda/p\le8KE/p$ by [J, (6),(8)], the plane sizes are at least $p$ times the line length, and the total extension norm is at most $(1+8K/p)E$. On summing this estimate on the at most $M$ high-leakage lines, pairwise overlaps cost at most $4M^2 E/p$ by [J, (8)]. The combined error is at most $5M^2 E/p$. Consequently [J, (10)] has upper bound

$$
                   \big(0.908+(8K+5M^2)/p\big)E<0.984E
                         \quad\text{if } E>0 .
$$

This is contrary to the lower bound there. The new anchors in the last step of [J, §2] exist since $K<p$. This proves that (6) uses at most $K$ lines under (3).

### 2.2. From a hole to a small demand

Let $V$ denote evaluation on the positive steps. Every full coordinate line evaluates to zero. Take a first hole, with optimum arrays in all strict copies. Within one copy set

$$
 d(v)=\left\lfloor\sum_{L\ni v}\theta_L\right\rfloor,\qquad
          W=\sum_L n_L\theta_L=s+|d|,
                            \qquad V(T)=-V(d),                   \tag{7}
$$

where $n_L$ is the full line length. The demands are at most two and occur only where at least two lines meet. Their sum is at most the number of unordered pairs of lines, because any two different lines meet at most once and a triple meeting has three pairs. Thus $|d|\le K^2$ in this copy.

By linear programming duality there is a table $U\ge0$ with line sums equal to the line lengths and $UT=0$ entrywise. Indeed $1-U$ is the supporting functional on the step array, with zero line sums. Let $m_i$ be the number of selected lines of length $i\in\{p,q,r\}$. Then

$$
              W=\sum_v U(v)\sum_{L\ni v}\theta_L\ge i m_i.        \tag{8}
$$

Where a selected line meets positive slack the inner sum is a positive integer by (6). Distinct lines of a given direction are disjoint. This proves (8).

There are at most eleven strict copies. Their combined $W$ is at most $Cp+11K^2<(C+1)p$. By (8) the **combined** number of lines in each direction is at most $C$. In each axis the labels fixed by those lines therefore use at most $3C$ positions, counting the copies separately. Relabel disjointly across copies on each axis, and combine the demands into one array in (4). Each contact cell has all three labels fixed by the incident lines. Its pair count proves the weight bound in (4). The array is nonempty: a zero demand in every copy would give the zero lattice point by (7).

No line through a demand from one copy meets a demand from another. The fractional and integral minima thus add over copies. Formula (7) gives $F_d\le\delta_m+|d|$. If $I_d\le\delta_m+|d|$, use the integral cover in the original copies, extending each line to its full length. Subtracting the demands gives a nonnegative integral representative of cost at most $\delta_m$ for the original lattice point, contradicting the hole. Therefore $F_d\le I_d-1$, and (5) is no greater than $\delta_m$.

### 2.3. No cheaper word outside the cover model

Conversely, embed any array (4) into the full box, padding with zeros. A fractional cover minus the demands represents $-V(d)$ by a nonnegative real word of cost $F_d-|d|$. Put $k=\lceil F_d\rceil-|d|$ and suppose $k\le Cp$ and $F_d\le I_d-1$.

If an integral nonnegative word $Z$ for that point had cost at most $k$, then $Y=Z+d$ would be an integral kernel table with

$$
                    \sum Y\le Cp+(3C)^2<(C+1)p .
$$

By the anchor expansion [J, (4)], now an **exact integer equality** since $V(Y)=0$, there is a representation of $Y$ as a sum of integer multiples $a_L$ of full coordinate lines with

$$
                         \sum_L n_L|a_L|\le 7\sum Y.
$$

This follows also by choosing the three anchors independently and uniformly in the mixed difference formula: each of its seven terms contributes expected absolute mass at most $\sum Y$. There are fewer than $7(C+1)<p$ nonzero lines. Each has a private cell on no other selected line, so nonnegativity of $Y$ forces every coefficient nonnegative. The lines cover $d$ at cost $\sum Y\le k+|d|<I_d$, a contradiction. Lines meeting no demand may be deleted, so this is a cover in precisely the small box of (4).

This proves the reverse inequality, using only one lattice copy. It also rules out $k=0$ since the zero point has an empty word. The existence of a candidate with $k\le Cp$ was proved in §2.2. Theorem 2 follows.

**Consequence.** On every fixed cone of comparable axes and beyond (3), the positive answer is the ceiling of one of finitely many affine functions on regions cut out by rational affine hyperplanes: take the minimum before rounding. Feasibility can switch at a boundary where the gap passes one. A genuine jump of the leading coefficient at a common limiting ratio is exhibited in [J, §1].

## 3. Distant axes and two divisions

For the signed problem [N, §1] and [G, §1] give

$$
                   \delta_m=r+2q+2p-12+\mathbf1_{p=3}             \tag{9}
$$

when $q\ge768$ **or** $r\ge50000q$, for all exponents. Only a bounded set of signed triples remains.

In the positive problem use the following branches first:

* If $q\ge256p$, take the minimum of [S, §2] with the two orientations $(Q,R')=(q,r),(r,q)$ by [L, §1].
* Otherwise, if $p\ge10^{48}$ and $r\ge10^6q$, apply [C, Theorem 1], with $(Q,R')=(q,r)$.

Both statements apply at arbitrary exponents. We verify that their common arithmetic rule uses only (1). One may read this verification directly as the implementation of the two branches. In the first branch the available lists of layer sizes are $(1,1),(1,2),(1,1,1)$, with size two omitted for $p=3$. In the second use lists of at most 1000 entries of sizes from 1 to 20.

In each layer of size $h$ choose two signs $\eta_A,\eta_B\in\{-1,0,1\}$, not both zero, at most $h$ of them positive. Choose $D_j$ between $-2p$ and $2p$ congruent to $hQ$ modulo $p$. Write

$$
     D_j=h(Q\bmod p)+c_jp,\qquad
          t_j=(hQ-D_j)/p=h\lfloor Q/p\rfloor-c_j .                \tag{10}
$$

The number of possibilities for $c_j$ is absolutely bounded; for instance $|c_j|\le22$. In the second branch also require $0\le t_j\le Q$ and at most $t_j$ negative signs.

The remaining test uses auxiliary real numbers $u_A,u_B$ separately in each layer:

$$
 0\le u_i\le p,\qquad u_i=0\ \text{if }\eta_i=0,\qquad
                     \eta_Au_A+\eta_Bu_B=D_j .
$$

A layer with a single nonzero sign is forced. In a double layer let $[L_j,H_j]$ be the allowed interval for $u_A$, and put $\rho=-\eta_A\eta_B$. Then $u_B=\rho u_A+\eta_BD_j$. Discard infeasible choices. Prescribe the sums $M_i$ of the $u_i$ over all layers by

$$
        M_i=(R'\bmod p)+a_i p,\qquad
        0\le M_i\le\ell p,\qquad
        m_i=(R'-M_i)/p=\lfloor R'/p\rfloor-a_i,                   \tag{11}
$$

where $\ell$ is the list length. Again $a_i$ is in a bounded integer set. For each $\rho$ separately the total $X_\rho$ of $u_A$ on double layers of that type must lie between $\sum L_j+1$ and $\sum H_j-1$ for those layers. Both totals are determined by (11): subtract the single layers and the known constants in $u_B$, then solve for the sum and difference of $X_+,X_-$. These are sufficient tests, since sums of real intervals fill their sum interval.

For a layer $j$ write $h_j$ for its size and $b_j$ for its number of nonzero signs. Substitution in [S, (8)] gives the price before taking its ceiling:

$$
          R'+\frac12\sum_j\big(h_jQ+(p-2h_j)t_j-2b_j\big)
                           +\frac{p-2}{2}(m_A+m_B).              \tag{12}
$$

Take the least ceiling over feasible lists. In (12) replace $pt_j$ by $h_jQ-D_j$ and $pm_i$ by $R'-M_i$. Thus all variable products disappear. Every test and every output before rounding is piecewise rational affine in (1), and fixed denominators are handled by fixed residue classes. In particular one need not compute the variable product $pq$ even in the branch where a shorter formula happens to be available for $q\ge p^2$.

If neither positive branch applies and $p\ge10^{48}$, then $r<256\cdot10^6p$. Take $R=256\cdot10^6$ in (3); here $10^{10}K^2<10^{48}$. Theorem 2 applies. The only untreated positive pairs satisfy $p<10^{48}, q<256p$, a finite set.

## 4. The unbounded third axis at a fixed pair

This step also supplies a single fallback for all bounded exceptions, of either sign. Fix $p,q$ and a number $1\le D_*\le10^4$ of copies. The constants in this section may depend on these bounded choices.

Use the two-axis lattice basis obtained by dropping one label on each of the first two axes. Write $e=(p-1)(q-1)$, so this lattice is $\mathbb Z^e$. Each coordinate of a represented vector is a mixed two-axis difference of its array, involving four entries. Let $g$ be the two-axis real word gauge with the specified sign. It is the maximum of finitely many rational linear forms, and

$$
                                g(u)\ge\|u\|_\infty,               \tag{13}
$$

since each coordinate of a step is $0$ or $\pm1$.

In one copy choose lattice coefficients $X_z\in\mathbb Z^e$ along the last axis. The real cost is $\min_b\sum_z g(X_z-b)$; the integral cost restricts $b$ to $\mathbb Z^e$ by two-axis integrality [F, §2]. For a first hole choose a minimizing center and an optimal array $T$. Translate each center and its coefficients by the same lattice vector so that $b\in[0,1]^e$. Since $X_z-b$ is represented by the slice $T_z$ and every entry has absolute value less than one, the mixed differences show that

$$
                    X_z\in\mathcal A=[-5,5]^e\cap\mathbb Z^e.      \tag{14}
$$

The choice of an ordering of these letters does not affect either minimum.

For each copy $j$ let $n_{j,u}$ be the multiplicity of $u\in\mathcal A$, a nonnegative integer. Impose $\sum_{u\in\mathcal A}n_{j,u}=r$ for each $j$. Subdivide $[0,1]^e$ simultaneously into rational polyhedra where each $g(u-b)$ is affine in $b$, and let $V_0$ be the finite set of their vertices. It is independent of the multiplicities and of $r$. The minimum on the cube of any of our weighted sums is attained at a vertex in $V_0$. For integer centers set $V_1=[-10005,10005]^e\cap\mathbb Z^e$. Any center outside it already costs more than $10^4r$ in its own copy, by (13) and (14).

Now require $1\le k\le10^4r$ and the two tests

$$
 \begin{array}{ll}
 \text{some } (b_j)_j\in V_0^{D_*}:&
       \displaystyle\sum_{j,u}n_{j,u}g(u-b_j)\le k,\\[4pt]
 \text{every }(b_j)_j\in V_1^{D_*}:&
       \displaystyle\sum_{j,u}n_{j,u}g(u-b_j)\ge k+1 .
 \end{array}                                                     \tag{15}
$$

These finite tests are linear in the integer counts, $r$ and $k$. A first hole supplies such counts: for the first test we need the cube only after the common translation just made. Conversely, any counts passing (15) give an actual hole at $k$ by ordering the letters arbitrarily within copies and evaluating the resulting last-axis coefficients. We do **not** need every possible set of counts to have an unrestricted real minimizer in the cube. Thus the smallest $k$ passing (15) equals $\delta_m$.

### Removing the counts

For completeness the needed integer elimination is elementary. Clear fixed denominators and use disjunctive normal form. To eliminate an integer variable $n$ in a single conjunction, first split it into residue classes $n=s+Mh$, with $M$ a common multiple of all congruence moduli in the conjunction. The congruences then involve only the other variables. The remaining inequalities involving $h$ give lower and upper bounds by rational affine functions of the other variables. Existence of an integer $h$ means that each rounded-up lower bound is at most each rounded-down upper bound; a missing side causes no obstruction. Split the other integer variables into classes modulo a common multiple of the fixed denominators to make these comparisons affine. Repeat until only $r,k$ remain.

Minimize over $k$ by the same residue splitting. Within each residue the least admissible value is determined by the largest rounded lower bound and the upper-bound tests. There is a lower bound since $k\ge1$. On each resulting residue class of $r$, take the least among the finitely many feasible affine answers. Thus for a fixed pair and fixed copy count the answer is eventually affine on each fixed residue class of $r$, with an effective finite description also of the initial segment.

## 5. Assembly and scope

Sections 2–4 cover all the inputs of Theorem 1. All lists, boxes and coefficient sets are effectively specified, including those at small pairs. The finite rule on (1) follows. In the positive case not covered by Theorem 2 or the two distant-axis branches, the first pair is bounded. When $r>100pq$ we have by [P, §1]

$$
                  \delta_m\le(2-2/p)r+7q<2r .
$$

Hence there can be only one strict copy, so the answer is independent of powers. The other such triples are bounded, as are the signed exceptions to (9). This proves the last claim of Theorem 1 about powers. Finally on an arbitrary fixed cone one may apply (3) directly as soon as $p$ is large, while (9) already handles the signed problem there.

The finite decision tree is a descriptive result, not a short table of numerical values. It does not assert that exponents never matter for the bounded residual set, determine how many comparable-axis chambers actually occur, or address an unbounded number of odd prime divisors.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2 and the upper bounds in §1.

[P] [*The positive first-hole constant in three-prime cyclotomic polytopes*](positive-first-hole.md), §1.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §2.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §1.

[C] [*The positive first hole with two neighboring primes*](close-primes-first-hole.md), Theorem 1.

[G] [*The exact signed first hole with one remote prime*](signed-first-hole.md), §1.

[N] [*At most ten lines: the signed first hole without prime separation*](ten-lines-signed.md), §1.

[J] [*Seven lines and a jump in the positive first hole*](seven-lines-positive.md), §2.