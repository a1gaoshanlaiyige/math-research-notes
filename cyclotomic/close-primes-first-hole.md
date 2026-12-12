# The positive first hole with two neighboring primes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 前文的正号精确公式要求三个素数两两拉开。本篇只要求最大的素数远离前两个，第二个充分大，前两个甚至可以相差二。它们越靠近，单个特殊切片可能越便宜；但看似无界的重复可以压到三个切片。当 $q/p\to1$ 时，减去主项后再除以 $p$，所有可能的极限恰为闭区间 $[1,3/2]$。文中的巨大门槛只为给出可逐项核对的绝对常数。

## 1. Two results

Let $p<q<r$ be odd primes. Use the positive model: the generating set is the set of $pqr$th roots, not its union with its negative. As in [F], $\delta_{pqr}$ denotes the least integer $k\ge1$ such that some lattice point of $k C_{pqr}$ is not a sum of $k$ lattice points of $C_{pqr}$, where $C_m$ is the convex hull of the $m$th roots in the real space of $\mathbb Z[\zeta_m]$. Write

$$
                 c=2-2/p,\qquad f(h)=h(1-h/p).
$$

**Theorem 1 (bounded rule).** Assume

$$
                r\ge10^6q,\qquad p\ge10^{48}.                    \tag{1}
$$

The exact answer is given by the rule of [S, §2] with the following changes to the permitted lists:

- If $q\ge256p$, use [S] unchanged.
- If $p<q<256p$, use all lists of at most $1000$ entries $1\le h\le20$, imposing in each layer also $t=(hq-D)/p$, $0\le t\le q$ and $\#\{\eta_i=-1\}\le t$.

These are absolute bounds, not a recommendation to enumerate large lists. The rule below for close primes needs only six candidates. Combining with [S], a bounded formula therefore holds for every $q\ge256\cdot10^{48}$ and $r\ge10^6q$, including arbitrary fixed smaller $p$. The formulas persist on raising any of the three primes to positive powers.

**Theorem 2 (six candidates).** Under (1), assume $a=q-p\le p/100$. Form two pairs

$$
 \begin{aligned}
  B_-&=p-a,& C_-&=p+a-3-a/p,\\
  B_+&=p+2a,& C_+&=p-3+2a/p .
 \end{aligned}                                                   \tag{2}
$$

Choose either $(B,C)$ in (2) and $k\in\{1,2,3\}$. Use the least integer $H$ with

$$
 \begin{aligned}
      &H\ge ak+2,\qquad H\equiv B-2r\pmod p,\\
      &\text{if } (2r+H-B)/p\text{ is odd, require }
                              ak\ge |B-p|+2.
 \end{aligned}                                                   \tag{3}
$$

One addition of $p$ at most is needed after taking the least member of the residue class above the lower bound. Discard the candidate if $H>2kp-ak-2$. Then

$$
     \boxed{\displaystyle
        \delta_{pqr}=\min
             \left\lceil cr+C+(a/2-1)k+
                                   \frac{p-2}{2p}H\right\rceil .}       \tag{4}
$$

Consequently along primes with $p\to\infty$, $q/p\to1$ and $r\ge10^6q$, the exact set of subsequential limits of

$$
                         \frac{\delta_{pqr}-cr}{p}                \tag{5}
$$

is $[1,3/2]$.

The proof has two independent parts. First, small entries in a matching of phases cannot collectively account for the obstruction: too many activated entries would charge the same exceptional slice quadratically. Second, near $p=q$ all but one of the necessary special layers can be chosen of a single very cheap kind. Their total cost depends on one integer $H$ and their count, and a parity test permits shortening the list without paying more.

## 2. The two marked cells without separation of $p$ and $q$

We recall the input of [P, §§2,4] and [S, §3]. For a first hole, choose a vertex minimizing center as in [S]. Let $T$ be the optimizing nonnegative table, all entries below one, and $U\ge0$ a dual table with every line sum the length of the line, $U T=0$ entrywise. In particular $U\le p$ and $\mathbb E_z U_{xyz}=1$. Put

$$
      s_z=\sum_{x,y}T_{xyz},\quad d_*=\mathbb E_z s_z\le c+7q/r
                <2.001,\quad F=T_{z_0},\quad s=s_{z_0}=\min_z s_z .
$$

The upper bound is [P, §5]. The common phase class of the slices is modulo integral tables and row and column functions. For every representative some simple alternating bipartite cycle has pairing of absolute value at least one. The cycles pairing integrally span the full space of zero-line-sum tables, since the center is a vertex. These two statements are [S, §3], before any separation estimates there.

We show that the class is represented by

$$
                  \tfrac12(E_A+E_B),\qquad A=(0,0),\ B=(1,1)   \tag{6}
$$

after permuting rows and columns. In this section a matching has no repeated row or column.

### A rectangular inequality

At a cell $(x,y)$ with $v=F_{xy}>0$ take row and column sets missing this row and column and omitting at most three labels on each axis. Let $L_z$ denote the sum of the averages of $T_z$ on the column and row through the cell over the retained labels. Let $M_z$ denote its average over the retained rectangle. Use $L_F,M_F$ for $F$. **Whenever $U_{xyz}>0$,**

$$
             1\le \frac{L_z+M_F}{1-v}+
                             \frac{L_F+M_z}{v}.                  \tag{7}
$$

Indeed $T_{xyz}=0$. For a retained row $i$ and column $j$ the rectangular difference gives

$$
     v+T_{iyz}+T_{xjz}+F_{ij}-F_{iy}-F_{xj}-T_{ijz}\in\mathbb Z .
$$

If this integer is positive, the three added terms after $v$ total at least $1-v$; otherwise the three subtracted terms total at least $v$. Average. This is the pointwise version of [P, (4)].

### Heavy cells

Call $v\ge p^{-2/3}$ heavy. Let $\mathbb E_*$ denote expectation multiplied inside by the indicator $s_z>p^{1/3}$. Set $W_z=U_{xyz}$. For each heavy cell,

$$
              \mathbb E_* W_z L_z\ge1-v-10p^{-1/3}.              \tag{8}
$$

In fact $L_F\le5/p$, $M_F\le3/p^2$ and $\mathbb E W_z M_z\le3/p$ by the bounds on the total cost and on $W_z$. Multiply (7) by $W_z$ and average; the discarded part of $\mathbb E W_z L_z$ is at most $p^{1/3}/(p-3)$. This proves (8).

For up to three distinct heavy cells omit all their rows and columns simultaneously. The charged strips are disjoint unless rows or columns are shared. On a shared row the weights have sum at most $q$, and on a shared column at most $p$, by the line sums of $U$. The sum of the left sides of (8) is therefore at most $(1+6/p)\mathbb E_* s_z$. The complementary expectation of $s_z$ is at least $s(1-2.001p^{-1/3})$. Hence for any such selection

$$
                    d_*\ge s+\sum(1-v)-50p^{-1/3}.              \tag{9}
$$

Three heavy cells are impossible since $s$ dominates their sum.

### The quadratic charge on a matching

For **every** matching of light cells (those with $0<v<p^{-2/3}$), its total mass is less than $0.011$. To prove this discard first the cells with $v<1/(100p)$, losing at most $0.01$. Discard also cells whose row and column mass in $F$ combined exceeds $p^{-1/3}$. There are at most $2s p^{1/3}$ such cells in the matching, so this loses at most $5p^{-1/3}$.

For a remaining cell, $U_{xyz}>0$ implies $s_z\ge p/1000$. Indeed in (7), omitting just its own row and column, we have $L_F\le2p^{-4/3}$, $M_F\le3/p^2$. If $s_z<p/1000$ then $L_z\le2/1000$ and $M_z\le2/(1000p)$, contradicting (7).

Let $N_z$ be the number of remaining cells with $U_{xyz}>0$. Index the retained matching as $(x_i,y_i)$, with values $v_i$. If $i,j$ are both counted, the two corresponding entries of $T_z$ vanish, so

$$
       T_{x_i y_j z}+T_{x_j y_i z}\equiv
        F_{x_i y_j}+F_{x_j y_i}-v_i-v_j\pmod1 .
$$

There are at most $201p$ unordered pairs for which the two crossed entries of $F$ total at least $1/(100p)$, since each such entry is charged only once. For every other pair counted on this slice the right side lies in $[-2p^{-2/3},0)$, forcing the crossed entries of $T_z$ to cost at least $1-2p^{-2/3}$. They too are charged only once. Thus

$$
        \binom{N_z}{2}\le201p+2s_z,\qquad
        N_z\le700\sqrt{s_z}\le23000s_z/\sqrt p                  \tag{10}
$$

whenever $N_z>0$, using $s_z\ge p/1000$. Each retained cell is counted on a fraction at least $1/p$ of slices since $\mathbb E_z U_{xyz}=1$. Averaging (10) leaves at most $50000\sqrt p$ cells, of total mass at most $50000p^{-1/6}$. Together with the discards and (1) this proves the assertion.

### From approximation to equality

A cycle pairing to at least one in absolute value gives a matching in $F$ of mass at least one. There must be a heavy cell. If it were the only one, its value would be at least $0.989$. Subtract one there: a cycle has its positive and negative parts in two matchings, and its pairing now has modulus at most $2(0.011)+0.011<1$. This is impossible.

For the two heavy cells with values $v_1,v_2$, (9) gives $s-v_1-v_2<0.001$. Replacing the heavy entries by nearest-to-zero lifts still leaves total absolute mass at least one by the cycle property. Thus the sum of their distances to $1/2$ is less than $0.001$. The argument at the end of [S, §3] now applies: if in one row or column, the two nearly equal halves contribute at most $1/2+0.002$ to any cycle including the error, impossible. Every integral cycle pairing agrees exactly with that of the two halves, by the half-integer spacing. The spanning property gives (6).

We record also that (6) forces cost at least $r$ by the cycle obstruction; in fact the cost in the following sections is at least $cr$.

## 3. Layer costs and realization

Here and below suppose $q<256p$, since the remaining case is [S]. Recall the layer description of [S, §§2,4–5]. In a slice $z$ there are row and column indicator functions $P,Q$ such that

$$
              2T_z(x,y)={\bf1}_{\{A,B\}}(x,y)\oplus P_x\oplus Q_y ,
$$

where $\oplus$ denotes addition modulo two. Write $h=|P|\le(p-1)/2$, $t=|Q|$, $\eta_i=P_{x_i}-Q_{y_i}$ and $u_i=U_z(i)$ for $i=A,B$. A layer with $h=0$ is ordinary; the others are special. A special layer has at least one mismatch $\eta_i\ne0$ and

$$
          D=hq-pt=\sum_i\eta_i u_i,\qquad
               0\le u_i\le p,\quad u_i=0\ \text{if }\eta_i=0 .  \tag{11}
$$

In particular $t\ge1$: otherwise $hq\le hp$ by the number of positive signs. Let $M_i$ sum the $u_i$ over special layers. We require $M_i\in r+p\mathbb Z$ for both marks. On a double layer (both signs nonzero) call $\rho=-\eta_A\eta_B$ its type, and take $[l_j,b_j]$ to be the feasible interval of $u_A$ in (11) on that layer $j$. For **each** type separately require

$$
                 \sum_j(u_A-l_j)\ge1,\qquad
                 \sum_j(b_j-u_A)\ge1.                           \tag{12}
$$

In particular there must be a double of each type. As shown in [S, §5], these are necessary conditions for a hole: taking a common half-unit correction on the two marks and then rounding each cut gives an integral word costing at most the real cost plus the smallest of the four slacks. This argument uses no separation condition.

The real cost is $cr+\sum_j C_j$ with the sum over special layers only. By [S, (15)], writing $a_0$ for the number of mismatches,

$$
         C_j=f(h)q-a_0-
          \frac{p-h-1}{p}\sum_{\eta_i=+1}u_i
          -\frac{h-1}{p}\sum_{\eta_i=-1}u_i .                    \tag{13}
$$

The formula is also valid algebraically on every proposed list. In particular the total depends only on the chosen discrete data and the two totals $M_i$, by [S, (8)]. Computing these totals and the two interval sums for bounded lists costs a bounded number of arithmetic operations exactly as in [S, §2], replacing $3p$ there by $1000p$.

### Sufficiency for bounded lists when $q$ is near $p$

Every retained list in the second part of Theorem 1 gives a hole at the ceiling of this real cost. We detail the adjustments to [S, §6].

On each special layer put exactly the positive marked rows into $P$ among the two marked rows, and exactly the negative marked columns into $Q$ among the two marked columns. Complete to the required sizes using unmarked indices. This is possible because $h\le20$, $t\le20\cdot256+2$, the numbers of positive and negative signs fit, and the axes are large. Put the prescribed $u_i$ at the mismatches; make all other off-diagonal rectangle entries ($P\ne Q$) zero. Fill the two $P=Q$ rectangles by nonnegative tables with the remaining row and column sums. Their two sets of margins balance by (11). A possible matched mark must stay zero on the side with $p-h$ rows; its row plus column demand is at most $q+p$, less than the total there, at least $(p-h)q-2p$. Such a zero can be imposed by paying that row first from the other columns. The construction works up to the endpoints in (11).

Write $n=r-\ell$ for the number of ordinary layers, where $\ell$ is the list length. Set $D_{xy}=r-\sum_{\rm special}U_{xyz}$. Take $m_i=(r-M_i)/p$ ordinary flips of marked column $y_i$ in disjoint layers. These are nonnegative integers, $m_i\le r/p$, with sum below $n$. On a flipped column assign all $p$ units to its mark. On other copies of the same column give zero to the mark and $D_{xy_i}/(n-m_i)$ to entry $x\ne x_i$. These values lie in $[0.99,1.01]$ since $D_{xy}\ge r-1000p$. The column totals are $p$ as in [S].

On a layer with a flip let $R_{xz}=q-\sum_{i=A,B}U_{xy_i z}$. This is nonnegative even if $q=p+2$, since $q-p\ge2>1.01$. For the remaining $q-2$ columns use the constant value $R_{xz}/(q-2)$ on row $x$. This has the required column totals. Finally, on every layer without a flip use, in each of these other columns,

$$
            U_{xyz}=\frac{D_{xy}-
                      \sum_{\rm flipped\ layers} R_{xz}/(q-2)}
                              {n-m_A-m_B}.                     \tag{14}
$$

All these values exceed $0.9$, since at most $2r/p$ terms bounded by $q/(q-2)$ are subtracted. This pays the remaining vertical totals exactly. The row and column sums are correct by subtraction, since the layers without flips are identical. Here and in (14) the terms in the sum use their own running layer index.

Thus on an unflipped ordinary layer all entries off the marks exceed $1/2$. The end of [S, §6] now applies without change. Explicitly, the point defined by $T$ is integral by the binary formula, and its real cost is optimal by $1-U$. An integral word below or at the ceiling would have slack at most $1/2$ and hence use only the marks on an unflipped layer. Its common slice correction therefore has the form $V(v_A E_A+v_BE_B)$ with both $v_i\in\mathbb Z+1/2$. Varying the double-layer dual parameters independently to the favorable endpoint as **slice** lower bounds increases the cost lower bound by at least $|v_A+v_B|+|v_A-v_B|\ge1$ by (12), a contradiction. This proves sufficiency.

## 4. Which layers could be numerous?

We use three estimates from (13).

- For $h\ge3$, $C_j\ge(3-9/p)q-2p-2\ge0.99q$. More generally $C_j\ge hq/2-2p-2$.
- For $h=2$ and at most one positive sign, $C_j\ge(2-4/p)q-p$. With two positive signs $u_A+u_B=2q-pt$ gives exactly
$$
               C_j=2q/p-2+(p-3)t .
$$
Here $t\ge1$ and $t\ge2q/p-2$, so this is at least $0.49q$ whether $q\le2p$ or $q\ge2p$.
- For $h=1$, (13) gives $C_j\ge (1-1/p)q-p>0$, since $q\ge p+2$ and $(1-1/p)q-p$ is increasing in $q$.

Thus in a first hole $\sum C_j\le7q$ forces every $h\le20$. If $q\ge1.01p$, each $C_j\ge0.009q$, so the list has fewer than $1000$ entries. This settles that range.

From now on assume $2\le a=q-p\le p/100$. A **cheap** layer has $h=t=1$ and opposite nonzero signs. Every other layer has cost at least $0.98p$. This follows from the preceding estimates for $h\ge2$ (use $t\ge1$ for two positives). For $h=1$ and no positive it is direct; if there is a positive but the layer is not cheap, its contact mass is at most $a$, by (11) with a single positive or with $t\ge2$.

In a cheap layer set $\mu=p-u_+$, where $u_+$ is the positive-sign mass. Then $u_-=p-a-\mu$, and $0\le\mu\le p-a$. Its cost is

$$
                  a-1-a/p+(1-2/p)\mu .
$$

For $k$ cheap layers put $Y=\sum\mu$ and $H=ak+2Y$. Their total cost and the type $+1$ slack condition, when there are no other doubles of that type, are

$$
 \begin{aligned}
      & (a/2-1)k+\frac{p-2}{2p}H ,\\
      & 1\le Y\le k(p-a)-1,
                    \quad\text{or}\quad ak+2\le H\le 2kp-ak-2.  \tag{15}
 \end{aligned}
$$

The latter equivalence uses only the interval lengths. Every permitted $Y$ is attained independently of the chosen orientations of the $k$ layers.

## 5. Reduction to six candidates

First construct lists with $k$ cheap layers and one extra layer of equal signs. Write $b_A,b_B$ for the two masses of the latter and $B=b_A+b_B$. Our two choices for this layer are

- $h=1,t=2$, two negatives;
- $h=2,t=1$, two positives.

Their respective pairs $(B,C)$ are exactly (2), by (11) and (13). The slack condition (12) on this single layer requires $1\le b_A,b_B\le p-1$, equivalently

$$
                         |b_A-b_B|\le p-|B-p|-2 .                 \tag{16}
$$

Let $k_i$ count cheap layers on which mark $i$ carries the negative sign; $k_A+k_B=k$. The total contact at mark $i$ is

$$
                    M_i=b_i+kp-ak_i-Y .
$$

The two congruences $M_i\in r+p\mathbb Z$ hold exactly when $H$ is an integer congruent to $B-2r$ modulo $p$, and

$$
             b_A-b_B=a(k_A-k_B)+p j,\qquad
                      j\equiv (2r+H-B)/p\pmod2                 \tag{17}
$$

for some integer $j$. This is just the sum and difference, keeping the parity needed to recover both original conditions.

For $1\le k\le3$ and an even required parity we may take $j=0$ and $|k_A-k_B|\le1$. For odd parity the least possible magnitude on the right of (17) is $p-ak$, attained by giving all negative signs of the cheap layers to one mark. Thus (16) is exactly the parity test in (3). Formula (15) completes the feasibility test and gives the cost (4); for fixed $k,B$ only the least admissible $H$ need be used. Every surviving candidate gives a hole by §3.

### Why longer lists do not help

For $k=3$ either parity works for both pairs in (2), since $3a\ge2a+2$. We may take $3a+2\le H<3a+2+p$. In particular with the negative pair these lists give a hole of degree below $cr+1.6p$. In a first hole there is consequently just **one** noncheap layer: there must be a double of type $-1$, and two noncheap layers would cost at least $1.96p$ in excess of $cr$.

That layer has two equal signs. With two negatives $h\ge2$ already costs more than $1.6p$ by (13); with two positives the same holds for $h\ge3$. For $h=1$ and two negatives, (11) forces $t=2$ or $3$; these give the same cost $C_-$ and respective totals $p-a,2p-a$. For $h=2$ and two positives, (11) forces $t=1$ or $2$; the latter costs $2p-6+2a/p>1.6p$.

There is therefore just one additional possibility, $B=2p-a$ with cost $C_-$. If $k\ge3$ in any of these cases, replace $k$ by three and $B=2p-a$ by $p-a$ if needed. The selected residue class of $H$ does not change. Taking the least representative above $3a+2$ cannot increase $H$, and both parities work. The fee in (15) cannot increase because $a\ge2$.

If $k=1$ or $2$ and $B=2p-a$, the right side of (16) is $a-2$. Hence the parity in (17) must be even and $k_A=k_B$. This forces $k=2$. Switching to $B=p-a$ flips the parity but allows the odd branch since $2a\ge a+2$, leaving $H$ and the cost unchanged. The two choices in (2) thus suffice throughout. This proves (4), and the shortened list has at most four entries. Theorem 1 follows.

For prime powers the direct-sum argument of [S, §8] applies. In detail, take a first hole in the full sum. On every copy with a strict cost gap the total bound still gives $d_*\le c+7q/r$, each coefficient is below one by subtraction in the full sum, and the vertex argument of §2 still applies. After (6) the cost expression (13) is valid without needing the unit slack in (12). All corrections $C_j$ are nonnegative by §4. Thus each such copy costs at least $cr$ and only one is possible since $2cr>cr+7q$. Subtract the integral costs of the remaining copies to get an integer-degree hole on the exceptional copy. Conversely any hole on one copy works in the sum.

## 6. The entire interval of limits

For $a=o(p)$, all candidates in (4) give $(\delta_{pqr}-cr)/p\ge1-o(1)$ on taking the minimum, and $k=3$ gives an upper bound $3/2+o(1)$. If the fractional parts $\{-2r/p\}$ converge to some $\beta\in(0,1)$, the least nonnegative residues of $B-2r$ divided by $p$ tend to $\beta$ for **both** choices of $B$. For $k=3$ they then already meet the thresholds. Hence

$$
                          \frac{\delta_{pqr}-cr}{p}
                                        \longrightarrow 1+\beta/2 .
$$

For any prescribed $\beta$ in this open interval choose consecutive primes $p,q$ tending to infinity. Their ratio tends to one by the prime number theorem. Take $r\ge10^6q$ in the residue class $2r\equiv-\lfloor\beta p\rfloor\bmod p$, which is nonzero for large $p$. Dirichlet's theorem gives such a prime. This proves attainment of every interior limit; a diagonal sequence gives each endpoint. One can impose $r/q\to\infty$ in the same argument.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[P] [*The positive first-hole constant in three-prime cyclotomic polytopes*](positive-first-hole.md), §§2,4–5.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §§2–6 and 8.
