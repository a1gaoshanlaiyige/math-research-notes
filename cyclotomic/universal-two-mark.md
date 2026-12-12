# One five-row rule for the first hole at three odd primes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 只要最小奇素数充分大，另两个奇素数无论相邻还是相差任意多个数量级，都可以用同一张表求出正号圆分多面体首次整数分解失败的次数。主表只标两条线，横截面里选的行合计至多五条；另有两幅固定的九线图。五不能换成四。核心引理与圆分数无关：任意维数组的需求只要支撑在一个足够小的盒里，用非负核数组去盖它，与用整条坐标线去盖它完全等价，价格无需预先有界。

## 1. Result and algorithm

For odd primes $p<q<r$ and positive integers $a,b,c$, put $m=p^a q^b r^c$. Let $C_m$ be the convex hull of the $m$th roots of unity in the realification of $\mathbb Z[\zeta_m]$. Its first hole degree $\delta_m$ is the smallest positive integer $k$ for which some lattice point of $k C_m$ is not a sum of $k$ lattice points of $C_m$. This is the **positive** problem.

**Theorem 1.** For all sufficiently large $p$, independently of the other primes and the exponents, $\delta_m$ is the least available price in the following rule. The bound of five rows is best possible in this rule.

There is no ratio test or exceptional congruence in the algorithm. The proof combines the structural results of the related papers listed below; in particular it inherits their small computer-assisted rank calculations. It makes no new enumeration assumption.

### Prices

On a $p$-by-$q$-by-$r$ box, a line is a full coordinate line. Its cost is its length. Select a set of lines with half weight each. Define

$$
 W=\tfrac12\sum_{\text{selected }L}|L|,\quad
 d(v)=\left\lfloor\tfrac12\#\{L\text{ selected}:v\in L\}\right\rfloor,
 \quad |d|=\sum_v d(v).
$$

A price is **available** precisely when the minimum cost $I(d)$ of an integral line cover of $d$ is greater than $\lceil W\rceil$. All coordinate lines, not just selected ones, are allowed. The price is

$$
                         \lceil W\rceil-|d| .                       \tag{1}
$$

### The main table

Choose any length $R$ as marked direction, and write $P<Q$ for the other lengths. On the $P$-by-$Q$ rectangle mark $A=(0,0)$ and $B=(1,1)$, and select the two $R$-lines through them. A row costs $Q$, a column $P$.

* In each special slice $j$ perpendicular to the marked direction select $h_j\ge1$ rows and $t_j\ge1$ columns, with
$$
        2\le n=\sum_j h_j\le5,\qquad |h_jQ-t_j P|\le 2P.
$$
At each mark give a sign $\eta_{ij}\in\{0,+1,-1\}$: select neither its row nor its column, its row only, or its column only, respectively. Require at least one nonzero sign per special slice and that the prescribed choices fit the counts. Fill to the counts with fresh labels, never used at a mark or as fresh labels in another slice on that axis.
* Include a double of each type: both signs nonzero and opposite, and both nonzero and equal.
* For each $i=A,B$ add $m_i$ ordinary slices, each containing only its column, with $m_i\ge0$ integral and $0\le R-Pm_i\le nP$. All these and the special slices are distinct. Discard impossible label counts.
* Require feasibility of
$$
 \begin{split}
 &0\le u_{ij}\le\min(P,R),\qquad u_{ij}=0\quad(\eta_{ij}=0),\\
 &h_jQ-t_j P=\sum_i\eta_{ij}u_{ij},\qquad
                         R=P m_i+\sum_j u_{ij}.                    \tag{2}
 \end{split}
$$
Only an interval test is needed. A single nonzero sign fixes both masses; on a double the second is an affine function of the first of slope $+1$ or $-1$. The totals determine the sum of the first masses separately for each slope. Check these sums against the sums of their feasible intervals.

With $k=m_A+m_B+\sum_j t_j$ and $a_j$ the number of nonzero signs in slice $j$,

$$
 W=R+(nQ+kP)/2,\qquad |d|=m_A+m_B+\sum_j(h_jt_j+a_j).
$$

To compute $I(d)$, try all sixteen choices of the $R$-lines at the four positions in the two marked rows and two marked columns, paying $R$ for each taken. For every uncovered mark pay $Pm_i$ for ordinary demands. On each special slice, try each subset of the selected rows at $Q$ apiece. For a positive mark still uncovered pay $P$. For each selected column independently take the cheaper of:

1. pay $P$;
2. pay $Q$ for a negative mark in it still uncovered, if any, plus $R$ for every intersection in it with a selected row that is still uncovered.

Minimize separately on each slice, then over the initial choices. This works because every other $R$-line at a demand is private by freshness, as is the missing column or row of a mismatched mark. Unmarked columns have identical tests, so their number is just a multiplier. Thus even when $Q/P$ and $R/P$ are huge, the number of arithmetic operations and comparisons is bounded by an absolute constant, counting integer division as one operation.

### Two extra patterns

Use families $A,B$ of lengths $(r,q)$ in pattern I and $(q,r)$ in pattern II. Describe each member by its fixed $p$-label and its other fixed label, and a $p$-line by the pair of other fixed labels in the order used by $A,B$. In both cases choose

$$
 A:(0,0),(0,1),(1,0),\qquad B:(0,0),(0,1),(1,2).
$$

Choose the three $p$-lines $(0,3),(0,4),(1,2)$ for I or $(0,3),(1,2),(2,0)$ for II. Apply (1) directly: $W=3(p+q+r)/2$ and $|d|=11,10$ respectively. These are the two patterns of [M, §2]; [M, §7] shows why the main table alone does not suffice.

## 2. A line-cover principle in arbitrary dimension

Let $Y=\prod_{i=1}^l Y_i$ be a finite box of dimension $l\ge2$, with $n_i=|Y_i|$. The kernel consists of sums of real functions each omitting at least one variable. Equivalently all full mixed differences vanish, by expansion about a fixed anchor. No sign condition is placed on the summands.

Let $d\ge0$ be supported in $X=\prod X_i$, with $X_i\subset Y_i$, $0<s_i=|X_i|<n_i$, and suppose

$$
               s_i/n_i+s_j/n_j\le1\qquad(i\ne j).                 \tag{3}
$$

A kernel majorant is a nonnegative kernel table $V\ge d$. Its cost is its total mass.

**Theorem 2.** Under (3) the minimum cost of a kernel majorant equals the minimum cost of a nonnegative line cover, with line prices $n_i$. This holds both over the reals and with integer entries and multiplicities. If all inequalities in (3) are strict, every optimal kernel majorant is a nonnegative sum of lines meeting $X$, with a unique such decomposition. It is integral term by term for integral majorants.

**Proof.** Put $\alpha_i=s_i/(n_i-s_i)$ and $\alpha_S=\prod_{i\in S}\alpha_i$. Thus $\alpha_i\alpha_j\le1$ for distinct indices. Write $V_S$ for the mass at points whose set of coordinates outside $X_i$ is exactly $S$. Take independent uniform anchors $z_i\in Y_i\setminus X_i$. If $v^S$ replaces the coordinates of $v$ in $S$ by the anchors, the mixed difference identity gives

$$
                 V(v)=\sum_{S\ne\varnothing}
                             (-1)^{|S|+1}V(v^S) .                 \tag{4}
$$

Summing on $X$ and averaging gives

$$
       \sum_Y V=\sum_{S\ne\varnothing}
                  \left(1+(-1)^{|S|+1}\alpha_S\right)V_S .        \tag{5}
$$

Keep only odd $S$ in (4), obtaining a majorant on $X$. For each such $S$ fix any $i\in S$. For each choice of the active coordinates other than $i$, use $V(v^S)$ copies of the corresponding full $i$-line; this number does not depend on $v_i$. Its contribution to the expected cost, summed over those choices, is

$$
      \frac{n_i}{s_i}\alpha_S V_S
            =(\alpha_{S\setminus\{i\}}+\alpha_S)V_S
            \le(1+\alpha_S)V_S .
$$

Indeed the other indices in $S$ can be paired. The even terms of (5) are nonnegative by the same argument. Some choice of anchors therefore gives a cover of no greater cost, with no loss of integrality. The reverse inequality is immediate.

In the strict case set $\rho=\max_{i\ne j}\alpha_i\alpha_j<1$. In fact the expected saving is at least

$$
                        (1-\rho)\sum_{|S|\ge2}V_S.                \tag{6}
$$

Thus all these masses vanish for any optimizer. On $X$, (4) now reduces to the singleton terms. Changing a single anchor leaves its term unchanged because the other terms are fixed. Consequently these singleton terms define a sum of full lines agreeing with $V$ on $X$, on each one-outside region and on the zero remainder. Their coefficients are read off on the one-outside regions, giving uniqueness. ∎

The common density $1/2$ in (3) cannot be increased in dimension at least three. In three dimensions take every active fraction equal to $s/n>1/2$ and $d=\mathbf1_X$. The table equal to one on $X$ and on the box with all three coordinates outside, zero elsewhere, is a kernel table: the two cubic terms cancel. Its mass $s^3+(n-s)^3$ is below $ns^2$, the exact cover cost by counting how many active points a line meets. For further axes of length $n$, multiply the example by the indicator of one label per new coordinate. It is still in the kernel and no line covers more than $s$ active points.

## 3. No false positives, even at unbounded ratios

In the squarefree copy of the cyclotomic lattice, evaluation of arrays is the tensor product of the three maps taking coordinate vectors to roots on their axes. Each factor has just the constant relation, and deleting one label from each axis gives an integral tensor basis. Thus the real evaluation kernel is exactly the kernel of §2. The only lattice points of $C_m$ are zero and the steps, by the normalized mean square over conjugates (at least one for a nonzero integer, by the arithmetic-geometric mean, with strict convexity on the sphere). At prime powers the lattice splits into independent rotated squarefree copies with additive real and integral word costs [F, §§1–2].

The selected half-lines minus $d$ form a nonnegative table of mass $W-|d|$ representing the negative evaluation of $d$. Adding $d$ to any nonnegative word for this same point gives exactly a kernel majorant, and conversely. For the two-mark lists the demands use at most

$$
        n+2,\qquad 2+nQ/P+2n,\qquad n+2R/P
$$

labels on the axes of respective lengths $P,Q,R$. Each active fraction is $O(1/p)$ uniformly. The two exceptional patterns have bounded support as well. Consequently Theorem 2 applies, and the **exact** integral word cost is $I(d)-|d|$, with the analogous fractional formula for real words. Each available price therefore gives a hole. This step does not use (2) and puts no restriction on the raw cost $W$.

We will also use a necessary slack test. In any available main-table list satisfying (2), consider for each double the interval for $u_{Aj}$ obtained by using the larger cap $P$ on both masses. In each of the two slope classes separately, the sum of these first masses is at distance at least one from **either** endpoint of the sum interval. To see this, assign the mismatch masses from (2) and distribute the remaining balanced row and column margins over the row-column meetings. Give every ordinary demand mass $P$. The mass totals on the selected lines are their prices and every demand is on two selected lines. Round each marked line to zero or one. On each special slice take all its rows or all its columns; a mismatch should be covered exactly once. For a fixed pair of mark choices only one class of doubles must violate this, and on each offending double the cheaper violation costs its distance from the appropriate endpoint: an extra cover costs the mismatch mass, a deficit repaired by a $P$-line costs $P$ minus that mass. Ordinary demands are covered exactly once. Complementing the two marked choices swaps endpoints, and both classes can be tested. This is the rounding argument of [V, §2] and [S, §5]. The two sums are half-integers by (2), while the endpoints are integral. An excess below one would thus give an integral price at most $\lceil W\rceil$.

Conversely, for $R\ge P$, if both slacks in both classes are at least one and the number of mixed layers times $P$ is at most $R$, the list is available. This is [M, (8)]: vary either class to a favorable endpoint while keeping row and column totals. The two marked totals change by equal or opposite amounts. For a fixed integral cover, their errors are multiplied by $1/2$ minus the chosen marked multiplicity, giving a gain at least one in the lower bound on its price. Unselected lines respect their capacities because only a cross position of the two marks can be repeated, at most once per mixed layer.

## 4. Where the structural results enter

We first allow boundedly more rows than five. We explain all changes of normalization, since in the very long direction the number of ordinary columns need not be bounded.

**Two large transverse alternatives.** If $q\ge256p$, [L, §§1,5] gives the least price in [S, §2] in one of the two orientations $(P,Q,R)=(p,q,r),(p,r,q)$. These lists have $n\le3$. Set $t_j=(h_jQ-D_j)/P$ in that notation and $m_i=(R-\sum_j u_{ij})/P$. Both counts fit, since $Q,R\ge256p$. Equations (2) hold, and the unit slacks of [S, (7)] give availability by §3. Substitution of these counts into $W-|d|$ gives exactly [S, (8)] before taking ceilings.

**The near cone.** Suppose $3r-q<4p$. The formula of [V, §1] supplies an available price with $n\le3$. To specify the translation, the following are its two special slices in order, allowing a swap of the marks. An entry indicates $(h,t)$; the first slice is mixed and the second has equal signs as indicated.

| Price | $(P,Q,R)$ | First | Second | Equal signs |
|:--|:--|:--|:--|:--|
| $7_p$ | $(p,q,r)$ | $(1,1)$ | $(1,2)$ | negative |
| $7_q$ | $(p,q,r)$ | $(1,1)$ | $(2,1)$ | positive |
| $8_q$ | $(p,r,q)$ | $(1,1)$ | $(2,2)$ | positive |
| $8_p$ | $(q,r,p)$ | $(1,1)$ | $(2,2)$ | positive |
| $9$ | $(p,q,r)$ | $(1,t_1)$ | $(1,t_2)$ | negative |

The first two are [J, (13)] (exchange the two transverse axes for $7_q$), and the others are [V, §3], with $t_1,t_2$ and the ordinary counts in the last row given by [V, (7)] and its preceding equations. The contact masses in those proofs give (2); the constructed holes prohibit any cover at or below the threshold, since subtracting $d$ from such a cover gives a word.

**Bounded ratios outside the near cone.** Suppose $q<256p,\ r<10^6q,\ 3r-q\ge4p$. Take $D=256\cdot10^6$ in [H]. The result is precisely §1 with the bound six instead of five. Feasibility (2), optional for testing prices there, may be imposed: it is necessary in the extraction from a two-line family [M, §3], and holds for the replacement lists constructed there and in [H]. When the marked length is not $r$, the extracted number of rows is the number of $r$-lines, at most four by [M, §3]. All explicit two-mark competitors added in [H] have at most four rows.

**One very long axis.** Suppose $p<q<256p$ and $r\ge10^6q$. By [C, §§1,3–5] there is a list in orientation $(P,Q,R)=(p,q,r)$ with at most $1000$ special layers of at most $20$ rows each. Its costs and counts translate exactly as in the first case: [C, (11)–(13)] give (2), the necessary unit slacks, and $W-|d|$ as the real cost. The signs and count restrictions there ensure $t_j\ge1$. The slack certificate of §3 applies; there are enough labels for freshness since $p$ tends to infinity and all row and special-column counts here are bounded.

It remains to decrease a bounded row count $n\ge6$ on $r$-marks to at most five when $q<256p$ and $3r-q\ge4p$. All the upper-bound constructions we use have boundedly many rows. The support argument of §3 applies unchanged to any fixed bound instead of five, by increasing the threshold on $p$.

## 5. Saving the sixth row

Work in orientation $(p,q,r)$ with $q<256p$. Write $a=q-p$ in this section only. For each layer let

$$
 G_j=h_jq-\sum_{\eta_{ij}=+1}u_{ij}
      =t_jp-\sum_{\eta_{ij}=-1}u_{ij},\qquad G=\sum_jG_j.
$$

Counting the two marked totals gives

$$
 W=2r+G,\quad W\ge nq,\quad
 |d|=\frac{2r}{p}+O(1),\quad
 \lceil W\rceil-|d|=(2-2/p)r+G+O(1).                             \tag{7}
$$

Indeed the implied constants depend only on the bounds for $n$ and $q/p$; all the ordinary flips together number $(2r-\sum_{ij}u_{ij})/p$. This subtraction is essential when $r/p$ is unbounded.

Suppose five rows fail for arbitrarily large $p$. By §4 take a minimizing available list with bounded $n\ge6$ and (2). Pass to a subsequence with fixed special counts and signs and limits

$$
 Q_0=\lim q/p=1+\lambda,\qquad R_0=\lim r/p\le+\infty,
                         \qquad g=\lim G/p.
$$

Here $R_0$ may be infinite. By (7) each competing available list of bounded size gives a comparison on $g$, even in that case.

### Two comparison bounds

The two-layer construction of [M, (7)–(9)] gives $g\le3Q_0$. It has just one mixed layer, so §3 applies for every $r>p$. Thus $R_0\ge(n-3)Q_0/2$. In fact $R_0>2$. Otherwise $1\le Q_0\le4/3$, $5/3\le R_0\le2$ and $8/3\le Q_0+R_0\le10/3$, so none of these three numbers is a strict half-integer. A congruence $2q,2r$ or $2(q+r)$ equal to $\pm1$ modulo $p$ would give a strict half-integer limit since the multiplier of $p$ must be odd. We may therefore apply [M, (10)] to get

$$
                   6Q_0\le 2R_0+g\le2Q_0+2R_0 .
$$

This forces $Q_0=1,R_0=2$. But the actual floor in [M, (10)] gives $2R_0+g\le 11/2$ at that pair.

Use now the two oppositely oriented mixed layers and one negative layer of [H, §2]. For $R_0>2$ that construction does not require resonance or a finite limiting ratio. Its masses are at most $p$ per mark per layer, hence the totals, congruent to $r$, are below $r+p$. The repeated-cross bound of §3 holds since $2p<r$. It gives

$$
       g\le
       \begin{cases}
          3Q_0-3/2 &\text{if }q\not\equiv\pm1\pmod p,\\
          3Q_0-1   &\text{otherwise}.
       \end{cases}                                                \tag{8}
$$

Take one branch along the subsequence. In the second, $Q_0$ is an even integer at least two. But $G_j\ge h_j a$, so $6\lambda\le2+3\lambda$, impossible. In the first we get $\lambda\le1/2$.

Call a mixed $(h,t)=(1,1)$ layer cheap. Each other layer costs

$$
                       G_j\ge p+\max(0,h_j-2)a.
$$

For $h=1$, a single positive has $G_j=tp$, no positive gives $q$, and a noncheap mixed layer has $t\ge2$. For $h\ge2$ either there is at most one positive, or $G_j=tp$ with $t\ge h-1$ and $G_j\ge hq-2p$.

If there are $b\ge2$ noncheap layers, then

$$
               g\ge b+\max(0,n-2b)\lambda\ge2+2\lambda .
$$

In view of (8) this forces $\lambda=1/2$, $g=3$ and $n=6$. Equality in the comparison with the three-row competitor is impossible. The raw prices differ by

$$
                  \tfrac12\left(3q+(k-k')p\right)
$$

with $k,k'$ integers. After division by $p$ this cannot tend to zero since $3Q_0=9/2$. By (7) the difference of the actual prices has the same normalized limit whenever it exists. This argument requires no upper bound on $k,k'$.

### A shortening that preserves the discrete slack

There is exactly one noncheap layer, necessarily the like-sign double. If it has $h\ge4$ then $g\ge2+n\lambda$; for $h=3$ its charge is at least $2p$, hence $g\ge2+3\lambda$. Both are impossible. For $h=2$ two negatives are excluded by $g\ge2+n\lambda$, and with two positives $t\ge2$ is excluded by $g\ge2+4\lambda$. The remaining choices, writing $B=b_A+b_B$ for the mass on the like-sign double, are

* two negatives, $h=1$, $t=2$ or $3$, $B=p-a$ or $2p-a$, respectively;
* two positives, $h=2$, $t=1$, $B=p+2a$.

Let $l=n-h$ count the cheap layers, with $l_i$ the number in which mark $i$ is negative. Write their positive and negative masses as $p-\mu$ and $p-a-\mu$, and put $H=la+2\sum\mu$. The total special mass at mark $i$ is

$$
                  M_i=b_i+lp-a l_i-\sum\mu .
$$

The two congruences $M_i\equiv r\bmod p$ are equivalent to

$$
 \begin{split}
 &H\equiv B-2r\pmod p,\qquad
 b_A-b_B=a(l_A-l_B)+pj,\\
 &j\in\mathbb Z,\qquad j\equiv(2r+H-B)/p\pmod 2 .
 \end{split}                                                       \tag{9}
$$

This is the sum and difference with parity retained. The unit slack conditions of §3 are

$$
        la+2\le H\le2lp-la-2,\qquad
                    |b_A-b_B|\le p-|B-p|-2 .                     \tag{10}
$$

In the mixed layers the slack sum is independent of orientation because $\mu$ ranges from zero to $p-a$ with the same direction of change in both masses. Every allowed sum of the $\mu$ is attainable. The price data are

$$
 \begin{split}
  G&=G_e+(la+H)/2,\qquad G_e=q\text{ for negatives, }p\text{ for positives},\\
  |d|&=l+ht+2+(2r-B+H)/p .
 \end{split}                                                       \tag{11}
$$

If $l\ge5$, (8) and $H\ge la$ give $\lambda\le1/6$ in the negative case and $\lambda\le1/4$ in the positive case. Also $\limsup H/p\le1+(6-l)\lambda\le5/4$. From $2r\ge2lp-H+B$ we get $R_0>4$. Replace $l$ by three and $B=2p-a$ by $p-a$ if necessary. Take the least allowed residue representative $H'\ge3a+2$ in (9). It is at most $H$, and $H'<3a+2+p$ gives the upper bound in (10). For even parity take $|l_A'-l_B'|=1$ and $j'=0$; for odd take difference three and $j'=-1$. The resulting magnitudes $a,|p-3a|$ fit (10), since $a\ge2$ and $a/p\le0.26$ eventually. The new totals are at most $4p<r$.

There remains $l=4$, necessarily $h=2$ with two positives. Here $\limsup H/p\le1+2\lambda$ and $B=p+2a$, so $R_0\ge4$. Keep $H,B$ unchanged.

* In even parity replace $l$ by two, balance the two orientations and set $j'=0$.
* In odd parity the original difference of counts must have magnitude four: zero and two cannot attain $|b_A-b_B|\le p-2a-2$ with odd $j$. Also $2a\le p-2$, so $|j|\ge3$ is impossible. Hence $|p-4a|\le p-2a-2$, in particular $3a\le p-1$. Replace $l$ by three with difference three and $j'=-1$. Then $|p-3a|\le p-2a-2$.

Both replacements respect (10), since $\limsup H/p\le2$ while even the new upper bound for two layers is at least $3p-2$. The new totals are at most $4p$, hence below $r+p$ and therefore at most $r$ by congruence.

In all cases add ordinary columns to complete the totals. There are enough distinct slice labels since their number is at most $2r/p+4$. At most three mixed layers remain and $R_0\ge4$, so §3 gives availability. The saving before taking ceilings, by (11), is

$$
                  (a/2-1)(l-l')+(1/2-1/p)(H-H')\ge0 .
$$

The possible change from $t=3$ to $2$ in the negative layer cancels the change in $B$ in the demand count. The shortened list has at most five rows, contradicting failure. This proves the formula of Theorem 1.

## 6. Five rows can be indispensable

Take $N=10^7$ and primes tending to infinity with

$$
                   q/p\to1.005,\qquad r/p\to N-0.003 .            \tag{12}
$$

Such triples exist by the prime number theorem. We claim that eventually

$$
            \delta_m=r+(N+1)p+5(q-p)/2-2N-6 ,                     \tag{13}
$$

and every winning list in the rule has five rows. These conclusions persist for all sufficiently large primes with the ratios in a sufficiently small fixed neighborhood of (12), by the sequential criterion.

Use (9)–(11) with $a=q-p$, a two-positive $(2,1)$ layer, $l=3$, $l_A-l_B=3$, $j=-1$, and

$$
                     H_*=2a+2(Np-r).
$$

Here $H_*/p\to0.016$, so $3a+2<H_*<4a$ eventually. The parity is odd since $(2r+H_*-B)/p=2N-1$. Both slacks hold, and the special totals are below $r$. Section 3 gives availability. The raw price is $r+(N+1)p+5a/2$, with demand total $2N+6$ by (11). In particular the limiting excess $(W-2r)/p$ is $1.0155$.

In this example all ratios are bounded, so the demand counts are bounded even for the other orientations. Neither extra pattern is available: taking all selected $p$- and $q$-lines covers every demand at cost $3(p+q)<W$. If $R\ne r$ and $n\ge3$, then $Q=r$ and $W\ge nr$ by (2), too large.

For $R=q,P=p,Q=r$ and $n=2$, both layers have one row, with signs $(-,+)$ and $(-,-)$ after a swap of marks. Denote their mismatch masses by $(u,v),(u',v')$. By §3 all four are in $[1,p-1]$. As in [V, (7)], (2) gives $2u'\equiv0\bmod p$, hence $u'=p/2$, and

$$
                    v=q+r-kp/2,\qquad k\text{ odd}.
$$

It follows that $v/p\to0.502$, and $(W-2r)/p=(2q-v)/p\to1.508$, too large. For $R=p,P=q,Q=r$ and $n=2$, there are no ordinary slices. Each special slice has one row. Taking the two marks and a $p$-line at each row-column meeting costs at most $(2+k)p$. This is below $W=p+r+kq/2$: use $k\le2r/q+4$ to get $W-(2+k)p\ge2r(1-p/q)+2q-5p>0$. Thus this orientation is unavailable.

Only $R=r$ remains. A competitive list has $G/p\le1.0155+o(1)$, so exactly one noncheap layer, as in §5. It must be one of the stated two-negative or two-positive choices; all others cost at least $2p$ on this layer alone. For two negatives we have $H\equiv-a-2r\bmod p$, whose least nonnegative representative divided by $p$ tends to $0.001$. It is below $a+2$, so (10) forces $H>p$, too expensive. For two positives we must have $H=H_*$: any smaller representative is negative and any larger one costs too much. Its parity is odd. Neither one nor two cheap layers can give a magnitude at most $p-2a-2$ in (9). Thus $l=3$ and (11) fixes the cost to (13). This proves sharpness. ∎

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[J] [*Seven lines and a jump in the positive first hole*](seven-lines-positive.md), §§4–5.

[V] [*Five prices for the positive first hole on a cone of nearby primes*](five-prices.md), §§1–3.

[M] [*Two marked lines and the exceptional nine-line patterns*](two-marks.md), §§2–4 and 7.

[H] [*Removing the congruence exceptions from the two-mark rule*](resonant-half-lines.md), §§1–2.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §§2 and 5.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §§1 and 5.

[C] [*The positive first hole with two neighboring primes*](close-primes-first-hole.md), §§1 and 3–5.
