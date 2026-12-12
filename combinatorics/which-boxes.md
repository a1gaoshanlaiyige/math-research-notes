# Which boxes force fractional Latin completion?

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 在一个高维方阵里，只允许在指定的小盒内预填。什么样的边长能保证每一份合法的预填都能补成各线和为一的非负阵？下面给出任意维等边方阵的精确判别。即使只测试零一预填，答案也不变。对偶地，判别式恰好刻画何时可以把一个非负的「缺变量函数之和」换成非负整条坐标线，且不增加总价。后一条在整数意义下也成立，但这不等于高维 Latin 完备本身可以取整数。

## 1. The two problems

Let $Y=\prod_{i=1}^l Y_i$, $l\ge3$, with $|Y_i|=n_i\ge2$. Fix an active box $X=\prod X_i$, where $\varnothing\ne X_i\subseteq Y_i$, and put $s_i=|X_i|$, $a_i=s_i/n_i$. An $i$-line is obtained by varying just coordinate $i$ over $Y_i$.

A partial table $U$ is nonnegative, supported on $X$, and has sum at most $n_i$ on each $i$-line. A completion is a table $W\ge U$ such that **all** these line bounds are equalities. For equal sides $n_i=n$, divide by $n$ to obtain the usual line-sum-one convention. The zero-one inputs in that convention are indicators of sets meeting each line at most once. Completion here is fractional, and it may add entries anywhere not already forced.

The **kernel** $\mathcal K$ consists of sums of functions each omitting at least one coordinate. Equivalently it is the real linear span of the full line indicators. Another test is that every full mixed difference vanishes: necessity follows termwise, and sufficiency by expansion about an anchor.

For a nonnegative demand $d$ supported in $X$, compare two covering costs:

1. the minimum total mass of a kernel table $V\ge d$ on $Y$;
2. the minimum cost of nonnegative multiples of full lines covering $d$, where each $i$-line costs $n_i$ per copy.

The second minimum is at least the first. We ask for equality for **every** such demand, both with real data and with integer demands and integer solutions. In the integer version $V$ itself is required to be integral; the functions in its definition need not have one sign.

**Theorem 1 (equal sides).** Suppose $n_i=n$ and order the active lengths $s_1\ge\cdots\ge s_l$. The following are equivalent.

* Every partial table has a completion.
* This holds just for the zero-one inputs in the line-sum-one convention.
* The two covering costs agree for every real demand.
* The two covering costs agree for every integer demand in the integer version.
* At least one of the following conditions holds:
$$
\begin{array}{ll}
 \mathrm{(i)} & s_3=1,\\
 \mathrm{(ii)} & s_1+s_2\le n,\\
 \mathrm{(iii)} & s_2+s_3\le n\quad\text{and}\quad
                    \sum_{i=2}^l(s_i-1)\le n-1.
\end{array}                                                         \tag{1}
$$

For example, in four directions with active sizes $(n,s,s,s)$ and $s\ge2$ the answer is exactly $3(s-1)\le n-1$ together with $2s\le n$. At $(6,3,3,3)$ in order 6 even a zero-one input can fail. In contrast $(3,3,3,3)$ always works in the same ambient box.

When $l=3$ the completion problem for zero-one inputs is the classical partial Latin square problem. In that case the sufficient direction also gives integral Latin completion: if $s_2+s_3\le n$, fill the $s_2$-by-$s_3$ rectangle greedily using $n$ symbols and apply Ryser's theorem [B, Theorem 1]. For $s_3=1$ the prescribed positions form a matching in the other two coordinates; extend it to a permutation and use a relabelled cyclic Latin square. We do not claim integral Latin completion in higher dimensions.

**Theorem 2 (three arbitrary sides).** Suppose $l=3$. Universal completion, equality of real costs and equality of integer costs are again equivalent. The criterion is that for some permutation $(i,j,k)$ at least one of

$$
       a_i+a_j\le1,\qquad a_k\le1/\min(n_i,n_j)                     \tag{2}
$$

holds. The second alternative matters at the discrete boundary.

For general unequal sides we give a sharp limiting criterion away from boundary equalities in §6.

### The common dual test

For any kernel table $V$ and any completion with the stated line sums,

$$
                         \langle W,V\rangle=\sum_Y V.                 \tag{3}
$$

In particular $V\ge d$ forces $\sum V\ge\langle U,d\rangle$. The latter quantity always bounds the line cost from below, even without a completion. We will disprove all the desired properties together by exhibiting $U,d,V$ violating the inequality. The real duality here is also immediate from finite linear programming: the line-cover dual has the upper bounds on lines, while the dual for kernel majorants has equality on lines.

## 2. Anchors, with one direction held back

We prove the covering assertions by a replacement procedure that preserves integrality. Use either all axes as the set $I$ of anchored directions or all but one, denoting the exceptional direction by 1. Suppose that every pair in $I$ has $a_i+a_j\le1$. The anchored axes have $s_i<n_i$. Set $\alpha_i=s_i/(n_i-s_i)$ and $\alpha_S=\prod_{i\in S}\alpha_i$, so $\alpha_i\alpha_j\le1$ for distinct anchored directions.

Write $Z$ for the box with active coordinates on $I$ and unrestricted coordinate 1 if held back. Write $V_S$ for the total mass of $V$ at points whose coordinates outside the active sets **among $I$** are exactly $S$. Choose independent uniform anchors in each $Y_i\setminus X_i$ for $i\in I$, and let $v^S$ replace the indicated coordinates of $v$ by their anchors. On $Z$ write

$$
           V(v)=D(v)+\sum_{\varnothing\ne S\subseteq I}
                                   (-1)^{|S|+1}V(v^S).               \tag{4}
$$

By the kernel condition the remaining mixed difference $D$ vanishes if all axes are anchored; otherwise it is independent of coordinate 1.

Keep $D$, but discard the even nonempty terms from the sum. Each odd term can be supplied by nonnegative full lines: choose $i\in S$ and for all settings of the other coordinates in $Z$ put $V(v^S)$ on the corresponding $i$-line. Its expected total cost is

$$
              (n_i/s_i)\alpha_S V_S
                  =(\alpha_{S\setminus\{i\}}+\alpha_S)V_S
                  \le(1+\alpha_S)V_S .
$$

The inequality follows by pairing the remaining indices. Charge $D$ at its signed mass on $Z$ as weights on full 1-lines in the exceptional case. Its expected charge by (4) is $V_\varnothing-\sum_{S\ne\varnothing}(-1)^{|S|+1}\alpha_S V_S$. Each nonempty even $S$ has $\alpha_S\le1$. Consequently some choice of anchors gives total charge at most $\sum_Y V$, while the resulting table dominates $V$ everywhere on $Z$. For integral $V$ all the coefficients just chosen are integers.

When all axes are anchored this proves the covering assertion outright, including case (ii). With one direction held back, the only negative weights are possibly on 1-lines. We next remove them. Write $y$ for the tuple in the other active sets indexing such a line. On it, every coordinate $x\in Y_1$ has some positive transverse line through $(x,y)$, because the table being used is nonnegative on $Z$. Choose one such line per $x$, with $m_j$ choices in direction $j$.

* For equal sides in case (iii), decrease each of the $n$ chosen weights by a common amount $\epsilon$. Increase the 1-line weights by $\epsilon$ at $y$ and at every active neighbour obtained by varying one coordinate of $y$. There are at most $1+\sum_{j\ge2}(s_j-1)\le n$ such weights to increase.
* In three dimensions with $a_2+a_3\le1$, at least one $j$ has $m_j/n_1\ge s_j/n_j$. Decrease only these $m_j$ lines by $\epsilon$, increasing 1-line weights by $\epsilon$ along that active $j$-arm including $y$. The change in cost is $(n_1s_j-m_j n_j)\epsilon\le0$.

Each operation preserves domination on $Z$. Take $\epsilon$ to be the smaller of the current deficit at $y$ and the minimum of the weights being decreased. Either a deficit disappears or a transverse line disappears. No new deficit is created and no transverse line is increased. The procedure terminates, and it is integral on integral input. Off $Z$ the final nonnegative line cover is sufficient since $d$ vanishes there.

## 3. Filling and the two-dimensional exception

Here are direct completion procedures for the cases just treated. On a currently active axis $i$ fill the outside labels uniformly: each gets

$$
                 \frac{n_i-\sum_{x_i\in X_i} U}{n_i-s_i}.            \tag{5}
$$

At each step $U$ denotes the current table on the box already reached. The extension preserves earlier full line sums by summing (5) along those lines. For an axis $j$ yet to be filled, each newly made entry is at most $n_i/(n_i-s_i)$, so its active line sum is at most $n_j$ if $a_i+a_j\le1$. This proves (ii) and the corresponding unequal-side result.

In case (iii) first work on $Z$. At a deficient 1-line indexed by $y$, try increasing some entry while respecting the transverse caps. If all $n$ choices are blocked, choose one saturated transverse line through each of the $n$ positions. The chosen lines have disjoint positions, so carry mass $n^2$. Their union lies in the 1-lines at the active neighbours of $y$, including $y$ itself: at most $n$ lines of capacity $n$, one still deficient. This is impossible. In three unequal dimensions the same argument uses a single direction $j$ with $m_j/n_1\ge s_j/n_j$; the chosen saturated lines of that direction carry at least $s_j n_1$ within an arm with strictly less capacity. Thus one can always add up to the next saturation. This takes finitely many steps, after which (5) works on all transverse axes.

For the other alternative in (2), fix the small direction $k$. On each active $k$-slice in turn, fill the $i,j$ matrix to its two full margins: take the product of the two sets of deficits divided by their common total if it is positive. Every entry is at most $\min(n_i,n_j)$. Thus the $s_k$ slices together respect the $k$-line caps; complete along $k$ by (5). For the covering assertion solve the row and column covering problem on each active slice separately. Its real dual is precisely the partial matrix problem with the two caps. The union of any such dual tables still respects the $k$-line caps by the entry bound, so (3) pays for the covers. For integer demands the row and column covers can be chosen integral: their incidence matrix is totally unimodular, since signing one side gives a directed graph incidence matrix. This proves both versions.

For equal sides and $s_3=1$, proceed as in the preceding paragraph with a single active matrix. Extend that matrix first. Add the singleton directions one by one by (5). Previously completed margins persist, and the lone active entry on any new line is at most $n$. The same two-dimensional dual proof now applies to the single active slice. This proves (i). The exception cannot simply be omitted: the full $n$-by-$n$ matrix with every other active length one always works.

## 4. The three-direction obstruction

In three directions suppose first that (2) fails. Put $b_i=\min(s_i,n_i-1)/n_i$. If no two ambient sides are both 2, then $b_i+b_j>1$ for every pair. Indeed a pair of proper sides was already tested. For a full side $i$ and a proper one $j$, failure of the second test gives $a_j>1/n_i$. Two full sides work because $1/n_i+1/n_j<1$.

Take active subsets with fractions $b_i$ and reorder them so $b_1\ge b_2\ge b_3$. Use demand one on their product and zero elsewhere. Take $V$ equal to one on this product and on the product of its three complements and zero elsewhere. This is a kernel table, since the cubic terms cancel. Take $U=1/b_1$ on the demanded product, zero elsewhere. It respects all line caps. In units of $|Y|$ we have

$$
   \langle U,d\rangle/|Y|-\sum V/|Y|
       = b_2 b_3-b_1b_2b_3-(1-b_1)(1-b_2)(1-b_3)
       =(1-b_1)(b_2+b_3-1)>0 .                                      \tag{6}
$$

If two ambient sides are 2 then both are full under failure of (2). Write $r$ for the third side; its active length is greater than $r/2$. In each third-coordinate slice take one of the diagonal cells $(0,0),(1,1)$, partitioning the active slices as evenly as possible between the two choices. On the remaining slices choose either diagonal cell. The table $V$ of the chosen cells is in the kernel: it is the sum of the two complementary product indicators as above. Its mass is $r$. Demand one at the chosen active cells, and place up to 2 there per cell for $U$, subject to the cap $r$ for each of the two diagonal positions across slices. The total obtainable is greater than $r$: if the two group sizes are $a,b>0$, it is $\min(2a,r)+\min(2b,r)$ and $a+b>r/2$. This proves necessity in Theorem 2.

For Theorem 1 assume $s_3\ge2$ and $s_2+s_3>n$. For $n\ge3$ the reduced lengths $t_i=\min(s_i,n-1)$ in the first three axes still satisfy $t_2+t_3>n$. Use the same $V$ as in (6), but put $n$ units of $U$ at each of the $t_2t_3$ points

$$
            x_1=x_2+x_3\pmod {t_1}
$$

with labels starting at 0. These points meet every line at most once. They give the same total dual test as in (6). For $n=2$ take the two opposite diagonal choices on the two slices above, with $U=2$ there. In either case fix all further axes at one active label, multiplying the tables by the corresponding indicators. This preserves membership in the kernel, and a new line meets at most one chosen point. Taking demand one just at the prescribed points suffices.

## 5. A star with shared negative lines

It remains to disprove the universal assertions for equal sides when

$$
         s_1+s_2>n,\qquad s_2+s_3\le n,\qquad
                     \sum_{j\ge2}(s_j-1)\ge n .                     \tag{7}
$$

Let
$$
       b=n-s_1+1,\qquad A=n-s_2+1,\qquad
                    m=s_2-b=s_1-A.
$$
Thus $1\le b\le A$, $m\ge0$, and $\sum_{j\ge3}(s_j-1)\ge A$. Split $X_1$ into an $m$-set and an $A$-set, and $X_2$ into a $b$-set $B$ and an $m$-set. Give each further axis an active label 0. Form a word of length $A$ using distinct tokens $(j,z)$ with $j\ge3$ and $z$ a nonzero active label on that axis.

The following signed sum of full lines defines a **nonnegative** kernel table $V$.

* Subtract one 1-line for each $v\in B$, at second coordinate $v$ and all further coordinates 0.
* For every first label outside $X_1$ or in the $m$-set add one 2-line at the further coordinates 0.
* Index the $A$-set and $B$ from 0. At each $(u,v)$ in their product take the token $(j,z)$ in slot $u+v\bmod A$ and add the $j$-line with all other further coordinates 0.

Every negative position is compensated exactly once. The total mass is

$$
           n\big[(n-s_1)+m+Ab-b\big]=n(m+Ab-1).                     \tag{8}
$$

Put one prescribed point at each matched pair between the two $m$-sets, with remaining coordinates 0. For every $(u,v)$ in the last step put one prescribed point on its chosen arm, with $j$-coordinate $z$. These $m+Ab$ points have pairwise distance at least two: within a fixed row or column the tokens are distinct by the cyclic indexing, and the two kinds of points use disjoint first and second labels. At each prescribed point $V$ equals one. Taking $U=n$ there and demand one there contradicts the bound from (3) by exactly $n$. Thus even the zero-one test fails. This finishes Theorem 1.

## 6. Unequal sides in the density limit

Let $l$ be fixed, all $n_i\to\infty$, and $a_i\to\beta_i>0$ in descending limiting order. Suppose neither $\beta_1+\beta_2$ nor $\sum_{j\ge2}\beta_j$ equals 1. For all sufficiently large boxes the two universal cost equalities and universal completion hold if and only if

$$
          \beta_1+\beta_2<1\quad\text{or}\quad\sum_{j\ge2}\beta_j<1.   \tag{9}
$$

The first sufficient test uses all anchors. For the second use transverse anchors and note that for every allocation of the $n_1$ first labels some $j$ has $m_j/n_1\ge a_j$. The one-arm repair and the one-arm saturation argument from §§2–3 apply without change.

Suppose both inequalities are reversed strictly. If $\beta_2+\beta_3>1$, use (6), reducing full lengths as necessary; its bounded entries respect all further line caps after fixing a single label there. Otherwise put $S=\sum_{j\ge3}\beta_j>1-\beta_2$. Choose positive fractions $b_*,m_*$ such that

$$
  1-\beta_1<b_*<\beta_2,\qquad 0<m_*<\beta_2-b_*,
              \qquad \max(\beta_1-m_*,b_*)<S.
$$

This is possible by choosing the first near $1-\beta_1$ from above and the second near $\beta_2-b_*$ from below. Let $b=\lfloor b_* n_2\rfloor$, $m=\lfloor m_* n_1\rfloor$, $A=s_1-m$. Use the same two splits as in §5, now with $|X_2\setminus B|=s_2-b$.

Choose positive rational proportions $\eta_j$ summing to one for $j\ge3$ with $\max(\beta_1-m_*,b_*)\eta_j<\beta_j$. Colour the $A$-by-$b$ array periodically according to $u+v$, using a fixed period containing the indicated proportions. The number of occurrences of colour $j$ per row is $b\eta_j+O(1)$, per column $A\eta_j+O(1)$. Define $V$ exactly as in §5 using the colour for the direction of each arm. It has mass

$$
           (n_1-s_1+m)n_2+\sum_{u,v}n_{j(u,v)}-n_1 b .
$$

On the product of the $m$-set with $X_2\setminus B$, at further coordinates 0, put $U=n_2/(s_2-b)$. On each colour-$j$ arm put $U=n_j/(s_j-1)$ at every nonzero active $j$-label. These are bounded entries. The first two line caps follow from $m/n_1<(s_2-b)/n_2$ and the two strict colour bounds. Each further line either uses its own arm or meets the support at most once. Thus $U$ is feasible. Its mass is $m n_2+\sum_{u,v}n_{j(u,v)}$, strictly greater than the mass of $V$ since $b/n_2>1-a_1$. At all these positions $V=1$, so take demand one there. The obstruction works for both costs and for completion, proving (9).

## Reference

[B] S. Ballif, [Conditions to Extend Partial Latin Rectangles](https://arxiv.org/pdf/1108.1913#page=1), Theorems 1–3, for the classical Ryser, Evans and Cruse results in two-dimensional Latin squares.
