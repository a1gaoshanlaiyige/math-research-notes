# A bounded formula for the first hole at three separated odd primes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is intended.*

**中文导读。** 设 $p<q<r$ 为三个奇素数。上篇给出了圆分多面体首次整分解失效的渐近主项。这一篇在分离条件下算出**精确次数**。不管三个素数有多大，最后只须检查有界数量的两层或三层小表。最小素数为三时答案尤其简单：$\lceil 4r/3\rceil+2q-8$。最小素数较大时，连 $q$ 前面的系数也会随模 $p$ 余数跳变。

## 1. The answer

Use the notation of [P]: $\delta_m$ is the smallest positive integer $k$ such that some lattice point in the $k$-fold dilate of the convex hull of the $m$th roots of unity in $\mathbb Z[\zeta_m]\otimes\mathbb R$ fails to decompose as a sum of $k$ lattice points in the original polytope. Throughout, $p<q<r$ are odd primes. We use the $pqr$ steps, not their negatives. Put

$$
 c=2-2/p,\qquad f(h)=h(1-h/p),\qquad
 d=q\bmod p,\quad e=r\bmod p .
$$

The residues $d,e$ are represented between 1 and $p-1$.

**Theorem.** Suppose

$$
                        q\ge256p,\qquad r\ge10^4 q .              \tag{1}
$$

Then $\delta_{pqr}$ is the minimum given by the bounded rule in §2. In particular:

1. If $p=3$, then $\delta_{3qr}=\lceil4r/3\rceil+2q-8$.
2. If $p\ge5$ and $q\ge p^2$, only the two-layer rule below is needed. In this range
$$
 \delta_{pqr}=cr+
 \begin{cases}
   (2-2/p)q+O(p) &\text{if none of }2d,2e,2(d+e)
                        \text{ equals }\pm1\bmod p,\\
   (3-5/p)q+O(p) &\text{otherwise}.
 \end{cases}                                                     \tag{2}
$$
The two-layer rule gives the exact integer including the displayed error.

The same formulas hold on raising any of the primes to positive powers. The numerical separation hypotheses are sufficient, not claimed optimal. In particular this note does not compute $\delta_{105}$.

### The two-layer rule

Take $(h,j)$ from the four possibilities

$$
                       (1,1),\ (1,2),\ (1,-2),\ (2,1).
$$

Write $k=|j|$. Solve

$$
 b-a\equiv hq,\quad a'+b'\equiv-jq,\quad
                     a+a'\equiv b+b'\equiv r\pmod p             \tag{3}
$$

for $a,b,a',b'$ in $[1,p-1]$, either all integers or all in $\mathbb Z+1/2$. Here congruence means difference in $p\mathbb Z$. There is at most one solution per choice of $(h,j)$ and fractional part. For every retained solution take the ceiling of

$$
 cr+\big(f(h)+f(k)\big)q-4
 - \frac{(h-1)a+(p-h-1)b+\lambda(a'+b')}{p},
 \qquad
 \lambda=
 \begin{cases}
 k-1&j>0,\\
 p-k-1&j<0.
 \end{cases}                                                     \tag{4}
$$

The answer for $p\ge5,\ q\ge p^2$ under (1) is the least of these ceilings. For instance with $p=5$ the two coefficients of $q$ in (2) are $8/5$ and $2$.

**Why a finite rule is possible.** Three ingredients are needed. An optimal fractional center may be chosen at a vertex. If the total cost is low enough, estimates on the phases in its columns force that vertex to be exactly the class of two half-entries. Its slices are therefore binary cuts with two entries toggled. Finally, each unusual slice can ask for one of two incompatible roundings. The price of disobeying the cheaper requirement in either direction is an explicit interval slack. The distinction between slack $1/2$ and slack $1$ matters for an integer degree.

## 2. The bounded rule in full

Use one of the following lists of layer sizes:

$$
               (1,1),\qquad(1,2),\qquad(1,1,1).
$$

Omit size 2 if $p=3$. The ordering of a list has no significance. For each entry $h$ choose:

- Two signs $\eta_A,\eta_B$ in $\{-1,0,1\}$, not both zero, at most $h$ of which are positive.
- An integer $D$ in $[-2p,2p]$ congruent to $hq$ modulo $p$.
- Two real numbers $u_A,u_B$ subject to

$$
 0\le u_i\le p,\qquad u_i=0\text{ if }\eta_i=0,\qquad
                \eta_Au_A+\eta_Bu_B=D .                         \tag{5}
$$

If only one sign is nonzero, the choice in (5) is forced. Otherwise call this a double layer, put $\rho=-\eta_A\eta_B$, and let $[L,H]$ be the interval of allowed $u_A$ in (5). Thus $u_B=\rho u_A+\eta_BD$. Discard infeasible choices. Sum $u_i$ over **all** layers to obtain $M_i$. Require

$$
                        M_A,M_B\in r+p\mathbb Z.                 \tag{6}
$$

Separately for double layers of each type $\rho=+1,-1$, let $X_\rho,L_\rho,H_\rho$ be the respective sums of $u_A,L,H$. An empty sum is zero. Require

$$
              \min_{\rho=\pm1}\big\{X_\rho-L_\rho,\
                                   H_\rho-X_\rho\big\}\ge1.     \tag{7}
$$

For a layer put $a_0=\#\{i:\eta_i\ne0\}$. For each retained list and choice take the ceiling of

$$
 s=cr+\sum_{\text{layers}}\left(
 f(h)q-a_0-\frac{p-2h}{2p}D\right)
                         -\frac{p-2}{2p}(M_A+M_B).              \tag{8}
$$

Take the smallest of these integers.

This is a bounded number of arithmetic operations, not a search over continuous parameters. The intervals in (5) have integral endpoints. Each $M_i$ lies in $[0,3p]$, giving at most four possibilities in (6). Once these totals are fixed, subtract the single-layer contributions and the constants $\eta_BD$ from the appropriate sums to obtain $X_++X_-$ and $X_+-X_-$. Hence the $X_\rho$ are determined half-integers. Test (7) directly. Every sum in an interval sum is attainable, and (8) uses only the totals. Each $D$ has at most five choices. All bounds on the numbers of choices are independent of the three primes.

## 3. An exact two-cell reduction

### Optimal centers

Let $V$ be evaluation on the two-prime lattice using rows $x$ of size $p$ and columns $y$ of size $q$. Write $g$ for its real positive word gauge. By [F, §2], the real word cost of a three-prime lattice point with integral two-prime coefficients $X_z$ on the last axis is

$$
                        \min_b\sum_z g(X_z-b).                   \tag{9}
$$

Restricting the common center $b$ to the lattice gives the integral word cost. The only lattice points in each polytope are the steps and zero, so a failure is precisely an integral cost larger than the degree containing the point.

Take a first hole and choose $b$ at a vertex of the compact convex set of minimizers of (9). Represent $X_z-b$ by a nonnegative real table $T_z$ at its optimum. Put $d_*=\sum_{xyz}T_{xyz}/r$. By [P, §5] we have

$$
                          d_*\le c+7q/r.
$$

Each entry is below one, since one could otherwise subtract a step and obtain an earlier hole. By duality there is $U\ge0$ with each coordinate-line sum equal to the length of the line, and $U_{xyz}T_{xyz}=0$. In particular $U\le p$ and $\mathbb E_z U_{xyz}=1$.

Choose a slice $F$ of $T$. Two tables have the same **phase class** if they differ by an integral table plus a sum of a row and a column function. All slices have the same phase class by (9). Let $D'$ denote a simple cycle of the complete bipartite graph of the rows and columns, with alternating signs. We use the following two properties:

- For every lift $F'$ of the phase class some $D'$ has $|\langle D',F'\rangle|\ge1$. This is [P, (3)]: otherwise the center could move to a lattice minimizer, since each edge of the two-prime polar is parallel to such a cycle.
- The $D'$ with $\langle D',F\rangle\in\mathbb Z$ span the full space of real tables with zero row and column sums. Otherwise move $b$ a little in either direction along a nonzero vector annihilated by these cycles. Each polar edge pairing with each $X_z-b$ retains its sign, including zero: a zero requires an integral cycle pairing with $F$. As in [F, §2], the sum in (9) is affine on this segment, hence constant. This contradicts the vertex choice.

We will show that, up to permuting labels, the phase class is that of

$$
                  F^0=\tfrac12(E_A+E_B),\qquad
                  A=(0,0),\quad B=(1,1),                        \tag{10}
$$

where $E_i$ denotes a unit entry. The second property is what turns approximation into equality.

### Paying for phase differences

Let $d_y=\mathbb E_z\sum_x T_{xyz}$, and take a reference column $y_0$ of least $d_y$, denoted by $d_{\min}$. Set $F'_{xy}=F_{xy}-F_{xy_0}$. Regard these entries as phases modulo one. In a given column $y$ let $n_y$ count unordered row pairs whose circular distance is at least $\tau=1/(32p)$. Then

$$
                  d_y\ \ge\ n_y/p-(32p-1)d_{\min}.             \tag{11}
$$

Indeed put $t_i=T_{iy_0z}$, $T_i=T_{iyz}$, $U_i=U_{iyz}$ in a fixed slice. For a counted pair let $\alpha=\{F'_{iy}-F'_{jy}\}$, so $\tau\le\alpha\le1-\tau$. At $U_j>0$ we have $T_j=0$ and $T_i\equiv\alpha+t_i-t_j$ modulo one. Consequently

$$
          T_i\ge \alpha-\frac{1-\tau}{\tau}t_i-t_j .
$$

Indeed a wrap above requires $t_i\ge1-\alpha$, when the right side is nonpositive; a wrap below causes no loss. Multiply by $U_j$ and add the reversed inequality. In the sum over all counted pairs the coefficient paid by $t_i$ is at most

$$
          (p-1)U_i+(32p-1)\sum_{j\ne i}U_j\le p(32p-1).
$$

The left side is at most $p\sum_i T_i$, and the expected main term is one per pair. This proves (11). In particular for any set $S$ of at most two nonreference columns,

$$
        d_*\ge\frac1p\sum_{y\in S} n_y+
                      \tfrac12\sum_{y\notin S} d_y .             \tag{12}
$$

Here $(q-2)d_{\min}$ is bounded by the outside sum and (1) pays the error in (11).

### Two stars

At least two columns have a pair at distance $\ge2\tau$. Otherwise all but one can be lifted within $2\tau$ of a reference phase in each such column. On any simple cycle their total contribution is at most $4p\tau=1/8$. The remaining column must have largest empty circular gap at most $1/8$, or cutting there gives a lift contradicting the first cycle property. Such a column contains four phases pairwise at distance $\ge2\tau$: otherwise a maximal separated set has at most three points and its $2\tau$ neighborhoods leave an empty gap of size at least $1/3-4\tau>1/8$. This is impossible for $p=3$; for $p\ge5$ it gives $n_y\ge6+3(p-4)=3p-6$, contradicting (12) and $d_*\le c+7/10^4$.

Select two such columns as $S$. Each has $n_y\ge p-1$, since every third point is at distance at least $\tau$ from one of a separated pair. Hence

$$
                   \sum_{y\notin S}d_y\le14q/r.
$$

In each selected column the graph of pairs at distance $\ge2\tau$ is a star, possibly a single edge. In fact two disjoint edges give $n_y\ge 4+2(p-4)=2p-4$: there are at least two further counted cross pairs among the four endpoints. A triangle gives $n_y\ge3+2(p-3)=2p-3$. Either is impossible by (12), using $p\ge5$ for disjoint edges. A nonempty intersecting family of two-sets without a triangle is a star.

Subtract a column constant from each selected column so that, apart from its star center, all its phases lift to absolute values at most $2\tau$. In every outside column the circular distance of two phases is at most $d_y+d_{\min}$, by the rectangular difference with $y_0$ in each slice and averaging over $z$. Subtract column constants there too and lift to this bound. On any simple cycle the total error contributed by entries other than the two centers is now bounded by

$$
               \epsilon=8\tau+4\sum_{y\notin S}d_y<1/10 .
$$

If the centers are in the same row, lift their two phases together with zero into an interval of length at most $2/3$ containing zero. A cycle uses them with opposite signs if it uses both. This contradicts the first cycle property. Thus they are in distinct rows. Lifting each as close to zero as possible, their two absolute values sum to at least $1-\epsilon$. In representatives between zero and one their total distance from $1/2$ is at most $\epsilon$. It follows that all cycle pairings of this lift differ from those of (10) by at most $2\epsilon<1/2$. Every integral pairing therefore agrees exactly with that of (10), which is half-integral. The spanning property proves (10) in the phase class.

## 4. The binary cuts behind the rule

In each slice the bipartite support of $U_z$ is connected: a component with $a$ rows and $b$ columns must satisfy $aq=bp$, and the line sums are positive. On its support $T_z=0$. By (10), modulo one, $T_z$ is $F^0$ plus row and column constants. Propagating along this connected graph shows that after a common gauge change the constants are multiples of $1/2$. Since all entries of $T_z$ are in $[0,1)$,

$$
  2T_z(x,y)={\bf1}_{\{A,B\}}(x,y)\ \oplus\ P_x\ \oplus\ Q_y ,    \tag{13}
$$

where $\oplus$ is binary addition and $P,Q$ are indicators of subsets of the two axes. Complement both if necessary so that $h=|P|\le(p-1)/2$. Write $t=|Q|$, and for $i=A,B$ put

$$
 \eta_i=P_{x_i}-Q_{y_i},\qquad u_i=U_z(i).
$$

Call the two positions marked, and a mark mismatched if $\eta_i\ne0$. Outside these two positions $U_z$ is supported in the rectangles where $P=Q$. At a matched mark we have $u_i=0$. Subtracting the total carried by the columns in $Q$ from that carried by rows in $P$ gives

$$
                   hq-pt=\sum_i\eta_i u_i=D.                    \tag{14}
$$

A slice with $h>0$ is **special**. As $p\nmid hq$ it must have a mismatch, and (5) holds. If $h=0$ the slice is **ordinary**. Every column in $Q$ must then be a marked column, with its mark carrying all $p$ units of $U_z$. Say such a column is flipped. If $m_i$ counts ordinary slices flipping column $y_i$, then

$$
                            pm_i+M_i=r .
$$

Both columns could be flipped on the same ordinary slice.

The sum of the entries in (13) divided by two is

$$
                  1+\tfrac12\big(hq+(p-2h)t\big)-a_0,
$$

where $a_0$ is the number of mismatches. On an ordinary slice this is $1+(p-2)t/2$. Substitution of (14) and the equations for $m_i$ gives precisely (8), now with an arbitrary list of special slices. An equivalent expression is $s=cr$ plus the sum of

$$
         f(h)q-a_0-
          \frac{p-h-1}{p}\sum_{\eta_i=+1}u_i
          -\frac{h-1}{p}\sum_{\eta_i=-1}u_i                      \tag{15}
$$

over those slices. Thus the correction to $f(h)q$ per special slice lies between $-2p-2$ and zero.

## 5. Why the slack condition is necessary

Write $\Delta$ for the left side of (7). A word of integral nonnegative coefficients representing the point of (13) can be made at cost

$$
                                s+\Delta .                       \tag{16}
$$

To see this, choose two signs $\sigma_A,\sigma_B\in\{-1,1\}$ and add $\sum_i\sigma_i E_i/2$ to every slice. The global point is unchanged by the last-axis relation. Apart from the marked toggles, each slice was half the indicator of the cut $P\ne Q$. Replace that half cut by the full indicator of one of its two rectangles, denoting by $\xi=+1$ the rectangle $P=1,Q=0$ and by $\xi=-1$ the rectangle $P=0,Q=1$. Their difference is $P_x-Q_y$, which evaluates to zero. The remaining coefficient at a mark is an integer correction: $(1+\sigma_i)/2$ for a match, $(-1+\sigma_i)/2$ for a mismatch.

At a mismatch the resulting coefficient is zero precisely for $\xi=-\eta_i\sigma_i$. If this requirement is violated the coefficient is $+1$ when $\sigma_i=+1$, and $-1$ when $\sigma_i=-1$. In the latter case repair it by adding the whole line of $p$ entries through this column. This does not change the evaluation. The extra cost, relative to the real optimum, is computed by summing the final word against $U$: indeed $1-U$ is a global lower supporting functional giving $s$ at the point. Thus a violation at $i$ costs respectively $u_i$ or $p-u_i$. Matched marks and unmarked cut entries cost nothing against $U$.

On an ordinary slice we may choose the full or empty column independently at **each** flip, because every such column is itself a line relation. All its requirements can be met. A special slice with a single mismatch is also free. On a double slice both requirements are compatible if and only if $\sigma_B=-\rho\sigma_A$. Otherwise violate just the cheaper of the two. When $\sigma_A=+1$ this price is $u_A-L$, and when $\sigma_A=-1$ it is $H-u_A$: intersect $[0,p]$ with the constraint $0\le\rho u_A+\eta_BD\le p$ to see the two endpoints.

For each sign choice just one type $\rho$ is incompatible. Summing and then minimizing over the four choices proves (16), also when a type is absent. As (16) is an integer, $\Delta<1$ would give a word of length at most $\lceil s\rceil$, a contradiction. In particular there must be double slices of both types.

## 6. Realizing every retained list

Conversely take a list in §2 passing all the tests. Let its length be $\ell\le3$. We give a three-dimensional array (13) and a dual $U$ meeting all the line-sum constraints, and then prove that its point is a hole at degree $\lceil s\rceil$.

**Special slices.** In each choose $P$ to include exactly the marked rows with positive sign among the two marked rows; complete it to size $h$ with other rows. Choose $Q$ to include exactly the marked columns with negative sign among the two marked columns; complete to $t=(hq-D)/p$. These counts are possible since $h\le(p-1)/2$, $h\le2$, $|D|\le2p$, and (1) holds.

Assign $u_i$ to the mismatched entries and zero to the other entries with $P\ne Q$. Fill the two rectangles with $P=Q$ by nonnegative transportation tables for the residual margins. On each side the row and column totals agree by (14). There is at most one matched mark, and it lies on the side of size $p-h\ge2$; it must receive zero. This is possible: its row demand plus its column demand is at most $q+p$, whereas the total on this side is at least $2q-2p$. For example, pay its row from the other columns, then fill the remaining rows in proportion to the remaining column demands. This construction works for every choice in (5), including both endpoints of each interval.

**Ordinary slices.** Write $n=r-\ell$, and

$$
        D_{xy}=r-\sum_{\text{special }z}U_{xyz}.
$$

In the $n$ remaining slices choose $m_i=(r-M_i)/p$ flips of column $y_i$, the two sets of slices disjoint. These are nonnegative integers and their sum is at most $2r/p<n$. Take $P$ empty and $Q$ the flipped columns. For a flipped column put its full $p$ units at the mark. For a column $y_i$ not flipped put zero at its mark and give entry $x\ne x_i$ the value $D_{xy_i}/(n-m_i)$. Its sum is $p$, since $D_{x_i y_i}=pm_i$ and $\sum_x D_{xy_i}=pn$.

For the other $q-2$ columns let $R_{xz}=q-\sum_{i=A,B}U_{xy_i z}$, and write $\bar R_x$ for its average over ordinary slices. Use

$$
               U_{xyz}=\frac{D_{xy}}n+
                              \frac{R_{xz}-\bar R_x}{q-2}.
$$

The line sums are correct since $\sum_{y\notin\{y_A,y_B\}}D_{xy}=n\bar R_x$ and $\sum_x R_{xz}=p(q-2)$. These values exceed $9/10$: $D_{xy}\ge r-3p$ and $q-2p\le R_{xz}\le q$. The same lower bound holds off the marks in unflipped marked columns. This completes the construction.

**An integral point with no short integral word.** The reduction modulo two of $2T$ in (13) is a sum of arrays each missing one axis. Lift their individual indicators integrally and subtract: each lifted array evaluates to zero, and all remaining entries are even. Thus $T$ defines a lattice point. Its optimal real cost is $s$ by $U\ge0$, $UT=0$ entrywise, and the line sums. In particular $s$ is a half-integer.

Suppose an integral word of cost at most $\lceil s\rceil$ represents that point, and call its nonnegative integral tables $W_z$. Its slack against $U$ is at most $1/2$. On an ordinary slice without flips it is therefore supported on the two marks. By the last-axis relation $V(W_z-T_z)$ is independent of $z$. Reading it on this unflipped slice gives

$$
              V(W_z-T_z)=V(v_AE_A+v_BE_B),\qquad
                         v_A,v_B\in\mathbb Z+1/2 .               \tag{17}
$$

Now vary the parameters of the double slices independently in their intervals, rebuilding the corresponding dual tables $U'_z$ there only. These need not give a global dual: each $1-U'_z$ is a valid **slice** lower bound, and that is all we use. Pair each with (17) and sum. The pairings with $T$ still total $s$ by the support condition, and the original $1-U_z$ sum to zero. Hence

$$
 \sum_{xyz}W_{xyz}\ \ge\
                 s+\sum_z\sum_{i=A,B}(u_i(z)-u_i'(z))v_i .
$$

Taking the favorable endpoint in every double slice gives at least

$$
              s+\Delta\big(|v_A+v_B|+|v_A-v_B|\big)\ge s+1.
$$

Here each type contributes its chosen side of the interval sum, and $2\max(|v_A|,|v_B|)\ge1$. This contradicts the proposed word. Thus all retained choices give genuine holes.

## 7. Why only the stated lists occur

### Two special slices

With exactly two special slices there must be two doubles of opposite types. Exchanging the labels of the marks if needed, one has signs $(-,+)$ and size $h$, and the other has equal signs and size $k$. Set $j=k$ for two negatives and $j=-k$ for two positives. Let $a,b$ be the contact masses of the first slice and $a',b'$ those of the second. Condition (7) now says simply that all four masses lie in $[1,p-1]$. Equations (14) and (6) give (3), which imply

$$
 \begin{aligned}
 2a&\equiv 2r+(j-h)q,&\quad 2b&\equiv 2r+(j+h)q,\\
 2a'&\equiv(h-j)q,& 2b'&\equiv-(h+j)q
 \end{aligned}                                                   \tag{18}
$$

modulo $p$. They are all integers or all strictly half-integral, by (3). Conversely, in either common fractional class each line of (18) determines its two entries uniquely in a half-open interval of length $p$, and (3) follows: twice each asserted difference is divisible by $p$, and the differences are integers. Test the interval restriction. Substituting in (15) gives (4).

If $h=j=1$, the integral branch fails because $a'\equiv0$. In the half-integral branch the representative $a'=p/2$ is fine. For the other three entries, the excluded half-integers at the endpoints modulo $p$ are exactly those for which the double is congruent to $\pm1$. This gives precisely the test in (2). It always fails at $p=3$.

For $p\ge5$, at least one of $(1,2),(1,-2)$ works in the integral branch. The last two residues in (18) are then nonzero. For the first two, the possible multipliers $j\pm1$ form the two disjoint pairs $\{1,3\}$ and $\{-1,-3\}$ modulo $p$. At most one pair contains $-2r/q\bmod p$. Hence there is always a hole of degree at most

$$
                   \left\lceil cr+(f(1)+f(2))q-4\right\rceil .  \tag{19}
$$

### Smallest prime three

For $p=3$ all special slices have $h=1$. Three suffice. In the following table each entry is a pair of contact masses, and the column headers show the signs on the three slices.

| $(d,e)$ | $(-,-)$ | $(-,+)$ | $(+,-)$ |
|:--:|:--:|:--:|:--:|
| $(1,1)$ | $(1,1)$ | $(1,2)$ | $(2,1)$ |
| $(1,2)$ | $(1,1)$ | $(3/2,5/2)$ | $(5/2,3/2)$ |
| $(2,1)$ | $(2,2)$ | $(5/2,3/2)$ | $(5/2,1/2)$ |
| $(2,2)$ | $(2,2)$ | $(1/2,5/2)$ | $(5/2,1/2)$ |

Each entry satisfies (5) with $D\equiv d$; the totals give (6), and the interval slacks on both sides for each type are at least one. By (15) these give

$$
                s=\frac43 r+2q-\frac{21+e}{3}
                         =\lceil4r/3\rceil+2q-8 .
$$

Conversely at least three special slices are needed. With exactly three, one is a double of two negative signs and at most two positive signs occur in total. Hence (15) gives $s\ge4r/3+2q-8$, as required on taking ceilings.

### Eliminating all larger lists

The function $f$ is increasing up to $(p-1)/2$. Four or more special slices cost at least $cr+4(f(1)q-2p-2)$ by (15), greater than the available upper bound for either case. For $p\ge5$, three slices with at least one of size two or more cost at least $cr+(2f(1)+f(2))q-6p-6$, also too much. Two slices both of size at least two are excluded by $f(2)-f(1)=1-3/p\ge2/5$. If a slice of size three or more occurs, $p\ge7$ and $f(3)-f(2)=1-5/p\ge2/7$ likewise excludes it. These strict comparisons all follow from $q\ge256p$. Together with §§3–6 this proves the bounded rule.

When $p\ge5$ and $q\ge p^2$, three slices of size one can be discarded too. One must have two negative signs, and the remaining two have at most one positive each. Formula (15) gives the lower bound $cr+3f(1)q-2p-2$. It exceeds the unrounded right side of (19) by $2q/p-2p+2>0$. The surviving two-layer choices are exactly those in §1. The choice $(1,1)$ when available beats all other choices by $f(2)-f(1)\ge2/5$ in the coefficient of $q$, since all corrections in (15) total $O(p)$ with absolute value at most $4p+4$. This proves (2).

## 8. Higher prime powers

Raising the exponents gives a direct sum of lattice copies, each carrying one copy of the original step set; see [F, §2]. The real and integral costs each add over the copies. A hole in one copy gives an upper bound for the full sum.

There is a rounding subtlety in the converse. A strict gap in a single copy need not by itself give an integer degree between the costs. Instead take a first hole of the full sum. In every copy choose a vertex center as above. Every optimal fractional coefficient is still below one, by subtraction in the full sum. For any copy with a strict gap between the costs the first cycle property holds, and the total cost bound gives $d_*\le c+7q/r$ in that copy. Consequently (11)–(12) and the two selected columns give a cost of at least $cr$ in **each** such copy. There cannot be two, since $2cr>cr+7q$. The other copies have equal real and integral costs, hence these costs are integers. Subtracting them from the degree exhibits an integer-degree hole in the remaining copy. This proves the assertion about powers.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §2: costs, phase cycles and direct sums.

[P] [*The positive first-hole constant in three-prime cyclotomic polytopes*](positive-first-hole.md), §§2 and 5: the cycle obstruction and a coarse upper construction.
