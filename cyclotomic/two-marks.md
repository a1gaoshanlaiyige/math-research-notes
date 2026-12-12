# Two marked lines and the exceptional nine-line patterns

*Research manuscript · 12 December 2026. Computer-assisted proof, not externally refereed. No priority claim is made.*

**中文导读。** 三个奇素数充分大且大小可比时，上篇的有限公式要在一个极大的固定盒子里搜索。这里除几类明确的同余外，只用一套标两条线、另一方向至多六条线的小表，外加两个只有九条线的图。九线图不是形式上的余项：当 $q/p\to1.7,\ r/p\to2.2$ 时，其中一个图给出唯一胜出的价格。每个最早点上的极端最优实表示都只用半整数。这最后一句限于本文定理指定的非共振区间，不是对整个多面体整性的判断。

## 1. Statement

Let $p<q<r$ be odd primes. We use the positive convention of [F]: $C_m$ is the convex hull of the $m$th roots of unity in the realification of $\mathbb Z[\zeta_m]$, and $\delta_m$ is the first positive integer $k$ for which some lattice point of $kC_m$ is not a sum of $k$ lattice points of $C_m$. Throughout, $m=p^a q^b r^c$ with $a,b,c\ge1$.

Fix any constant $D$. Assume $p$ sufficiently large in terms of $D$ and

$$
                   r\le Dp,\qquad 3r-q\ge4p.                     \tag{1}
$$

The opposite strict inequality has a five-price formula [V]. Thus one may, for example, take $D=256\cdot10^6$ and use [L] for $q\ge256p$, [C] for $q<256p,\ r\ge10^6 q$ to handle the rest. Call a triple **resonant** if

$$
               2q,\quad 2r,\quad 2(q+r)
             \quad\text{include a residue }\pm1\bmod p.          \tag{2}
$$

**Theorem 1.** Under (1), for a nonresonant triple the answer is the least of the following available prices:

* the two-mark lists of §2, in the three choices of direction and with at most **six** lines in the longer of the two remaining directions;
* the two nine-line patterns of §2.

Every extreme optimal real word at a first hole on a nonresonant triple has entries in $\{0,1/2\}$, and just one nonzero lattice copy is needed even at prime powers. The numerical bound six is for obtaining the minimum; it is not asserted that every minimizing pattern has this bound.

**Theorem 2.** If (2) holds, use the two-mark lists and, only if $r<6p$, the following reserve in place of the nine-line patterns. Enumerate at most **four** lines in the $r$ direction, **six** in the $q$ direction, and **twenty-five** in the $p$ direction, using a common denominator at most sixteen. The precise test is in §2. Only one nonzero copy is needed here too.

The role of the two nine-line patterns is not merely to simplify an elimination. For primes tending to infinity with

$$
                       q/p\to17/10,\qquad r/p\to11/5
$$

the first of those patterns wins, and

$$
          \delta_m=\left\lceil\frac{3(p+q+r)}2\right\rceil-11.   \tag{3}
$$

In particular a theory requiring two marked lines in *some* direction of every extreme first-hole representation would be false. See §7.

## 2. The rules

Use labels $(x,y,z)$ on axes of lengths $p,q,r$. The price of a line is its length. For a list of lines with amplitudes $\theta_\ell$ strictly between zero and one put

$$
     W=\sum_\ell n_\ell\theta_\ell,\qquad
     d(v)=\left\lfloor\sum_{\ell\ni v}\theta_\ell\right\rfloor ,
     \qquad |d|=\sum_v d(v).
$$

Here $n_\ell$ is the line length. A listed candidate is available exactly when, writing $I(d)$ for the minimum price of a nonnegative integral line cover of $d$,

$$
         I(d)>\lceil W\rceil;\qquad
         \text{its price is }\ \lceil W\rceil-|d| .              \tag{4}
$$

The cover may use **all** coordinate lines. One needs only lines meeting a demand, with multiplicities zero, one or two. No linear programming oracle is required.

### Two marks

All amplitudes are $1/2$. Choose $R$ among $p,q,r$, and call the remaining lengths $P<Q$. In the $P$-by-$Q$ rectangle use two marks $A=(0,0),B=(1,1)$, each carrying a selected $R$-line. In one slice perpendicular to these lines, a selected row costs $Q$, a selected column costs $P$.

Make an unordered list of special slices, with the following data on each:

* positive integers $h,t$ (row and column counts), with $2\le n:=\sum h\le6$;
* two signs $\eta_A,\eta_B\in\{0,1,-1\}$, not both zero. Among the marks select just the rows with sign $+1$ and just the columns with sign $-1$. Require these counts to fit $h,t$; complete the counts with fresh labels, always distinct from marked labels and from earlier fresh labels on this axis;
* the test $|hQ-tP|\le2P$. Thus at most five $t$'s need be tried per choice of $h$.

Require at least one double with opposite signs and one double with like signs (a double has no zero sign). For each mark $i$ separately add $m_i'$ ordinary slices, each containing only its column, with

$$
              m_i'\in\mathbb Z_{\ge0},\qquad
                           0\le R-Pm_i'\le nP .
$$

It is convenient, though optional, to test the existence of numbers $u_{ij}$ at each mark $i$ in each special slice $j$ satisfying

$$
 \begin{split}
  &0\le u_{ij}\le\min(P,R),\qquad u_{ij}=0\text{ if }\eta_{ij}=0,\\
  &h_j Q-t_j P=\sum_i\eta_{ij}u_{ij},\qquad
                    R=P m_i'+\sum_j u_{ij}.                     \tag{5}
 \end{split}
$$

This is just an interval test: single signs are forced, and on a double the second mass is a fixed constant plus or minus the first. Group the doubles by slope. The two totals determine the sum in each group, so one checks whether each sum belongs to the sum of its intervals.

Writing $k=m_A'+m_B'+\sum t$, we have

$$
           W=R+\frac{nQ+kP}{2},\qquad
       |d|=m_A'+m_B'+\sum_j(h_jt_j+\#\{i:\eta_{ij}\ne0\}).
$$

Here is a fast integral cover test. Enumerate the sixteen choices of $R$-lines at the four positions using the two marked rows and two marked columns. Pay $R$ apiece. For each uncovered mark $i$, pay $Pm_i'$ on ordinary slices. On a special slice choose any subset of its $h$ rows and pay $Q$ apiece. For each still uncovered positive mark (neither its $R$-line nor its row was taken), pay $P$. For each of the $t$ columns independently choose the cheaper of:

1. pay $P$;
2. pay $Q$ if this column contains a negative mark without its $R$-line, plus $R$ per row-column intersection in it still uncovered by the chosen rows and the four initial choices.

Take the minimum in each slice and then over the initial choices. This gives $I(d)$. Indeed every $R$-line at a demand outside the four positions is private to that one demand by freshness. A missing column at a positive mark or missing row at a negative mark likewise serves just that mark. The only demand on an ordinary slice is its mark. The unmarked columns have identical tests, so $t$ need not be looped over.

### The nine-line patterns

Again use halves. Fix two labels $0,1$ in the $p$ direction. Use families $A,B$ of lengths $(r,q)$ in pattern I, $(q,r)$ in pattern II. A member is described by its fixed $p$-label and its other fixed label. In both patterns take

$$
          A_0,A_1,A_2:(0,0),(0,1),(1,0),\qquad
          B_0,B_1,B_2:(0,0),(0,1),(1,2).
$$

A $p$-line is specified by the pair of the other fixed labels, in the order used by $A,B$. Use the following three:

| Pattern | $p$-lines | Demand total |
|:--|:--|:--|
| I | $(0,3),(0,4),(1,2)$ | 11 |
| II | $(0,3),(1,2),(2,0)$ | 10 |

In each case $W=3(p+q+r)/2$. Apply (4) directly.

### The reserve at resonance

Use counts $3\le m_r\le4,\ 3\le m_q\le6,\ 3\le m_p\le25$. Enumerate the label coincidences of these lines, excluding repetitions of the same line. One can use at most 35 labels on each axis. Take a denominator $2\le D_0\le16$ and amplitudes $j/D_0$ for $0<j<D_0$, and test (4).

For fewer independent parameters choose the longer two families first. For each pair $(y,z)$ the only necessary choices of amplitude of a $p$-line, besides absence, are the nonzero fractional parts of $-a_{xy}-b_{xz}$ at some $x$, where $a,b$ are the amplitudes on the $r,q$ lines, zero at missing lines. Indeed an actual selected $p$-line must have a contact with integral total. For this reduced enumeration it suffices to choose up to ten amplitudes before using the local lists.

## 3. Why these are the right tests

We recall [B, §2] and [V, §2] to fix the scope of the reduction. The real word cost of a point in the squarefree copy is the minimum mass of a nonnegative representing array. The integral cost requires an integral array. Every coordinate line represents zero. The only lattice points of the unit polytope are the steps and zero, so a first hole means an integral cost larger than the ceiling of the real optimum. The costs add across the rotated lattice copies at prime powers. Copies on which the costs agree can only be zero at a first hole, since otherwise one subtracts their common integral cost. Every real optimal array at a first hole has entries below one, by subtracting a step. Each strict copy costs at least $r$, and the full first degree is at most $11r$ by [F].

Choose an extreme optimal array $T$ on each strict copy. Under (1) the sparsity result [B, §2.1] gives a bounded number of lines, depending only on $D$, with

$$
            T=\sum_\ell\theta_\ell\mathbf 1_\ell-d,\qquad
                        s=\sum T=W-|d| .
$$

All demands and their total are bounded in terms of $D$. Conversely every proposed pattern in §2 has this form and represents a lattice point, since its evaluation is that of $-d$. If (4) holds it has no integral word within the indicated degree by [B, §2.3]: adding $d$ to such a word would give a nonnegative integral kernel table of mass at most $\lceil W\rceil=O_D(p)$. The three-anchor identity writes it as an integral sum of lines with total absolute weighted cost at most seven times its mass. There are only $O_D(1)$ lines, so each has a private cell and every coefficient is nonnegative. This would be a cover. Conversely, any such cover gives an integral word by subtracting $d$.

As in [V, §2], there is a dual slack $U\ge0$ with every line sum equal to its length and $UT=0$ entrywise. In particular $U\le p$ and

$$
         W=\sum_{\rm contacts}U(v)\sum_{\ell\ni v}\theta_\ell
                  \ \ge\ \max\{m_r r,m_q q,m_p p\}.              \tag{6}
$$

A contact here means an intersection of at least two selected lines. The contacts having integral total amplitude have full incidence rank on all selected lines. In every direction at least two lines are selected and the fixed positions of this family use at least two distinct labels on either other axis. If a family has size two, every amplitude is a half. For size three or four the whole array has denominator at most four or sixteen, respectively: the full-rank projected cycle equations of [V, §2] have coefficients in $\{0,\pm1\}$, so the three-by-three determinant bound of [V, §5] or Hadamard's bound applies, followed by the connected-slice propagation in [V, §2].

For a two-line family, the slice description and (5) are necessary by [V, §2]; the actual ordinary columns for a mark have total slack $P$ apiece. A special slice has at least one mismatch by coprimality, and $t\ge1$ since $hQ>hP$. When there is just one strict copy, there must be doubles of both types, by the complementary rounding in [V, §2].

We may pass from an actual two-mark array to the fresh labels used in §2 without making the cover any cheaper. In particular, if both row and column at a mark were selected, move both to fresh labels. The old triple supplied just the single demand at that row-column meeting. Each special slice has exactly the same demands as before, indexed by its row-column meetings and its mismatches. Ordinary slices with both flips can be separated, as there are boundedly many flips. There is a map from the new demands back to the old ones, bijective, taking every collinear set on a coordinate line to a collinear set in the same direction: send fresh labels to their old values and split ordinary slice labels to their original slice. Thus any cover maps to a cover of no greater price. This justifies using the split normal form, not merely a subclass of the possible coincidences.

### Two useful upper bounds

There is always a two-mark example with the marks of length $r$ and

$$
                   W\le2r+3q .                                  \tag{7}
$$

Use a mixed layer with $h=1$, signs $(-,+)$, and a like-sign layer with $h=2$, both negative for $j=2$, both positive for $j=-2$. The four masses $u,v,u',v'$ are the integer representatives in $[1,p-1]$ given by

$$
    2u\equiv2r+(j-1)q,\quad 2v\equiv2r+(j+1)q,\quad
           2u'\equiv(1-j)q,\quad 2v'\equiv-(1+j)q\pmod p .
$$

One choice works: the two pairs of multipliers $\{1,3\}$ and $\{-1,-3\}$ are disjoint modulo $p$. The equations determine $t$ in each slice and the ordinary counts by (5), all integral and nonnegative since $r>p$ and the sum per mark is below $2p$. The signs fit: in the mixed layer $t\ge1$, in the negative layer $t\ge3$ and in the positive layer $t\ge1$.

For clarity we record a cover certificate that will also apply below. Assign each mismatch its prescribed mass. Complete the $h$-by-$t$ rectangle of row-column meetings with the remaining margins of the selected rows and columns. These are nonnegative and balanced by (5), so taking products of margins divided by the common sum works. Put $p$ on each ordinary demand. All selected lines receive their own prices, while any unselected line receives at most its price: the only possibly repeated diagonal position occurs in mixed layers, and here there is just one. Each meeting receives at most $p$ by the column sum. The sum of demand masses is $W$. We may vary the masses of a double freely along its full interval, refilling the rectangles, **without** maintaining the two marked totals. Fix any integral cover; let $\sigma_i\in\{0,1\}$ be its choices of the two marked lines (all demands are one). Comparing the price with the varied masses gives the lower bound

$$
           W+\sum_i (1/2-\sigma_i)(M_i^{\rm new}-M_i),             \tag{8}
$$

where $M_i$ denotes total mismatch mass at that mark. Indeed the total mass changes by half the change of the marked totals, since every demand lies on two selected lines. A change on a mixed double has equal components, one on a like double opposite components. According to the two signs in (8), one type can therefore produce a gain equal to its one-sided interval slack. If on each type the aggregate distance from either endpoint is at least one, (4) holds. In the integer example all four masses lie in $[1,p-1]$, giving this slack. The same certificate works for several mixed layers whenever their number times $p$ is at most $r$.

For any pattern satisfying (5) in this orientation one has

$$
  W=2r+G,\qquad
  G=\sum_j G_j,\qquad
  G_j=h_j q-\sum_{\eta_i=+1}u_{ij}
      =t_jp-\sum_{\eta_i=-1}u_{ij}.                              \tag{9}
$$

This follows by adding the two expressions and using the marked totals. In particular the integer example gives (7).

If the triple is nonresonant, we have the sharper bound

$$
 W_*=q+r+p\left(\left\lfloor\frac{q+r}{p}+\frac12\right\rfloor-
                                   \frac12\right)<2(q+r).         \tag{10}
$$

Use the construction in [V, §3, (7)] with two $q$-lines instead of three. Explicitly use two $h=1$ layers with signs $(-,+)$ and $(-,-)$. Take $u'=p/2$, take $u,v'$ respectively the representatives in $(0,p)$ of $r-p/2,-q-p/2$ modulo $p$, and set $v=2(q+r)-W_*$. These four masses give (5), with $t_1\ge1,t_2\ge2$ and nonnegative ordinary counts. They lie in $[3/2,p-3/2]$ by nonresonance, so (8) proves availability.

### Counting copies and long lines

For bounded numbers of lines the term $|d|$ is $O_D(1)$. We shall use compactness for the coarse exclusions: if an exclusion failed for arbitrarily large $p$, pass to a subsequence on which all bounded integer counts are constant and

$$
        Q_0=\lim q/p,\quad R_0=\lim r/p,\quad
        S=Q_0+R_0,\quad M=\lim W/p .
$$

Use total $W$ over strict copies until only one remains. We have $R_0\ge Q_0\ge1$, $3R_0-Q_0\ge4$ and $R_0\ge5/3$. By (7), $M\le2R_0+3Q_0$. In the nonresonant case also

$$
        M\le2S,\qquad M\le S+j+1/2
                 \quad\text{if } j+1/2\le S<j+3/2 .             \tag{11}
$$

This uses the upper value at a jump.

We use the following overlap bound, including for arbitrary subfamilies of the selected $r$- and $q$-lines. For each $p$-label $x$ let $a_x,b_x$ be their respective counts; let $H_x$ count pairs at that label whose amplitudes sum to at most one. For halves we may omit pairs forming a triple. Write $H=\sum H_x$. On one copy

$$
  W\ge \sum_x \left(a_xr+b_xq-
                       \min\{a_xr,b_xq,pH_x\}\right).             \tag{12}
$$

Indeed charging one $U(v)$ to each incident selected long line costs at most the available mass in (6), except for a possible double charge at one of the listed pairs. Half-amplitude triples have $U=0$.

In particular any strict copy has limiting cost at least $2R_0$. If it has exactly two $r$-lines, take also two $q$-lines; the $r$-lines use distinct $x$, so (12) gives at least $2S-2$. If it has more, the bound $3R_0$ suffices. Two copies with exactly two $r$-lines each would give $4S-4>2R_0+3Q_0$ since $2R_0+Q_0>4$. If one has at least three, two copies would cost at least $5R_0$, forcing $Q_0=R_0\ge2$ and counts three and two. Then the two-line copy costs at least $2S-2>2R_0$. Thus just one strict copy remains.

Put $m_1=m_r,n_1=m_q$. If both are at least three, take three lines in each family, each triple using at least two $x$ labels. Then $H\le5$, giving $M\ge3S-5$ and therefore $R_0\le5$. In particular $r<6p$ for large $p$, and $m_p\le25$ by (6). Always $m_1\le5$; equality requires $R_0=Q_0\ge2$ and $M=5R_0$. Then each of at least two $x$ labels of the $q$ family would need at least $Q_0$ incident $r$-lines, by (12). This gives $Q_0=2$. Such a limit cannot be resonant: an even integer equal to a multiple of the odd $p$ plus or minus one requires an **odd** multiplier, whereas $2Q_0,2R_0,2S$ are all even. In the nonresonant case (11) already excludes five. This proves $m_1\le4$.

## 4. A six-row bound

The following inexpensive comparison is helpful both for two marks and in treating the reserve. Write $a=q-p$ in this section only, and $\lambda=Q_0-1$.

### A replacement using two mixed layers

Suppose $0\le\lambda\le0.65$ and $R_0>2$. Then

$$
                         M\le2R_0+1.5+3\lambda .                  \tag{13}
$$

Here are the details, including the congruence check for later use. Use $k$ mixed layers with $h=t=1$, called cheap layers. On each write the positive and negative masses as $p-\mu,p-a-\mu$ with $0\le\mu\le p-a$. Add one equal-sign layer with masses $b_A,b_B$ and total $B$. Put $H_0=ak+2\sum\mu$. With $k_i$ negative occurrences of mark $i$ the two total special masses are

$$
 M_i=b_i+kp-ak_i-\sum\mu .
$$

Their congruences to $r$ modulo $p$ say exactly

$$
 \begin{split}
      H_0&\equiv B-2r\pmod p,\\
      b_A-b_B&=a(k_A-k_B)+pj,\qquad
                       j\equiv(2r+H_0-B)/p\pmod2 .
 \end{split}                                                     \tag{14}
$$

The endpoint slacks for (8) are at least one when

$$
       ak+2\le H_0\le2kp-ak-2,\qquad
                    |b_A-b_B|\le p-|B-p|-2 .                    \tag{15}
$$

Take $k=2$ and a negative layer $(h,t)=(1,2)$, so $B=p-a$. Take the least integer $H_0\ge2a+2$ in (14), which is below $2a+2+p$ and satisfies (15). For even parity take $j=0$ with balanced counts, and for odd parity take opposite extreme counts and $j=\pm1$ so the difference has magnitude $|p-2a|$. This is at most $p-a-2$ for large $p$ since $2\le a\le0.66p$. These choices give valid masses. The two $M_i$ are at most $3p$, so congruence and $r>2p$ give $M_i\le r$. The repeated diagonal presents no problem since $2p<r$. Apply (8) and use $G=q+(ak+H_0)/2$ to get (13).

### A bound for a two-mark optimum

If the marked direction is not $r$, the counted rows number $m_r\le5$. Suppose it is $r$ and the number $n=m_q$ is at least seven. By (6) and (7), $R_0\ge2Q_0$. In fact $R_0>2$: equality forces $Q_0=1$, impossible at resonance by the parity observation above or away from resonance by (11).

For each special layer, $G_j\ge h_j a$ by (9). Thus $7\lambda\le3+3\lambda$, so $\lambda\le3/4$. If $\lambda>1/2$, the required like-sign layer pays, over $h_j a$, at least $2(p-a)$ when $h_j=2$ with two positives (then $t_j\ge2$); in all other cases at least $p$. It follows that

$$
                         7\lambda+2-2\lambda\le3+3\lambda ,
$$

which is impossible.

Now $\lambda\le1/2$, so we use (13). Every layer other than a cheap one costs at least $p+\max(0,h_j-2)a$. Indeed for $h_j=1$ use $t_j\ge2$ in a noncheap mixed layer, or (9) directly. With two positive signs the charge is $t_jp$ and $t_j\ge h_j-1$; for $h_j\ge3$ one may also use $h_j q-2p$. These bounds imply at least $2+3\lambda$ in limiting cost over $2R_0$ if there are two or more noncheap layers: for $j$ such layers use $j+\max(0,n-2j)\lambda$. This contradicts (13).

The only noncheap layer is therefore the required like-sign layer. If it has $h\ge3$, (9) gives a total limit at least $1+n\lambda$, forcing $\lambda\le1/8$; yet its own cost is at least $2p$ since two positives require $t\ge h-1$. If $h=2$ with two negatives the total is at least $2+n\lambda$ in the limit. Thus only two possibilities remain:

1. $h=1$, both signs negative, $t=2$ or $3$, $B=p-a$ or $2p-a$, and $\lambda\le1/8$;
2. $h=2$, both signs positive, $t=1$, $B=p+2a$, and $\lambda\le1/4$.

For the second, the lower bound $t+(n-2)\lambda$ forces $t=1$ and the asserted bound. In both cases $k=n-h\ge5$. The original slacks satisfy (15) by the necessary rounding test [S, §5]: for fixed marked roundings, a double which cannot be satisfied costs the smaller of its two possible violations; this is the distance to the corresponding endpoint. Changing both roundings interchanges the endpoints. These distances **sum** within a type. Their sums are half-integers by (14), and a sum below one gives an integral cost at most the ceiling of the real optimum.

Let $G_e=q$ in case 1 and $G_e=p$ in case 2. Since $G=G_e+(ak+H_0)/2$, (13) gives $\limsup H_0/p\le1+(6-k)\lambda\le1.25$. But $2r\ge M_A+M_B=2kp-H_0+B$, so $R_0>4$. Replace $k$ by three. In case 1 also replace $2p-a$ by $p-a$ if needed. Take the least $H_0'$ in the same residue class above or at $3a+2$. Then $H_0'\le H_0$, and the upper bound in (15) holds. Both parities in (14) work: use difference $a$ in magnitude for even parity and $|p-3a|$ for odd, both within (15), using $a\ge2$ and $a/p\le0.26$. All new marked totals are at most $4p<r$ and the diagonal charge is at most $3p$. The new list therefore gives a hole by (8). It costs no more: the original demand count is

$$
                  k+ht+2+(2r-B+H_0)/p .
$$

The change $t=3$ to $2$ in case 1 cancels the change of $B$ in this count. Subtracting demands, the old cost less the new is

$$
           (a/2-1)(k-3)+(1/2-1/p)(H_0-H_0')\ge0 .
$$

This proves the bound for finding a two-mark minimum.

### The reserve also has at most six $q$-lines

Suppose $m_1,n_1\ge3$ but $n_1\ge7$. As above $R_0\ge2Q_0$ and $R_0>2$, whence $m_1=3$. Choose an $x$ supporting just one $r$-line. Write $b$ for its $q$-count and $\Delta=2R_0+3Q_0-M\ge0$. Taking that singleton and the $q$-lines elsewhere, then all three $r$-lines and the $b$ lines at the singleton, gives

$$
   (n_1-b-3)Q_0+\Delta\le R_0\le(3-b)Q_0+b-\Delta .              \tag{16}
$$

If $b\ge3$ use just three of them in the upper bound, giving $R_0\le3-\Delta$, hence $Q_0\le1.5$. Then (13) gives $\Delta\ge1.5$, a contradiction. For $b\le2$ we obtain $Q_0+2\Delta\le2$. By (13) this requires $1.65<Q_0\le2$.

Use the integral or strictly half-integral choice of the mixed and two-positive construction from (7), i.e. $j=-2$, whenever the four masses can be taken in $[1,p-1]$. In the half-integral choice one takes the half-integral representatives of the four congruences; (5) still follows since the doubled congruences have integral undoubled differences and $p$ is odd. The positive layer has $t\le3$ if $Q_0<2$, and at $Q_0=2$ possibly $t=4$. At $Q_0<2$ this saves at least $(2Q_0-3)p+o(p)$ from (7). In particular $Q_0+2\Delta\le2$ forces $Q_0\le1.6$ if this weak estimate is used.

Indeed the two classes cannot both fail for $1.65<Q_0<2$. Failure of the integer class means one of $2r-q,2r-3q$ is zero modulo $p$; failure of the other class means one of $2r-q,2r-3q,q,3q$ is $\pm1$. Together these require $q,2q$ or $3q$ to be $\pm1$ modulo $p$. The limiting multiplier for $q$ or $3q$ must be even, and for $2q$ odd; none is possible in this open interval. At $Q_0=2$, (16) forces $R_0=4$ (here $b=2$). Both $2r-q$ and $2r-3q$ then have limiting even multipliers, so the integer class works. Its two positive masses are $(3q-5p)/2,(q-p)/2$ for large $p$, saving asymptotically $p$. This final contradiction proves the six-line bound and completes Theorem 2.

## 5. Nonresonant triples without a two-line direction

Suppose now $m_1,n_1,k=m_p$ are all at least three, and use (11). We show that the only remaining counts are $3,3,3$.

Four $r$-lines would force $R_0=Q_0\ge2$ by (6). By (12), each of at least two $x$ labels used by the $q$-lines needs at least $Q_0$ of the $r$-lines. Thus $Q_0=2$, impossible since (11) gives $M\le7.5$ at $S=4$. So $m_1=3$, implying $R_0\le2Q_0$. Recall that $H$ in (12) counts eligible overlaps.

**Six $q$-lines.** These require $R_0=2Q_0$ and $M=3R_0=6Q_0$. We have $Q_0>1$ by (11) at $S=3$. Every singleton $x$ of the $r$ family needs at least three $q$-lines there since each overlap pays at most $p$ and $R_0>2$. A double needs at least four by its total mass. This needs more than six.

**Five $q$-lines.** If a singleton $x$ of the $r$ family sees at most one $q$-line, (12) yields

$$
              M\ge 5Q_0+R_0-1\ge 2S+Q_0-1.
$$

Equality throughout forces $Q_0=1,R_0=2$, again impossible. Thus the $r$ counts must be $2,1$. The double needs at least three $q$-lines: otherwise the two $r$-lines there and at least three $q$-lines elsewhere cost $2R_0+3Q_0$. The $q$ counts are therefore $3,2$ in the same order. By (12) with the two $q$-lines at the singleton,

$$
                        M\ge3R_0+2Q_0-2.
$$

Consequently $R_0\le2$, while $5Q_0\le2S$ gives $Q_0\le4/3$. Hence $S<3.5$ and $M\le S+2.5$. Halves are impossible since $1.5R_0+2.5Q_0+1.5>S+2.5$. Also $H\ge5$, as otherwise $3R_0+5Q_0-4>2S$.

For the nonbinary calculation use the integer rank sieve of [V, §5] on the $3+5$ long lines. In the appendix to [V] replace the line beginning `if n==4 and` by

```python
            if max(a)==2 or set(c)!=set(a) or c.count(0)!=3:continue
```

and replace the final assertion and outer driver by

```python
    assert all(D==3 and i>=4 and j>=7 and i+j>=12 for h,i,j in count)

for D in (3,4):
    check(5,D)
```

The label $0$ of the normalized three-line family is its double. For denominator three the output triples are $(6,5,7),(7,4,8)$, four occurrences each; for four there are none. For clarity, the sieve imposes full rank on the equalities modulo one among the values $0,a_{xy}+b_{xz}$ as $x$ varies with $y,z$ fixed. A motion preserving those equalities can be cancelled separately on each selected $p$-line at all its integral contacts, so full rank is necessary. The output gives

$$
                  M\ge(4R_0+8Q_0+3)/3>S+2.5 ,
$$

using the minimum amplitudes on the $p$-lines. This excludes five.

**Four $q$-lines.** If $H\le3$ then $M\ge3R_0+4Q_0-3>2S$. A $q$-line at a label with no $r$-line gives $M\ge3R_0+Q_0$. Thus equality would require $R_0=Q_0\ge2$; each of the other three $q$-lines must then see at least $Q_0$ of the $r$-lines. Since the latter use at least two labels, $Q_0\le2$, already excluded at equality. If all three $r$-lines have distinct $x$ labels and all $q$-lines meet them, two of the $q$-lines share a label and overlap at most $r$ there; the other two overlap at most $p$ each. Hence $M\ge2R_0+4Q_0-2$. This forces $Q_0=1$ and $8/3\le S\le3$, where (11) gives $M<2S$. These exclusions dispose of every nonbinary pattern by [V, §5, item 2].

For halves we have $M=1.5R_0+2Q_0+k/2$, so $R_0\ge k\ge3$. Since $S\le5$ and $S\ge1.5R_0$, (11) gives $M\le S+4.5$. Thus $R_0+2Q_0\le6$, forcing $R_0=3,Q_0=1.5,k=3$. All four $q$-lines must now be fully overlapped since $M=3R_0$. Every one thus needs two $r$-lines at its label, impossible on two distinct labels.

**Three $q$-lines.** For a nonbinary pattern $H\le2$ gives $M\ge3S-2>2S$. For $H\ge3$ the sieve in [V, §5, item 1 and appendix] gives $H=3$ and denominator three. Thus $M\ge3S-3$, so $S\le3$. The nine-line determinant bound [N, §§5–6] forces $k\ge4$ here. Using the amplitude sums in [V] gives

$$
                  M\ge(4R_0+5Q_0+4)/3>S+2.5
$$

because $R_0+2Q_0\ge11/3$, again a contradiction.

It remains to treat halves with three in each long family. Now

$$
                M=(3S+k)/2,\qquad 3\le k\le S\le5 .
$$

The sharper part of (11) shows $S\ge3.5$ and $k\le4$. For $k=4$ we must have $S\ge4.5$.

## 6. Two shapes out of the nine-line calculation

We have $M<2S$: equality would require $k=S=4$, ruled out by (11). Also $H\ge4$ by (12). Thus both long families have $x$ counts $2,1$. If the doubles have different labels, take the two doubles alone in (12) to obtain $M\ge2S$. If their singleton labels differ, one family has a line at a label outside the other; taking an external $q$-line and all three $r$-lines gives $M\ge3R_0+Q_0\ge2S$. Hence we may assume the same double label $0$ and the same singleton label $1$ in both families.

The graph on selected lines, joined at pair contacts, must have full unsigned incidence rank. In particular it cannot be bipartite. The four long lines at label 0 give a square of potential contacts, and the two at label 1 give one potential edge. A $p$-line has at most one pair contact at each of the two labels. Suppressing a $p$-line with two such contacts imposes *equal* colours on its endpoints in an attempted bipartite colouring.

In each long family, say the other fixed label of the singleton is repeated when it also occurs on a member of the double. Exactly one family has a repetition. Indeed, without either repetition, the suppressed links can join only different families at different labels. Colour by family with the colours interchanged at label 1. If both have repetitions, a link between different families at different labels would make a triple at label 0. So colour just by family. In either case $p$-lines with one pair contact extend the colouring freely, a contradiction.

Write $A$ for the repeated family and use the names of the patterns in §2. The only possible two-contact links are

* $E$, between $A_0$ and $A_2$, possibly several copies, and
* $F$, between $A_1$ and $B_2$, at most one copy.

Each kind must occur or one of the preceding colourings works. No triple can occur. Indeed a triple could lose only one of the five long-long pair contacts, since $H\ge4$. This would imply $M\ge3S-4$, hence $S\le4$ and $k=3$. The remaining $p$-line making the triple must have a pair contact as well. It can do so only on the repeated label, with that pair contact on an $A$-line. If the lost edge is on the square, the corresponding $B$-line has only one pair contact; if the lost edge is at label 1, $B_2$ has only $F$. In either case one contact pays at most $p$ while the line costs strictly more.

Let $a,b$ now stand for the actual lengths of $A,B$ divided by $p$, and write $s=a+b,\ d_0=a-b$. Let $e\ge1$ be the count of $E$-links. The remaining $p$-lines with just one contact can be incident only with $A_1,B_0,B_1,B_2$; write their respective counts as $\alpha,\beta,\gamma,\delta$, with $\nu=\beta+\gamma$. Thus $k=e+1+\alpha+\nu+\delta$.

Divide the masses $U$ by $p$. Let $Y$ be the total on $E$ incident with $A_0$, $x$ the mass on $F$ incident with $A_1$, and $z$ the mass on the edge $A_2 B_2$. Directly from the line budgets,

$$
 \begin{split}
       2Y&=d_0+2e-k+2\nu,\\
       2x&=3d_0+2-k+2\nu+2\delta,\\
       2z&=s+2d_0-k+2\nu .                                     \tag{17}
 \end{split}
$$

Indeed $z=a-e+Y=b-\delta-1+x$, and the totals on the square, computed from either side, give $2a-Y-x-\alpha=2b-\nu$. We require $Y\ge0,\ 0\le x,z\le1$ and

$$
                 a-Y,\ a-\alpha-x,\ b-\beta,\ b-\gamma\le2        \tag{18}
$$

by the two meetings available to each vertex on the square.

First let $k=4$, so $s\ge4.5-o(1)$. If $a>b$, then $\nu=0$ by $z\le1$. If $e\le2$ then $a-Y\ge s/2>2$; thus $e=3$. Now $a-x=1+(s-2d_0)/2\le2$, giving $d_0\ge1.25-o(1)$, contrary to $z\le1$. If $a<b$ then $b>2$ forces $\beta,\gamma\ge1$ and so $e=1,\nu=2,\delta=0$. But $2z=s+2d_0\le2$ gives $d_0\le-1.25+o(1)$, contrary to $x\ge0$.

Finally let $k=3$. If $a>b$ then $3a-b\ge4$ by (1); hence $\nu=0$ by $z\le1$. If $e=1$, $Y\ge0$ and $x\le1$ give $d_0=1$ exactly, impossible since the difference of two odd primes cannot equal $p$. Hence $e=2$, giving pattern I. If $a<b$, then $e=2$ would give $x<0$ and $e=1,\nu=0$ would give $Y<0$. Thus $e=1,\nu=1$, giving pattern II after interchanging $B_0,B_1$ if necessary. The labels of any single-contact line may be taken fresh as in §3. This proves Theorem 1.

## 7. Where the nine-line pattern is indispensable

Consider primes tending to infinity with the ratios in (3); such sequences exist by the prime number theorem. The limiting values $Q_0=1.7,R_0=2.2$ give nonresonant triples satisfying (1) eventually.

For pattern I the quantities $Y,x,z$ in (17) tend to $0.75,0.25,0.95$. Split $Y$ equally over the two $E$-links and divide the remaining $A$-masses equally between the two sides of the square. The square entries tend to $0.725,0.975$. These choices give all the selected line sums, with every contact price strictly between zero and $p$ by margins of order $p$. Every unselected line sees at most one contact: this follows immediately by inspecting the three lists in §2. Thus an integral cover within the ceiling would use only selected lines and cover each demand exactly once by the contact certificate in [V, §2]. That is impossible on the odd cycle through $E,F$, the singleton edge and a two-edge path on the square. Thus pattern I gives (3). Pattern II cannot occur at an optimum since (17) would give limiting $x=(1-3(2.2-1.7))/2<0$.

We exclude any two-line direction from the actual extreme choices. The price just obtained gives $M\le7.35$. Thus $m_r\le3,\ m_q\le4$, and all amplitudes are halves in this discussion.

* If $m_r=m_q=2$, [V, (7)] forces $m_p=7$ since $0<q+r-m_p p/2<p$, giving $M=7.4$.
* If $m_r=2,\ m_q=4$, then $m_p\le3$. Use $r$-marks. A slice with $h=1$ has $t\ge1$, and one with $h\ge2$ has $t\ge h$ since $t\ge hq/p-2$. This requires four columns.
* If $m_r=2,\ m_q=3$, then $m_p\le5$. With three one-row special layers, one must have two negatives and hence $t=2$ or $3$. For $t=2,3$ its total mismatch mass divided by $p$ is respectively $0.3+o(1),1.3+o(1)$. On either other layer the mass divided by $p$ is at most $1.3+o(1)$ for $t=1$, or at most $1.7+o(1)$ for $t=2$, by (5). With at most five columns including ordinary flips, the total paid on the marks is at most $(3.9+o(1))p$, less than $2r$. With just two special layers each mark requires at least one ordinary flip since $r>2p$. Thus the two layers have $(h,t)=(1,1),(2,2)$, with opposite signs then two positives, and one ordinary flip at each mark. The difference of the second pair of masses is $q-p$ up to orientation, and the sum is $2q-2p$. Their larger member divided by $p$ tends to $1.05$, impossible.
* If $m_r=3,\ m_q=2$, use $q$-marks. A like-sign layer with two positives has $h=2,t\ge3$ and the mixed layer then costs at least $r-p$ in (9) with $q,r$ interchanged. Thus $M\ge 2Q_0+3+R_0-1=7.6$. If the like signs are negative, the three rows together have at most two positive mismatches, giving $M\ge2Q_0+3R_0-2=8$.
* If $m_r=3,\ m_q\ge3,\ m_p=2$, the half-sum bound forces $m_q=3$. Apply [V, §3, (8)] with marks of length $p$. The two layers have $(h,t)=(1,1),(2,2)$; the negative mass on the first layer is $u=p-3(r-q)/2$. The row-column meeting on that layer needs $q-u$ units, asymptotically $1.45p$, but no entry of $U$ exceeds $p$.

This proves the assertion. In particular the alternative to a two-mark list is genuinely necessary on an open set of limiting ratios, not just at a congruence boundary.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[B] [*An absolute finite rule for the first hole with three odd prime divisors*](finite-cover-rule.md), §2.

[V] [*Five prices for the positive first hole on a cone of nearby primes*](five-prices.md), §§2–3, 5 and appendix.

[N] [*At most ten lines: the signed first hole without prime separation*](ten-lines-signed.md), §§5–6.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §5.

[C] [*The positive first hole with two neighboring primes*](close-primes-first-hole.md), §1.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §1.