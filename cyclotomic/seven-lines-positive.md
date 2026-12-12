# Seven lines and a jump in the positive first hole

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 三个奇素数很接近时，正号圆分多面体的首次整分解失效由七条坐标线组成的奇圈控制。哪一方向占三条线，取决于几个线性不等式。跨过第一道边界，次数会多出 $(q-p)/2$；跨过第二道边界，七圈完全消失，并留下与最小素数同阶的空档。证明的起点是三轴稀疏性：大表中代价仅与边长同阶的最优解，实际只用有界条数的坐标线。

## 1. The two thresholds

Let $p<q<r$ be odd primes. Use the convex hull $C_m$ of the $m$th roots of unity in the real space of $\mathbb Z[\zeta_m]$. Denote by $\delta_m$ the least positive integer $k$ for which some lattice point of $k C_m$ cannot be written as a sum of $k$ lattice points of $C_m$.

**Theorem.** Suppose $p$ is sufficiently large, $q\le3p/2$ and $r\le2p$. Use the tests

$$
 \begin{aligned}
       \mathcal P &: \quad 2(q+r)\le5p-3,\\
       \mathcal Q &: \quad 4p\ge3q+3,\qquad 2(r-p)\le q-3 .
 \end{aligned}                                                     \tag{1}
$$

For every choice of positive exponents $a,b,c$, put $\delta=\delta_{p^a q^b r^c}$. Then

$$
 \begin{array}{ll}
 \mathcal P: & \displaystyle\delta=r+q+\frac{3p-13}{2},\\[3pt]
 \neg\mathcal P,\ \mathcal Q:
             & \displaystyle\delta=r+p+\frac{3q-13}{2},\\[3pt]
 \neg\mathcal P,\ \neg\mathcal Q:
             & \displaystyle\delta\ge r+p+\frac{3q}{2}
                                                 +\frac p{13}.
 \end{array}                                                       \tag{2}
$$

The last line is only a lower bound. In particular when $q/p,r/p\to1$, the first line is eventually exact. The formulas and thresholds concern **positive** steps, without adjoining their negatives.

Here is a limiting illustration using just the prime number theorem. Along primes with $q/p\to 6/5$, take $r$ approaching $(5p/2-q)$ from below or above, keeping a distance tending to infinity and $o(p)$ from that boundary. Such sequences exist by taking successively smaller fixed relative intervals on the required sides and then a diagonal sequence. The limiting ratios $q/p,r/p$ coincide for the two choices, but $\delta/p$ tends to $4$ on the first side and $4.1$ on the second. Thus even the leading coefficient is not determined by the two limiting ratios at the transition.

## 2. A sparsity lemma on comparable axes

Use coordinates $x,y,z$ on axes of lengths $p,q,r$; a step is the product of the three corresponding roots. Write $T$ for a nonnegative real representation of a lattice point, of least cost $s=\sum T$. The dual has a real table $P$ with zero sums on every coordinate line, $P\le1$ and $PT=T$ entrywise. Put $U=1-P$, so $U\ge0$, $UT=0$, and the sum of $U$ along any line equals its length.

As in [F, §§1–2], the kernel of evaluation, over any abelian coefficient group, consists of sums of functions missing one coordinate. We use this both for real relations and modulo one. A **line** always means an entire coordinate line, of length $n_L$.

**Lemma.** Fix $R,C\ge1$. If $r\le Rp$, $s\le Cp$ and $0\le T<1$ entrywise, then for sufficiently large $p$ there are at most $K=K(C,R)$ distinct lines and numbers $0<\theta_L<1$ such that

$$
                   T(v)=\left\{\sum_{L\ni v}\theta_L\right\}
                         \qquad\text{at every cell }v .           \tag{3}
$$

Here braces mean fractional part. The constants and the threshold are effective. No vertex assumption is needed.

### First cover and closure

By the kernel description modulo one, the anchored mixed difference of $T$ vanishes modulo one. Thus $T$ is represented modulo one by the sum of three real functions

$$
 \begin{aligned}
  &T(x_0,y,z)-T(x_0,y_0,z)-T(x_0,y,z_0)+T(x_0,y_0,z_0),\\
  &T(x,y_0,z)-T(x,y_0,z_0),\\
  &T(x,y,z_0).
 \end{aligned}                                                    \tag{4}
$$

Call the coefficients of the corresponding lines $a_L$. The anchors can be chosen so $\sum_L n_L |a_L|\le7s$: choose each uniformly and independently and use the triangle inequality.

Mark all lines with $|a_L|\ge1/20$ and all lines with at least $1/1000$ of their cells satisfying $T\ge4/5$. The total length of these initial lines is $O_{C,R}(p)$: for the second test each cell is counted at most three times. Let $B$ be the union of marked lines. In succession mark any as yet unmarked line satisfying

$$
                      \sum_{v\in L\cap B}U(v)>0.9 n_L,             \tag{5}
$$

updating the union each time. If $D_0,D_1$ are the sums of lengths initially marked and subsequently added, then $\sum_B U\le D_0+0.1D_1$. Moreover the left sides in (5) together count each cell's mass at most twice, once it has first entered $B$. Hence $0.9D_1\le2(D_0+0.1D_1)$. The final number of marked lines is bounded solely in terms of $C,R$; denote a bound by $K$. Each unmarked line meets $B$ in at most $K$ cells.

### An extension of small weighted norm

Put $G=B^c$ and let $u$ on $G$ be the sum in (4) as a real number. Then $|u|<3/20$. Write $E=\sum_G|u|$. Among all representations of $u$ on $G$ by constants on **unmarked** lines, minimize $\Lambda=\sum n_L |b_L|$. Such representations exist by (4). Extend a minimizer to the full box by the same formula and call the result $v$. Then

$$
                    \sum |v|\le E+K\Lambda/p.                    \tag{6}
$$

For any function $v$ on the full box which is a sum of line constants, there is a canonical representation by assigning to each line $L$ the coefficient

$$
 b'_L=\operatorname{avg}_L v
       -\frac12\big(\operatorname{avg}_{D_1(L)}v+
                        \operatorname{avg}_{D_2(L)}v\big)
       +\frac13\operatorname{avg}_{\rm box}v .                    \tag{7}
$$

The two $D_i(L)$ are the coordinate planes containing $L$. Indeed the sum of these coefficients through each point is the sum of the three line averages minus the three plane averages plus the full average. This equals $v$ by direct verification on a function missing any one coordinate. Also $\sum_L n_L|b'_L|\le7\sum |v|$ by averaging.

Drop the marked coefficients of (7) on restriction to $G$. Minimality and (6) imply $\Lambda\le7(E+K\Lambda/p)$, so for $p\ge56K$,

$$
       \Lambda\le8E,\qquad \sum_Ln_L|b'_L|\le8E,\qquad
       \max_G |u|\le8E/p.                                        \tag{8}
$$

In particular, for any unmarked line, (6)–(7) give

$$
          n_L|b'_L|\le\sum_{G\cap L}|u|+O_{C,R}(E/p).             \tag{9}
$$

Indeed the full exterior contribution to the line sum is at most $K\Lambda/p$, and the planes have at least $p n_L$ cells each.

### Contraction to zero

On $G$, $T=\{u\}$, so $P u=|u|$ except possibly when $u<0$, in which case $T>4/5$. The absolute sum of $u$ on the latter cells is at most $8E/1000$, by (8) and the initial marking rule applied to the unmarked representation. Thus

$$
                         \sum_G Pu\ge0.984E .
$$

On the other hand, by zero line sums and $P=1-U$,

$$
   \left|\sum_G Pu\right|
       \le\sum_{L\ {\rm unmarked}} |b'_L|
                            \left(K+\sum_{L\cap B}U\right).        \tag{10}
$$

The first terms cost at most $8KE/p$. For lines where the inner sum is at most $n_L/1000$, its contribution totals at most $0.008E$. There are only $O_{C,R}(1)$ other lines, since $\sum_B U=O_{C,R}(p)$ and every cell lies on three lines. On them $\sum n_L |b'_L|\le E+O_{C,R}(E/p)$ by (9): any two different lines intersect at most once and (8) pays those overlaps. The closure rule (5) bounds their remaining contribution by $0.9E+O_{C,R}(E/p)$. For sufficiently large $p$ this forces $E=0$.

It follows that $T=0$ on $G$. Choose new anchors avoiding every fixed coordinate of the marked lines. In (4) all terms with two or three anchors vanish, and a term with one anchor can be nonzero only on a marked line parallel to its anchored direction. The resulting representation modulo one proves (3).

## 3. Prices, ranks and the reduction to seven lines

Consider now the theorem's range. Write $M=r+p+3q/2$. We need examine only a first hole of degree $<M+p/13$. In each lattice copy take an extreme optimal $T$. Each entry is below one by subtraction of a step; the cost is at most $6p$. Apply §2 with $C=6,R=2$. A contact is a cell on two or three lines of (3). Every line has positions on no other line.

In a strict-gap copy, let $m_p,m_q,m_r$ denote the numbers of lines of the three lengths. By the common cycle rank criterion of [L, §2], in every direction the projected positions on the other two axes use at least two distinct labels on each axis. Indeed they represent the phase class of those slices modulo row and column functions; if all positions were in a single row or column, one could vary the distinct phase groups while preserving every integral cycle pairing. A zero class itself would give integral rounding on each slice by [F, §2]. In particular all $m_i\ge2$.

There are two rank and cost observations.

* The contact-versus-line incidence vectors at the contacts where $T=0$ have full column rank. A vector in their kernel would give a line motion fixing all zeros, nonzero by the isolated positions on each line. Its cost is locally affine in both directions, contradicting extremality.
* Put $W=\sum_L n_L\theta_L$. Only contacts can contribute nonzero integer parts in (3), hence $s\ge W-O(1)$ with an absolute effective constant. By the dual line sums,

$$
       W=\sum_{v\ {\rm contact}}U(v)\sum_{L\ni v}\theta_L
                      \ \ge\ \max(m_p p,m_q q,m_r r).             \tag{11}
$$

Indeed a positive contact mass forces a positive integer sum of amplitudes, and each contact belongs to at most one line of each direction. Also $U(v)\le p$. If there are $t_3$ triple contacts, then

$$
                   2W\ge m_p p+m_q q+m_r r-t_3 p,               \tag{12}
$$

by counting every mass with its incidence multiplicity.

There cannot be two strict-gap copies. Their total cost by (11) would be at least $4r-O(1)$, greater than $M+p/13$ since $q,p\le r$. Other copies have equal, integral costs and can be subtracted from the degree. Work henceforth with the resulting integer-degree hole.

### When no count is two

Suppose first all three counts are at least three. We claim

$$
                                W\ge M+p/12 .
$$

If $m_r\ge4$, use (11). If $m_q\ge4$, use $\max(3r,4q)-r\ge8q/3$; the surplus over $M$ is at least $7q/6-p\ge p/6$. If $m_p\ge5$, use $\max(3r,5p)-r\ge10p/3$; the surplus is at least $7p/3-3q/2\ge p/12$.

The remaining counts $(m_p,m_q,m_r)$ are $(3,3,3)$ and $(4,3,3)$. In the first case the nine-line determinant bound of [N, §§5–6] applies: all amplitudes are halves by full rank and Cramer's rule. Thus $W=3(p+q+r)/2$. In the second, if $t_2$ counts double contacts, $t_2+2t_3\le13$ by the elementary intersection count of [N, §4]. Full rank gives $t_2+t_3\ge10$, so $t_3\le3$. Now (11)–(12) give

$$
                        W\ge\max\{4p,\ (p+3q+3r)/2\}.
$$

For $r\le7p/6$ use the first bound and $q\le r$; for $r\ge7p/6$ use the second. Both give the claim. Since $p/12-p/13$ absorbs the absolute error in $s$, this excludes the entire case.

### When some count is two

The two entries in that direction must be halves in distinct rows and columns by the cycle rank test [L, §4]. In each perpendicular slice the graph of zero entries is connected: an additive row-plus-column motion constant on components would otherwise allow a segment of optima. Propagating the known half phases along this graph shows that every entry of $T$ is zero or $1/2$. Reading the isolated entries of (3), all amplitudes are $1/2$.

Eight or more lines give $W\ge p+q+r+p\ge M+p/4$. With six lines, all three families have distinct labels on both axes. The zero contacts are pair contacts only, and each line can meet at most two others. Full rank of the unsigned edge incidence matrix requires each component to contain an odd cycle (otherwise alternate signs on the component). A triangle of pairwise meetings in three directions is a single triple contact, not three pair contacts. With at most six vertices and degrees at most two, there is therefore no full rank graph.

With seven lines the counts are $3,2,2$ in some order. Write $\ell$ for the tripled length and $Q<R$ for the other two. The two families of size two meet in at most two pairs. Each of the other three lines can have at most two pair contacts, one with each family. At least seven pair contacts are necessary.

If the size-two families meet in two pairs, a line of the third family can meet both without a triple contact only in one of the two off-diagonal positions of a two-by-two box. Thus to have seven pair contacts both off-diagonal positions must be used, with a further single meeting. This gives a six-cycle with a pendant edge, hence not full rank. If the size-two families meet in one pair, all three remaining positions in that box must be used, giving exactly a seven-cycle. Fewer meetings cannot work.

## 4. Capacity along the cycle

Up to independent relabelling, the cycle has successive line lengths

$$
                          R,\ \ell,\ Q,\ \ell,\ R,\ Q,\ \ell .
$$

Every line has two contacts. For later use an explicit model, with axes $(x,y,z)$ of lengths $(\ell,Q,R)$, is the following list in cyclic order; a star indicates the variable coordinate:

$$
        (0,0,*),\quad(*,0,1),\quad(2,*,1),\quad(*,1,1),\quad
        (1,1,*),\quad(1,*,0),\quad(*,0,0).                        \tag{13}
$$

Solving for the masses on successive contacts (start between the first two lines), the sums of adjacent masses being the intervening length, gives

$$
 \frac{\ell}{2},\quad\frac{\ell}{2},\quad Q-\frac{\ell}{2},
 \quad\frac{3\ell}{2}-Q,\quad Q+R-\frac{3\ell}{2},
 \quad\frac{3\ell}{2}-R,\quad R-\frac{\ell}{2}.                  \tag{14}
$$

The remaining coordinate directions through these contacts have lengths

$$
                            Q,\ R,\ R,\ Q,\ \ell,\ R,\ Q .         \tag{15}
$$

The real cost is $s=Q+R+3\ell/2-7$, a strict half-integer. At a contact with mass $b$ and remaining length $n$, we must have

$$
                               3/2\le b\le n-3/2 .                \tag{16}
$$

Indeed add alternating halves along the seven lines so all contacts except this one have net change zero. At this contact choose the change $+1$, giving a nonnegative integral table at additional cost $b$ by the dual. Or choose $-1$ and add the whole remaining line to restore nonnegativity, at additional cost $n-b$. Each is half-integral and must exceed $1/2$, proving (16).

For $\ell=p$, the fifth position gives exactly test $\mathcal P$. For $\ell=q$, the fourth and seventh give test $\mathcal Q$. For $\ell=r$ the fourth forces $4p\ge3r+3$, which implies $\mathcal Q$ for sufficiently large $p$. Thus when both tests fail there is no seven-line option. Otherwise the shortest available tripled length is at least $p$ if $\mathcal P$ holds, at least $q$ if it fails. Taking ceilings gives the lower bounds in (2).

## 5. A dual completion and an integer obstruction

Take $\ell=p$ when $\mathcal P$ holds and $\ell=q$ when $\mathcal Q$ holds but $\mathcal P$ fails. Put $Q<R$ as above. All the inequalities (16) hold. For $\ell=p$ use $Q,R>\ell$ and $Q+R\le5\ell/2-3/2$. For $\ell=q$ use

$$
               3\ell/4+3/4\le Q<\ell<R\le Q+\ell/2-3/2
$$

in (14)–(15). Define $T$ to be $1/2$ on the isolated positions of (13) and zero elsewhere. It evaluates to a lattice point since modulo one it is the sum of the seven half-lines.

We construct a dual $U$ giving the masses (14), zero elsewhere on the seven lines, and at least $2/(3p)$ at every cell outside their union. Call the labels $0,1,2$ on the first axis and $0,1$ on each other axis fixed; all others are free.

* In the box of fixed labels put the specified entries, and $2/(3p)$ at every other cell not on the lines.
* On each line with both other labels fixed, distribute its remaining mass equally among its free positions. A selected line uses its entire mass at the contacts. For an unselected line there is at most one contact: in (13) the seven lines in the remaining directions through the contacts are distinct. Thus (16) leaves at least $3/2$ before paying the other fixed cells, sufficient to pay $2/(3p)$ at every remaining position since $n\le2p$. Each new entry is at most $n/(n-3)\le2$.
* Fill next the cells with two free coordinates, then those with three. At each stage make entries constant as the free labels vary, for fixed choices of the remaining labels. Along one free axis of length $n$ the entry must be $(n-\text{sum on the fixed positions})/(\text{number of free positions})$. The prescriptions from any two free axes agree: in their two-dimensional slice the required total is the product of their lengths, the fixed rows and columns already have their prescribed sums, and the remaining free rectangle is constant. Each entry at these stages lies between $1/2$ and $2$ since the preceding entries with at least one free coordinate are bounded by two.

This proves all line sums, so $1-U$ certifies the optimum $s$. If an integral word of length at most $\lceil s\rceil$ represented the same point, its total mass against $U$ would be at most $1/2$. It uses no contact by (16) and has at most $3p/4$ terms outside the seven lines. On each axis choose a free anchor avoiding the labels of all those outside terms. This is possible for large $p$.

Subtract $T$ from that word. The difference is a real kernel table. Its anchored expansion (4) is exact over the reals and uses just the seven line indicators: a term with two or more anchors vanishes, and terms with one anchor can only see lines in that direction. The difference vanishes at every contact; the seven line coefficients must therefore alternate around an odd cycle and are zero. The word would have to equal $T$, which is not integral.

These constructions attain the ceilings, and work in one lattice copy at arbitrary prime powers. This finishes the proof.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §§2 and 4.

[N] [*At most ten lines: the signed first hole without prime separation*](ten-lines-signed.md), §§4–6 for the unsigned incidence counts and nine-line minor check.