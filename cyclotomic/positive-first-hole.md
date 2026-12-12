# The positive first-hole constant in three-prime cyclotomic polytopes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is intended.*

**中文导读。** 三个奇素因子为 $p<q<r$，只用正号的单位根。若 $q$ 趋于无穷而 $q/r$ 趋于零，第一次整数分解失败的次数除以 $r$ 不是签号问题里的 $1$，而是 $2-2/p+o(1)$。下界用同一份最优实表及其对偶：格点取整失败迫使两列有相位差；当最小素数也大时，少数代价高的切片必须额外付款。上界用一个奇环和若干条附着的坐标线，面上的一半顶点和给出所需格点。

## 1. Statement

For distinct odd primes $p<q<r$ put $m=pqr$. Let $C_m$ be the convex hull of the $m$th roots of unity in the real space of the lattice $\mathbb Z[\zeta_m]$. Here “positive” specifies the generating set $\mu_m$ itself, not $\mu_m\cup(-\mu_m)$. Denote by $\delta_m$ the least positive integer $h$ such that $hC_m$ contains a lattice point which is not a sum of $h$ lattice points of $C_m$.

**Theorem.** With absolute implied constants,

$$
 \begin{aligned}
 \delta_{pqr}/r
     &\ge 2-2/p-O\big(\min\{p^3/q,\ p^{-1/3}\}\big),\\
 \delta_{pqr}&\le (2-2/p)r+7q
                 \qquad (r\ge100q).
 \end{aligned}                                                     \tag{1}
$$

Consequently, uniformly as $q\to\infty$ and $q/r\to0$,

$$
             \delta_{pqr}/r=2-2/p+O(q^{-1/10}+q/r).
$$

One may raise any of the three factors to arbitrary positive powers without changing these estimates. Compare the signed version $\delta_{2pqr}/r=1+O(q/r)$ in [F]. We do not claim the asymptotic at fixed $p,q$.

The note uses the elementary edge and rounding argument of [F, §2]. We recall the part that matters here, since the distinction between a full unit in the lattice and a small error on a cycle is important.

## 2. A certificate for a first hole

Choose a hole in the least degree $h=\delta_{pqr}$. Index steps by $x,y,z$ in sets of sizes $p,q,r$, respectively, using products of the corresponding prime-order roots. The only lattice points in $C_m$ are zero and the steps, by strict convexity and the arithmetic-geometric mean inequality on the squared moduli of conjugates.

Represent the hole by a nonnegative real table $T$ on these indices of least possible sum, say $rd\le h$. This is possible by the definition of the convex hull and the relation expressing zero as the average of all steps. Write $T_z$ for a $p$-by-$q$ slice and $s_z$ for its sum. Every entry of $T$ is below one: subtracting a step otherwise gives a hole in a smaller degree. There is also a table $U\ge0$ such that

$$
 \sum_{\text{each line}} U=\text{length of the line},
                \qquad U_{xyz}T_{xyz}=0 .                         \tag{2}
$$

Indeed a dual optimum is an array of functional values $1-U$ with zero line sums and entries at most one, and equality of the primal and dual values gives the last assertion. These are finite-dimensional linear programs. In particular $U\le p$ and $\mathbb E_z U_{xyz}=1$, where the expectation is uniform on $z$.

Put $F=T_{z_0}$ for a slice of least sum $s$. We assume $d<2$, since the lower bound is otherwise immediate. Thus $s\le d<2$. We use two facts:

1. For every $z$ all rectangular differences of $T_z-F$ are integers.
2. For every integral $p$-by-$q$ table $B$, there is a simple bipartite cycle with alternating sign table $D$ such that

$$
                   |\langle D,F-B\rangle|\ge1.                   \tag{3}
$$

In particular $s\ge1$. The positive and negative positions of $D$ are each a matching.

Here is a proof. Write $V$ for evaluation on the two-prime lattice, and $X_z$ for integral two-prime lattice coefficients of the hole on the last axis. There is a common vector $b$ with $V(T_z)=X_z-b$, because the only last-axis relation is the sum. Thus $V(T_z-F)$ is integral, giving the first fact by pairing with rectangular differences. The tensor basis and relations follow by dropping the last label on each axis and using the degree formula.

As in [F], $b$ minimizes $\sum_z g(X_z-b)$ for the two-prime real gauge $g$. No lattice $b'$ is a minimizer: at a lattice argument the two-prime gauge equals integer word cost. Indeed two real representatives differ by a row potential minus a column potential; relative to an integral representative, round all potentials down after a common uniform shift in $[0,1)$ to preserve both nonnegativity and expected cost. Edges of the two-prime polar are parallel to alternating simple cycles, by taking a cycle of free cells in a zero-row-sum, zero-column-sum table bounded above by one. If (3) failed, put $b'=X_{z_0}-V(B)$. Moving from $b'$ to $b$ and slightly beyond, each objective at each polar edge has increment of modulus less than one in going from parameter zero to one, and starts with an integral edge pairing against the primitive cycle. Its sign is therefore fixed on $0<t<1+\eta$ for some $\eta>0$. The maximizing vertices cannot change there. The sum of the gauges is affine on this interval, hence constant by minimality at one. This would make $b'$ optimal, a contradiction.

## 3. Two columns when the shortest axis is bounded

On each column of $F$, regard the $p$ entries modulo one as phases. Two distinct columns each contain a pair with circular distance at least

$$
                                \tau=1/(4p^2).
$$

Otherwise lift the phases in the one possible exceptional column to an interval of length $1-1/p$, cutting at a longest empty arc. In each other column lift them within distance $\tau$ of the first phase of that column. The lifted table differs from $F$ by an integer table. A simple alternating cycle uses at most $p$ columns and contributes just a difference in each. Its total has modulus at most $1-1/p+2p\tau<1$, contrary to (3).

In one such column $y$ select $p-1$ distinct unordered pairs at distance at least $\tau/2$: the original pair together with a pair joining each other entry to one of the first two. For an ordered pair $i,j$ of these rows put $\alpha=\{F_{iy}-F_{jy}\}$, with braces denoting fractional part. Thus $\alpha,1-\alpha\ge\tau/2$. For each $z$ the difference $T_{iyz}-T_{jyz}$ equals $\alpha$ modulo one up to an error of absolute value at most

$$
                         \epsilon_z=(s+s_z)/q .
$$

Indeed choose another column, or the same one, minimizing the sum of its four entries in the two rows of $F,T_z$, and take a rectangular difference. Where $U_{jyz}>0$ we have $T_{jyz}=0$, so

$$
             T_{iyz}\ge\alpha-2\epsilon_z/\tau .
$$

This follows without wrapping when $\epsilon_z<\tau/2$, and is trivial otherwise. Multiply by $U_{jyz}$, average over $z$ and add the reverse inequality. By (2), the resulting lower bound for the two ordered products is $1-O(p/(q\tau))$. But

$$
  p\sum_i T_{iyz}=\sum_{i<j}
             (T_{iyz}U_{jyz}+T_{jyz}U_{iyz}).
$$

Summing over the selected pairs and then the two columns gives $d\ge 2-2/p-O(p^3/q)$.

## 4. An additional cost on large slices

We prove $d\ge2-O(p^{-1/3})$. It suffices to treat sufficiently large $p$. Call $z$ exceptional if $s_z>p^{1/3}$. The exceptional fraction is at most $2p^{-1/3}$. Write $\mathbb E_*$ for the expectation with an exceptional indicator, **not** the conditional average. The nonexceptional contribution to $d$ is at least $s-O(p^{-1/3})$.

For a cell $(x,y)$ of $F$ with $f=F_{xy}>0$, let $A,B$ be sets of rows and columns excluding $x,y$, respectively, each omitting at most two labels in total on its own axis. Define

$$
 \begin{aligned}
 L_z &= |A|^{-1}\sum_{a\in A}T_{ayz}
               +|B|^{-1}\sum_{b\in B}T_{xbz},\\
 M_z &= (|A||B|)^{-1}\sum_{a\in A,b\in B} T_{abz},
 \end{aligned}
$$

and define $L_F,M_F$ similarly on $F$. In this calculation put $W_z=U_{xyz}$. We claim

$$
  1\le \frac{\mathbb E_z W_z L_z+M_F}{1-f}
             + \frac{L_F+\mathbb E_z W_z M_z}{f}.                 \tag{4}
$$

For $W_z>0$, $T_{xyz}=0$. By the rectangular difference,

$$
 f+T_{ayz}+T_{xbz}+F_{ab}-F_{ay}-F_{xb}-T_{abz}\in\mathbb Z .
$$

If the integer is positive, the first three added terms sum to at least $1-f$; otherwise the three subtracted terms sum to at least $f$. Average the resulting inequality over $a,b$ and then use the weight $W_z$ of mean one.

Call a cell heavy if $f\ge p^{-2/3}$. For each such cell,

$$
                   \mathbb E_* W_z L_z\ge 1-f-O(p^{-1/3}).         \tag{5}
$$

In fact $L_F=O(1/p)$, $M_F=O(1/(pq))$, and $\mathbb E_z W_z M_z=O(1/q)$ since $W_z\le p$ and $d<2$. Further $L_z\le s_z/(p-2)$, so the nonexceptional part of $\mathbb E_z W_z L_z$ is $O(p^{-2/3})$.

If there are two heavy cells, take any two and omit both their rows and both their columns in forming $A,B$ for (5). The sum of their left sides is at most $(1+O(1/p))\mathbb E_* s_z$: the charged rows and columns are disjoint, except that if a row is shared the weights on it sum to at most $q$ by (2), and similarly a shared column has total weight at most $p$. More explicitly each row term has denominator $|B|\ge q-2$, each column term denominator $|A|\ge p-2$, and (2) bounds each numerator's total multiplicity. Adding the nonexceptional bound $s-O(p^{-1/3})$ settles this case because $s$ dominates the two entries' sum.

Suppose instead there is at most one heavy cell, of mass $f_0$ if present and $f_0=0$ otherwise. There is a matching of light cells of total mass at least

$$
                         c=\max(f_0,1-f_0).
$$

In fact (3) with zero correction gives a matching of mass at least one; delete the possible heavy cell. If present, apply (3) also with the heavy cell replaced by its difference from one. The alternating sum has modulus at least one. If the negative corrected entry aids that sign, its contribution is at most $1-f_0$, so the same-sign light positions contribute at least $f_0$; if it does not, the light positions on one side already contribute at least one.

From this matching delete every cell whose row and column, in $F+\mathbb E_z T_z$, have combined mass greater than $p^{-1/3}$. At most $8p^{1/3}$ cells are deleted since the matching has no repeats. Their total mass in $F$ is at most $8p^{-1/3}$. Consequently some remaining cell has

$$
                  pf\ge c-O(p^{-1/3}),\qquad f\ge1/(4p).
$$

Use (4) at this cell, omitting also the heavy row and column if present. Its row and column mass bound implies $\mathbb E_z W_z L_z\le p\mathbb E_z L_z=O(p^{-1/3})$ and $L_F=O(p^{-4/3})$. Also $f<p^{-2/3}$. Hence $\mathbb E_z W_z M_z\ge f(1-O(p^{-1/3}))$. The nonexceptional part is at most $p^{1/3}/(|A||B|)=o(f p^{-1/3})$, so

$$
 \mathbb E_*\sum_{a\in A,b\in B}T_{abz}
     \ \ge\ \frac{|A||B|}{p} f(1-O(p^{-1/3}))
     \ \ge\ c-O(p^{-1/3}).                                    \tag{6}
$$

When a heavy cell is present this rectangle is disjoint from the strips charged in (5). Adding the nonexceptional contribution gives at least $s+c-O(p^{-1/3})$ if there is no heavy cell, and $s+c+1-f_0-O(p^{-1/3})$ otherwise. Both are at least $2-O(p^{-1/3})$, as required. The uniform error in (1) now follows by splitting at $p=q^{1/10}$.

## 5. A positive witness with only two vertical lines

We construct the upper bound for $r\ge100q$. Begin with two vertical lines

$$
                     (0,0,*),\qquad (1,1,*),
$$

where a star indicates the variable coordinate. In the following table each listed line in the $x$ direction is short. A line in the $y$ direction is horizontal. There are $k$ copies of the last type of level, with $k\in\{1,2\}$ specified below.

$$
\begin{array}{c|c|c}
 z &\text{short lines}&\text{horizontal line}\\ \hline
 0&(*,0,0)&(1,*,0)\\
 1&(*,1,1)&(0,*,1)\\
 2\le z<2+k&(*,0,z),\ (*,1,z)&(2,*,z)
\end{array}
$$

The line-intersection graph is connected and contains an odd cycle: the vertical lines are joined by a path of length three in level 0 and a path of length four through level 2. There are no triple intersections.

We prescribe an array $U$ having (2)'s line sums and vanishing exactly on the points on **one** selected line, called marks. Additional short lines will be attached as leaves to the graph. Put $n=2+k$ and call the positions with $y=0,1$ and $0\le z<n$ the core, including all $x$ there.

### Core contacts

Let $d_0,e_0$ be the nonzero residues of $q,r$ modulo $p$, and let $v$ be the representative between 1 and $p-1$ with $2v\equiv d_0\pmod p$. Set $u=p-v$. We need $a,a'$ such that

$$
 a,a'\not\equiv0,-d_0,\qquad
                  a+a'+d_0+ku\equiv e_0\pmod p .                \tag{7}
$$

If $p\ge5$ take $k=1$ and avoid at most four forbidden residues for $a$, then determine $a'$. If $p=3$ take $a=a'=d_0$; then $u=d_0$, and one of $k=1,2$ works. Use representatives in $[1,p-1]$ and write $b,b'$ for the corresponding representatives of $a+d_0,a'+d_0$.

- At $(y,z)=(0,0)$ put masses $a,p-a$ at $x=0,1$ respectively, zero elsewhere. At $(1,0)$ put $b$ at $x=1$ and share $p-b$ equally among the other $p-1$ positions.
- For $z=1$ interchange 0 and 1 in both first and second coordinates of the preceding rule and use $a',b'$.
- At $2\le z<n$, for $y=0,1$ put $u$ at $x=y$ and $v$ at $x=2$, zero elsewhere.

All short lines have their required total $p$. The core mass along the horizontal lines is $p-a+b,\ p-a'+b',\ 2v$ respectively. Each is congruent to $q$ modulo $p$, is strictly between zero and $2p$, and hence is at most $q$. The two vertical lines have respective sums $a+b'+ku,\ a'+b+ku$. These are congruent to $r$ by (7) and at most $r$.

### Leaves and the two strips

For each vertical line of label $y$ let $m_y$ be its missing mass divided by $p$; for each horizontal line of level $z$ use $l_z$ analogously. Choose $m_y$ new $z$ labels from $z\ge n$ disjointly for the two vertical lines. Choose $l_z$ new $y$ labels from $y\ge2$ for each horizontal line, always taking the first $l_z$ available in the ordering $2,3,\ldots,q-1$; here reuse between levels is allowed. At each such pair $(y,z)$ select the short line and put $p$ at its contact with its parent and zero elsewhere on it. There is no other intersection of the new line with a selected line. There is an unused fixed label on each of the $y,z$ axes, since $m_0+m_1<2r/p<r-n$ and $l_z<q/p<q-2$.

Complete the two strips separately.

- At core $y$, outer $z$ not used for a leaf at this $y$, put zero at $x=y$ and otherwise

$$
       R_{xy}=\frac{r-\sum_{z'<n}U_{xyz'}}{r-n-m_y}.
$$

- At outer $y$, core $z$ not used for a leaf at this pair, put zero at the horizontal line's fixed $x$ and otherwise

$$
       C_{xz}=\frac{q-\sum_{y'<2}U_{xy'z}}{q-2-l_z}.
$$

These entries are positive where prescribed by a quotient, and give the required totals on the long axes through the core. The totals on each $x$-line are $p$ by subtraction, since all earlier $x$-lines had this sum. In detail,

$$
           R_{xy}\le\frac r{(1-1/p)r-4}<1.6,\qquad
           C_{xz}\le\frac q{(1-1/p)q-2}\le 15/4 .
$$

The first numerator defining $R_{xy}$ is positive since $r>4p$. The core sum subtracted in defining $C_{xz}$ is at most $p$ away from the horizontal line itself: in the first two levels this uses $a,a'\le p-1$ and each shared entry at most one, and in the remaining levels it uses $u<p$.

### Completing the outside

Let $J$ be the set of outer $z$ labels chosen for either vertical line, of cardinality $m_0+m_1$. For $z\in J$, set for every outer $y$

$$
               U_{xyz}=(q-U_{x0z}-U_{x1z})/(q-2).               \tag{8}
$$

This is positive since the two subtracted entries total at most $p+1.6<q$. It has the right $x$- and $y$-line sums. Finally, for each $x$ and outer $y$, divide what is left of its $z$-line mass $r$ equally among the $r-n-|J|$ remaining levels.

This last mass is positive. The core levels cost at most $4\max(p,15/4)$. Every entry of (8) is at most $q/(q-2)$, so the cost in $J$ is at most $2rq/(p(q-2))\le 14r/15$ when $q\ge7$. The core cost is then less than $r/15$. In the only remaining case $p=3,q=5$, consider $x=0,1$ first. On its own $m_x$ leaves, the cost of (8) is at most $(5-3)/3$ per level, and on the $m_{1-x}$ opposite leaves it is at most $5/3$. Since both counts are below $r/3$, the total cost in $J$ is at most $7r/9$. For $x=2$ the sum of the two subtracted entries in (8) includes $R$ on the opposite row, with $R\ge1$ since $m_y\ge(r-4p)/p>4p$. Thus the cost in $J$ is at most $8r/9$, again sufficient.

Each $x$-line on the last levels now has sum $p$ by subtraction. For each fixed $x$, the sum over $y$ on those levels is the same from one such level to the next: at the two core $y$ labels it is prescribed by the same vertical zeros or values $R_{xy}$, and outside it was made constant. It must therefore be $q$, by subtracting the already completed levels from $qr$. This finishes the construction of $U$.

### The hole

The functional $1-U$ takes value one exactly on the marks and is strictly smaller elsewhere. We show that the corresponding steps are linearly independent. This argument avoids requiring an unused $x$ label, which need not exist when $p=3$.

By the tensor relations any real relation table is a sum of functions each missing one axis. Anchor at the unused fixed labels $y_*,z_*$. For a relation supported on the marks,

$$
              F(x,y,z)=F(x,y,z_*)+F(x,y_*,z)+c(y,z),
$$

since $F(x,y_*,z_*)=0$. The first and second terms are supported on the selected vertical and horizontal lines respectively. If the short line at $(y,z)$ is not selected, some $x$ lies on neither of these two kinds of selected lines, since at most two $x$ labels are covered and $p\ge3$. Hence $c(y,z)=0$ there. The relation is thus a linear combination of the selected lines' indicator functions. Coefficients change sign across every intersection since contacts are not marks, so connectivity and the odd cycle make all coefficients zero.

The number of marks equals twice

$$
 h_0=r+(1+k)p+(1+k/2)q-6-4k
                   +\frac{p-2}{2}\left(\sum_y m_y+\sum_z l_z\right).
$$

Indeed before attaching leaves there are $6+4k$ contacts, and each leaf adds $p-2$ marks. This number of marks is even: the sum of the selected lines' lengths is twice the sum of the integer contact masses, since each line is fully paid at the contacts. The indicator of the marks modulo two is the sum of those line indicators, so the marked steps have an integral half-sum. Its functional value $h_0$ forces any representation of cost at most $h_0$ to use only the marked steps. Their independence makes such a representation impossible with integer coefficients.

Since $\sum m_y<2r/p$, $\sum l_z<(2+k)q/p$, the degree is at most

$$
            (2-2/p)r+(2+k)(1-1/p)q+(1+k)p
                   \le (2-2/p)r+7q.
$$

This proves the upper bound. For raised prime powers use the direct sum of rotated copies in [F, §2]. In particular the lower bound still applies: for a hole in the larger lattice at least one summand has integral cost strictly larger than its real cost. The lower-bound proof above uses only this strict inequality and entries below one; if necessary subtract steps with coefficient at least one from an optimal table on that summand first. Each subtraction leaves the real optimum smaller by exactly one and the integral gap positive.

**Reference.** [F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–3.
