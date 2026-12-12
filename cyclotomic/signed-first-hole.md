# The exact signed first hole with one remote prime

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 若圆分阶含有因子二，就可以用正负两个方向的单位根。此前的上界在最大奇素因子充分远时其实取等，而且允许另外两个素数固定。关键是低代价的非整中心只能携带两个半单位；把这两处同时取整时，每种相容性都必须遇到足够宽的阻碍。两个方向的宽度预算正好给出原构造的全部次数，包括常数项。

## 1. Statement

Let $p<q<r$ be odd primes. For the convex hull $C_m$ of the $m$th roots of unity in $\mathbb Z[\zeta_m]\otimes_{\mathbb Z}\mathbb R$, write $\delta_m$ for the least positive integer $k$ such that some lattice point in $k C_m$ is not a sum of $k$ lattice points of $C_m$.

**Theorem.** If $r\ge 50000q$, then

$$
              \delta_{2pqr}=r+2q+2p-12+{\bf1}_{p=3}.             \tag{1}
$$

The same formula holds if any of the four primes is raised to a positive power. No separation between $p$ and $q$ is required. The constant $50000$ is only a sufficient one. For example, $\delta_{30r}=r+5$ for every prime $r\ge250000$. The theorem is not a computation at $r=7$.

The upper bound is [F, §§3–4]. We prove the converse. The method is related to [P] but the absolute-value objective changes both the phase selection and the rounding. Here a slice is controlled by a circulation, not by a nonnegative transportation table. We do not use the positive three-prime result.

## 2. Centers, cycles and most of the slices

Take the three axes of lengths $p,q,r$, with indices $x,y,z$. Allow either sign of each step, the product of the three indexed roots. The lattice is unchanged by the factor two. The only lattice points of the unit polytope are zero and the steps, by the conjugate norm argument in [F, §1].

Let $V$ denote evaluation on the first two axes and $g$ the real signed word norm there. Thus $g(X)=\min_{V(M)=X}\|M\|_1$ on real tables. By [F, §2] it agrees with integral word cost at lattice points. If $X_z$ are integral two-axis coefficients of a three-axis point, its real cost is

$$
                        s=\min_b\sum_z g(X_z-b).                 \tag{2}
$$

The integral cost restricts $b$ to the lattice. We work with a first hole. Its two costs have a strict gap and $s\le r+4q$ by the known upper bound. Every coefficient in every optimizing table has modulus below one, since otherwise we could subtract a signed step and get an earlier hole.

Choose $b$ at a vertex of the compact convex set of minimizers. For each $z$ let $T_z$ be a minimizing table for $X_z-b$, itself a vertex among minimizers. The bipartite graph of its zero entries is connected: otherwise a nonzero row-plus-column perturbation vanishes at every zero entry, so the norm is affine and hence constant in a small segment about this optimum. Such a perturbation is obtained by assigning different potentials to the components and taking row potential minus column potential. Also every column has median zero, by varying its additive constant.

There is a common supporting functional $A$, a real array with all coordinate-line sums zero and $|A_{xyz}|\le1$, taking the prescribed signs on the support of $T$. This follows from linear programming duality and the coordinate relations. In particular

$$
                        \sum_z A_z=0.                           \tag{3}
$$

All $T_z$ differ by integral tables plus row and column functions. We call this their common phase class. A cycle below is a simple bipartite cycle with alternating signs, identified with its signed table $D$. Two properties will be used.

1. Every representative $F$ of the common phase class has $|\langle D,F\rangle|\ge1$ for some cycle $D$.
2. The cycles with $\langle D,F\rangle$ integral span the full space of zero-row-sum, zero-column-sum tables.

Indeed the edges of the two-axis polar are parallel to cycles, by the free-cell argument in [F, §2]. If the first property failed, move the center from $b$ towards the lattice point obtained by adding $V(F)$ to $b$. The objective at every polar edge for every slice preserves its sign, including zero, until the endpoint, and a little past $b$ in the opposite direction. This follows from the strict edge differences $|\langle D,F\rangle|<1$ and integrality at the lattice endpoint. Hence (2) is affine on that segment and gives a lattice minimum, a contradiction. For the second property move $b$ in either direction annihilating all integral cycles if they do not span. All zero edge differences remain zero, and the others keep their signs locally. This contradicts the vertex choice. In both arguments the maximizing vertices of the polar are read off from the signs on incident edges.

Write

$$
         \varepsilon=1/2500,\qquad
         \text{a slice is good if }\|T_z\|_1\le1+\varepsilon .
$$

Every slice costs at least one by property 1. Since $s\le r+4q$ and $r\ge50000q$, at least $4/5$ of the slices are good. On any good slice, property 1 gives a cycle oriented to pair to at least one. Keeping only its entries with agreeing signs leaves an error of norm at most $\varepsilon$. The retained array has at most one positive and one negative entry in every row and column.

We will prove that the phase class, up to permutation, is exactly

$$
                  \tfrac12(E_A+E_B),\qquad
                   A=(0,0),\quad B=(1,1),                       \tag{4}
$$

where $E_i$ is a unit table. We temporarily write $A_z$ for the functional and $A$ for the first marked position when both are needed.

It suffices to find a representative $F$ of norm in $[1,1+\varepsilon]$ at distance less than $0.49$ in $\ell^1$ from a table $H$ with entries $0,\pm1/2$. Its support must consist of exactly two entries. If they are in one row or column, we may change their signs modulo integers to be equal, altering $F$ by the same integers. All cycle pairings would then have modulus below one, impossible. For distinct rows and columns, every integral cycle pairing of $F$ must coincide exactly with the corresponding half-integral one of $H$. Property 2 gives $V(F)=V(H)$, proving (4) in the phase class.

## 3. The phase when $p\ge5$

Fix a good slice $F_0$. For every other good slice $T$ we have

$$
          T-F_0=E+U,\qquad E\text{ integral},\quad
                                 \|U\|_1\le148\varepsilon .      \tag{5}
$$

Here are the estimates. The norm of $V(T-F_0)$ is at most $2+2\varepsilon<3$. By two-axis integrality take $E$ representing it with $\|E\|_1\le2$. Then $U_{xy}=R_x-S_y$ for some real numbers. The signed cycle approximations above give $T-F_0=B+W$, where $\|W\|_1\le 2\varepsilon$ and $B$ has at most two entries of either sign in each row and column.

Let $m$ be the median of the $S_y$. Call a row regular if it contains at most one unit of absolute mass of $E$. In each regular row,

$$
 \big((q+1)/2-3\big)|R_x-m|\le\sum_y |W_{xy}|.
$$

Indeed, if $R_x>m$, take the columns with $S_y\le m$, dropping the two possible positive entries of $B$ and the possible entry of $E$. The opposite inequality is symmetric. Since $q\ge7$ we get $q\sum_{\rm reg}|R_x-m|\le7\|W\|_1$.

In a given column at least $p/5$ regular rows remain after dropping the two entries of $B$ of the relevant sign and the entries of $E$. This uses $p-4\ge p/5$ when all rows are regular; if one is exceptional then $E$ vanishes in every regular row. On the retained entries $|S_y-m|\le |R_x-m|+|W_{xy}|$ by the same sign comparison. Therefore $p\sum_y |S_y-m|\le40\|W\|_1$. If there is an exceptional row, at least $q-4$ entries remain there for comparison with $m$, so

$$
 q|R_x-m|\le3\left(\|W\|_1+\sum_y |S_y-m|\right)\le27\|W\|_1 .
$$

Adding $7+40+27$ proves (5).

Now replace $F_0$ by its entrywise nearest-to-zero lift $F$. Put $b_i=|F_i|\le1/2$ and $m_i=\min(b_i,1-2b_i)$, where $i$ runs over cells. Property 1 gives $\sum b_i\ge1$. Equation (5) still holds with a changed integral table. For each good $T=T_z$,

$$
 |T_i|-b_i+2|U_i|
             \ \ge\ \tfrac12 m_i(1-\operatorname{sgn}(F_i) A_z(i)).
$$

The left side is nonnegative. If the integral correction at $i$ is nonzero it is at least $1-2b_i$. Otherwise a zero or reversed sign of $T_i$ requires $|U_i|\ge b_i$; with an agreeing nonzero sign the right side vanishes. Sum and average, assigning zero on omitted bad slices. By (3) each factor $1-\operatorname{sgn}(F_i)A_z(i)$ averages at least $1-2/5$ after omission. Thus

$$
                   \tfrac3{10}\sum_i m_i\le297\varepsilon .
$$

The distance to the nearest half-table is at most $\sum_i m_i\le990\varepsilon<0.49$. This proves (4) in the first case.

## 4. Three rows, including five columns

For a three-vector $v$, write $\operatorname{osc}(v)=\max v-\min v$ and

$$
         b(v)=\min_{n\in\mathbb Z^3}\operatorname{osc}(v-n).
$$

This is the shortest circular arc containing its three phases; in particular $b(v)\le2/3$. It is unchanged by constants and satisfies the triangle inequality. A column of a good slice $T$ has median zero and hence cost $a_y(T)=\operatorname{osc}(T_{\cdot y})$. Replacing each column by a shortest lift and recentering its median gives a representative of the same phase class. By property 1,

$$
        0\le a_y(T)-b(T_{\cdot y})\le\varepsilon
                   \quad\text{and}\quad \sum_y b(T_{\cdot y})\ge1.       \tag{6}
$$

Fix a good slice $F$. For any good $T$, there is a row vector of shifts $h\in\mathbb R^3$ such that $T_{\cdot y}-F_{\cdot y}$ agrees with $h$ modulo constants and integers for all $y$. We claim that every difference of two coordinates of $h$ has circular distance at most $5\varepsilon$ from zero.

Choose two columns $j,k$ outside the cycle approximation for $F$; this is possible as $q\ge5$, and their total cost in $F$ is at most $\varepsilon$. For $v=T_{\cdot j}$ and $w=T_{\cdot k}$ we have $b(v-w)\le\varepsilon$. Thus by (6) their oscillations differ by at most $2\varepsilon$, and each is at most $1/2+3\varepsilon/2$.

If for some row pair the corresponding real differences of $v$ and $w$ differ by more than $\varepsilon$, they differ by at least $1-\varepsilon$ in absolute value. Both row differences then have absolute values between $1/2-5\varepsilon/2$ and $1/2+3\varepsilon/2$. The corresponding difference of $h$ has circular distance at least $1/2-4\varepsilon$ from zero. Yet the total cost of the other columns of $T$ is at most $2\varepsilon$. Taking three of these columns would give total cost in $F$ at least $3(1/2-4\varepsilon)-2\varepsilon>1+\varepsilon$.

Consequently $\operatorname{osc}(v-w)\le\varepsilon$. Both medians are zero, so $|v_x-w_x|\le\varepsilon$ for each $x$. If some $|v_x|>2\varepsilon$, both entries in this row have the same sign and exceed $\varepsilon$ in modulus, contradicting the cycle approximation of $T$. Thus $\|v\|_\infty\le2\varepsilon$, giving the claim about $h$ by column $j$. In fact $b(h)\le5\varepsilon$.

It follows from (6) that $|a_y(T)-a_y(F)|\le6\varepsilon$ for every $y$. If $a_y(F)<1/2-6\varepsilon$, corresponding row differences in the two columns agree to within $5\varepsilon$ as **real** numbers: the sum of their oscillations is less than $1-5\varepsilon$, so there can be no wrap. The median condition gives entrywise agreement to within $5\varepsilon$. No entry of this column of $F$ can exceed $5\varepsilon$ in modulus, since otherwise its sign persists on all good slices, contradicting (3). These small columns have total cost at most $31\varepsilon$: at most three are on the cycle of $F$, and the rest cost at most $\varepsilon$ together.

There are therefore exactly two remaining columns, since each costs at most $2/3+\varepsilon$ by (6). Each of the two has cost in $[1/2-6\varepsilon,1/2+7\varepsilon]$ in $F$. In each at least one entry has modulus greater than $1/2-20\varepsilon$. Indeed, if not, compare each row to a row at which that column of $F$ is zero. In any good slice the corresponding differences have modulus at most $1/2+13\varepsilon$, so again no wrap is possible in these comparisons. All entries then agree to within $10\varepsilon$ by the zero medians, forcing a persistent sign.

Round the two large entries to signed halves and the rest to zero. Each of the two columns costs at most $(20+27)\varepsilon$ in this change. The total error is at most $125\varepsilon$, so §2 proves (4).

## 5. How much a slice can resist rounding

Denote the marked positions of (4) by $A,B$. Propagation from the connected zero graph of each minimizing $T_z$ gives

$$
          2|T_z(x,y)|={\bf1}_{\{A,B\}}(x,y)\oplus P_x\oplus Q_y .        \tag{7}
$$

Here $P,Q$ are zero-one vectors, $\oplus$ denotes binary addition, and the slice coefficients have modulus below one as noted in §2. In fact the phases are those of (4) plus row and column constants; the zero graph determines the constants modulo a common translation and forces all differences to be half-integral. Complement both vectors to have $h=|P|\le(p-1)/2$, and put $t=|Q|$. A mark $i$ is mismatched if $\eta_i=P_{x_i}-Q_{y_i}\ne0$; it then lies off the support of $T_z$. Write $a_0$ for the number of mismatches. The excess over cost one in this slice is

$$
                   e_z=\tfrac12(hq+(p-2h)t)-a_0\ \ge0 .          \tag{8}
$$

**The slice face.** Let $\mathcal A_z$ be the set of tables $B'$ with zero row and column sums, $|B'_{xy}|\le1$, agreeing with the signs on the support of $T_z$. It contains $A_z$. The values $b_i=B'(i)$ at matched marks are fixed, and

$$
                     \sum_i\eta_i b_i=\text{constant}            \tag{9}
$$

since pairing with $P_x-Q_y$ gives zero and the other cut entries have fixed signs. Thus only a slice with two mismatches can vary at the marks. For such a slice write

$$
              \rho=-\eta_A\eta_B,\qquad
              b_B=\rho b_A+\text{constant},
$$

and let $w_z$ be the width of the closed interval of feasible $b_A$. Put $w_z=0$ on all other slices.

We next prove

$$
               \sum_{z:\ \rho=+1}w_z\ge2,\qquad
               \sum_{z:\ \rho=-1}w_z\ge2 .                       \tag{10}
$$

Choose $\sigma_A,\sigma_B\in\{-1,1\}$, and add $J=(\sigma_A E_A+\sigma_B E_B)/2$ to every $T_z$. This keeps the global point fixed, and $V(T_z+J)$ is a lattice point by (4). Each slice can now be separately represented at its integral optimum, equal to its real optimum by [F].

In computing that optimum it is enough to maximize against $\mathcal A_z$, rather than the entire signed two-axis polar. To prove this, let $B'$ be any maximizing polar table at $T_z+J$, and decompose $A_z-B'$ into sign-compatible alternating cycles with positive weights. This is the ordinary circulation decomposition: direct positive entries from row to column and negative entries back, and remove directed cycles by their least weight. We may apply any subcollection to $B'$ and remain within the coordinate bounds. On each cycle meeting the support of $T_z$ the gain against $T_z$ per unit weight is half the number of supported edges, since all changes there have the prescribed direction. The loss against $J$ is at most half the number of marks on the cycle. The former count is at least the latter: by (7) their parities agree since a cycle meets a cut evenly, and the latter count is at most two. Applying all cycles meeting the support therefore gives an optimizer in $\mathcal A_z$.

Consequently the cost of the resulting word, less $s$, is

$$
          \tfrac12\sum_z
             \max_{B'\in\mathcal A_z}
                        \sum_{i=A,B}\sigma_i\big(B'(i)-A_z(i)\big),     \tag{11}
$$

using (3). Each term after the factor $1/2$ contributes zero unless the slice is double and $\rho=\sigma_A\sigma_B$. On the contributing type, the two choices of $\sigma_A$ give the two distances from $A_z(A)$ to the endpoints of the interval of $b_A$. Their sum is $w_z$. Both resulting words have integral cost strictly larger than the degree of the hole, hence at least $s+1$. This proves (10).

## 6. Paying for the two widths

Consider a double slice. In general $w_z\le2$. If $h=0$, both mismatched marks lie in columns full of supported entries except for the mark itself. The other $p-1$ entries have fixed signs of even sum; hence $b_i=0$ for the remaining entry by its bound and the zero column sum. The same holds by rows when $t=0$. These slices have width zero.

If $h=1$, at least one mismatch has negative sign, as the marks are in distinct rows. In its column the unsupported entries are just that mark and the intersection with the unique row of $P$. Their sum in the polar is an odd integer because the other $p-2$ signs are fixed. Thus both belong to $[0,1]$ or both to $[-1,0]$. This bounds $w_z$ by one via (9). Interchanging rows and columns gives the same bound if $t=1$.

For $p\ge5$ we conclude that

$$
                       e_z\ge (q+p-6)w_z/2.                      \tag{12}
$$

Indeed if $h,t\ge1$ their expression in (8) is minimized at $t=1,h=1$, since $p-2h>0$ and $q>2$. It is then at least $(q+p-6)/2$. If both are at least two, use $t=2,h=2$ instead, giving $q+p-6$. The remaining cases have width zero. Summing and using (10) proves $s\ge r+2q+2p-12$.

For $p=3$ any positive width requires $h=1$ and $t\ge1$, so $w_z\le1$. Opposite mismatch signs give $e_z\ge(q-3)/2$ by (8). Equal mismatch signs must both be negative, so $t\ge2$ and $e_z\ge(q-2)/2$. This proves $s\ge r+(q-3)+(q-2)=r+2q-5$ and completes the squarefree case.

## 7. Powers

As in [F, §2], each cost is additive over the rotated copies of the squarefree model. A hole in one copy gives the upper bound. Conversely, every copy with any strict cost gap has real cost at least $r$, by the primitive-edge argument of [F, §2]. At a first hole there is only one such copy, since $2r>r+4q$. The other copies have integral costs equal to their real costs, so subtracting them from the degree gives a genuine integer-degree hole in that one copy. Thus (1) holds unchanged.

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–4: two-prime cost, polar edges and the two signed upper constructions.

[P] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), for comparison with the positive model only.
