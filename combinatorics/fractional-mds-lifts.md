# Fractional MDS embeddings and exact lifts of rational distributions

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 这里分开两个问题。第一，旧字母表有 $s$ 个字母，最小距离是 $t+1$，放大到多大才能保证任意部分码都有分数完备？强度至少二时答案恰为 $(t+1)s$，并且新添字可以强制只用很少旧标签。第二，分数阵能否细分成真码？任意有理阵都可以。等价地，任何有限的有理 $k$ 重独立分布都是真正指数一正交表做逐坐标归类后的分布。后者要再扩大字母表，不声称在前一个锐阈值就能整数化。

## 1. Margins and two kinds of enlargement

Fix $d=k+t$, with $k,t\ge1$. A length-$d$ MDS code of strength $k$ and order $N$ is a set in $[N]^d$ projecting bijectively onto $[N]^k$ on every $k$ coordinates. This is an orthogonal array of index one. For $N\ge2$ its minimum Hamming distance is $t+1$.

For a nonnegative array $U$ and an index set $I$, write $U_I$ for its marginal on $I$, formed by **summing** over coordinates not in $I$. A fractional partial code has $U_I\le1$ for every $|I|=k$. A fractional MDS code has equality throughout. Zero-one partial codes are exactly sets of minimum distance at least $t+1$.

Choose nonempty old alphabets $X_i\subseteq [N]$, of sizes $s_i$, and write $X=\prod_i X_i$. We call a completion $W\ge U$ **separated** if each word charged by $W-U$ uses old letters in at most $k$ positions.

**Theorem 1.** Every fractional partial code supported in $X$ has a separated fractional completion if and only if the largest $t+1$ of the $s_i$ have sum at most $N$. The answer is unchanged for zero-one inputs.

**Theorem 2.** Suppose $k\ge2$, all $s_i=s\ge2$, and $N\ge s$. Even without separation, universal fractional completion is equivalent to $N\ge(t+1)s$. The same statement holds testing just zero-one partial codes if there is an index-one orthogonal array of strength 2, length $t+2$, and order $s$. In particular this applies for prime powers $s\ge t+1$, and for all sufficiently large $s$ at fixed $t$.

The different threshold for $k=1$ is elementary. Without separation there is universal completion for every $N\ge s$: take the product of the deficits of the one-coordinate marginals divided by the $(d-1)$st power of their common total, unless the total vanishes. For zero-one inputs one can just match the unused letters.

Here is the second kind of enlargement. For an array $W$ of order $N$, a **lift of factor $H$** is an MDS code of order $NH$ on alphabets $[N]\times[H]$ in which each old cell $v$ has precisely $H^k W(v)$ words above it. Thus the entire table, not just its support, is prescribed.

**Theorem 3.** Every fractional MDS code with common denominator $D$ admits a lift. Write

$$
                 m=\binom dt,\qquad g=\gcd(t,m-1).
$$

A factor $H\le C_{d,t}D^{(m-1)/g}$ suffices, with $C_{d,t}$ explicit in §4. For $t=1$ and $d\ge3$ one can instead take $H=D^{\lceil d/2\rceil-1}$. In both constructions one can require that above each cell of value 1 the word with all auxiliary labels zero belongs to the code, with the same zero labels for all these cells.

In particular, a rational separated completion has an integral realization at a larger order in which each originally prescribed unit cell carries a full MDS subcode. For square arrays in three coordinates, Hilton's outline-square theorem is stronger on the possible factors: any $H$ with $D\mid H^2$ suffices for the prescribed coarse counts [H, Theorem 2.5], by taking all parts of size $H$. This comparison concerns counts; our argument in arbitrary dimension is explicit.

## 2. The separated threshold

Fix $k-1$ old letters outside any given $t+1$ positions. In a completion of the empty input this section has mass $N$ and uses every letter in each remaining position with mass one. Separation permits at most one more old letter per word. Thus the sum of the $t+1$ active lengths cannot exceed $N$.

For sufficiency, suppose all these inequalities hold. In particular $s_i<N$ for all $i$. Keep the given $U$ on its old box, and add mass only at words whose set $S$ of old positions has size at most $k$. For fixed old values $x_S$ write $R_S(x_S)$ for the mass to add on precisely that pattern, distributed uniformly over the outside letters in all other positions.

For $|S|\le k$, let $r=k-|S|$, $B=[d]\setminus S$ and denote by $e_j(B)$ the elementary symmetric function of the $s_i$ with $i\in B$. Then $|B|=t+r$. Put

$$
 P_r(B)=\sum_{j=0}^r(-1)^j e_j(B) N^{r-j},
 \qquad
 R_S=P_r(B)-(-1)^r\binom{t+r-1}r U_S .                             \tag{1}
$$

Indeed the prescribed marginal increment at the old values on any $T$ of size at most $k$ is $N^{k-|T|}-U_T$. Invert the upper sums over $T\supseteq S$, summing over the extra old letters. The contribution from $U_T$ is always $U_S$, and the alternating binomial sum gives the coefficient in (1). Thus all these old marginal equalities hold. For any set of $k$ positions, fixing some old values and requiring the others to be outside gives the correct total by inclusion-exclusion. Uniformity on outside letters then gives marginal one at every tuple.

We check nonnegativity. The case $r=0$ is the assumed margin bound. For every $r$ we have

$$
      U_S(x_S)\le \min_{\substack{A\subseteq B\\ |A|=r}}\prod_{i\in A}s_i
$$

by summing a $k$-margin. The recurrence

$$
       P_r(B)=(N-s_i)P_{r-1}(B\setminus\{i\})
                          +(-1)^r e_r(B\setminus\{i\})                 \tag{2}
$$

shows inductively that $P_r\ge0$, and for even $r\ge2$ it gives at least $e_r(B\setminus\{i\})$, sufficient for (1). For odd $r=1$ use the assumed sum bound. For odd $r\ge3$, choose distinct $i,j$ in $B$ and put $C=B\setminus\{i,j\}$. The even step and (2) give

$$
             P_r(B)\ge(N-s_i-s_j)e_{r-1}(C)-e_r(C)\ge0 .
$$

In fact each $(r-1)$-subset of $C$ leaves $t-1$ indices with sum at most $N-s_i-s_j$, so $r e_r(C)\le(N-s_i-s_j)e_{r-1}(C)$. This proves Theorem 1.

The same construction preserves rationality. In the equal-length case with integral input the added entries have denominators dividing $(N-s)^d$, since the masses in (1) are integers and the denominators from outside labels are powers of $N-s$.

## 3. Why the threshold can persist without separation

Fix $k-2$ old positions and values. The remaining $t+2$ positions then have every pair marginal equal to one in any completed section. Prescribe in this section an entire old fractional code of strength 2, for instance the constant $s^{-t}$ on the old box of those $t+2$ positions, zero elsewhere. Extended by the fixed values and zero outside the section this is a valid fractional partial code: any $k$ positions include at least two of the remaining positions.

The old section saturates every pair of old labels. Each additional word in the section therefore uses at most one old letter among its $t+2$ free positions. At each free position the additional mass using an old letter is $s(N-s)$. The additional total mass is $N^2-s^2$, so

$$
                        N^2-s^2\ge(t+2)s(N-s).                       \tag{3}
$$

For $N>s$ this forces $N\ge(t+1)s$. The same proof uses only zero-one inputs if an old strength-2 array of the indicated length exists. For a prime power $s$, use any $t+2$ distinct projective directions on the two-dimensional vector space over the field of order $s$, evaluated as linear forms. For all sufficiently large $s$ use the complete $(t+2)$-partite graph with parts of size $s$ and decompose into transversal cliques by [K, Theorem 1.7]. It is exactly balanced and typical with densities one.

For $N=s$ a separate obstruction is needed. Label the alphabet from 0 and use the same section. Prescribe $(0,j,j,\ldots,j)$ for $1\le j<s$ and $(1,0,0,\ldots,0)$. Any two agree in at most one free position. A word starting with $(0,0)$ cannot be charged: its third value would repeat a saturated pair with one of the first two coordinates. The $(0,0)$ marginal cannot be filled. Together with §2 this proves Theorem 2.

## 4. A lift by finite linear equations

Write $b=(m-1)/g$ and $a=t/g$, so $tb=(m-1)a$. Choose $h$ with $D\mid h^a$ and every prime-power factor $p^{v_p(h)}$ for $p\mid h$ strictly greater than $m$. One may start from $D$ and raise each insufficient prime power to the least power exceeding $m$. Thus for $D>1$ one may take

$$
                   h\le (m^2)^{\pi(m)}D,\qquad H=h^b,                 \tag{4}
$$

where $\pi(m)$ counts the primes up to $m$. For $D=1$ there is nothing to prove. Use as ring $R$ the product of the finite fields of orders $p^{v_p(h)}$, so $|R|=h$.

For each $t$-subset $J$ of $[d]$ prepare a block row of linear maps

$$
                A_{J,i}:R^b\longrightarrow R^a,\qquad
                                A_{J,i}=0\quad(i\in J).
$$

We require that **for every $t$-subset $I$**, the submatrix with block rows $J\ne I$ and block columns $i\in I$ is invertible.

To see existence, first consider any one field factor. Put separate indeterminates in every permitted entry. For the square submatrix belonging to $I$, a set of columns using $u$ different block columns has at most $ub$ columns and has

$$
                 a\left[\binom dt-\binom{d-u}{t-u}\right]
$$

neighbouring rows. This is at least $ub$: the bracket starts at zero, ends at $m-1$ for $u=t$, and its successive increments $\binom{d-u-1}{t-u}$ for the step from $u$ to $u+1$ are nonincreasing. Hall's theorem gives a perfect matching. Its determinant monomial is unique, so the determinant is a nonzero polynomial in any characteristic. The product of all $m$ determinants has degree at most $m$ in each variable. It has a nonzero evaluation on the field, by successive univariate interpolation. Choose the maps componentwise in all field factors.

Place $h^a W(v)$ distinct tokens at cell $v$. For each $J$ independently, over every fixed tuple of old letters outside $J$ there are $h^a$ tokens. Assign these tokens bijectively all colours in $R^a$, writing $c_J(\lambda)$ for the colour of a token $\lambda$. At each cell of value one choose a distinguished token and give it colour zero for every $J$. This is possible because it is the only occupied cell with its outside tuple for that $J$.

A fine word above cell $v$, with auxiliary labels $z_i\in R^b$, belongs to the code if for some token $\lambda$ there one has

$$
                \sum_{i\notin J} A_{J,i}z_i=c_J(\lambda)
                                     \qquad\text{for all }J.          \tag{5}
$$

Given any $k$ fine letters, let $I$ be the missing positions. Equation $I$ first determines the token and thus the entire old word. All remaining equations determine the missing auxiliary labels uniquely by the invertibility just proved. This gives index one and no multiplicities.

For the count, each block row $I$ alone maps onto $R^a$: it is part of an invertible system when a different block row is omitted. It uses only the $k$ known coordinates. Thus a given token has $h^{kb-a}$ choices of their labels, each admitting one extension. Multiplication by $h^a W(v)$ gives $H^k W(v)$, as required. The zero-label conclusion follows directly from (5).

## 5. A shorter lift for line sums

For $t=1$, group the $d$ coordinate indices into $r=\lceil d/2\rceil$ pairs or singletons. Place $D W(v)$ tokens at each cell. For each group $B$ assign one colour in $\mathbb Z/D\mathbb Z$ per token so that every line in each of the group's directions sees all colours exactly once.

This is immediate for a singleton. For a pair, fix the other letters. The tokens are the edges of a $D$-regular bipartite multigraph on the two alphabets. Split it into perfect matchings successively by Hall's theorem. A unit cell gives $D$ parallel edges forming a component on their own, so a common distinguished token of that cell can again receive zero in all groups.

For each $i$ take one auxiliary label $z_{i,B}\in\mathbb Z/D\mathbb Z$ for each group $B$ **not** containing $i$. The code condition for a token is

$$
                       \sum_{i\notin B} z_{i,B}=c_B(\lambda)
                                             \qquad(B\text{ a group}).
$$

Given all coordinates except $i$, the colour of its own group fixes the token on that line. Each other group then fixes one missing auxiliary label. For a given token its own-group colour on the known coordinates is uniform when their labels vary, since the group has a nonempty complement. Hence it has $H^{d-1}/D$ choices there, each giving one fine word. Here $H=D^{r-1}$. This proves the stated improvement for $d\ge3$. For $d=2$ a unit-margin matrix need not be integral, but the strength is then $k=1$: factor $D$ works and every feasible factor is divisible by the least common denominator, by the prescribed counts. In that case simply assign the $D$ tokens at each letter bijectively to its auxiliary labels on each of the two sides.

## 6. An equivalent statement about probability

**Corollary.** A finite random vector has a rational joint law and $k$-wise independent coordinates if and only if it is obtained by applying deterministic maps separately to the coordinates of a uniformly random word of some index-one orthogonal array of strength $k$.

The reverse implication follows by projection. For the forward implication remove unused letters, write $\mu_i$ for the marginals and $\mu$ for the joint law, and choose a common denominator $N$ of the one-coordinate probabilities. Make $N\mu_i(x_i)$ clones of each letter $x_i$. On the resulting equal alphabets give each tuple of clones above $x$ value

$$
                       \frac{N^k\mu(x)}{\prod_i N\mu_i(x_i)}.
$$

Summing out all but any $k$ clone coordinates gives one by independence. Apply Theorem 3 to this rational fractional code. Forgetting first the auxiliary labels and then the clone labels gives the original joint law exactly.

This statement uses index **one** before the coordinate maps. Merely listing atoms with multiplicities would not in general give that property.

## References

* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900#page=4), Definition 1.6 and Theorem 1.7, pp. 4–5.
* [H] A. J. W. Hilton's outline-square theorem, as stated in T. Kemp and J. Lefevre, [Further results on latin squares with disjoint subsquares using rational outline squares](https://arxiv.org/pdf/2505.07252#page=4), Theorem 2.5.
