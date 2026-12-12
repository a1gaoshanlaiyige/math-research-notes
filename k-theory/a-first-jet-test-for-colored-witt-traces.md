# Recovering the positions of a colored Witt trace from one jet

> **导读**　在长度为 $p$ 的圆上，每个标记带有一种颜色。若只准出现 $l$ 个标记，可以记颜色而完全不记位置吗？这里给出一个精确答案：除了不带位置的迹，只需再记一阶导数。导数也不是随时都用得上，只有一个整数成本恰好等于 $p$ 时才有可能用到。
>
> 证明的逆向最关键。把压缩后的一个值重新铺成许多变量的齐次多项式，在相邻变量相等的各张面上规定乘法。三张面会在同一条线上相交，恰好要检查一次导数；从四张面开始，只检查两两相容就够。由此得到固定颜色数与固定深度、按输入位数计的判别法，以及一个少掉任意一种颜色都不行的三色族。这是未经同行评议的研究稿。

## 1. A small system for a long circle

Use the matrix problem of [C: *A colored circle for arbitrary Jordan lengths*](a-colored-circle-for-arbitrary-jordan-lengths.md). Fix an odd prime $p$, integers $2\le H<p,\ 1\le l<p$, and a nonempty set $C\subset\{1,\ldots,H-1\}$ of size $c$. Over a field $k$ of characteristic $p$, ask if there is a square matrix of any size over a commutative local Artin $k$-algebra of residue $k$ with radical $\mathfrak n$, such that

```math
X^H=0,\qquad \mathfrak n^{l+1}=0,\qquad
 S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}\ne0,
 \qquad \text{all residual Jordan lengths belong to }C.
```

Division in the polynomial is before reduction. Write $\lambda_C\le l$ for a positive answer.

Use the path algebra $U$ over $k$ with one vertex per color, one arrow $Q_{ij}$ from $i$ to $j$ for each ordered pair including loops, and all paths of length $>l$ killed. Read paths from left to right. Put $J=(Q_{ij})$, the arrow ideal. We use matrix notation for composable sums:

```math
R=Q+Q^2+\cdots+Q^l,\qquad
 \operatorname{cost}(Q_{ij})=i,\qquad
 \operatorname{cost}(R_{ij})=H-j .                               \tag{1}
```

A signed word uses either symbol on each edge; its cost is the sum of the **displayed** costs before expanding. For instance $Q_{ij}R_{ji}$ costs $H$, no matter how many terms are in its expansion. All functionals below are zero on nonclosed paths.

**Theorem.** The assertion $\lambda_C\le l$ is equivalent to the following linear test in $k$. Find a cyclic functional $\tau:J\to k$ and an ordinary linear functional $\phi:J\to k$ satisfying:

1. For every signed closed word $w$ of cost $<p$, $\tau(w)=0$.
2. For every cut $w=ab$ of a signed closed word into two nonempty segments of costs $A,B$ with $A+B\le p$,

```math
\phi(ab)-\phi(ba)=A\,\tau(ab).             \tag{2}
```

3. With the matrix trace summing over the starting color,

```math
\sum_{r=1}^l\frac1r\,\tau(\operatorname{tr}Q^r)=1.
                                                                    \tag{3}
```

All signed words in this test have at most $l$ letters. There are at most $2\sum_{r=1}^l c^r$ unknowns, using cyclic reduction for the first functional or simply identifying its variables under rotation, and $1+\sum_{r=1}^l r(2c)^r$ equations suffice. A witness can always be made over the prime field using $l$ blocks per color.

The decision problem, given the primality promise, thus takes a function of $c,l$ times a polynomial in the binary input length. In particular no enumeration of positions on a circle of length $p$ remains. This is a bound for **decision**, not for writing out the matrix or its coefficient algebra. If no word has cost exactly $p$, take $\phi=0$ and omit (2). More generally, a functional killing through cost $p$ suffices with (3) alone. We do not assume that the equality-cost equations are redundant in general.

## 2. Extracting a first jet

From [C, (5)–(6)], a matrix as above gives a block polynomial $Q(z)$ with zero constant term and all entries in $\mathfrak n[z]$, such that

```math
\deg Q_{ij}(z)\le i,\qquad
 \deg R_{ij}(z)\le H-j,\qquad
 S(X)=[z^p]\sum_{r=1}^l\frac{\operatorname{tr}Q(z)^r}{r}.        \tag{4}
```

Here and in the proof the size of a color block is the number of chains of that length. The two traces, over colors and within diagonal blocks, are taken together in (4). Recall that $Q_t=[z^t]Q(z)$ describes returns after $t$ steps from a last position to a last position. Conversely the two degree constraints for a polynomial of this form give a companion matrix with $X^H=0$.

Choose a linear form on the coefficient algebra sending $S(X)$ to one. Denote by $L$ the operation taking the ordinary trace, then coefficient of $z^p$, then this linear form. Set

```math
\tau(a)=L(a(z)),\qquad D(a,b)=L(z a'(z)b(z)).
```

The first assertion and (3) follow from (4). If $A+B\le p$, the only possible contribution to $D$ at total degree $p$ uses the two top permitted degrees, so $D(a,b)=A\tau(ab)$.

To see that $D(a,b)=\phi(ab)-\phi(ba)$, consider a closed path $a_1\cdots a_m$ of arrows $Q_{ij}$. Write $d_j$ for $L$ of its product with $z\,d/dz$ applied only to slot $j$. We have $\sum d_j=0$, since the total Euler derivative multiplies the extracted coefficient by $p$. On this path put

```math
\phi(a_1\cdots a_m)=\frac1m\sum_{j=1}^m(m-j)d_j .
```

This value minus its value on the rotation moving the first slot to the end is $d_1$. Iteration and the product rule give the assertion. Terms of length $>l$ give zero even after differentiation, by the radical bound. This proves necessity.

## 3. A cyclic interpolation lemma

Assume (1)–(3). Filter $J$ by the increasing spaces $F_b$ spanned by nonempty signed words of cost at most $b$. We have $F_0=0,\ F_b F_d\subset F_{b+d}$. Simultaneously adapt a basis of each endpoint space to $F_b$ and to the descending powers $J^a$. This uses just two flags: on each successive $F_b/F_{b-1}$ choose a basis adapted to the images of $F_b\cap J^a$, and lift each element in its deepest such intersection. Successive subtraction verifies both adaptations.

We construct multilinear polynomials

```math
f_m(a_1,\ldots,a_m;z_1,\ldots,z_m),
                  \qquad 1\le m\le l,\quad a_i\in J,
```

homogeneous of total degree $p$ in the $z$'s, cyclic in the pairs of arguments. They are zero off closed composable tuples. For $a_i\in F_{b_i}$ the individual degrees are at most $b_i$. On inputs $a_i\in J^{r_i}$ they vanish if $\sum r_i>l$. On setting two cyclically adjacent variables equal one must obtain the preceding polynomial with those slots multiplied in cyclic order and the common variable retained. In particular

```math
f_m(a_1,\ldots,a_m;z,\ldots,z)
                            =z^p\tau(a_1\cdots a_m).            \tag{5}
```

Start with $f_1(a;z)=z^p\tau(a)$. On a basis pair write $A,B$ for its two filtration costs and $D(a,b)=\phi(ab)-\phi(ba)$. For $f_2(a,b;x,y)$ prescribe

```math
f_2(1,1)=\tau(ab),\qquad \partial_x f_2(1,1)=D(a,b),
                                                                    \tag{6}
```

suppressing the pair on the left. If $A+B<p$, both values vanish. For equality they are realized by $\tau(ab)x^A y^B$. If $A+B>p$ the allowed exponents

```math
\max(0,p-B)\le i\le\min(p,A)
```

contain two consecutive integers, since $A,B\ge1$. The two corresponding monomials $x^iy^{p-i}$ solve (6), with determinant one up to sign. We used (2) also on linear combinations in filtered spaces: at total bound $p$, terms with one strict inequality have both values zero. For total order $>l$ take the zero polynomial. Average with the exchanged pair: this preserves (6) because $D$ is antisymmetric and the two partials sum to zero at $(1,1)$ by homogeneity in characteristic $p$.

For $m\ge3$, fix a basis tuple in the permitted order range. On each face $z_i=z_{i+1}$, cyclically indexed, prescribe $f_{m-1}$ on the merged tuple. The bound on the merged degree is $b_i+b_{i+1}$, and the other bounds are unchanged. These prescriptions agree on pair intersections by associativity, the previous face identities and cyclicity. For $m=3$ they satisfy an additional condition:

```math
D(ab,c)+D(bc,a)+D(ca,b)=0 .                     \tag{7}
```

This is telescoping. It is exactly what is needed for first derivatives along the common diagonal. Indeed the derivatives in the three **single**, unmerged variables on their respective faces at $(1,1,1)$ are $D(c,ab),D(a,bc),D(b,ca)$; for any homogeneous polynomial of degree $p$ their sum must be zero. Homogeneity transports the same identity to the entire diagonal as an identity of polynomials.

Here is an elementary extension argument. Match the faces successively in cyclic order $12,23,\ldots,m1$. On the next face the discrepancy vanishes on each previous face intersection. There it is divisible by the product of the previous differences $z_i-z_{i+1}$ restricted to that face: these are distinct up to associates and irreducible for $m\ge4$. The sole repeated factor occurs at the last face for $m=3$. In this case the restriction has a double zero on the common diagonal. Its derivative in the unmerged variable there is zero by (7), since the previously chosen extension matches the first two single-variable derivatives and is homogeneous. This proves the required divisibility also in that case.

After division, the allowed degree in each unmerged variable drops by the number of previous edges incident to it. For the merged variable subtract the sum of those two incidence counts from $b_i+b_{i+1}$. These degree statements follow by additivity of the degree in each variable under nonzero products. Negative bounds force a zero discrepancy. Each of the two vertices now being merged has at most one previous incident edge, so its own remaining allowance is nonnegative. Split each power of the merged variable between the two variables within their remaining allowances, and multiply back by the previous differences, now in all $m$ variables. This adds a homogeneous correction of the right bounds that fixes the next face without disturbing the earlier ones. The same argument with empty product starts the induction.

Tuples of excessive total order may be given value zero, because multiplication adds the orders at least. Extend multilinearly and average over the $m$ rotations; $m<p$ and all prescriptions are cyclic. This proves the lemma. Notice that **zero exponents** in the individual variables were essential to the argument.

## 4. Realization and removal of the constant term

The interpolation gives a cyclic functional on paths of coefficient arrows $Q_{ij,t}$, $0\le t\le i$. On a closed path of length $m\le l$ take the coefficient of $\prod z_s^{t_s}$ in $f_m$ on the corresponding original arrows. Use zero elsewhere. Give each coefficient arrow weight $t$. The functional is supported in weight $p$.

In the path algebra cut after length $l$, use $\widehat Q_{ij}(z)=\sum_{t=0}^i Q_{ij,t}z^t$ and $\widehat R=\sum_{r=1}^l\widehat Q^r$. The functional kills the ideal of entries

```math
[z^t]\widehat R_{ij}(z),\qquad t>H-j .   \tag{8}
```

In fact, test such an entry inside any closed path of outside coefficient arrows. Give all arrows within the entry the **same** variable and keep the outside variables independent. Each term in the entry then merges into one slot by the face rule; excessive orders give zero on both sides. Summed over paths it is the input $R_{ij}$ in that slot, so its allowed degree there is at most $H-j$. This also works with no outside arrows, using $f_1$. By (5) and (3) the value on

```math
[z^p]\sum_{r=1}^l\frac1r
                                     \operatorname{tr}\widehat Q(z)^r
```

is one.

To pass to commuting entries, use $l$ labeled vertices of each color. Take all generic matrices of coefficient arrows between the corresponding label sets. Kill ordinary degrees greater than $l$, weights greater than $p$, and the entries of (8). The resulting ring is local Artin even for weight-zero variables, by the ordinary cutoff. Apply the distinct-label argument of [C, §2]: on a monomial forming a single directed cycle on distinct vertices give the path value divided by $\prod_i(l)_{n_i}$, where $n_i$ counts the vertices of color $i$ and $(l)_n$ is a falling factorial. Give zero on other monomials. In testing an entry times an outside monomial, any nonzero contribution uses an outside simple path, or just an anchored vertex for an empty outside path. With $d_i$ labels fixed there, the number of internal labelings is $\prod_i(l-d_i)_{n_i-d_i}$; it cancels all but $\prod_i(l)_{d_i}$ in the denominator. Thus the previous ideal check applies without change. In a trace, the sum over all distinct labelings cancels the entire denominator. In particular the displayed logarithm coefficient is nonzero in the commuting quotient.

Write $Y(z)=1-\widehat Q(z)$ after this passage. Its constant term is invertible, congruent to the identity modulo the radical. Replace it by

```math
Y_0(z)=Y(z)Y(0)^{-1}.
```

This preserves the row bounds on $Y$ and the column bounds on its inverse, since the inverse changes by **left** multiplication by a constant matrix. It also preserves the weight-$p$ coefficient of $-\log\det Y(z)$ in the variable $z$: determinant multiplicativity changes the logarithm only by a constant. Here $\log\det=\operatorname{tr}\log$ and additivity are identities through ordinary degree $l<p$, by first expanding over the rationals and retaining only invertible denominators. We may now use (4) with $1-Y_0(z)$, which has zero constant term. This gives the required matrix. All linear conditions descend to the prime field and all the constructions work there. This finishes the proof.

## 5. A family requiring all three colors

For any positive integer $t$ and prime $11t<p<12t$, let

```math
H=8t,\qquad C=\{t,4t,6t\}.
```

Then $\lambda_C=4$ and **every proper nonempty subset has depth at least five**. The family includes all sufficiently large primes by choosing $t=\lfloor p/11\rfloor$. Its colors are not reflection invariant.

Measure costs in units of $t$. No equality-cost equation is needed. Write the three colors in increasing order as $A,B,C$ just in this section. A word of colors denotes the closed path with these successive row colors, using only $Q$'s. At cutoff four the following is a cyclic functional, all unlisted necklaces having value zero:

```math
\begin{array}{c|rrrrrrrrrrr}
 w&BCC&BCBC&BBBC&BBBB&BBB&ACC&ACBC&ACBB&ACAC&ABBC&ABAC\\ \hline
 \tau(w)&1&1&-1&1&-1&-1&-2&1&3&1&-1 .
\end{array}                                                        \tag{9}
```

Its value in (3) is $-1/12$, so rescale by $-12$. The check of vanishing through cost 11 uses only integer additions. For reproducibility, the following finite pseudocode specifies the entire check; the mask is read starting with its least significant bit.

    for each nonempty color string s of length m <= 4, up to cyclic rotation:
        for each mask r from 0 to 2^m - 1:
            cost = sum over positions a (numbered from 0 cyclically):
                if bit a is set then 8 - length(s[a+1]) else length(s[a])
            if cost > 11: continue
            row = zero vector on ordinary color necklaces of length <= 4
            for all tuples of strings u[a] with total length <= 4-m,
                    allowing arbitrary strings at set bits and only empty elsewhere:
                w = concatenate s[a] followed by u[a] in cyclic order
                row[necklace(w)] += 1
            assert dot(row, table (9)) == 0

There are 44 columns and 88 rows counting repetitions (6, 22, 32 and 28 by length; 649 summands counting multiplicities). In this check a set bit means $R$; the strings inserted after it are exactly the intermediate colors in (1).

For a short converse certificate at cutoff four, take the pairs $(1,4)$ and $(4,6)$ separately and rename the two colors $A,B$ in increasing order. Use the same row construction now with just these two colors. Each of the following lists gives a square minor of absolute determinant one, on all 15 columns. A subscript is the integer mask:

```math
\begin{split}
 (1,4):\quad&
 (BB)_0,(BB)_1,(BB)_3,B_0,B_1,(ABB)_0,(ABB)_2,(ABAB)_0,\\
 & (AB)_0,(AB)_3,(AABB)_0,(AAAA)_0,(AAA)_0,(AA)_0,A_0;\\
 (4,6):\quad&
 (BBBB)_{15},(BBB)_3,(BBB)_7,(BB)_1,(BB)_3,B_0,B_1,(ABB)_7,\\
 & (AB)_0,(AB)_3,(AAB)_7,(AA)_0,(AA)_1,(AA)_3,A_0.
\end{split}
```

Thus no cyclic functional works on either pair. For $(1,6)$ use the complementary principal minors of the matrix $Y=1-Q(z)$ in (4). Its determinant is $\det Y_{11}/\det (Y^{-1})_{66}$, using the two whole color blocks. Both blocks are identity plus radical polynomials of degree at most $2t$; through order four their logarithms have degree at most $8t<p$.

Finally at cutoff three the pure $Q$ words of length three may be tested with each edge independently replaced by $R$, since the extra terms have length at least four. The minimum cost is thus the sum of $\min(i,8-j)$ on the three directed edges. All such sums are at most 11 except on $BBB$. On that path use $Q_{BB}R_{BB}$, of cost 8: the length-two term itself vanishes by cost and the other length-three terms through $A,C$ have already vanished. This kills $BBB$ as well. At lengths one and two the same independent replacements now apply, forcing every value to vanish. This proves the lower bound for the triple and the assertion.

## 6. Chambers away from equality

For fixed $c,l$, give the colors a fixed increasing ordering. Normalize the lengths and $H$ by $p$. The equalities saying that a signed word costs precisely $p$ are a finite rational hyperplane arrangement in these coordinates. On each open chamber the integer matrices for the test without (2) are constant after clearing denominators in (3). Their ranks, and the ranks after adjoining the last row, are therefore independent of all sufficiently large characteristics: use any nonzero maximal minor over the rationals. There are finitely many chambers, so the cutoff can be uniform in $c,l$ when those two parameters are fixed. This conclusion is for the open chambers. The theorem itself is exact also **on** the walls.
