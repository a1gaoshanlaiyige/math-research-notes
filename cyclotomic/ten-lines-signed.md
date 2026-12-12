# At most ten lines: the signed first hole without prime separation

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 允许取正负号时，最小的反例次数最终只有一个线性公式，不要求三个奇素因子间有任何相对间距。证明中出现一幅小图：若有更早的反例，要么两个半单位已经把它排除，要么三维数组只能剩下每方向三条线。后一种情形只须核查九条线的相交方式，不须枚举任何大素数上的数组。文末附完整整数核验代码。

## 1. Statement

For the convex hull $C_m$ of the $m$th roots of unity in the real space of $\mathbb Z[\zeta_m]$, let $\delta_m$ be the least positive integer $k$ for which a lattice point in $kC_m$ is not a sum of $k$ lattice points of $C_m$.

**Theorem.** Let $p<q<r$ be odd primes and $q\ge768$. For all positive integers $a,b,c,d$,

$$
 \boxed{\displaystyle
 \delta_{2^a p^b q^c r^d}=r+2q+2p-12+\mathbf1_{p=3}.}           \tag{1}
$$

There is no restriction on $q/p$ or $r/q$. The cutoff is sufficient, not asserted sharp. The three-row case $p=3$ is [T, Theorem (1)]. In what follows $p\ge5$.

The upper bound $U=r+2q+2p-12$ was constructed in [F, §3]. We prove the lower bound. An important distinction is that the upper example has ten lines, but a competing example with only nine lines could in principle save order $p$. It is the latter case that needs a separate argument.

## 2. Two large axes with a signed dual

We recall the framework of [F, §§1–2] and [L, §2]. Use positive steps indexed by $x,y,z$ on axes of lengths $p,q,r$, allowing real coefficients of either sign and charging their absolute values. Thus the integral cost is word length with both signs allowed. Raising exponents gives a direct sum of lattice copies with real and integral costs additive. A first hole has real cost at most its degree, which in turn is at most $U$, but integral cost strictly above that degree.

Work in any copy with a strict gap between the costs. Choose an extreme minimizing real table $T$ of cost $s$. Every $|T_{xyz}|<1$, since otherwise one could remove a step from the original first hole. There is a supporting table $P$ with zero sums on each coordinate line, $|P|\le1$ and $PT=|T|$ entrywise. In particular each coordinate line has a zero entry of $T$, by oddness of the lengths. Evaluation over any abelian coefficient group has kernel given by the arrays missing a coordinate and their sums. In particular

$$
             (T_{xyz})_x=A_y-B_z
          \quad\text{in }\mathcal T=(\mathbb R/\mathbb Z)^p/
                                           \text{constants}.     \tag{2}
$$

For each choice of two-dimensional slicing the simple alternating cycles pairing integrally with the common phase class span the real zero-row-sum, zero-column-sum space. This follows directly by varying $T$ through its zeros [L, §2]. No phase class can vanish, since then every slice could be separately rounded at optimum by two-axis integrality.

We use the following improvement to the simultaneous cleaning lemma [L, §3]. There is a common translation in (2) after which the counts $m,n$ of nonzero profiles $A_y,B_z$ satisfy

$$
                     m\le62.5,\qquad n\le62.5r/q .               \tag{3}
$$

The point here is that **$q\ge768$ suffices, not $q\ge256p$**. Here are the details of the change. Use $s\le5r$; good labels have conditional average line cost at most $0.08$, and the bad fractions are at most $\alpha=62.5/q$. As in [L] the good-pair lifts $u=A_y-B_z$ have oscillation at most $0.16+15/q<0.18$. For $\rho(v)=\sum_{i<j}|v_i-v_j|/(p-1)$ and $E$ the average of $\rho(u)$ over good pairs, [L, (4)–(5)] remain unchanged: their proofs require just this oscillation bound. On missing pairs use the signed estimate

$$
 |P\cdot v|\le\min_c\sum_i|v_i-c|
             \le\frac2p\sum_{i<j}|v_i-v_j|\le2\rho(v),
$$

by averaging over $c=v_j$. The final inequality of [L, §3] therefore becomes

$$
                 E\le\frac2{1-\alpha}(0.16/0.82+2\alpha)E ,
$$

forcing $E=0$. This proves (3). Both lists contain zero. Each has at least two nonzero members: a single one would allow motion of its distinct phase groups, since every integral cycle would meet it at two equal phases or not at all.

### Two marks, in any orientation

If a phase class on an $a_1$-by-$a_2$ slice is represented by just two nonzero entries, then both are halves and in different rows and columns. Indeed, the rank condition on cycles requires both a sum and a difference relation on the two entries, and the sum cannot occur in a common row or column. Here and below $a_1,a_2,a_3$ are a permutation of $p,q,r$.

For this phase class [G, §§5–6] give the bounds

$$
 \begin{array}{ll}
 s\ge a_3+a_2+a_1-6 &\text{in a strict-gap copy},\\
 s\ge a_3+2a_2+2a_1-12 &\text{for an integer-degree hole in that copy}.
 \end{array}                                                     \tag{4}
$$

For clarity, those sections use no separation once the two marks are given. Each slice's zero graph is connected: an additive row-plus-column motion vanishing on its components would otherwise contradict extremality. Thus all entries are $0,\pm1/2$. The two opposite-sign choices for each of the two rounding types in [G, (11)] give integral words, and their two excess costs sum to the total interval width for that type. For a strict gap each excess is at least $1/2$ by half-integrality; for an integer-degree hole each is at least one. Hence each type has total width at least one or two, respectively. Applying [G, (12)] gives (4). The second line is at least $U$.

## 3. Pricing a profile by an ordered split

We may now suppose neither list in (2) has the two-mark class. **An ordered split** of a profile means choosing lifts $0\le\alpha_i<1$ of its entries and marks $0\le u_i\le1$ nondecreasing in the order of the lifts, equal on ties. Put $v_i=\alpha_i-u_i$. On a line having that profile, take a zero position $j$ of $T$. Then

$$
                  \sum_i |T_i|-v\cdot P
                 \ \ge\ \sum_i\operatorname{dist}(u_i-u_j,\mathbb Z).
                                                                    \tag{5}
$$

Indeed $T_i=\alpha_i-\alpha_j+k_i$ with $k_i$ an integer. If $\alpha_i>\alpha_j$, the contribution on the left after using $\sum P_i=0$ is $(u_i-u_j+k_i)P_i$, either $u_i-u_j$ or $1-u_i+u_j$. The other order is symmetric, and ties contribute zero.

Assign a price $\lambda$ to each nonzero profile, with a split for which the right hand side of (5) is always at least $\lambda$, as follows.

* If one phase has multiplicity greater than $p/2$, rotate it to zero. Let $h$ count the remaining entries. Set $u=0$ on the majority and $u=1/2$ elsewhere, and take $\lambda=h/2$.
* Otherwise for $p\ge7$ take a circular interval containing between $p/3$ and $2p/3$ of the entries, without breaking ties. One phase suffices if it has size at least $p/3$; otherwise accumulate consecutive phase groups to the first crossing of $p/3$. Rotate suitably and assign the two parts marks $0,1/2$. Take $\lambda$ equal to half the smaller size, so $\lambda\ge3/2$.
* In the remaining case $p=5$, all groups have size at most two. Merge consecutive groups, if necessary, to obtain sizes $2,2,1$ in cyclic order. Give them marks $0,2/5,7/10$ respectively. The three costs on the right of (5) are $11/10,11/10,6/5$. Use $\lambda=11/10$.

In all cases $|v\cdot P|\le3\lambda$ for **any** zero-sum $P$ of modulus at most one. In the majority case the bound is even $\lambda$ by the chosen lift. Otherwise the oscillation of $v$ is at most one by monotonicity, and $p/2\le3\lambda$.

Write $A,B$ for the sums of the prices on the two axes, using the negative profiles $-B_z$ on the second. Each sum is at least $3/2$. Indeed there are at least two profiles; the only way to pay less is to have just two single spikes, already excluded by (4). Summing (5) over the disjoint strips with exactly one profile nonzero and completing the dual sums gives

$$
                 s\ge rA+qB-4(nA+mB).                            \tag{6}
$$

For example each omitted position on the first strip loses at most $\lambda+3\lambda$.

Set $X=A+B$. By (3), (6) gives $s\ge(1-250/q)(rA+qB)$. Since $(1-250/q)A\ge1$, subtraction of $r-q$ from both sides of the upper comparison with $U$ yields $X\le5/(1-250/q)<7.5$. Now $m\le2A,n\le2B$, so $4(nA+mB)\le16AB\le4X^2$. Consequently

$$
                         q(X-3)\le2p-12+4X^2.                    \tag{7}
$$

On $[3,7.5]$ the left side minus $4X^2$ is increasing. Thus:

1. For $p\ge100$, $X<5.5$ by testing $5.5$ and using $p<q$. All profiles have majorities since the other prices are at least $p/6$.
2. For $7\le p<100$, testing $3.5$ gives $X<3.5$, hence $X=3$. For $p=5$ testing $3.1$ similarly forces $X=3$. Each side therefore costs exactly $3/2$. A non-majority profile would cost at least $11/10$ and need at least one more profile beside it, so none occurs.

Represent all profiles by nonzero entries only off their majorities. The totals of these entries are

$$
                     H_1=2A,\qquad H_2=2B,\qquad H=H_1+H_2 .
$$

In particular $H_1,H_2\ge3$, $H\le10$, and $H=6$ for $p<100$.

## 4. Line contacts

Modulo one, the whole table is now a sum of constants on lines. There are $H_1$ lines of length $r$, $H_2$ of length $q$, and some number $k$ of length $p$ supplying the missing constants in (2). Keep only nonzero amplitudes $\theta_\ell\in(0,1)$. Each family, viewed as marked positions on the other two axes, uses at least two different labels on *each* axis. Otherwise its phase matrix is zero or supported on one row or one column: every integral cycle then pairs equal values there, and a nontrivial motion exists unless the phase class vanishes. Hence $k\ge2$; when $k=2$ we are done by (4) in the third orientation. Assume $k\ge3$.

At an isolated position on a single line $\ell$, $|T|=1/2+(\theta_\ell-1/2)P$. At a contact of $j=2$ or 3 lines, write $T=\sum_{\ell}\theta_\ell-i$ with $i\in\{0,\ldots,j\}$. The loss of true cost from the corresponding sum of $j$ single-line expressions is

$$
                             j/2+(i-j/2)P\ \le\ j-1.             \tag{8}
$$

For $T>0$ this is $i\le j-1$, for $T<0$ it is $j-i\le j-1$, and for zero use $1\le i\le j-1$. The linear terms sum to zero on every line. Positions on no line vanish.

Write $W_y$ for the set of rows of the first family's marks at $y$, and $Z_z$ for those of the second at $z$. The total contact loss in (8) is at most

$$
        \sum_{y,z}|W_y\cap Z_z|
                    +\sum_{(y,z)\text{ carrying a short line}}
                                                |W_y\cup Z_z|.
                                                                    \tag{9}
$$

Indeed each triple contact costs at most two rather than three. In particular the bound is at most $H^2/4+kH$, giving

$$
            s\ge (H_1r+H_2q+kp)/2-H^2/4-kH .                    \tag{10}
$$

### The more precise estimate for two three-line families

Whenever two families have three lines each, relabel them as the first two in (9), with $k'$ lines in the remaining direction. Then (9) is at most $2k'+5$. To see this it suffices to prove

$$
    \sum_{y,z}\max\big\{|W_y\cap Z_z|,\ |W_y|+|Z_z|-2\big\}\le5.
$$

Each family has nonempty column sizes $1,1,1$ or $2,1$, and no row occurs more than twice. If both have only singletons, the sum counts equal-row pairs, at most $2^2+1$. If just one has a doubleton, it gives at most three against the singletons, and its remaining singleton at most two. For two lists $2,1$, the four bounds are $2,1,1,1$. Empty columns never contribute. This proves the estimate.

### Reduction to nine lines

If $H+k\ge11$, first suppose $p\ge100$. Subtracting $U$ in (10) gives

$$
                 s-U\ge (H+k-10)p/2+12-H^2/4-kH>0 .
$$

Indeed the expression increases with $k$. For $6\le H\le8$ take $k=11-H$ and use $11H-3H^2/4\le121/3$; for $H=9,10$ take $k=3$. If $p<100$, we have $H=6$ and the sharper estimate applies. In fact in this case already $k\ge4$ gives

$$
 s-U\ge(r-q)/2+7+(k-4)(p/2-2)-8\ge0 .
$$

If $H+k=10$ in general, the counts are $3,3,4$ up to order. The loss is at most $13$, and the half-sum of line lengths is at least $(3r+3q+4p)/2$. Thus $s-U\ge (r-q)/2-1\ge0$.

The only remaining counts are $3,3,3$. In this case (9) gives $s\ge3(r+q+p)/2-11$. In particular every strict-gap copy considered so far, including (4), has cost at least $r+q+p-6$. Two such copies would exceed $U$. All copies but one therefore have equal (integral) costs; their costs can be subtracted from the degree. We need only exclude a genuine integer-degree hole with nine lines.

## 5. The nine-line obstruction

Each line has a position not on another line: each of the other families meets it in at most two points, and $p\ge5$. Consider the incidence vectors in $\{0,1\}^9$ of the contacts where $T=0$. These must span $\mathbb R^9$. If they did not, vary the line amplitudes by a real vector in their kernel, changing the real table by precisely that sum of line indicators. All its previous zero entries stay zero, so the cost is locally affine. The motion is nontrivial by the isolated positions and contradicts extremality.

We use two small facts about three lines in each direction when their fixed labels on either other axis are not all equal. A reproducible finite proof is given in §6.

* Every nine-by-nine minor of the contact-versus-line incidence matrix has determinant of absolute value at most two.
* If the **pair** contacts alone have rank nine, the lines admit a two-colouring with at most one monochromatic pair contact and no monochromatic triple contact.

Nine independent zero contacts impose integral sums on the amplitudes. By the first fact and Cramer's rule, every amplitude equals $1/2$. Thus the zero contacts are exactly the pairs; the second fact applies.

Let $b_\ell\in\{0,1\}$ denote such a colouring. Add $b_\ell-1/2$ along each line, obtaining an integral table with unchanged evaluation. Do the same with the complementary colouring. At an isolated position the two changes are opposite halves, so the average absolute cost is unchanged. This holds also at every triple contact, since the original entry is $\pm1/2$ and the triple is not monochromatic. A pair contact stays zero unless monochromatic, when it costs one. The average cost is therefore at most $s+1$.

However, $s$ is a strict half-integer. Indeed $2s$ counts the positions incident with an odd number of lines, whose parity is the parity of the sum of the nine odd lengths. One of the two integral words consequently has cost at most $\lceil s\rceil$. This excludes the last possible integer-degree hole below $U$ and proves (1).

## 6. Reproducible finite proof of the two facts

A family of three lines is a simple three-edge bipartite graph on its two fixed-label sets. Relabel each part in order of first appearance, minimizing also over the six edge orders. Excluding a constant part leaves four shapes. For a pair of families the common labels on their shared axis are a partial matching of the two label sets. The three matchings can be chosen independently. A triangle of pairwise meetings is a single triple contact and must replace its three edges. These steps enumerate every possible contact table up to relabelling; duplicates do not matter.

Tables with fewer than nine rows or a missing column cannot matter for either fact. Among the remaining 5,123 distinct lists generated below, the ones with rank nine on pair contacts have the following counts:

| pair contacts | triple contacts | lists |
|---:|---:|---:|
| 9 | 0 | 589 |
| 9 | 1 | 13 |
| 10 | 0 | 135 |
| 11 | 0 | 3 |

The first fact is checked on **all** remaining lists, not just the four rows of the summary. All arithmetic is integral; the determinant routine uses fraction-free elimination, with row-swap signs irrelevant. Run in standard Python 3 with assertions enabled.


```python
from itertools import combinations, permutations, product
from functools import lru_cache

def normal(a):
    d = {}
    return tuple(d.setdefault(x,len(d)) for x in a)

def perm(a,P):
    return normal(a[i] for i in P)

S = {normal(a) for a in product(range(3),repeat=3)}
graphs = {min((perm(a,P),perm(b,P)) for P in permutations(range(3)))
          for a,b in product(S,repeat=2)
          if max(a) and max(b) and len(set(zip(a,b))) == 3}
assert len(graphs) == 4

@lru_cache(None)
def align(a,b,i,j):
    # common labels form a partial one-to-one matching
    def go(k,used,links):
        if k > max(a):
            yield links
            return
        yield from go(k+1,used,links)
        for l in range(max(b)+1):
            if l not in used:
                extra = {(i+h,j+v) for h in range(3) for v in range(3)
                         if a[h] == k and b[v] == l}
                yield from go(k+1,used|{l},links|extra)
    return list(go(0,set(),set()))

pat = set()
for (a,b),(c,d),(e,f) in product(graphs,repeat=3):
    for X,Y,Z in product(align(a,c,0,3),align(b,e,0,6),align(d,f,3,6)):
        E = X | Y | Z
        for i,j in X:
            for k in range(6,9):
                if (i,k) in Y and (j,k) in Z:
                    E -= {(i,j),(i,k),(j,k)}
                    E.add((i,j,k))
        if len(E) >= 9 and len(set().union(*E)) == 9:
            pat.add(tuple(sorted(E)))

def det(F):
    M = [[int(j in e) for j in range(9)] for e in F]
    prev = 1
    for i in range(9):
        h = next((j for j in range(i,9) if M[j][i]),None)
        if h is None:
            return 0
        M[h],M[i] = M[i],M[h]
        cur = M[i][i]
        for j in range(i+1,9):
            M[j] = [(M[j][k]*cur-M[j][i]*M[i][k])//prev for k in range(9)]
        prev = cur
    return abs(prev)

def ok(E,b):
    return (all(len({b[i] for i in e}) > 1 for e in E if len(e) == 3)
            and sum(b[e[0]] == b[e[1]] for e in E if len(e) == 2) <= 1)

count = {}
for E in pat:
    assert all(det(F) <= 2 for F in combinations(E,9))
    pairs = [e for e in E if len(e) == 2]
    if any(det(F) > 0 for F in combinations(pairs,9)):
        assert any(ok(E,(0,)+b) for b in product(range(2),repeat=8))
        key = (len(pairs),len(E)-len(pairs))
        count[key] = count.get(key,0)+1
print(len(pat), sorted(count.items()))
```

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–3.

[G] [*The exact signed first hole with one remote prime*](signed-first-hole.md), §§5–6.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §§2–3.

[T] [*Three rows in the signed cyclotomic problem*](three-rows-signed.md), §§1–4.