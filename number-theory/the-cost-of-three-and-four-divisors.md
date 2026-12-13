# The cost of three and four divisors
## A sharp count for short primitive collisions, and a weighted prime equation

> **导读**　把等式两边的公共项约掉后，原始约数子集和碰撞若能用三项或四项写出，计数各自达到一个明确的尖锐阶。四项里，一对三和二对二的数量级相同。证明把六种共有素因子化作二维整格同余，并在小素数按项着色后，用平均圆法找到剩下的真素数。对任意固定项数，本篇也给出各项两两互素时的完整阶。本文为研究稿，未经同行评议。

### 1. The count

Call an integer clean if all sums over subsets of its positive divisors are distinct. Call n **primitive** if n is not clean but all its proper divisors are clean. This is the first sequence on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). A relation will mean

```math
\sum_{i=1}^s e_i d_i=0,\qquad e_i=\pm1,
```

on **distinct** positive divisors of n. Thus common terms are already cancelled. Both signs must occur. Count relations up to reversal of all signs and reordering.

Write

```math
\delta=\log 2,\quad \alpha=\frac{1+\log\delta}{\delta},\quad
 H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}},\qquad
 F_s(X)=X^{1-1/s}\frac{H(X)}{(\log X)^{s-\log_2 s}} .
```

Here $\log_2$ denotes base two and all unsubscripted logarithms are natural.

**Theorem.** Fix $s\ge3$ and $1\le h\le s-1$.

1. The number of primitive $n\le X$ with a relation of h terms against $s-h$, **on pairwise coprime divisors**, is $\asymp_s F_s(X)$.
2. For $s=3,4$ one may remove the pairwise coprimality condition, with no change to the order. In particular the counts for an arbitrary three-term relation and an arbitrary four-term relation have orders

```math
\frac{X^{2/3}(\log X)^{\alpha+\log_2 3-3}}{(\log\log X)^{3/2}},
 \qquad
      \frac{X^{3/4}(\log X)^{\alpha-2}}{(\log\log X)^{3/2}}.          \tag{1}
```

3. Every lower bound holds already in $(X/2,X]$, with n squarefree, odd for even s and twice an odd number for odd s. The indicated relation is the unique one of minimum support. For even s it is the **only** relation. One can impose $\omega(n)=\log_2\log X+O_s(1)$, where $\omega$ counts distinct prime divisors.

In particular one against three and two against two have the **same** order in (1), even on odd squarefree integers. The former gives a member of both primitive sequences of Benkoski and Erdős, the latter need not. We are not requiring any sum to equal n. In contrast the prime-only four-term family of [the sparsity note][S] has order $X^{3/4}/(\log X)^4$. The composite terms in this paper account for an extra factor $H(X)(\log X)^2$. We make no priority claim.

We prove the upper bounds in §§2–4. For four terms, after the single-position factors are removed, six pair factors remain. Simply recovering a pair of complementary factors does not suffice. We will also extract a congruence on two other factors using a determinant. The lower bounds in §§5–7 use one small prime core, coloured by the s positions, and s additional large primes. The three-variable prime estimate uses averaging over the core: at a denominator dividing one coefficient there may only be **two** oscillating prime sums.

### 2. The harmonic cost of a coloured clean core

Let

```math
\mathcal H_s(X)=H(X)(\log X)^{\log_2 s}.
```

We need the bound

```math
\sum_{\substack{b\le X\\ b\ {\rm clean}}}\frac{s^{\omega(b)}}b
                             \ll_s \mathcal H_s(X).                    \tag{2}
```

Indeed pigeonhole gives $2^{\tau(b)}\le1+\sigma(b)\le 1+b^2$ for the number and sum of divisors $\tau,\sigma$. Hence $\omega(b)\le N+O(1)$, $N=\log_2\log X$. Give all integers with primes at most X harmonic weights $z^{\omega(b)}/b$, $z=1/\delta$; the normalizer is $\asymp(\log X)^z$ by [Mertens's estimates, Theorems 2 and 4](https://arxiv.org/pdf/math/0504289#page=3). At count k the probability of that count **and** cleanliness is

```math
\ll (1+(N-k)_+)(1+N)^{-3/2}
```

by [Critical count, (12) and the following paragraph][C] at mean one. Summing with the factor $(s/z)^k$, geometric towards the upper endpoint, proves (2), since $z+\log_2(s/z)=\alpha+\log_2 s$.

For $y\ge2,\ \theta=1/(4\log y)$, we also have

```math
\sum_{\substack{b\le X,\ P^+(b)\le y\\ b\ {\rm clean}}}
     \frac{s^{\omega(b)}}b\left(\frac b{\varphi(b)}\right)^s b^\theta
                          \ll_s\mathcal H_s(X),                       \tag{3}
```

where $P^+$ is the largest prime factor, $P^+(1)=1$, and $\varphi$ is Euler's totient. At $p^a\parallel b$ expand the additional factor as $1+((1-1/p)^{-s}p^{a\theta}-1)$. Removing all chosen powers preserves cleanliness, so (2) pays for the rest. The cost multiplier is bounded by the product of

```math
1+s\sum_{a\ge1} p^{-a}\big((1-1/p)^{-s}p^{a\theta}-1\big)
```

over $p\le y$. For $a=1$ sum $O_s(1/p^2+\theta\log p/p)$ by Mertens; the higher powers are summable uniformly since $\theta\le1/(4\log2)<1/2$. This proves (3).

### 3. One position or two

For any primitive relation the lcm of its terms is n, their gcd is one, and each prime dividing n is absent from at least two terms. The first two assertions follow by passing to a proper divisor or cancelling a common factor, the third by reduction modulo the prime. In particular for three terms pairwise coprimality holds automatically. In the pairwise coprime case put $d_i=A_i$, so $n=\prod_i A_i$.

For four terms we can always write

```math
d_i=A_i h_i,\qquad h_i=\prod_{j\ne i}C_{ij},\qquad
     n=C\prod_i A_i,\qquad C=\prod_{i<j}C_{ij},\qquad C_{ij}=C_{ji}.
                                                                  \tag{4}
```

For a prime dividing two terms put its common power in their pair factor, and any excess in the one corresponding single factor. The $A_i$ are pairwise coprime, as are the six pair factors, and $A_i$ is coprime to every nonincident pair factor. It need **not** be coprime to incident ones. Thus no squarefreeness assumption has been made.

We prove that, in a shell $X/2<n\le X$, one may discard at a power saving all contributions except

```math
C\le X^\epsilon,\qquad
               A_i\ge X^{1/s-2s\epsilon}\quad(1\le i\le s),          \tag{5}
```

for any sufficiently small fixed $\epsilon=\epsilon(s)>0$. Use $C=h_i=1$ in the pairwise case. Use dyadic boxes for all single and pair factors, thus losing only a power of $\log X$. In a box let $a_i,c_{ij}$ be the logs to base X of their lower bounds, $c=\sum c_{ij}$, $x_i=a_i+\sum_{j\ne i}c_{ij}$ and $x_*=\max_i x_i$. Write equalities and inequalities among these exponents up to $O_s(1/\log X)$ in this section. We have

```math
\sum a_i=1-c,\qquad x_*\ge(1+c)/s.
```

Saving t means a box count at most $X^{1-t+o(1)}$. If the terms are pairwise coprime solve for a largest one to save $x_*$; if (5) fails this exceeds $1/s$ by a fixed amount.

Suppose now $s=4$. No proper nonempty subsum with the given signs vanishes, since a zero pair would repeat a term.

**First estimate.** Fix i with $x_i=x_*$, and any $j\ne i$. We save

```math
\min(x_*,a_i+a_j+c_{ij}).                         \tag{6}
```

In fact leave $C_{ij},A_i,A_j$ free. The first divides the nonzero sum of the other two signed terms and hence has $X^{o(1)}$ choices by the divisor bound. With it fixed, $A_i,A_j$ satisfy a linear equation with relatively prime coefficients of absolute values $h_i/C_{ij},h_j/C_{ij}$. The step in $A_j$ is $h_i/C_{ij}$, giving (6). The largest of $a_i+a_j+c_{ij}$ is at least the average

```math
(1-c+x_i+a_i)/3\ge (5-3c)/12 .
```

For $\epsilon\le c\le .60$ this proves a power saving over $1/4$. For $c<\epsilon$ and a failed lower bound in (5), one has $x_*\ge \max_i a_i\ge (1-\epsilon-(1/4-8\epsilon))/3$, again enough.

**Second estimate.** Take $c\ge .60$. Choose a partition into two pairs so that the absolute signed sum within either pair is $\asymp X^{x_*}$. For two against two take the two sign classes. For one against three, pair two of the three like-signed terms, including the largest among these three. Renumber to make this partition $12|34$, and write

```math
u=C_{12},\quad v=C_{34},\quad
      a=C_{13},\quad b=C_{14},\quad c'=C_{23},\quad d=C_{24}.
```

Interchange positions 3 and 4 if necessary so that the box product for $bc'$ is at least that for $ad$. With $B_i=e_iA_i$ the equality is

```math
u(B_1ab+B_2c'd)+v(B_3ac'+B_4bd)=0.
```

Put $H_0$ equal to the positive gcd of the two parentheses. Since $(u,v)=1$, their absolute values are $vH_0,uH_0$ respectively. If the exponent of the box product for $uv$ is t, then

```math
H_0\asymp X^{x_*-t},\qquad
                  H_0\mid B_1B_3a^2-B_2B_4d^2 .
```

The divisibility is the determinant test on the vector $(b,c')$, whose entries are coprime. If the determinant vanishes, the two products in it are coprime by (4), so all $A_i,a,d$ are one. More generally when all $A_i=1$, choosing the complementary pair of largest box product and fixing all other factors saves at least $1/3$: its ratio is prescribed by the equation, even if the two parentheses might be small, since neither is zero.

Otherwise fix the $A_i,a,d$, leaving $X^{o(1)}$ choices of $H_0$. The congruence $B_1ab+B_2c'd=0\bmod H_0$ places $(b,c')$ in an integral lattice of index $H_0$, since $B_1a,B_2d$ are coprime. A plane lattice of determinant D in a centred rectangle of area W contains $O(1+W/D)$ points primitive in the ambient integer lattice. For a proof scale to a bounded square. On a single line through the origin there are at most two primitive points. Otherwise a shortest nonzero lattice vector has length $\lambda\ll1$; lines parallel to it are spaced by $D'/\lambda$ for the rescaled determinant $D'$, and $\lambda/D'\gg1$ since another line meets the square. Counting $O(1+\lambda/D')$ lines with $O(1+1/\lambda)$ points each proves the claim. Finally $u,v$ are prescribed by their ratio and coprimality. This saves at least

```math
t+\min((c-t)/2,x_*-t)\ge\min(c/2,x_*)\ge .30 ,
```

finishing the proof of (5).

### 4. Upper sieve on the single factors

Work in (5), taking $\epsilon=10^{-6}/s^2$ for definiteness. Fix the pair factors and the dyadic boxes $A_i\in[M_i,2M_i)$; set $T=\max_i M_i h_i$, so $T\gg_s (XC)^{1/s}$ since $\prod h_i=C^2$. Let b be the longest prefix of the prime factors of $\prod_i A_i$ in increasing order **with repetitions** whose product is at most $X^\epsilon$. It is a clean proper divisor of n. Write

```math
A_i=B_i v_i,\qquad \prod_i B_i=b .
```

There are at most $s^{\omega(b)}$ assignments by coprimality of the singles. Let p be the next prime, so $pb>X^\epsilon$ and all $v_i$ have no prime below p. There is a p since $\prod A_i>X^\epsilon$.

Here is the upper sieve needed with b and its assignment fixed. If all primes of the $v_i$ are at least $y$, $2\le y\le X$, their count in the specified boxes and with the relation is at most

```math
\ll_s \frac{\prod_i M_i}{bT(\log y)^s}
                          \left(\frac{bC}{\varphi(bC)}\right)^s .      \tag{7}
```

The coefficients $e_iB_i h_i$ have gcd one: any prime occurs in at most two when $s=4$ and at most one in the pairwise case. Ignore assignments incompatible with (4). Solve for the maximizing index j, dropping its interval condition. The projected lattice has index $\Delta=B_jh_j\le X^{2\epsilon}$ and contains $\Delta\mathbb Z^{s-1}$. The free box volume divided by $\Delta$ is exactly $(\prod M_i)/(bT)$.

For details, sieve with primes $\ell>2s$ not dividing bC. Modulo $\ell$, the integral kernel reduces onto the full hyperplane, and each pair of coordinates projects onto the full plane since $s\ge3$. Thus the excluded fraction $g_\ell$ for a zero in any coordinate is $s/\ell+O_s(1/\ell^2)$. For a squarefree product $m\le X^{1/(10s)}$ of sieving primes, the count with $m\mid\prod_i v_i$ has main term the preceding lattice volume times $\prod_{\ell\mid m}g_\ell$, with relative error $O_s(m\Delta X^{-1/(2s)})$ by the grid $m\Delta\mathbb Z^{s-1}$ on the free coordinates. Indeed the side lengths there exceed $X^{1/(2s)}$. Use the upper block polynomial of [the elementary sieve, §5][V] through $\min(y^{1/2},X^{1/(10sS)})$ with S sufficiently large in terms of s. Its coefficients are bounded by one with the preceding support, its independent-model expectation is at most a constant times the sieving product, and the sum of grid errors is a power saving. The product is bounded by the last two factors in (7) by Mertens, proving (7), also for bounded y.

Group p by $2^j\le p<2^{j+1}$, with j itself grouped as $2^l\le j<2^{l+1}$, using $y=2^{2^l}$. Then $y\le p<y^2$, $P^+(b)\le y^2$ and $b>X^\epsilon/y^2$. By (3) at $y^2$, the harmonic sum over b with weight $s^{\omega(b)}(b/\varphi(b))^s$ is

```math
\ll_s\mathcal H_s(X)
                   \exp(-\epsilon\log X/(8\log y)).
```

Consequently the price $(\log y)^{-s}$, summed over these ranges with the exponential loss, is $O_s((\log X)^{-s})$. Indeed $(\log X)/\log y\ge1$ runs over a geometric progression. This is why exposing **a small initial product**, rather than one large prime of each colour, suffices for the upper bound.

It remains to sum (7) over boxes and pair factors. For fixed pair factors the product of the $M_i$ is $\asymp_s X/C$. The ratios $T/(M_i h_i)$ are at least one. Grouping each into a dyadic interval with index $w_i\ge0$ determines T within a bounded factor, hence leaves $O_s(1)$ choices of boxes. The factor $1/T$ is

```math
\ll_s (XC)^{-1/s}2^{-\sum_i w_i/s}.
```

The geometric sum is bounded. For the pair factors use convergence of

```math
\sum_{C_{ij}\ge1} C^{-1-1/s}
                               (C/\varphi(C))^s
```

over the six variables when present, by $C/\varphi(C)\ll_\eta C^\eta$ for every $\eta>0$. We obtain $O_s(F_s(X))$, and descending dyadic shells give the same order up to X.

### 5. A separated core with s colours

Put $Y=X^{1/s}$, and let $k=\lfloor\log_2\log Y\rfloor-J$ with J a large fixed integer depending on s. Use a seed $b_0=1$ for even s and $b_0=2$ for odd s. We construct squarefree

```math
b=b_0 p_1\cdots p_k\le Y^{10^{-6}},
```

with odd prime labels, distinct. Each label has one of s colours. Let $D_i$ be the product of the labels of colour i and set

```math
B_1=b_0 D_1,\qquad B_i=D_i\quad(i>1).
```

For this section regard the odd prime labels also as formal variables.

The following separation can be imposed. For every pair $i\ne j$, every polynomial

```math
D_i U-D_j V                                      \tag{8}
```

where U,V are multiaffine on the k labels with integer coefficients of absolute value at most 6, vanishes on evaluation only if it is the zero polynomial. Require the same of U alone. In particular b is clean: combine the two seed positions in each monomial if $b_0=2$, using that a signed sum on $1,2$ can be zero only trivially. The harmonic mass of the family, with each different assignment of colours counted, satisfies

```math
\sum_{\rm coloured\ cores}1/b\gg_s\mathcal H_s(Y).           \tag{9}
```

Here are details of existence. Use k bins $C_*2^{j-1}<\log p\le C_*2^j$, $1\le j\le k$, with $C_*$ sufficiently large and fixed before J. Take occupancies $a_j$ with weights proportional to $1/\prod a_j!$, prefix sums at most the prefix lengths and total k. By [the parking construction, (2)–(3)][B] and its ballot count the normalizer is $(k+1)^{k-1}/k!$, and except at probability at most .02 one has $\sum_i2^i a_i\ll 2^k$ with an absolute constant. Draw ordered labels independently in each bin with probabilities proportional to $1/p$. The bin mass is $\delta+O(2^{-j}/C_*)$, by Mertens. Give each position a colour independently uniformly.

At each step before the first failure, a nonzero test on the labels so far has a nonzero coefficient when collected in powers of the last variable and evaluated on the previous ones. Indeed if that variable belongs to neither D in (8), the two coefficients are tests of the old type. If it belongs to one D, the middle coefficient is of the old type and the outer two are single tests multiplied by a nonvanishing monomial. The assertion for U by itself is immediate. Thus at most two new labels fail a specified nonzero test. In bin j the number of tests up to any step is $O_s(13^{2\cdot 2^j})$ since at most j positions have occurred. The pointwise probability of a label is $O(\exp(-C_*2^{j-1}))$. A union bound over steps rules out repeated labels and all failures at total cost below .01 for large $C_*$.

The bound on size follows by taking J large. A successful coloured core has probability at most

```math
\ll_s\frac{k^{3/2}}{(se\delta)^k b},
```

since the permutations in each bin cancel its factorial, the mass errors cost $O(1)$ using $a_j\le j$, and Stirling applies to the normalizer. This proves (9). Take J so large also that

```math
3^{2^s\tau(b)}<Y^{1/10}.                         \tag{10}
```

Both choices of J are fixed, affecting only constants in (9). A further useful consequence of the construction is

```math
\sum_{p\mid b} p^{-1/2}\ll_s1,                       \tag{11}
```

again by the bin constraints.

### 6. An averaged linear equation in primes

We show that for a positive fraction of the mass (9), there are

```math
\gg_s \frac{Y^{s-1}}{b(\log Y)^s}
       \quad\hbox{ordered prime tuples with}\quad
        \sum_{i=1}^s e_i B_i q_i=0,\quad
      B_iq_i\asymp_s Y,\qquad X/2<b\prod_i q_i\le X.                 \tag{12}
```

Take $e_i=1$ for the first h positions and $-1$ elsewhere. All averages here use harmonic core weights, with their colours, divided by their total. For squarefree l,

```math
\Pr(l\mid b)\ll_s s^{\omega(l)}/l.               \tag{13}
```

Indeed remove the primes of l, use that the remaining part is clean, bound the number of assignments to l by $s^{\omega(l)}$, and apply (2) and (9).

Choose positive constants $w_i$ with $\sum e_i w_i=0,\ \prod_i w_i=3/4$, by taking one common value on each side and rescaling. Let $I_i$ be fixed sufficiently short open intervals about $w_i$. Replace $Y/B_i$ by $M_i$ chosen from a geometric mesh with a fixed ratio sufficiently close to one. Thus $r_i=M_iB_i/Y$ is sufficiently close to one that $\prod_i r_i u_i\in(1/2,1)$ on $u_i\in I_i$, and the hyperplane $\sum e_i r_i u_i=0$ cuts the interior of that box with a uniform margin. The mesh has $O_s(\log Y)$ possible values. We take $q_i\in M_i I_i$. Put

```math
e(t)=\exp(2\pi i t),\qquad
 S_{i,M}(t)=M^{-1}\sum_{p\in M I_i,\ p\ {\rm prime}}(\log p)e(pt),
 \qquad F_i(\xi)=S_{i,M_i}(e_i B_i\xi),\quad l_Y=\log Y .
```

By the orthogonality of exponentials it suffices to give an $\gg_s 1/Y$ lower bound for $\int_{\mathbb R/\mathbb Z}\prod F_i(\xi)\,d\xi$ for that fraction of the mass.

**First restriction.** Work on the disjoint arcs

```math
\xi=a/d+v/Y,\qquad (a,d)=1,\quad d\le Y^{.08},\quad |v|\le Y^{.08}.
```

Off these arcs at most one of the $B_i\xi$ has a Dirichlet approximation of denominator $\le Y^{.01}$ at parameter $\lfloor Y^{.99}\rfloor$. Indeed two would combine by Bézout, with multipliers $O(Y^{.000001})$, to place $\xi$ on one of the arcs. Hence we can bound one factor by $O_s(Y^{-.004})$ using [the Vaughan estimate, (5)][W], valid for our fixed intervals by subtraction or a fixed subdivision. Use the $L^2$ norm $O_s(l_Y/\sqrt{M_i})$ on two others by Parseval, bounding any rest by constants. Thus the complementary integral is $o(1/Y)$.

On the arcs set $g_i=(d,B_i),\ d_i=d/g_i$. Uniformly there we have

```math
|F_i(\xi)|\ll_s l_Y^5
                           (d_i(1+|v|))^{-1/2}.                     \tag{14}
```

Indeed the reduced fraction for $B_i a/d$ has denominator $d_i$ and the displacement has absolute value $r_i|v|/M_i$. For bounded v apply the same Vaughan estimate directly. For large $|v|$ a second Dirichlet approximation, at parameter $\lfloor 4M_i/(d_i r_i|v|)\rfloor$, must be different and has denominator $\asymp M_i/(d_i |v|)$ by separation from the first fraction. Applying (5) again proves (14), since $d_i(1+|v|)\ll Y^{.16}$ and $M_i\gg Y^{.999999}$.

**The intermediate denominators.** Use three specified factors and bound all others by constants. For dyadic $d\in[D,2D)$ and $1+|v|\in[V,2V)$, we claim

```math
\mathbb E\sum_{d}\sum_{a\bmod d}^{*}\int_{v}
                 |F_1 F_2 F_3|(a/d+v/Y)\,dv
              \ll_s l_Y^{10}D^{-.02}V^{-1/2},                       \tag{15}
```

where the star denotes reduced residues and the arc restrictions are understood. Here is a proof which keeps track of rational frequencies that coalesce on multiplying by a coefficient.

For a positive integer r up to $Y^{.08}$ let

```math
\mathcal E_i(r)=\sum_M\sum_{a\bmod r}^{*}
      \int_{|v|\le 2Y^{.08}}|S_{i,M}(a/r+v/M)|^2\,dv ,
```

summing over the mesh values $M\gg Y^{.999999}$ in use. For each M the arcs in this formula are disjoint across all reduced fractions, so Parseval gives

```math
\sum_r \mathcal E_i(r)\ll_s l_Y^3 .           \tag{16}
```

The choice of mesh makes these quantities independent of the core.

For the proof of (15) sum over the six possible orderings, say $g_1\le g_2\le g_3$. Fix these three gcds. They are pairwise coprime and their product G divides b and d. Apply (14) to the third factor. For the other two apply Cauchy–Schwarz over d, a and v. In the squared sum for position i, changing variables by the factor $r_i$ costs a bounded Jacobian. The frequency reduces to denominator $r=d/g_i$, each numerator repeated at most $g_i$ times, and $g_3\mid r$. For fixed $g_i$, r determines d. Thus the bound at this triple, conditional on a particular core, is zero unless $G\mid b$, and otherwise is at most

```math
\ll_s l_Y^5 V^{-1/2}(G/D)^{1/2}
         \left(\sum_{g_3\mid r}\mathcal E_1(r)\right)^{1/2}
         \left(\sum_{g_3\mid r}\mathcal E_2(r)\right)^{1/2},          \tag{17}
```

where both sums may be restricted to $r<2D$. Here and below restriction to some of the mesh values or signs only decreases the upper bound, since changing the sign of the argument preserves the absolute value.

Average (17) using (13). If $G\le D^{1/2}$, gain $D^{-1/4}$ and use (16); the remaining weights $s^{\omega(G)}/G$ summed with their possible splittings cost $O_s(D^{.01})$ by the divisor bound. If $G>D^{1/2}$, then $g_3>D^{1/6}$. Use the arithmetic mean on the two energy sums. For each fixed r the total remaining probability bounds cost at most

```math
\ll_s
 \left(\sum_{g\le 2D}\frac{s^{\omega(g)}}g\right)^2
 \sum_{\substack{g\mid r\\ g>D^{1/6}}}\frac{s^{\omega(g)}}g
                  \ll_s D^{-1/6+.02}.
```

This uses $r<2D$, and any fixed-power divisor bound with sufficiently small exponent. Summing by (16) proves (15).

**The small arcs.** Take $R=(\log Y)^{2000}$. By (15) the mean integral of the absolute product off $d,1+|v|\le R$ but on the first arcs is $o(1/Y)$. Markov's inequality permits deletion of $o(1)$ of the normalized mass at any fixed positive tolerance times $1/Y$.

On the remaining arcs, the [Siegel–Walfisz theorem, as in Thorner–Zaman §1.2](https://arxiv.org/pdf/2108.10878#page=3), partial summation and the reduced residue sum give

```math
F_i(a/d+v/Y)=
       \frac{\mu(d_i)}{\varphi(d_i)}
       \int_{I_i}e(e_i r_i u v)\,du+O_s(l_Y^{-10000}) .
```

The error is negligible even over all these arcs; here $\mu$ is the Möbius function. Extending to all denominators gives the Euler product

```math
\prod_p\left(1+\frac{(-1)^{s_p}}{(p-1)^{s_p-1}}\right),
          \qquad s_p=\#\{i:p\nmid B_i\}.
```

Indeed if the denominator has a repeated prime its term is zero since at most one coefficient contains that prime. At 2 the number $s_2$ is even by the choice of seed; elsewhere $s_p\ge2$, and a negative correction needs $s_p\ge3$. Thus the product is uniformly bounded below. The absolute series weighted by $d^{1/3}$ is bounded above uniformly: outside the primes of b use $s_p=s\ge3$, and at primes of b use (11). This also justifies the extension. The archimedean integral of the product of the interval transforms is absolutely convergent with a uniform tail, and uniformly positive by Fourier inversion, integrating out one coordinate on the interior section chosen above. The resulting main term is $\gg_s1/Y$. Taking the fixed tolerance sufficiently small proves (12).

### 7. Excluding all unintended relations

Discard coincident large primes; they cost $O_s(Y^{s-2})$ tuples even subject to the linear equation, unless the equation is proportional to an equality of just two coordinates, impossible for $s\ge3$. Each prime exceeds b. For the remaining tuples let $n=b\prod q_i$. A relation on n yields a multiaffine polynomial in the $q_i$ with coefficients given by signed sums on b. There are at most the number of patterns in (10).

If such a polynomial does not vanish identically on

```math
\sum e_i B_i q_i=0,
```

it costs $O_s(Y^{s-2})$ solutions: eliminate the last prime and count zeros on the remaining integer grid by induction on dimension and the univariate root bound. By (10) the total loss is negligible in (12). A polynomial vanishing identically is a multiple of the linear form and the multiplier must be a constant, since partial degrees add in every variable. The zero polynomial encodes no nontrivial relation by cleanliness of b. Otherwise the constant l is a nonzero integer by coprimality of the coefficients.

Only singleton prime columns can then be used. Write $C_i'$ for their signed coefficients, so $C_i'=l e_i B_i$, and combine any seed factors within each as in §5. Comparing columns i and j gives precisely a test of type (8), absorbing the signs and factors of at most two into the allowed bounds. Thus, **as polynomials** in the small odd labels, the columns are proportional to the $e_i B_i$: the pairwise identities first show that $D_i$ divides $C_i'$, by disjointness, and then that the remaining polynomial after division by $e_i B_i$ is common to all positions. It has degree zero in every label, since every label is in one $D_i$ and the columns are multiaffine. Hence the only contributing monomial at i is $D_i$; all other seed digits vanish trivially.

With seed one this forces $l=\pm1$ and exactly the displayed relation. With seed two the first digit equals $2le_1$, of absolute value at most three, so again $l=\pm1$; the only way to make $+2$ from signed digits $1,2$ is to use 2 alone, and similarly for $-2$. At any other position $+1$ may be made either as 1 or as $2-1$, and correspondingly for $-1$. Thus even in this case the minimum support is exactly s, with the designated relation unique at that support. In every case every relation uses every prime of n, which proves primitivity.

Finally b is recovered by deleting the s large primes from n. For any ordering of those primes the minimum relation recovers the assignment of the small labels by factoring its terms. Thus multiplicity is bounded by a constant depending only on s. Summing (12) by (9) yields

```math
\gg_s \frac{Y^{s-1}\mathcal H_s(Y)}{(\log Y)^s}
                    \asymp_s F_s(X).
```

This proves all the lower bounds.

[S]: one-shared-relation-and-the-cost-of-sparsity.md
[C]: the-critical-prime-count-for-divisor-sums.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[B]: parking-and-one-divisor.md
[W]: a-narrow-window-for-a-single-divisor.md
