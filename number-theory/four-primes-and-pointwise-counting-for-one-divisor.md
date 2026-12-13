# Four primes and pointwise counting for one divisor
## A lower bound on every scale for the second primitive sequence of Benkoski and Erdős

> **导读**　把一个约数写成其余若干不同约数之和，并要求每个真因子都做不到，这样的整数在每个大尺度上有多少？本文把四个大素数放进一条线性等式，再排除删掉任何一个奇素数后出现的所有其他等式。这样从可表示整数取到极小见证时，至多损失一个有界的 2 的幂。每个大尺度的计数和累积倒数和都得到下界，各自与上界还差一个双对数因子。不要求左边约数是整数本身。本文为研究稿，未经同行评议。

### 1. What is counted

Let $\mathcal V$ be the integers represented by an identity

```math
a=\sum_{d\in E}d,\qquad
                  a\mid n,\quad E\subseteq\{d:d\mid n,\ d\ne a\},
```

such that no proper divisor is represented. Divisors are positive and the terms on the right are distinct. This is the [second sequence on p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4), not the sequence obtained by requiring $a=n$. We make no priority claim.

Write $\delta=\log2,\ \alpha=(1+\log\delta)/\delta,\ \kappa=1-\alpha$, and use natural logarithms. Set

```math
H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}},
                    \qquad D(X)=H(X)/\log X .
```

**Theorem.** For some fixed constants $c>0,\ B\ge1$ and every sufficiently large X,

```math
\#\{cX<m\le X:m\in\mathcal V,\ v_2(m)\le B,\
                         m/2^{v_2(m)}\ \text{squarefree}\}\gg X D(X).
                                                                    \tag{1}
```

We may also require that m have exactly four primes exceeding $m^{.2}$, each of them between $m^{.23}$ and $m^{.24}$. In particular,

```math
H(X)\ll\sum_{\substack{m\le X\\m\in\mathcal V}}\frac1m
                      \ll (\log X)^\alpha/\sqrt{\log\log X},
 \qquad
            X D(X)\ll\#\{m\le X:m\in\mathcal V\}
                      \ll X D(X)\log\log X.                          \tag{2}
```

The upper and lower estimates leave a factor of $\log\log X$. We do **not** obtain (1) here with oddness or squarefreeness at 2.

The distinction between represented integers and minimal ones is especially important in (1). Removing a single prime of size $X^\nu$ would place the witness below the required scale. Our construction excludes **every** deletion of an odd prime; it can lose only a bounded power of two.

We use the [binary core theorem][B], the [prime exponential sum bounds][W] and the [projected-lattice sieve][V]. The role of the number four is numerical. If $\tau(b)=t$ and $\log_2 b$ is near t, take four primes of logarithms near $3.86t$ in base two. Five independently chosen subset sums on b supply enough entropy to hit one precise linear equality, since $1+3.86<5$. But once a prime is removed, even nonlinear equations can be counted: they usually determine **two** primes up to a divisor bound, and $2\cdot3.86>\max(7,15/2)$. The exact exceptions and the role of the single target are treated in §6.

### 2. The boxes and coefficients

Use $L,r_0$ from [B, §1]. For every sufficiently large X choose an integer $r_0\le r<2r_0$ and an integer k so that

```math
t=r2^{k+L},\qquad 16.42\le
                         \frac{\log X}{\delta t}\le16.46 .          \tag{3}
```

To do this, take $\log X/(16.44\delta)$, divide by a suitable power $2^{k+L}$ to land in $[r_0,2r_0)$, then round down to r. Increase $r_0$ once if necessary. Only finitely many r occur and $k\to\infty$.

For each of the corresponding b take a fixed first scale $T_1$ and let $T_2,T_3,T_4$ range independently over the scales of [B]. Put

```math
P=\left(\frac{X T_1T_2T_3T_4}{4b}\right)^{1/4},\qquad
        Y_1=3P/T_1,\qquad Y_i=P/T_i\quad (2\le i\le4).
```

Write $I_1=[.9,1.1]$ and $I_i=[1,1.01]$ for $2\le i\le4$. We seek primes $q_i\in Y_i I_i$. Then

```math
V=\prod_iY_i=\frac{3X}{4b},\quad
       .67 X < b\prod_i q_i < .86 X,\quad
       b^{3.84}<Y_i<b^{3.88},\qquad b^{4.83}<P<b^{4.89}.            \tag{4}
```

These inequalities follow from (3), $\delta t\le\log b\le(1+4\cdot10^{-7})\delta t$ and $b^{.999}\le T_i\le b$. The boxes are pairwise disjoint as ordered boxes: the ratio $q_i/q_1$ determines $T_i/T_1$ within a multiplicative range of ratio $1.01\cdot1.1/.9<2$, and adjacent scales differ by factors at least two.

Use five independent random variables

```math
x_0=U_*,\qquad x_1=T_1-U_{T_1},\qquad x_i=T_i+U_{T_i}
                                     \quad(2\le i\le4),
```

as in [B], using independent copies even at repeated scales. The equation is

```math
-x_1 q_1+\sum_{i=2}^4 x_i q_i+x_0=0.              \tag{5}
```

If the primes are distinct this gives a representation on $N=b\prod q_i$, with target $T_1q_1$. Indeed every summand uses a different divisor within its column, the random set for the first column excludes $T_1$, and different columns have different large-prime parts.

We recall the estimates needed for these variables. All atoms have mass at most $b^{-.999}$, all coordinates lie in $[0,3b]$, and $.99\le x_i/T_i\le1.01$ for $i>0$. The distribution of each coordinate modulo m has maximal atom

```math
\ll m^{-.90}\ (2\le m\le b^{.05}),\qquad
             \ll (1+b/m)b^{-.999}\ (m\ge2).                        \tag{6}
```

The first bound remains valid given all bits at divisors above $b^{.1}$. In particular for $m\le b^{1.2}$ the bound $O(m^{-.8})$ holds, and for $m\le b^3$ we have $O(m^{-.3})$. We will prove that each box contains

```math
\gg V/(\log b)^4                          \tag{7}
```

distinct ordered tuples of primes satisfying at least one equation (5). The constants throughout are uniform for the finitely many fixed core parameters.

### 3. Averaging the prime sums

For each prime tuple write Z for the probability of (5). We first show

```math
\sum_q Z(q)\gg\frac{V}{P(\log b)^4}.       \tag{8}
```

A uniform asymptotic for every underlying coefficient row will not be needed. Let $e(v)=\exp(2\pi i v)$, $\epsilon_1=-1,\epsilon_2=\epsilon_3=\epsilon_4=1$, and set

```math
\begin{aligned}
 S_i(\theta)&=Y_i^{-1}\sum_{p\in Y_i I_i,\ p\ {\rm prime}}
                         (\log p)e(p\theta),\\
 F_i(\theta)&=\mathbb E S_i(\epsilon_i x_i\theta)\quad(i>0),&
 F_0(\theta)&=\mathbb E e(x_0\theta).
 \end{aligned}
```

By independence, the integral of $\prod_{i=0}^4 F_i$ is the expected prime count with logarithm weights divided by V. We show it is $\gg1/P$.

Consider disjoint arcs $\theta=a/q+v/P$ with $(a,q)=1$ and
$q(1+|v|)\le b^{1.2}$. Disjointness follows from $P> b^{4.83}$ and the spacing of distinct fractions. The product cutoff, rather than two separate cutoffs of the same size, will be useful for (10).

**Outside the arcs.** Dirichlet approximation to $\epsilon_i x_i\theta$ with parameter $\lfloor Y_i b^{-.1}\rfloor$ gives a reduced fraction of denominator r. If $r<b^{.1}$, division by $x_i$ puts $\theta$ on an arc: the new denominator q is at most $x_i r$, and $|v|\ll b^{.1}/r$ since $x_iY_i\asymp P$. Hence $q(1+|v|)\ll b^{1.1}$. It follows from the [elementary Vaughan bound W, (5)][W] that outside the arcs $|F_i|\ll b^{-.04}$ for all $i>0$. The proof there applies unchanged to these intervals in a fixed compact subinterval of $(0,\infty)$ after scaling.

To integrate, use two of these bounds and Cauchy–Schwarz on the other two factors. We have

```math
\int|F_i|^2\ll\frac{(\log b)^2 b^{-.999}}{Y_i}
                               \ll\frac{(\log b)^2 b^{.001}}P .     \tag{9}
```

Indeed the integer $x_i p$ uniquely determines $x_i,p$ since $p>3b$, and the sum of squared coefficient probabilities is bounded by the largest atom. With $|F_0|\le1$ the integral outside the arcs is $o(1/P)$.

**On the arcs.** Put $r_i=q/(q,x_i)$ and $\lambda_i=\epsilon_i x_iY_i/P$. As in [W, (6)],

```math
|S_i(\epsilon_i x_i\theta)|
          \ll (\log b)^5\big(r_i(1+|v|)\big)^{-1/2}.                \tag{10}
```

Here $|\lambda_i|\asymp1$. To check the different ranges, the frequency differs from a reduced fraction of denominator $r_i$ by $\beta_i=\lambda_i v/Y_i$ and $r_i^2|\beta_i|\ll b^{2.4}/Y_i=o(1)$. For $|v|\le1$ use the bound directly. Otherwise the approximation with parameter $\lceil 2/(r_i|\beta_i|)\rceil$ gives a different fraction of denominator $\asymp Y_i/(r_i |v|)$ by separation. Use the same bound at this denominator, or the trivial bound if the denominator exceeds $Y_i$. The $Y_i^{-1/5}$ term is harmless since $r_i(1+|v|)\le b^{1.2}$.

By (6),

```math
\mathbb E(q,x_i)^{1/2}
           \ll\sum_{m\mid q}m^{1/2-.8}\ll q^{.01}.
```

Here and below $\tau(q)=q^{o(1)}$, for instance by the elementary estimate in [B, §4]. For the constant coordinate, orthogonality at denominator q, followed by Cauchy–Schwarz, gives uniformly in v

```math
\sum_{a\bmod q}|F_0(a/q+v/P)|
                    \le q\sqrt{\max_z\Pr(x_0\equiv z\bmod q)}
                    \ll q^{.6}.
```

Thus after summing numerators the product is bounded in absolute sum by

```math
O((\log b)^{20} q^{-1.36}(1+|v|)^{-2}).
```

In particular the part with $q$ or $|v|$ above $(\log b)^{200}$ has integral $o(1/P)$.

**Narrow arcs.** By [Siegel–Walfisz, Thorner–Zaman §1.2 p. 3](https://arxiv.org/pdf/2108.10878#page=3) and partial summation as in [W, §3], on these arcs replace each prime sum by

```math
\frac{\mu(r_i)}{\varphi(r_i)}
                          \int_{I_i} e(\lambda_i v u)\,du
```

with error $O((\log b)^{-2000})$ before averaging. The total integrated error is $o(1/P)$. The main integrand after summing numerators is now majorized by $O(q^{-1.36}(1+|v|)^{-4})$ by the same estimates, using $\varphi(r)\ge\sqrt{r/2}$ and the interval integral bound. For fixed reduced $a/q$, $q>1$, $F_0(a/q+v/P)\to0$ at every fixed v: removing $v/P$ costs $O(b|v|/P)$, and among the independent bits for $x_0$ there are at least $2^{k-O_q(1)}$ divisors coprime to q. Each of their Fourier factors has modulus at most $\cos(\pi/q)<1$. Thus dominated convergence removes all $q>1$ terms, uniformly over the admissible boxes.

At $q=1$ replace $F_0(v/P)$ by 1 and extend the v integral to the whole line with error $o(1)$ in the scaled integral. For each row the integral of the four interval transforms is $.01^3/|\lambda_1|$ by Fourier inversion: for $u_i\in[1,1.01]$ with $i=2,3,4$, the value of $u_1$ forced by $\sum\lambda_i u_i=0$ lies strictly inside $[.9,1.1]$. This is uniformly positive. Multiplying by $V/P$ and removing the logarithm weights proves (8).

### 4. Two independent rows: common factors and angle

Take an independent copy $x'$ and put

```math
D_{ij}=x_i x'_j-x_j x'_i,\quad
 \rho=\max_{1\le i<j\le4}\frac{|D_{ij}|}{T_iT_j}.
```

When $\rho>0$ let G be the gcd of all the $D_{ij}$, **including** the constant column 0. We claim

```math
\mathbb E[(G/\rho)^{1.01};\rho>0]\ll1,\qquad
   \Pr(\exists\,1\le i<j\le4:\ D_{ij}=0)\ll b^{-.999}.              \tag{11}
```

The last assertion follows by prescribing one entry after fixing the other three. We show the first in two ranges.

**Small moduli with moderate angles.** For $1\le m\le b^{.05}$ and $b^{-.4}\le h\le1$,

```math
\Pr(m\mid D_{ij}\ \forall i,j,\ \rho\le h)
                        \ll \tau(m)m^{1-5\cdot .90} h^{3\cdot .38}.
                                                                    \tag{12}
```

For the congruence part put $a=\gcd(m,x_0,\ldots,x_4)$. The first row divided by a is primitive modulo $m/a$, meaning its entries span the unit ideal there. If all minors vanish modulo m, then $x'$ is a scalar multiple of $x/a$ modulo $m/a$: take a linear combination of entries of $x/a$ equal to one there, and use the minor identities. This holds also for composite moduli. Given all high bits, the cost for $a\mid x_i$ for all i is $O(a^{-5\cdot .90})$ by (6). Given also the full first row, there are at most $m/a$ possible scalar residues and the five entries of the second row are independent with the same conditional bounds. Summing over $a\mid m$ gives the stated modular factor.

For the real factor, first condition on the first row and $x'_1$, without fixing the high bits. From $\rho\le h$, each of $x'_2,x'_3,x'_4$ must lie in a prescribed interval of length $O(hT_i)$. By [B, (2)] the probability is $O(h^{3\cdot .38})$. To combine the estimates, observe that if **some** choice of the low bits realizes $\rho\le h$, then **all** such choices satisfy $\rho\le2h$ for large b. Indeed each entry changes by at most $t b^{.1}$ while $T_i\ge b^{.999}$. Thus the high-bit configurations on which the event is possible have total probability $O(h^{3\cdot .38})$. Apply the conditional modular bound on these configurations to prove (12).

**The other ranges.** For $1\le m\le b^3,\ 0<h\le1$ we have the cruder but more global bound

```math
\Pr(m\mid D_{ij}\ \forall i,j,\ 0<\rho\le h)
                           \ll b^{.01}\tau(m)m^{-4}h^3 .             \tag{13}
```

Indeed, using the same a and a choice of scalar c modulo $m/a$, the five points $(x_i,x_i')$ all belong to the same planar lattice

```math
a\mid z,\qquad z'\equiv c(z/a)\pmod{m/a}
```

of covolume m. There are at most $m\tau(m)$ such lattices. Cover the possible ratios $x'_1/x_1$ by $O(1/h)$ intervals of length h. For one such interval with center w, the four variable points all satisfy

```math
|z|\le3b,\qquad |z'-wz|\ll hb.
```

They include two independent points. Hence the number of possible points for each is $O(h b^2/m)$. Similarly the constant column has $O(b^2/m)$ possibilities in a square. To justify the area bound, take all the lattice points in the indicated symmetric rectangle or parallelogram. Its lattice-point hull has positive area because of the two independent points and the origin. Triangulate the hull using all points as vertices, subdividing edges where necessary. With n points there are at least $n-2$ triangles, each of area at least $m/2$. This proves the bound even for a very thin region. Multiply the five counts, sum over the choices of lattice and interval, and use the maximal mass $b^{-9.99}$ for ten independent entries. This proves (13).

Now use $G^{1.01}\le\sum_{m\mid G}m^{1.01}$ and split $\rho$ into dyadic intervals $h/2<\rho\le h$. We have $\rho\le1,\ G\le b^3$. For $m\le b^{.05},\ h\ge b^{-.4}$, (12) gives a convergent double sum, since $1.01+1-4.50<-1$ and $1.14>1.01$. In the remainder use (13); either the m tail saves $b^{-.05(1.99-o(1))}$ or the h tail saves $b^{-.4\cdot1.99}$, more than paying for $b^{.01}$. This proves (11).

One more moment will avoid a logarithmic loss in the sieve. For F the product of the absolute values of the nonzero $D_{ij}$ with $1\le i<j\le4$, we have

```math
\mathbb E(F/\varphi(F))^B\ll_B1                \tag{14}
```

for every fixed $B>0$. Here an empty product is 1. As in [S, (14)], for squarefree $m\le b^3$ partition the primes of m according as they do not divide $x_i$, divide $x_i$ but not $x_j$, or divide both. On a part of product at least $m^{1/3}$, divisibility of $D_{ij}$ by m respectively prescribes $x'_j$ given $x_i,x_j,x'_i$, prescribes $x'_i$ given $x_i,x_j,x'_j$, or requires $x_i$ to vanish. Thus (6) gives probability $O(3^{\omega(m)} m^{-.1})$ after summing possible partitions. For a nonzero minor D expand
$(|D|/\varphi(|D|))^B\le\sum_{m\mid D,\ m\ {\rm squarefree}} C_B^{\omega(m)}/m$. The expected bound converges by the Euler product with local excess $O_B(p^{-1.1})$. Hölder over the six pairs yields (14).

### 5. A sieve on affine sections

We prove

```math
\sum_q Z(q)^2\ll\frac{V}{P^2(\log b)^4}.      \tag{15}
```

First suppose $\rho>0$. If there is a simultaneous integral solution, the column containing the constants belongs to the integral span of the four variable columns. So the gcd of the variable minors is exactly G. Solve for two variable coordinates attaining the maximum defining $\rho$, say i and j. Projecting the affine integral solutions to the remaining two coordinates gives a translate of a lattice of index $\Delta/G$ containing $\Delta\mathbb Z^2$ in its underlying difference lattice, where $\Delta=|D_{ij}|$. This follows by comparing the indices of the solved columns and of the whole column span in $\mathbb Z^2$. Dropping the two solved interval conditions gives the unsieved bound

```math
O\left(\frac{V}{Y_iY_j}\frac{G}{\Delta}\right)
                              =O\left(\frac{VG}{P^2\rho}\right).     \tag{16}
```

Indeed $\Delta\ll b^2$ and all interval lengths are $\gg b^{3.84}$, so counting grid classes of step $\Delta$ is uniform.

If all six variable minors are nonzero one may multiply (16) by

```math
O\big((F/\varphi(F))^4(\log b)^{-4}\big).
```

Here are the details adapting the sieve of [V, §5] to this affine problem. Use primes $\ell>8,\ \ell\nmid F$ up to $b^{1/(4S)}$, where S is a sufficiently large fixed integer. Modulo each such prime any two coordinate projections of the affine plane are surjective; indeed whichever two columns remain form an invertible matrix. The reduction of integral solutions fills the plane by translation and saturation of the rank-two kernel. Thus the density $g_\ell$ of at least one zero coordinate satisfies $4/\ell-6/\ell^2\le g_\ell\le 4/\ell$. By Mertens,
$\prod(1-g_\ell)\ll(F/\varphi(F))^4/(\log b)^4$.
For a squarefree product $m\le b^{1/4}$ of used primes the Chinese remainder theorem gives density $\prod_{\ell\mid m}g_\ell$ in the projected grid, with relative counting error $O(m\Delta/b^{3.84})$, by counting residue classes of step $m\Delta$. The model upper sieve of [V, §5] applies with the same blocks and even truncations $2(R+j)$ in block j, taking $S=4R+6$. Its coefficients have absolute value at most one and moduli at most $b^{1/4}$, and the independent model costs at most a constant times the last product of local densities of avoidance. The summed grid error relative to the unsieved main term is $O(b^{1/2}\Delta/b^{3.84})$, negligible.

Average the sieved bound by (11), (14) and Hölder with exponents $1.01,101$. On the exceptional pairs with some vanishing variable minor but $\rho>0$, average (16) using (11) with the exceptional indicator; the resulting power saving absorbs $(\log b)^4$.

It remains to account for $\rho=0$. Write $h=\gcd(x_1,\ldots,x_4)$. Given the first row, compatibility then requires the second **full** row to be a rational multiple of the first with denominator dividing h and ratio in $[.9,1.1]$. Thus the conditional probability is $O(h b^{-4.995})$ by the five atom bounds. For one row the number of integral solutions is $O(V h/P)$: solve for the first prime, using a grid of step $x_1$ and index $x_1/h$ if soluble. Also $\mathbb E h^2\ll1$, since
$\Pr(m\mid h)\ll m^{-3.2}$ for $m\le 3b$ by (6) and independence. This contribution to (15) is $O(V b^{-4.995}/P)$, negligible because $P<b^{4.89}$.

By Cauchy–Schwarz, (8) and (15) give (7) before excluding repeated primes. Repeated entries cost $O(V/b^{3.84})$ even among all integer tuples. Thus (7) holds.

### 6. All odd primes are indispensable

We must rule out other identities on proper divisors, not merely show that (5) uses many columns. We discard every tuple on which $N/p$ is represented for **any odd prime** $p\mid N$. There are two kinds of deletion:

```math
\begin{array}{c|c|c|c}
 p&\text{remaining base }b'&t'=\tau(b')&\text{remaining large primes}\\ \hline
 q_i& b & t &3\\
 p\mid b,\ p\ne2&b/p&t/2&4.
\end{array}
```

In either case $b'$ is dissociated, and $\sigma(b')\le3b$. The number of deletion choices is $O(1+\log t)$.

In a putative representation divide through by any large prime common to all terms, and ignore large primes absent from all terms. Renumber the d remaining active primes and let $J\subseteq[d]$ be the set used by the target. Combine all terms having the same large-prime part. With $q_S=\prod_{i\in S}q_i$ the result is

```math
-A q_J+\sum_{S\ne J} B_S q_S=0.                  \tag{17}
```

Here $B_S\ge0$, at least one is positive, and $A>0$: otherwise the original identity is impossible or reduces to one on $b'$, contrary to dissociativity. In particular $d>0$. Each $B_S$ is a subset sum of divisors of $b'$, with at most $2^{t'}$ choices; A is the difference of a target divisor and a subset sum and has at most $t'2^{t'}$ choices. All coefficients are bounded by $3b$.

All the large primes are in $(b^{3.83},b^{3.89})$ by (4). Consequently $B_S=0$ whenever $|S|>|J|$, since even a single such positive term would exceed $Aq_J$. Also $|J|=d$ is impossible, since the target would then exceed the whole remaining sum. These comparisons follow, with room for fixed factors, from
$3.83-3(3.89-3.83)>1$. We have $1\le|J|\le d-1$.

**A single target prime.** If $J=\{i\}$, then $q_i$ divides a nonzero positive sum involving only the constant term and at most $d-1$ other singleton terms. Once all the other primes are fixed there are at most $2^{dt'}$ such sums, **without** needing to count A. Each sum is at most a fixed power of b and therefore has only $O(1)$ prime divisors above $b^{3.83}$. As $dt'\le3t$ and $2^t\le b$, the total number of tuples lost per choice of deletion and indices is

```math
O(V b^{3-3.83}).
```

This uses the entire box of integer choices for all other entries, including any deleted or inactive entries.

**At least two target primes.** Fix $i,j\in J$, all other entries and all coefficients in (17). Since the full subset has coefficient zero, the number of coefficient patterns is at most

```math
t' 2^{(2^d-1)t'}\le t b^{7.5},
                  \qquad (2^d-1)t'\le\max(7,15/2)t.
```

Collect (17) into

```math
A' q_i q_j+B q_i+C q_j+D=0,\qquad B,C,D\ge0.
```

We must have $A'<0$, because otherwise all terms vanish and both primes are common. Moreover $BC-A'D>0$. If it vanished then $D=0$ and one of B or C would vanish, forcing one prime to be common to all original terms. Hence

```math
(A'q_i+C)(A'q_j+B)=BC-A'D>0.                   \tag{18}
```

The number on the right is bounded by a fixed power of b. Counting its signed divisor pairs gives only $b^{o(1)}$ possibilities for $q_i,q_j$. The total loss in this case is at most $V b^{7.5-2\cdot3.83+o(1)}$.

Both losses, even summed over deletions and choices of active and target sets, are $o(V/(\log b)^4)$. By (7) there remain $\gg V/(\log b)^4$ admissible tuples in each box.

Choose **any** represented divisor m of a surviving N that is minimal under divisibility. Then $m\in\mathcal V$. If it missed any odd prime p of N, then $N/p$ would be represented. Thus $m=N/2^j$ for some $0\le j\le r-1$. In particular $cX<m\le X$ with a fixed $c>0$, and the odd part of m is squarefree. By (3)–(4), the four large primes are all in $(m^{.23},m^{.24})$: for large X the exponents lie between $3.83/16.46-o(1)$ and $3.89(1+4\cdot10^{-7})/16.42+o(1)$. The other primes are at most $b<m^{.07}$.

Each m gives at most $2r_0$ possibilities for N and at most $4!$ orderings of the four recoverable large primes. These recover b and then the ordered box. There are $\gg(\log b)^3$ boxes for each b. Thus the number of **distinct** m is

```math
\gg \sum_b (\log b)^3\frac{X}{b(\log b)^4}
                  \gg \frac X{\log X}H(X),
```

by [B, (1)] and (3). This proves (1). Partial summation, just integrating the lower bound on $[\sqrt X,X]$, gives the reciprocal-sum lower bound of (2).

### 7. Endpoint upper bounds

We include the pointwise upper bound in (2). For $y$ large, put $s=\log y,\ \theta=1/(16s)$; let $P^+(1)=1$. We need a small shift of [W, (15)]:

```math
\sum_{\substack{P^+(u)\le y^2\\\tau(u)>s/20}}
                     u^{-1+\theta}\ll s^\alpha/\sqrt{\log s}.       \tag{19}
```

For clarity put $\beta=1/\delta,\ t_0=(\log\beta)/\delta$, so $2^{t_0}=\beta$ and $\beta-t_0=\alpha$. The total weight $\tau(u)^{t_0}u^{-1+\theta}$ over all integers supported on these primes is $O(s^\beta)$. Indeed the local factors are $1+\beta p^{-1+\theta}+O(p^{-3/2})$, and
$\sum_{p\le y^2}(p^\theta-1)/p\ll\theta\sum_{p\le y^2}(\log p)/p\ll1$
by Mertens.

Normalize these weights and expose the prime exponents at least two, including their locations E. Independently for each p the probability of membership in E is $O(p^{-3/2})$, so $\mathbb E\exp(\sum_{p\in E}1/p)\ll1$. Except with probability $O(s^{-1/2})$, this sum of reciprocals is at most $(\log s)/2$. The remaining exponents are independent Bernoulli variables with parameters $\beta/(p^{1-\theta}+\beta)$. Their total variance is $\gg\log s$ outside that exception. The maximum atom of their sum is $O((\log s)^{-1/2})$ by integrating its characteristic function, bounded in modulus at angle z by $\exp(-2\operatorname{Var}\sin^2(z/2))$. Thus every interval of length one for $\log\tau(u)$ has probability $O((\log s)^{-1/2})$. Undoing the tilt on successive unit intervals above $\log(s/20)$ gains $O(s^{-t_0}/\sqrt{\log s})$ by geometric summation and proves (19).

By [V, (4)] the primitive witnesses with $\tau(m)\le(\log P^+(m))/10$ and $P^+(m)>y$ cost $O(y^{-1/2})$ in reciprocal weight. Those with repeated largest prime in $(y,y^2]$ have the same bound by the Euler product, independently of the divisor count. For others in the shell, write $m=pu,\ p=P^+(m)$. Then $\tau(u)>s/20$. Summing $1/p$ in the shell costs $O(1)$, so (19) gives the upper bound $O(s^\alpha/\sqrt{\log s})$ for its reciprocal weight. Summing shells $y=X^{2^{-j}},\ j=1,2,\ldots$, down to a fixed cutoff yields the harmonic upper bound in (2); the finitely supported remainder has bounded reciprocal weight.

For the pointwise count restrict to $\sqrt X<m\le X$ and $P^+(m)>\exp(\sqrt{\log X})$. The complement costs at most

```math
O(\sqrt X)+O\big(X e^{-\sqrt{\log X}/8}
                                           (\log X)^{O(1)}\big)
```

by summing $m^{-1+1/(8\sqrt{\log X})}$ over integers supported below that threshold and bounding the Euler product as above. In the remaining shells, with $s\ge\frac12\sqrt{\log X}$, the two exceptional cases cost $O(Xy^{-1/2})$ per shell. For each u in the other case there are $O(X/(us))$ primes $p\le X/u$ above y, by the prime number upper bound. Since $u\ge\sqrt X/y^2$, shifting in (19) gives at most

```math
O\left(\frac{X s^{-\kappa}}{\sqrt{\log s}}\,
                               e^{-(\log X)/(32s)}\right)
```

integers per shell. The exponential absorbs the geometric growth in $2^j$, proving the pointwise upper bound of (2).

[B]: binary-cores-for-a-one-divisor-identity.md
[W]: a-narrow-window-for-a-single-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[S]: parking-and-one-divisor.md
