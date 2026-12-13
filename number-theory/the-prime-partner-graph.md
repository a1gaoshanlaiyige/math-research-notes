# The prime partner graph in a dyadic layer
## Integer cells, a triangle and the distribution at a single prime

> **导读。** 固定二进指数，把能配成原始怪数的两个奇素数连一条边。较小素数处在指定尺度时，一个两端各自算出的整数把所有可能的搭档分成互不连边的格。在三分之二次方附近及其上方，典型一格的两边各有四分之一孤点，其余几乎全在同一个连通分量内；给定可配，归一化后的搭档数趋于均匀分布。单格三角形还给出任意固定二分图的计数和最大完全二部图。这里的「典型」按格的个数计，不能指定某一格。下方固定幂差只给误差界。内部研究稿，未经过外部同行评议。

### 1. The cells

An integer is weird when its proper divisors sum to more than itself but do not contain a subset summing to it. It is primitive weird if no proper divisor is weird. Put
$$
 X=2(2^{k+1}-1),\quad P=\log X,\quad H=X/U,\quad L=U^2/X,\quad
 X^{2/3-1/2000}\le U\le X^{7/10-\epsilon},\qquad 0<\epsilon<.01.
$$
Consider primes $p<q$ with $u=X-p\asymp U$. Join $p$ to $q$ if $2^kpq$ is primitive weird. There is **no** initial size restriction on $q$ apart from $q>p$. The graph here is restricted on the small-prime side; we do not rule out partners at other scales for the large prime.

Write $v=q-X$ and
$$
       R(u)=\frac{u^2}{X-2u},\qquad S(v)=\frac{v^2}{X+2v}.
$$
For an edge, $v>0$ and the two integers
$$
          \lfloor R(u)\rfloor=\lfloor S(v)+3/8\rfloor=N              \tag{1}
$$
are equal. This is exact, not an assertion for most edges.

Fix $0<a<b$. Use all integers $N$ with $aU\le u_N<bU$, where $R(u_N)=N$ on $(0,X/2)$. Put
$$
                  s_N=u_N/U,\qquad h_N=X/(2u_N).
$$
Their number is $(b^2-a^2+o(1))L$. A full cell $N$ has all primes of the following two kinds:
$$
 \begin{array}{c|c|c}
   &\text{condition}&\text{coordinate}\\ \hline
  p=X-u &0<u<X/2,\quad N\le R(u)<N+1 & r=R(u)-N\\
  q=X+v &v>0,\quad N-3/8\le S(v)<N+5/8 & c=1/2+N-S(v).
 \end{array}
$$
Thus the coordinate intervals are $I=[0,1)$ and $J=(-1/8,7/8]$, both of length one. On either side one may independently restrict to a specified reduced residue class of modulus $g_i\le P^C$ ($i=1,2$), fixed across the cells for a given $X$. Modulus one means no restriction. Use the scales
$$
                     n_i(N)=\frac{h_N}{P\varphi(g_i)} .
$$
These are asymptotic sizes in typical cells, not exact vertex counts.

The limiting edge region is the open triangle
$$
 \mathcal T=\{(r,c)\in I\times J:
       r+c>1/2,\quad 3r-c<3/2,\quad 3c-r<3/2\}.                      \tag{2}
$$
Its vertices are $(0,1/2),(1/2,0),(3/4,3/4)$. In particular, its area is $1/4$.

Use the error parameter
$$
       E=\frac{\log P}{P}+\left(2/3-\frac{\log U}P\right)_+ .
$$
In the statements below, for each fixed $D>0$ one may instead use $E=P^{-D}$ provided $U\ge X^{2/3}P^{B}$ with $B$ sufficiently large in terms of $C,D,\epsilon$. Constants can depend on these parameters and on $a,b$. A convergence statement requires $E\to0$.

**Theorem 1.** There are numbers $\Delta_N>0$ of bounded size with
$$
                 L^{-1}\sum_N\Delta_N^2\ll E^2                       \tag{3}
$$
such that the following hold, with absolute errors in the indicated normalized units.

* Counting vertices in any subinterval on side $i$, divided by $n_i(N)$, gives its length up to $O(\Delta_N)$. For **every** vertex of coordinate $x$ on either side, its degree divided by the opposite scale is
$$
         d(x)+O(\Delta_N),\qquad
         d(x)=\max(0,\min(4x/3,\,2-8x/3)).                          \tag{4}
$$
On each side the isolated count in its own units is $1/4+O(\Delta_N)$. A single component accounts on both sides for $3/4+O(\Delta_N)$ in these units when $\Delta_N$ is small. The empirical law of the normalized degree, including zero, is within $O(\Delta_N)$ in distribution function of
$$
                 \tfrac14\delta_0+\tfrac34\,{\rm Unif}[0,2/3] .
$$
Here an empirical law only concerns nonempty sides.
* The maximum number of edges in a complete bipartite subgraph, divided by $n_1(N)n_2(N)$, is $1/9+O(\Delta_N)$. For small $\Delta_N$ the lower bound is attained up to this error by taking $1/3+O(\Delta_N)$ on each side in its own units.
* Let $F$ be any fixed labelled bipartite graph, with prescribed sides of sizes $i,j$. The number of side-preserving injective embeddings in this cell is
$$
           n_1(N)^i n_2(N)^j\big(V_F+O_F(\Delta_N)\big),              \tag{5}
$$
where $V_F$ is the volume in $I^i\times J^j$ cut out by (2) on every required edge. For induced embeddings additionally require the complement of (2) at every cross nonedge. These volumes are rational.

**Corollary 2.** For a connected $F$ with at least one edge, $l=i+j$, the count with every left vertex in $aU\le u<bU$, no prescribed cell and no windows on the right, is
$$
 \frac{L(H/2P)^l}{\varphi(g_1)^i\varphi(g_2)^j}
        \left(2V_F\int_a^b s^{1-l}\,ds+O_F(E)\right).               \tag{6}
$$
For a single edge this gives $X\big(\log(b/a)/8+O(E)\big)/(P^2\varphi(g_1)\varphi(g_2))$. For a uniformly chosen eligible small prime in this shell the law in (4) holds with error $O(E)$ and normalization $2uP\varphi(g_2)/X$ multiplying its number of partners. In particular the probability of no partner is $1/4+O(E)$. Neither a pointwise short prime gap bound nor the equidistribution of a remainder among **pairs** would by itself imply this assertion about one vertex.

We use the arguments of [One eighth of a logarithmic shell][A] and [Primes in local windows of reciprocal length][B]. We give the modifications for the transition across exponent $2/3$, where simply invoking their stated bounds would leave a gap. In particular (3) is an averaged estimate. We make no assertion of uniform relative asymptotics at every cell or over the entire dyadic layer.

### 2. Exact separation

For $u\asymp U$ we first recall the elementary test from [A, §2]. Put $M=X/2$. With $m=q-p$, the excess over twice the integer is
$$
        M(p+1)-(p-M)q=(u-m/2)p+M+um/2 .
$$
For $0<m\le u$ it lies in $[ip,iq+M]$ for $i=u-m/2\in[0,M]$. Every integer in this interval is a sum $A+Bp+Cq$ with $0\le A,B,C\le M$, $B+C=i$: the starting points differ by $m\le M$. These are sums of distinct proper divisors by binary expansion, so taking the complement rules out weirdness. Hence $v>0$. Positive excess gives $v<(u+1)/(1-2u/X)$.

For $u,v>0$ of size $O(U)$ put $K=\lfloor uv/X\rfloor$, $z=uv/X-K$ and $w=(u-v)/2+K$. The excess is $M+wX+Xz$. If $w<0$ it is less than $M$. Otherwise it is less than $pq$ and lies between $wp$ and $(w+1)q+M$. The intervals just used are still filled since $m=o(M)$ and $w+1\le M$; no multiple of $pq$ can enter. Comparing the upper end at $w$ with the lower end at $w+1$ shows that the exact test is
$$
                   w\ge0,\qquad
           wv/X< z < 1/2-(w+1)u/X .                                \tag{7}
$$
The three maximal proper divisors have negative excesses $M-p,M-q$ and $(2^k-1)(1+p+q)-pq$, so all proper divisors are deficient. This proof did not require $U$ below $X^{2/3}$.

For an edge (7) gives $w=O(H)$, so $v=u+O(H+L)\sim u$. Write $\beta=u/X$, $\gamma=v/X$. The identities
$$
       R(u)-K=\frac{z+2\beta w}{1-2\beta},\qquad
       S(v)-K=\frac{z-2\gamma w}{1+2\gamma}                         \tag{8}
$$
hold even with an arbitrary integer in place of $K$ if $z,w$ are redefined by the same formulas. The first ratio is positive and strictly below one: $z+\beta w<1/2-\beta$ and $\beta w<1/2-\beta$. The second is below $1/2$ and greater than $-1/4-o(1)$, since $(\beta+\gamma)w<1/2$ and $\gamma/\beta\to1$. This proves (1).

Conversely, take vertices of a common cell and in (8) use $K=N$, **without** first assuming that this is the floor of $uv/X$. Both $u$ and $v$ are $u_N+O(H+L)$, by the defining functions or their quadratic formulas. Subtraction in (8) gives $w=O(H)$. Put $\delta=X^{-1/5}$; then $U/X+1/L=o(\delta)$. Uniformly,
$$
          z=(r+1/2-c)/2+o(\delta),\qquad
          \beta w=(r+c-1/2)/4+o(\delta),\qquad
          \gamma w=\beta w+o(\delta).
$$
Thus outside strips of width $O(\delta)$ along the three boundary lines of (2), the graph agrees exactly with (2). In fact its strict inner inequalities with this margin force (7), including $0<z<1$ so that the floor is the chosen one. In the other direction (1) ensures we have used the right $K$. The length of the intersection of these strips with **any** horizontal or vertical line is $O(\delta)$.

### 3. The prime estimate at the join

Here $X$ can be real. Fix any $C,F,D_0>0$ and take $U$ as in §1. Fix also $A>1$. Write $\phi$ for the even smooth probability density of [B, §2] supported on $[-1,1]$ with derivative bounds $C_0^{j+1}(j!)^2$, and $\phi_h(t)=\phi(t/h)/h$, $h=HP^{-F}$. For $g\le P^C$, $(a_0,g)=1$, set
$$
 G(t)=\varphi(g)P\sum_{p\equiv a_0\bmod g}\phi_h(t-(p-X)),
$$
where the sum is over primes. We claim
$$
 \sup_{|t|\le AU} G(t)\ll1,\qquad
        \frac1U\int_{-AU}^{AU}|G(t)-1|^2dt\ll E^2 .                \tag{9}
$$
The improved version with $E=P^{-D_0}$ holds above $X^{2/3}P^B$ for sufficiently large $B$ depending also on $F,A$. Constants do not depend on the class or modulus.

We recall the elementary upper sieve of [E, §3] with a modulus. Use level $D_1=X^{.0001}$ and the same squared divisor sum, with all indices coprime to $g$. Its coefficients satisfy
$$
 \lambda_1=1,\quad |\lambda_d|\le d,\qquad
 \sum_{d,e\le D_1}\frac{\lambda_d\lambda_e}{[d,e]}
 =\left(\sum_{\substack{d\le D_1\\(d,g)=1}}
                      \frac{\mu^2(d)}{\varphi(d)}\right)^{-1}
       \ll \frac{g}{\varphi(g)P}.
$$
Indeed in the diagonalization in [E] set the coordinates with $(d,g)>1$ to zero. The unrestricted denominator is $\gg\log D_1$ and is at most the restricted one times $\sum_{a\mid g}\mu^2(a)/\varphi(a)=g/\varphi(g)$ by separating the prime divisors of $g$. Counting a progression and a divisibility condition gives length divided by $g[d,e]$ with error at most one. Thus for any interval of length $h'\ge X^{1/4}$ near $X$ the prime count in the class is $\ll h'/(\varphi(g)P)$, including the $O(D_1^4)$ total rounding cost. This proves the supremum assertion, and will also control arbitrary narrow cell boundaries by enlargement.

Take $U_0=2AU$ and
$$
 \nu=\sum_{|n-X|\le 3U_0}
        \big(\varphi(g)1_{n\equiv a_0\bmod g}\Lambda(n)-1\big)\delta_{n-X},
 \qquad f=\nu*\phi_h*\phi_h .
$$
As in [B, §7], it suffices to prove
$$
        \|\nu*\phi_h\|_2^2=\int f\,d\nu\ll E^2 U.                   \tag{10}
$$
Indeed on the interior the lattice differs from unit density after smoothing by $O(1/h)$, replacing $\log p$ by $P$ costs $O(U/X)$ by the sieve, and higher prime powers cost $O(P^{C+2}/h)$ since at most one of each exponent occurs near a fixed point. Also $\|f\|_\infty\ll1$ globally by this sieve.

For clarity we detail which parts of [B] are uniform through this range. Its Type I and Type II estimates (13) and (6), including the progression in Type I, hold here to any fixed log saving for $m\le X^{.48}$ and $HP^{C_*}/4\le M_0\le 2\sqrt X$ respectively, with $C_*$ sufficiently large. One applies [B] with outer length $U_0$ and margin $\epsilon/2$ in its proof, not in the statement of its theorem. Multiplying the test by $P^{-C-3}$ as there, or changing the smoothing length by a constant factor, costs only fixed log powers or constants. Here are the checks:
* Its (3) needs only $U_0$ above $X^{3/5+\epsilon/2}$ and the same local length $Y=X^{3/5+\epsilon/2}$; [MPPTW, Theorem 1.2 (1.4)][M] and the model subtraction apply unchanged. For $M_0\le X^{2/5}$, the errors in its (8) and slope estimate after extracting the log powers use the bounds
$$
       M_0 U_0^3/X^{5/2},\qquad
       M_0^{3/2} U_0^2/X^2,\qquad
       M_0^2 U_0/X^{3/2},
$$
all $O(X^{-\epsilon})$ up to fixed constants, with the first $O(X^{-3\epsilon})$. The Taylor approximation still works, and the lower limit on $M_0/H$ is imposed explicitly.
* For $M_0\ge X^{2/5}$, $Y/H^2\ll X^{-\epsilon}$, $Y^2/X\ll HX^{-.05}$, and $M_0Y/X\gg X^{\epsilon/2}$. The rounding and continuous resonance estimates of [B, §§5–6] only get more room as $H$ increases. In Type I the two errors after dyadic splitting, $X^{.005}\sqrt{M_0}/H$ and $X^{.0025}M_0/\sqrt X$, still save powers.

In the decreasing-prime decomposition of [B, §7] take $Y_1=HP^{C_*}$ and $Z_1=X/Y_1$. The small-sieved terms and the stops in $[Y_1,Z_1]$ are negligible to any **prescribed** log saving, with $C_*$ chosen accordingly. Indeed the old product is less than $Y_1$; multiplying by $X^{O(1/\log P)}$ in truncated inclusion-exclusion keeps it below $X^{.48}$. The split at $\sqrt X$ for the stopped products costs one log for the dyadic scales, one for the least-factor comparison and at most $g$ for the residues. In (10) changing $\log p$ to $P$ within the cutoff, removing prime powers and the end intervals of length $2h$, and summing against the unit lattice are as in [B, §7]. Thus (10) follows to the improved accuracy if $Y_1^2<Z_1$, in particular for $U\ge X^{2/3}P^B$ with $B>C_*+1$.

Suppose now $Y_1^2\ge Z_1$, and write
$$
             \eta_0=\log Y_1/P-1/3\in [0,.00051]
$$
for large $X$. Then $\eta_0\ll E$ with the original $E$. A strictly overshooting product, times the residual, has the form $pqr$ with all three prime factors between $X^{1/3-2\eta_0}$ and $2Y_1$. Indeed the last selected prime exceeds $Z_1/Y_1$, so the preceding product consists of a single larger prime. The residual is bigger than one since the stopped product is at most $Y_1^2$, is at most $2Y_1$, and has no smaller prime factor than the last selected one. We need the bound
$$
 \#\{(p,q,r)\ \text{in that range}:\ 
    |pqr-X|\le 4U_0,\ pqr\equiv a_0\bmod g\}
             \ll \frac{E^2 U}{\varphi(g)P}.                        \tag{11}
$$

Fix $p$ and $Q<q\le2Q$ dyadic, and put $J_0=U_0/(pQ)$. We have $X^{-.005}\ll J_0\ll X^{.008}$ since $U\le X^{2/3}P^{C_*}$. For each unit class of $q$ there is one unit class of $r$. In each such pair of classes impose divisibilities by $e_1,e_2$ respectively, where these integers are at most $D_1^2$ and coprime to $g$. The conditions amount to two progressions of steps $d_i=ge_i\le X^{.001}$. The number of integer pairs also satisfying $Q<q\le2Q$ and $|r-X/(pq)|\le 4J_0$ is
$$
                   \frac{8QJ_0}{d_1d_2}+O(QX^{-.014}).             \tag{12}
$$
This is the shifted version of [A, (12)]. Indeed, for $q=d_1w+q_0$ the periodic count in the other variable has its argument translated by the constant $-r_0/d_2$. Remove whole periods and smooth the residual circular interval from above and below at radius $X^{-.015}$, exactly as there. Up to frequency $X^{.02}$ the second derivative parameter in $w$ is comparable to $|\ell|d_1^2 X/(p d_2 Q^3)$ for frequency $\ell\ne0$, still between $X^{-.36}$ and $X^{-.28}$ for large $X$. Thus the per-frequency error is $\ll Q X^{-.13}$ by the second derivative bound; the smooth majorant and minorant have bounded coefficients and absolute tail $O(X^{-.1})$ beyond this cutoff, by thirty integrations by parts. The frequency-zero rounding cost is $O(1+J_0)$. This proves (12) without needing coprimality of the two steps.

Insert the squared sieve weights above for $q$ and $r$ and add the $\varphi(g)$ choices of compatible classes. This bounds the prime count at this $p,Q$ by
$$
 \ll \frac{\varphi(g)QJ_0}{g^2}
           \left(\frac{g}{\varphi(g)P}\right)^2
      +\varphi(g)D_1^8QX^{-.014}
            \ll \frac{U}{p\varphi(g)P^2}.
$$
The number of dyadic ranges is $O(1+\eta_0 P)\ll EP$, and the reciprocal sum over $p$ is $O(E)$ by the elementary upper sieve with modulus one. This proves (11). By the uniform supremum bound for $f$, (11) pays precisely the overshoot contribution to (10) on multiplying by $P\varphi(g)$. This establishes (9) across the join.

### 4. Typical cells

Fix $D>0$ if using the improved parameter; otherwise take $D=1$. In (9) choose $F>D+3$ and $A$ sufficiently large in terms of $a,b$. On the two axes use the corresponding densities $G_1(-u)$, $G_2(v)$. In cell $N$ let $\Omega_{i,N}$ be its intervals in real $u$ and $v$ respectively. They have lengths comparable to $h_N\asymp H$. More precisely the absolute derivatives of the inverse coordinate maps are
$$
             (1+O_{a,b}(\delta))h_N
$$
uniformly, by the formulas for $R,S$ and the estimates in §2. Take
$$
 \Delta_N=\delta+P^{-F}
    +\frac1{h_N}\left(
          \int_{\Omega_{1,N}} |G_1(-u)-1|\,du
        + \int_{\Omega_{2,N}} |G_2(v)-1|\,dv \right) .
$$
The supremum bound in (9) makes $\Delta_N\ll1$; disjointness on each axis and Cauchy–Schwarz give (3), since $LH=U$. For any subinterval on either side, unsmoothing changes the corresponding mass by $O(h)$ in the unnormalized length units: only two intervals of radius $h$ are affected and the upper sieve applies. This gives the interval assertion of Theorem 1, with open, closed or mixed endpoints.

From now on fix a cell, using the shorthand $\Delta=\Delta_N$. On either axis the number of vertices in any strip of length $O(\delta)$ is $O(\Delta)$ in its own units. This and the boundary-line observation of §2 prove (4) by taking the length of the section of (2). Explicitly at $x\in(0,3/4)$ the section is
$$
             \max(1/2-x,3x-3/2)<y<1/2+x/3.
$$
All other sections are empty. More precisely, outside an $O(\delta)$ enlargement of $[0,3/4]$ there are **no** neighbors, by the three necessary inequalities with error $O(\delta)$. For $x$ in $[C_1\Delta,3/4-C_1\Delta]$ there is a neighbor by the section length, for a sufficiently large fixed $C_1$. These statements imply the assertion about isolates. The piecewise linear positive part of $d$ has two nonzero slopes. Its pushforward of the length measure on either interval is the stated law; interval discrepancy and (4) give the distribution-function assertion away from zero, using the just-proved isolate estimate at or within $O(\Delta)$ of zero.

Here are details concerning connectivity. Take a fixed $C_2$ large enough that every subinterval of length $C_2\Delta$ inside either axis contains a vertex. For small $\Delta$ the central intervals $[.46,.54]$ on the two sides span a complete bipartite graph. Each vertex with $C_1\Delta\le x\le .6$ reaches this graph in one step by choosing a neighbor near $1/2$, on increasing $C_1$ to dominate $C_2$ and the strip constants. If $.6<x\le .75-C_1\Delta$, write $x=.75-z$. Choose a neighbor within $C_2\Delta$ of $.75-2z$: the target has distances $z$ and $5z/3$ from the two endpoints of its section. This stays above $.4$ and increases the distance from $.75$ by a factor at least $3/2$. Iteration reaches the preceding range. The rest of the nonisolates have total size $O(\Delta)$ on each side. In particular a unique component of positive limiting proportion is meant, not that every last fringe vertex lies in it.

For a nonempty biclique let the coordinate extremes on its two sides be $l_1,r_1$ and $l_2,r_2$. Applying the necessary inequalities to the extreme pairs gives
$$
       l_1+l_2\ge1/2-O(\delta),\qquad
       r_i\le 1/2+l_{3-i}/3+O(\delta).
$$
Consequently the two spans have sum at most $2/3+O(\delta)$. By the interval estimate their normalized size product is at most $1/9+O(\Delta)$. Take both intervals to be $[1/4+C_1\delta,7/12-C_1\delta]$ for the reverse bound. For $\Delta$ not small the claimed error bounds are automatic from bounded total masses.

### 5. Embeddings and the shell

To prove (5), use the two atomic vertex measures divided by $n_i(N)$, not by the actual vertex counts. In their product on $i+j$ coordinates, collisions on a given side have mass $O_F(1/n_i(N))=O_F(\delta)$, where the subscript on $n$ denotes the side. Replacing the exact edge tests by (2) costs $O_F(\Delta)$: for each pair hold one endpoint fixed and use interval discrepancy on the other with the boundary strips. Now replace one measure at a time by length measure. Holding every other variable fixed, the admissible set is a union of a bounded number of intervals or points, also for induced embeddings. Thus the cost is again $O_F(\Delta)$. This proves (5); decomposing along the finitely many rational hyperplanes gives the rationality assertion by triangulation.

For connected $F$ with an edge, (1) forces a single value of $N$ throughout an embedding. Only the two end cells may be cut differently by the shell, and (5) or just the mass bound applies also to the adjacent cells by slightly enlarging $[a,b]$. For each fixed nonnegative integer $l$,
$$
                 \sum_N s_N^{-l}
         = 2L\int_a^b s^{1-l}\,ds + O_{a,b,l}(1+L U/X).
$$
Indeed replace the sum by the integral in $R(u)$ using monotonicity, and then $dR=(2u/X)(1+O_b(U/X))\,du$. By (3) the sum of $\Delta_N$ is $O(LE)$. Substitution into (5) proves (6).

The left prime count is $(b-a+O(E))U/(P\varphi(g_1))$ by the same summation with one left vertex. For the degree distribution one may use the counting estimate in each cell with its own normalization $n_1(N)$ (total mass $1+O(\Delta_N)$). The change from $u_N$ to $u$ in the degree scale is relatively $O(\delta)$ and leaves degree zero unchanged. The continuous part of the limiting distribution has bounded density, so the same distribution-function error holds; sum and divide by the total left count. This argument directly applies when $E$ is small. For completeness, the count in the denominator is positive throughout the range for large $X$: apply [M, Theorem 1.2 (1.4)][M] to the constant phase on the shell, retaining the reduced class. The model has its expected mass by the same elementary inclusion-exclusion as in [B, §2]; higher powers cost $O(\sqrt X P^2)$ before the class normalization. For larger $E$ the probability estimate is then trivial on increasing its constant. This proves Corollary 2. $\square$

**Two distinctions.** For an unconditioned prime on one side, degree zero has a genuine positive mass. Sampling an **edge** first weights vertices in proportion to degree and removes all such isolates. And (1) uses $v>0$ and the specified smaller-prime shell: the separation does not describe all other resonances of the prime-pair problem.

[A]: one-eighth-of-a-logarithmic-shell.md
[B]: primes-in-local-windows-of-reciprocal-length.md
[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
[M]: https://arxiv.org/pdf/2610.09567#page=2
