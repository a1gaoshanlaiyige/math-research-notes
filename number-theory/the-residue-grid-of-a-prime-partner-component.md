# The residue grid of a prime partner component
## Why consecutive reduced residues join different triangles

> **导读。** 在同一个二进指数下，把能配成原始怪数的两枚奇素数连边。较大素数靠近较小素数的 $\ell$ 倍时，典型一包的连通分量由模 $\ell+1$ 的简约余数连续段决定。$\ell$ 是奇数时每个大分量只有一个三角格；是偶数时必有拼接。例如 $\ell=2$ 时四个格拼成一个大分量，两侧非孤点的比例分别趋于 $8/9$ 与 $7/9$。拼接增加了连通性，却不能增大最优完全二部图。下文还给出匹配、度分布与直径的结果。整数分包在整层图里严格成立，统计量只对典型包给出。内部研究稿，未经过外部同行评议。

### 1. The graph and its packets

Fix an integer $k\ge1$, put $M=2^{k+1}-1$ and join **any** two odd primes $p<q$ if $2^kpq$ is primitive weird. This means its proper divisors sum to more than the number but no subset sums to it, and no proper divisor is weird. In [the partner graph][G] the primes near $2M$ were treated by a triangle, with an imposed window on the smaller prime. [The resonance count][R] gives a triangle law for a sampled edge on each branch near $q=\ell p$. We study **incidences** across classes; a triangle law for edges by itself does not say which of them have a common endpoint.

Fix an integer $\ell\ge1$ and a sign $\rho\in\{1,-1\}$, taking only $+1$ for $\ell=1$. Set
$$
 \begin{gathered}
  g=\ell+1,\quad a=\ell/g,\qquad P_*=(1+1/\ell)M,\quad Q_*=gM,\\
  P=\log M,\qquad H=M/U,\qquad L=U^2/M,\\
  M^{2/3-1/4000}\le U\le M^{7/10-\epsilon},\qquad 0<\epsilon<.01 .
 \end{gathered}
$$
All limits are as $k\to\infty$; constants may depend on the fixed parameters. Use ordinary increasing order on the reduced residues in $[1,g-1]$, **not** circular order. Write $\nu=\varphi(g)$ for their count and $h_g$ for the number of their maximal runs of consecutive integers. For instance $g=9$ has the three runs $[1,2],[4,5],[7,8]$ of integer labels.

Use these real functions:
$$
 \begin{split}
 Q(t)&=M+\frac{M(M+1)}{t-M},\\
 \Phi(t)&=\rho(Q(t)+\ell^2 t)+(\rho-1)/2,\qquad
 \Psi(t)=\rho(t+\ell^2 Q(t))+(\rho-1)/2 .
 \end{split}                                                     \tag{1}
$$
Thus $Q$ is an involution and $\Psi(Q(t))=\Phi(t)$. Fix $0<c<C$. Use all integers $b$ with a solution
$$
  \Phi(p_b)=gb,\qquad cU\le u_b=\rho(P_*-p_b)\le CU.
$$
Here $p_b$ need not be prime. The solution is unique for large $M$ and the count of these indices is
$$
        (1+o(1))\ell^3(C^2-c^2)L/g.
$$
Take vertices in the following enlarged windows and define their labels:
$$
 \begin{array}{lll}
   cU/2\le u=\rho(P_*-p)\le 2CU, & i\equiv\rho p\bmod g,
       &1\le i\le g-1,\\
   \ell^2 cU/2\le v=\rho(q-Q_*)\le 2\ell^2 CU, &
          j\equiv\rho q\bmod g, &1\le j\le g-1.
 \end{array}
$$
A vertex gets the unique integer index $b$ putting its coordinate in the indicated interval:
$$
 \begin{array}{ll}
   x=\Phi(p)-gb-i\ \in [-(1-a)/2,g-(1-a)/2),\\
   y=\Psi(q)-gb-j\ \in [-1+a/2,g-1+a/2).
 \end{array}                                                       \tag{2}
$$
A **packet** consists of all vertices of one of the selected indices $b$. Its rows are the labels $i$ and its columns are the labels $j$.

**Theorem 1 (exact separation, approximate triangles).** For all sufficiently large $M$ every edge of the full graph touching a packet stays inside the same packet and joins a row to a column, with $q-\ell p$ of sign $\rho$ and magnitude asymptotic to $\ell g u_b$. For labels $i,j$ set
$$
             r=x-j,\qquad s=y-i .
$$
The edge rule is, up to strips of width $\delta=M^{-1/25}$ about the three sides, the open triangle
$$
    T_a=\operatorname{int\,conv}\{(-1,-1),(0,0),(a,a-2)\}.             \tag{3}
$$
More precisely every edge is within $\delta$ of the closed triangle and every point of the triangle at distance greater than $\delta$ from the boundary gives an edge. For each pair $I,J$ of runs take the rows in $I$ and the columns in $J$, retaining only
$$
 \begin{array}{ll}
 x\in [\min J-1-\delta,\max J+a+\delta],\\
 y\in [\min I+a-2-\delta,\max I+\delta].
 \end{array}                                                       \tag{4}
$$
These $h_g^2$ subgraphs, called grids, are vertex disjoint, with no edges between them. Everything else in the packet is isolated.

There is also no need to guess a scale for the opposite endpoint when using (2). For example on the smaller-prime side $cU\le u\le CU$ differs from the packet selection only within $O(H)$ of the two ends.

### 2. Typical grids

Give the row and column vertices respective units of count
$$
 n_p=\frac{M}{2\ell^3u_b\,\nu\log P_*},\qquad
 n_q=\frac{M}{2\ell u_b\,\nu\log Q_*}.
$$
Thus masses on the two sides are counts divided by $n_p,n_q$ respectively, not probabilities. Edge masses use $n_p n_q$. Let
$$
 \mathcal E=\frac{\log P}{P}+\left(2/3-\frac{\log U}{P}\right)_+ .
$$
For any fixed $D>0$ one may instead take $\mathcal E=P^{-D}$ when $U\ge M^{2/3}P^{B}$ for sufficiently large fixed $B$ depending also on $D$.

**Theorem 2.** There are numbers $\delta\le\Delta_b\ll 1$ with
$$
                   \sum_b\Delta_b^2\ll L\mathcal E^2,               \tag{5}
$$
such that every subinterval of any row or column of the packet has mass its length plus $O(\Delta_b)$. In the following take any packet with $\Delta=\Delta_b$ sufficiently small.

* Each grid $I,J$ has a single large connected component. Its two masses and its edge mass, each up to $O(\Delta)$, are
$$
       |I|(|J|+a),\qquad |J|(|I|+1-a),\qquad |I||J|.                \tag{6}
$$
The component contains a connected core omitting only $O(\Delta)$ of each of the two vertex masses of the grid. The core has diameter $\asymp\log(1/\Delta)$, even if measuring distances in the full graph. In particular the diameter of the component is at least this large; the upper bound need not account for exceptional fringe vertices.
* The grid has a matching missing only $O(\Delta)$ mass of its row vertices. For $\ell=1$ it also misses only $O(\Delta)$ mass of its column vertices.
* The largest number of edges of a complete bipartite subgraph in a grid, divided by $n_p n_q$, is
$$
                     \frac{1}{(1+a)(2-a)}+O(\Delta).               \tag{7}
$$
For sufficiently small $\Delta$ every maximizer uses only one row label and one column label.
* At a uniformly sampled row vertex of the **whole packet**, multiply the degree by $(1+a)/(2n_q)$. Its distribution function agrees to $O(\Delta)$ uniformly with a law having mass $1-(\nu+a h_g)/g$ at zero and density on $(0,1)$
$$
       \frac1g\left[h_g(1+a)+
          \frac{\nu-h_g}{1-a}\,\mathbf 1_{z>a}\right].              \tag{8}
$$
The zero-degree probability itself has the same accuracy. For a column vertex interchange $n_q,n_p$ and replace $a$ by $1-a$ throughout this rule.

If $\mathcal E\to0$ these conclusions with errors tending to zero hold for all but a vanishing fraction of the indices. For example one can require $\Delta_b\le\sqrt{\mathcal E}$. In the range with a fixed exponent margin above $2/3$, the diameter lower bound divided by $\log\log M$ tends to infinity in probability: apply (5) with arbitrarily large fixed $D$. The lower exponent range with a fixed gap below $2/3$ gives bounds, not assertions of convergence. No particular selected packet is asserted to be typical.

When $\ell$ is odd all runs have length one, including $\ell=1$. When $\ell$ is even the labels $1,2$ already give a joined grid on both axes. At $\ell=2$ all four triangles form one grid, with proportions $8/9$ and $7/9$ of the two sides in its large component, up to the stated errors. A single edge count would see only the sum of the four triangle areas.

### 3. Why the two indices agree on the full graph

On the respective windows the derivatives and the image of the first window are given by
$$
 \begin{split}
 \Phi'(p)&=-2\ell^3u/M\,(1+O(U/M)),\\
 \Psi'(q)&=2v/(\ell M)\,(1+O(U/M)),\\
 \rho(Q(p)-Q_*)&=\ell^2u+O(1+L).
 \end{split}                                                       \tag{9}
$$
These follow by expansion of (1); here $1/U=O(U/M)$. In particular the solution count in §1 follows by integration. The inverse images for (2) at a selected index lie within $O(H)$ of $p_b,Q(p_b)$ respectively and are wholly inside the enlarged windows.

Recall the following consequences of [the counting bound, §1][C] and [R, §3]. For an edge with smaller and larger endpoints $p',q'$ set
$$
 d=p'-M,\quad D'=Q(p')-q',\quad \mathcal D=dD',\quad
 t=\lfloor\mathcal D/q'\rfloor,\quad
 R=|q'-\ell'p'|
$$
with $\ell'$ the nearest integer to $q'/p'$. Then
$$
 M<p'<2M,\quad Q(p')/2<q'<Q(p'),\quad
             tR<d,\qquad t\ll \ell'+\sqrt d .
$$
If either endpoint is comparable with $M$ and the smaller one stays a fixed proportion above $M$, then $d\asymp M,\ \ell'\ll1$ and $D'\ll\sqrt M$ by $dD'<(t+1)q'$. In fact when just the **larger** endpoint is known comparable with $M$, the bound $Q(p')<2q'$ already forces $d\gg M$.

A column vertex is above $2M$ and hence cannot be the smaller endpoint. A row vertex is below $2M$ by at least a constant times $U$ and cannot be the larger endpoint either, since $Q(p')\ge 2M$ and $D'\ll\sqrt M$. In either case (9), or the inverse $Q$, now forces the other vertex into the opposite window. Thus $p'=p,q'=q$ and
$$
            q-\ell p=(1+o(1))\rho\ell g u_b,\qquad \ell'=\ell.
$$
Inverting here costs only a fixed factor since $d\asymp M$. It follows from $tR<d$ that $D'=O(H)$, including when $t=0$.

In these windows put $w=\ell uD'/M$. Whenever $|D'|\ll H$, not yet assuming an edge, expansion gives
$$
       \frac{gtR}p=w+O(M^{-1/10}),\qquad
        \Phi(p)-\Psi(q)=2w+O(M^{-1/10}).                            \tag{10}
$$
Indeed $R=\ell g u+O(H+1+L)$, $t=dD'/q+O(1)$, and for the second equality integrate $\Psi'$ from $q$ to $Q(p)$. The relative errors in the slopes are $O(U/M+H/U)$.

For an edge take $N=1+\lfloor\mathcal D/p\rfloor$, put $F=\mathcal D/p-N+1$ and define
$$
  z=\begin{cases}g(1-F)&\rho=1,\\gF-\ell&\rho=-1,\end{cases}
      \qquad A=\rho(\ell^2p+q+gN).
$$
The crucial integer $A$ is congruent to $i+j$ modulo $g$, as $\ell^2\equiv1$. The identity $gd/p=1-\rho\ell u/p$ gives
$$
     g\mathcal D/p=Q(p)-q-\rho wM/p,\qquad
     \Phi(p)-A=wM/p-z.
$$
Thus
$$
 \big(\Phi(p)-A,\Psi(q)-A\big)=(aw-z,(a-2)w-z)+O(M^{-1/10}).        \tag{11}
$$
In particular the additive $-1$ in (1) for the minus sign is not dropped.

For $D'>0$ the exact test is that the least nonnegative residues of $\mathcal D-mq$ modulo $p$ lie strictly between $M$ and $p$ for every $0\le m\le t$. Successive residues must then differ by $-\rho R$ as ordinary integers: the permitted arc has length $d<p/2$. Conversely checking the endpoints of the unwrapped progression suffices. As $gM/p=\ell+\rho\ell u/p$, these tests for the true fractional part $F$ are exactly
$$
 \begin{array}{ll}
    0<z<1-\ell u/p-gtR/p,&\rho=1,\\
    -\ell u/p<z<1-gtR/p,&\rho=-1 .
 \end{array}                                                       \tag{12}
$$
This uses [R, (5)], with the same elementary calculation as [R, (12)] but without omitting $t=0$. For an edge $(w,z)$ is therefore within $O(M^{-1/10})$ of the closed unit simplex $w,z\ge0,\ w+z\le1$. Its affine image in (11) is the closed triangle of (3).

Now put $b'=(A-i-j)/g$. By (11) the coordinates computed with $b'$ are, up to $O(M^{-1/10})$, in $[j-1,j+a]$ and $[i+a-2,i]$ respectively. These projections lie inside the intervals in (2) with fixed positive margins. Hence **both** endpoints have index $b'$ and it is the original packet index. This proves the necessary assertion in Theorem 1. It also proves the separation of the grids since different runs leave gaps of at least $1-a$ and $a$, respectively, between the corresponding unpadded projections.

Conversely start with two vertices of the same packet. Their positions within $O(H)$ of $p_b,Q(p_b)$ ensure $|D'|\ll H$. Take $A=gb+i+j$ and solve for $N$ in its definition. This is an integer; use $F=\mathcal D/p-N+1$ without yet claiming $0\le F<1$. The identities through (11) hold unchanged. If $(r,s)$ is farther than $\delta$ inside the triangle, the inverse linear map gives $w,z,1-w-z\gg\delta$. In particular $D'>0$ and $0<z<1$, which forces $0<F<1$. Hence $N$ was the true integer and (10) gives (12). This proves the converse.

### 4. Sampling and the two marginal laws

Apply [G, §3 (9)] with modulus $g$, separately at $P_*,Q_*$, with outer windows large fixed multiples of $U$. In that estimate the local scale at either centre $X$ is $(X/U)(\log X)^{-F_0}$, with $F_0$ as large and fixed as desired. Our exponent margins absorb the fixed ratios $X/M$: use $\epsilon/2$ there and the lower bound $X^{2/3-1/2000}$. Its error is $O(\mathcal E)$, also for the improved version by increasing $B$. We obtain for each label a nonnegative smoothed density $G_i$ or $G_j$ on its axis. It spreads mass $\nu\log X$ at each prime in the indicated class over distance $O(HP^{-F_0})$, has bounded supremum and satisfies
$$
              \int |G-1|^2\ll U\mathcal E^2
$$
on the relevant window. In this notation the argument of the density is the prime-axis variable, shifted back by the centre as necessary. By the upper sieve in the same section, undoing this smoothing on any interval costs $O(HP^{-F_0})$ in these mass units, by bounding the two endpoint neighborhoods.

On a row or column the absolute derivative of the inverse coordinate in (2) is respectively
$$
 \frac{M}{2\ell^3u_b}(1+O(\delta)),\qquad
 \frac{M}{2\ell u_b}(1+O(\delta)),
$$
by (9). Take $\Delta_b$ to be $\delta+P^{-F_0}$ plus the sum, over the finitely many rows and columns, of $H^{-1}\int |G-1|$ on their real prime-axis intervals. For the improved error take $F_0>D+2$; otherwise $F_0=3$ suffices. Intervals of the same label are disjoint over $b$, and $LH=U$. Cauchy–Schwarz proves (5) and the preceding estimates give the interval assertion, for arbitrary endpoint conventions.

All sides of $T_a$ have nonzero finite slope. Thus the error in a fixed horizontal or vertical section costs $O(\Delta)$ mass. The section length on the right at $r$ is
$$
 f_a(r)=\frac{2}{1+a}
     \begin{cases}
        1+r,&-1\le r\le0,\\
        1-r/a,&0<r\le a,\\
        0,&\text{otherwise}.
     \end{cases}                                                   \tag{13}
$$
Indeed its endpoints inside the projection are
$$
     -D_a-\gamma r,\quad\min(r,-\kappa r),\qquad
 D_a=\frac2{1+a},\quad \gamma=\frac{1-a}{1+a},\quad
                         \kappa=\frac{2-a}{a}.                     \tag{14}
$$
For the other section the length is $f_{1-a}(-s-1)$, by the symmetry $(r,s)\mapsto(-s-1,-r-1)$ taking $T_a$ to $T_{1-a}$. The area is one. Two applications of interval discrepancy, first to a section then to the tent (or to all its level sets), give edge mass $1+O(\Delta)$ per label pair. The two vertex masses in (4) follow by measuring their intervals.

On one row the degree divided by $n_q$ is $\sum_j f_a(x-j)+O(\Delta)$. For one run of $m$ column labels, in units of the peak $D_a$, the first rising edge has length one and the last fall has length $a$. Together they give constant density $1+a$ between zero and one. Between successive peaks the sum falls linearly from $1$ to $a$ over length $a$, then rises linearly back to $1$ over length $1-a$. This gives extra density $(m-1)/(1-a)$ above $a$. Different runs have separated supports. Outside them there are no neighbors except in the padded strips, while at distance at least a sufficiently large multiple of $\Delta$ inside the supports the section count is positive. This proves (8) including its atom, since the row mass is $g+O(\Delta)$ and all the level sets use boundedly many intervals. Reflection and reversal of the labels give the column law.

### 5. Connectivity and distances

In a single label pair keep both projections after trimming $K\Delta$ from each end, with $K$ a sufficiently large constant. We verify that these kept vertices are connected using only kept vertices, with diameter $O(\log(1/\Delta))$. Interval discrepancy guarantees a vertex in every interval of length $K_0\Delta$ lying on the corresponding axis for a fixed $K_0$.

First, compact subintervals of the two open projections are joined in boundedly many steps, allowing intermediate vertices elsewhere in the trimmed projections. Indeed, around each lift of a projected point choose an open axis-parallel rectangle with closure inside the triangle. Finitely many suffice to cover the desired compact intervals by their projections. Join these rectangles to a common one by finite chains of overlapping such rectangles, possible by convexity and compactness of each joining segment. For small enough $\Delta$ each rectangle gives a complete bipartite graph and each consecutive overlap has vertices on both axes. All the rectangles are fixed at positive distances from the projection endpoints.

For $r$ near $-1$ the possible $s$ lie on the two sides of $-1$, extending distances $\gamma(1+r)$ and $1+r$. Thus a kept vertex there can reach a fixed interior portion of the opposite projection. Similarly for $s$ near zero use the reflection of §4. The remaining two extremes meet at the tip. With
$$
                          z_1=a-r,\qquad z_2=s+2-a
$$
the triangle near the tip has precisely the inequalities
$$
                    \gamma z_1<z_2<\kappa z_1,\qquad
                              0<\gamma<1<\kappa .                  \tag{15}
$$
Fix $1<\lambda<\min(\kappa,1/\gamma)$. From either side with $K\Delta\le z_i$ sufficiently small one may choose the next vertex within $K_0\Delta$ of distance $\lambda z_i$ on the other side. Taking $K$ large ensures the pair is farther than $\delta$ inside the triangle and increases the distance by a factor at least $(1+\lambda)/2$. Stop at a small fixed distance, so the first argument applies. This proves the assertion for a label pair.

For fixed $i$ the trimmed row projections for consecutive $j$ overlap by $a-2K\Delta$; for fixed $j$ the trimmed column projections for consecutive $i$ overlap by $1-a-2K\Delta$. Each overlap contains vertices. Taking the union inside a grid now gives the asserted connected core with its upper diameter bound. Only $O(\Delta)$ mass on either side was excluded, also costing $O(\Delta)$ edge mass. This proves (6) and uniqueness in the stated sense.

For the lower bound take $i=\min I,\ j=\max J$. On each of the two axes sufficiently near their common tip, an edge must still use this same label pair. Indeed the other projected intervals end a fixed distance short of this tip or belong to other grids. The necessary version of (15) gives
$$
            |z_{\rm next}|\le C_1(|z_{\rm current}|+\delta)
$$
there. This works also for vertices in the padded strips. A core vertex at distance in $[K\Delta,2K\Delta]$ exists by discrepancy. Reaching any fixed interior portion requires $\gg\log(1/\Delta)$ steps, even permitting every edge of the full graph.

### 6. Matchings

Suppose $\ell\ge2$. In each row keep all vertices of its trimmed projections as above and assign each one to a single column label for which the trimmed row projection contains it. It suffices to match these assigned vertices to distinct column vertices. For a row label $i$ assigned to column $j$, use $r=x-j$ and split at $r=0$. We seek neighbors close to, but below, the upper endpoint of (14). As a function of $r$ this endpoint has absolute slope $1$ on the first piece and $\kappa$ on the second.

In every column divide the vertices, in increasing coordinate order, into four colors by a periodic word. They correspond to the parity of $i$ and the two slope pieces. For each parity choose rational proportions $w_1,w_2$ summing to $1/2$ with
$$
                  \ell^2w_1>1,\qquad \ell^2w_2>1/\kappa.
$$
This is possible since $2(1+1/\kappa)=4/(2-a)<\ell^2$. Each color still has interval masses its proportion times length plus $O(\Delta)$, since $1/n_q\ll\delta$.

For each assigned vertex set $Y=i+\min(r,-\kappa r)$, and allow all vertices of its color in
$$
                     [Y-2K_1\Delta,\ Y-K_1\Delta].
$$
Choose $K_1$ sufficiently large, then increase $K$ accordingly. By (13)–(14) and trimming these are genuine neighbors. Different $i$ of the same parity in this column cannot compete, since their projections are separated by at least $a$. For a fixed color and fixed $i,j$, take any subset of requests and group the allowed intervals by connected components of their union. In a component where the $Y$'s span length $b_0$, the requests number at most
$$
       n_p(b_0/\sigma+O(\Delta)),\qquad \sigma\in\{1,\kappa\}.
$$
Available vertices number at least $n_q(w_s(b_0+K_1\Delta)-O(\Delta))$ with the corresponding proportion. Since $n_q/n_p\to\ell^2$, the choice of proportions and $K_1$ gives Hall's inequality on summing these disjoint components. This proves the claim.

If $\ell=1$, there is one label on each side, $n_p=n_q$, and in coordinates $r,t=-s-1$ the tests are
$$
              r+t>-1,\qquad 3r-t<1,\qquad 3t-r<1.
$$
On $[-1+K\Delta,0)$ pair vertices by opposite order on the two sides, and on $[0,1/2-K\Delta]$ by the same increasing order. Use only as many as the smaller count on each corresponding interval. Discrepancy gives $r+t=-1+K\Delta+O(\Delta)$ on the first interval, and $r-t=O(\Delta)$ on the second, with error constants independent of $K$. For sufficiently large $K$ all inequalities have the needed margin, and only $O(\Delta)$ mass is missed on either side.

### 7. Why mixing labels cannot improve the best biclique

First take just one label pair. If the row extremes are $l,l+b_0$ in the $r$ coordinate, all column coordinates of a biclique span at most
$$
       D_a+\gamma l+\min(l,-\kappa(l+b_0))+O(\delta).
$$
The maximum of the main expression occurs at $l=-(2-a)b_0/2$. Thus by discrepancy the normalized size product is at most
$$
             b_0D_a\big(1-(2-a)b_0/2\big)+O(\Delta)
                \ \le\ \frac1{(1+a)(2-a)}+O(\Delta).
$$
Equality to the stated accuracy is obtained at $b_0=1/(2-a)$, $l=-1/2$, using the entire common column interval of (14) with its ends moved in by a sufficiently large multiple of $\delta$.

Now consider a biclique with more than one column label. No three are possible, since the row projections for columns two apart are disjoint. The two labels must be consecutive, say $j,j+1$. Likewise there are at most two row labels. For any participating row use $r=x-j$; then $-O(\delta)\le r\le a+O(\delta)$. If there are two rows $i,i+1$ as well, every vertex in column $j+1$ has $y-i\ge a-1-O(\delta)$ by adjacency to row $i+1$. Adjacency of row $i$ to that column requires $y-i\le r-1+O(\delta)\le a-1+O(\delta)$. Thus that entire column of the biclique has mass $O(\Delta)$; also all the vertices of row $i$ have $r=a+O(\delta)$. But now applying the lower bound in (14) to row $i+1$ and column $j$ gives $y-i\ge1-D_a-\gamma a-O(\delta)=a-1-O(\delta)$, while adjacency to the almost extreme row $i$ forces $y-i\le a-2+O(\delta)$ by the upper bound in (14). This is impossible for large $M$.

For just one row, with extremes $l,l+b_0$ as before, (14) applied to $r$ and $r-1$ gives the sum of the two column spans at most
$$
     D_a-\kappa b_0+(D_a+\gamma-\kappa)l+O(\delta)
                   \le D_a-\kappa b_0+O(\delta),
$$
since $D_a+\gamma-\kappa<0$. The normalized size product is bounded by
$$
             \frac{D_a^2}{4\kappa}+O(\Delta)
        =\frac{a}{1+a}\cdot\frac{1}{(1+a)(2-a)}+O(\Delta).
$$
For two rows and a single column the reflected coordinates of §4 give the same bound with $a$ replaced by $1-a$. Both are strictly below the single-label optimum. This proves (7). $\square$

[C]: counting-two-prime-primitive-weird-numbers.md
[G]: the-prime-partner-graph.md
[R]: all-resonances-of-a-primitive-weird-pair.md
