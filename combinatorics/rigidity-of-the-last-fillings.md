# Rigidity of the last triangular fillings
## Pathwise agreement under sparse branching or sparse reuse

*Research manuscript · 12 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 把所有三角圈放在同一个随机复形过程里。有的填盘可以折叠，反复用同一张三角面；有的连一条边也不许重用。本文给出两种稀疏折叠限制，在这些限制下，最慢的一批圈在整个时间段上的两种最小面积都与不许重边时完全相同。即使某个圈只在一个瞬间进入这批，结论也追溯到整条轨迹。关键是估计条件概率：已经知道某个圈缺少便宜填盘，不能再把一张竞争图里所有局部替换的机会当成独立。我们把一次替换的面强行放进去，计数它能触发多少原先被禁止的盘。

## 1. A common trajectory

All random complexes in this paper use one set of independent uniform face times in $[0,1]$, with the complete graph on $[n]$ present throughout. Put
$$
 \begin{gathered}
 L=\log n,\quad \Gamma=256/27,\quad \rho=1/\Gamma,\quad
 c_*=\sqrt\rho,\qquad B=(295/729)c_*,\\
 p(w)=c_*n^{-1/2}\exp\{(B+w)/(2\sqrt n)\},\qquad
 b_k=\rho^k\,\frac{6(4k+1)!}{k!(3k+3)!},\\
 \theta=27/64,\qquad \kappa=37/64,\qquad
 \Psi_w(K)=\theta p(w)\sum_{k=0}^K b_k e^{wk/\sqrt n}.
 \end{gathered}                                                     \tag{1}
$$
At $p(w)$ consider fillings of an unordered three-cycle $T$, with its names in one fixed order. A diagram is a simplicial triangulated disc with that boundary, with arbitrary names from $[n]$ at interior vertices. Each triangle must map onto a triangle present at the stated time. Allow the one-triangle disc. Use
$$
 k=\#\{\text{interior positions}\},\qquad
 f=\#\{\text{distinct image triangles}\}.
$$
The two prices to be minimized are $k$ and $(f-1)/2$, respectively. The second price can be half-integral; interpolate (1) linearly and allow value infinity for an empty minimum.

For an **edge-injective** diagram different edges have different unordered images. Its two prices agree. Write $K_T(w)$ for their common minimum over such diagrams. We allow the following larger family:
$$
 \boxed{\quad u\le n^{1/200}\qquad\text{or}\qquad s\le n^\delta.\quad}  \tag{2}
$$
Here $u$ counts edges in at least three distinct triangles of the simplicial image after adjoining the exterior triangle $T$ as cap; $s$ counts the image faces used at least twice by the diagram, without the cap. There is no bound on individual face multiplicities or edge degrees. These are different allowances: in particular all face-injective diagrams satisfy the second one. Edge injectivity implies both (including when a cap is already present). A *permitted rule* chooses any family between the edge-injective family and (2), and either price. It may depend on the circuit, time and entire realization. Denote its minimum by $D_T(w)$.

**Theorem 1.** Given $0<\epsilon<1/2$, there exist $\eta,\delta>0$ such that for every fixed $C>0$ the following hold with probability tending to one, simultaneously for the entire interval
$$
                           I=[n^{-\eta},C]
$$
and all permitted rules.

* All $K_T(w)$ are finite. For all but at most $n^{5/2+\epsilon}$ circuits, $D_T(w)=K_T(w)$ for **every** $w\in I$.
* For every circuit with
$$
                 \sup_{v\in I}\Psi_v(K_T(v))\ge(5/2+\epsilon)L,        \tag{3}
$$
we have $D_T(w)=K_T(w)$ throughout $I$. This also describes exactly the same set of circuits if $D_T$ replaces $K_T$ in (3).
* At each $w\in I$ the largest $\lfloor n^{1/2-2\epsilon/3}\rfloor$ prices, including their circuit identities and **all** ties at the cutoff, agree for both models.

For the third assertion we will use the second with the smaller tolerance $\epsilon/3$. Equivalently there is agreement of the top $n^{1/2-o(1)}$ ranks in the sense of any fixed exponent below $1/2$, with the width parameter chosen accordingly.

In particular the last-circuit Poisson window [M, Theorem 1][M], the sweep law [S, Theorem 1][S] and the two process laws [T, Theorems 1–2][T] are unchanged when these prices replace the edge-injective one. Use the intersection of their parameter ranges with $I$, or shrink the width exponent to accommodate fixed local horizons. In the latter results use measurable choices and actual paths with the stated regularity. For example, for any deterministic $w\in I$ and any threshold $H$ with $\Psi_w(H)=3L+\xi+o(1)$,
$$
 \#\{T:D_T(w)>H\}\ \Longrightarrow\
                         {\rm Poisson}(e^{-\xi-\kappa}/6).
$$
The simultaneous path assertion is stronger than the fixed-boundary, fixed-$w$ equalities in [B] and [P]. It does **not** address all continuous fillings.

We use the following ingredients from the companion papers. The disc count before assignment of names is $b_k\Gamma^k$ by [Luria–Peled, Theorem 2.1][LP] after dividing by $k!$. The corrected weights, proper three-cycle tests, two-colour count and ordered estimates are those of [M]. The cut of a normalized branching image, including the projective-plane case, is from [B]. The reduction of a small number of reusable faces to this branch allowance at bounded sizes uses [N] and [P]. All cited manuscripts are linked at the end.

## 2. Small patches forced into the process

Choose $a>0$ sufficiently small as in [M, §2][M], let $\eta=a/100$, and put $J=\lceil n^a\rceil$. Decrease $a$ throughout as necessary. All $O(a)$ losses in exponents below have absolute coefficients and arise from fixed polynomial costs. In particular we can take $a$ arbitrarily small relative to $\epsilon$. For the rest of the proof let $w\in I$, $p=p(w)$ and
$$
               1\le\Psi_w(K)\le C_1 L
$$
for a fixed constant $C_1$. We repeatedly use [M, (2)–(4)][M]:
$$
 \sqrt n\le K\le n^{1/2+2\eta},\quad
 wK/\sqrt n=\tfrac54 L+\tfrac32\log(1/w)+O_{C,C_1}(\log L),\qquad
 \sum_{k<K/2} p b_k e^{wk/\sqrt n}=O(n^{-1/3}).                     \tag{4}
$$
The power in the last bound follows from the integral estimate there, separating the initial range $k\le\sqrt n/w$. The price step is $O_C(L/\sqrt n)$.

A **proper cell** is a disc cut off away from the exterior by a three-cycle other than the exterior. An embedded **primitive frame** of size $i$ is a disc of size $i\ge1$ with a marked face removed, all names distinct, and no three-cycle other than the marked and exterior circuits separating the two open faces on restoring both. It requires $2i$ faces. The class $\mathcal P$ on fixed circuits with a forbidden set $W_0$ containing their names means the positive-size edge-injective diagrams of size at most $K$, with no internal name in $W_0$ and all proper cells of size at most $K^{4/5}$. We allow $|W_0|=O(J)$.

**Lemma 2 (forced faces).** Set all faces in a prescribed list $F$ to time zero, keeping all other times independent. At a given $T$ consider the probability of an edge-injective diagram, present by $p$, of size at most $K$, **using at least one face of $F$**.

1. If $F$ is an embedded triangular disc of size at most $J$ using no name of $T$, the probability is $O(n^{-3/2})$. There are no other restrictions on this competing diagram.
2. If $F$ is the required list of an embedded primitive frame of size at most $J$ at a prescribed circuit (possibly $T$), with interior names outside $W_0$, and the competitor must be in $\mathcal P$, the probability is $O(n^{-1/4})$.

The constants are uniform in the named patch. In the second case include the frame's outside names in $W_0$.

**Proof.** Neither case permits the bare triangle of $T$ as a shared face. Take the first witness in the order of [M, §2][M]: size, sum of rationally independent costs on interior names, then deterministic tie-breaking. Protect one shared face, chosen by a fixed rule on each candidate. A cheaper embedded replacement in a positive proper cell of size at most $J$ with fresh internal names off the diagram, $F$ and $W_0$ is forbidden unless it destroys the protected face. We ignore cells containing that face and any cells with bare test in $F$. There are $O(J)$ such cells by nesting and uniqueness of boundary triples. All other tests involve only unexposed faces. They preserve the proper-cell cutoff if imposed. By [M, Lemma 2][M], conditional on occurrence of the witness's required faces, the additional cost is at most
$$
                     \exp\{-Bk/\sqrt n+O(n^{-a/2})\}                 \tag{5}
$$
for $k\ge n^{1/8}$ off the exceptional scores, and this bound is harmless for smaller sizes by increasing the error constant. The exceptional raw contribution is smaller than any power of $n^{-1}$: the unrestricted raw sum at that size has factor $e^{O_C(n^{2\eta})}$, conditioning on $F$ costs at most $p^{-O(J)}$, and the exceptional fraction is at most $\exp(-k n^{-6a})$. This argument charges the absence of tests for a candidate; it does not condition the unrestricted score law on a particular intersection.

Take a nonempty set of $s$ shared faces in $F$, using $v$ names of which $t$ lie on $T$. On the competitor's capped sphere colour those faces red. If the frame and competitor have the same outside circuit, colour the cap red too and call this the **same** case. Otherwise the cap is white and we call it the **other** case, including part 1. Put
$$
                       \alpha=v-t-s/2.
$$
In the other case $t\le2$ and $v-s/2\ge5/2$: the embedded subset is planar with nonzero binary boundary of at least three edges, so use the planar edge bound. In the same case $\alpha\ge0$, with equality only for the entire frame. Indeed in the original disc of the frame take the shared faces and all three boundary edges. The omitted-disc proof of [W, Lemma 4][W] gives vertex count minus half the shared face count at least three. Equality makes the omitted faces a single three-sided cell containing the removed face; by primitivity and nonempty sharing it must be that face alone.

Count red positions on the competitor, including the red cap when used, and write this number as $v'=v+q$ in the other case and $v'=v+3-t+q$ in the same case. Thus $q\ge0$ measures splitting. Put $\alpha'=\alpha+q$. There is at least one white face: when the cap is red, the red list in the frame sphere omits the hole and is not a binary cycle. Its named boundary equals the competitor's red boundary by edge injectivity.

Split the white faces at vertex fans, retaining their side gluings. Write $b$ for the number of interface edges, $r$ for the number of white boundary circles, $g$ for the number of white pieces, and $\ell=r-g$. We have $r\ge1$, $b\ge3r$ and
$$
 \begin{array}{ll}
        2\alpha'=-1+b-2r+4\ell &\text{same},\\
        2(\alpha'+t)=4+b-2r+4\ell &\text{other}
 \end{array}                                                        \tag{6}
$$
by [M, (12)][M]. In particular $b=O(1+\alpha')$, $\ell\le\alpha'/2$ in both cases. The entire interface is specified by listing $b$ edges among $O(J)$ in the known patch, including its cap in the same case. The mod-two boundary determines the subset: the full patch in use is contained in a sphere with one face missing. This avoids an exponential cost in $s$. Pair the boundary half-edges into walks and group these into pieces. All these choices, including the integer parameters up to the position splittings but not the white sizes, cost at most
$$
                              (C_2J)^{O(1+\alpha')}.
$$
For instance $q=O(J)$ from the number of red face corners, and at most $O(b)$ indices among $O(J)$ possibilities specify the walks and groupings. One need not specify the red lift: the completed named faces with their cap recover the diagram, by splitting the circular components of each link as in [M, §1][M].

Write $z_i$ for the interior sizes of the split white pieces, $o=\sum z_i=k+3-v'$. By coning the boundaries and rooting each sphere on a specified cone face, [M, (13)][M] gives the upper count
$$
                  C_3^b K^\ell \Gamma^o\prod_i(1+z_i)^{-5/2}.       \tag{7}
$$
Only the extra rims require marks costing $O(K)$ each, since we already paid for all pairings and groupings. For a vector $(z_i)$ there is just one $k$. In the other case pay a factor $O(K)$ to mark the white cap and prescribe the $3-t$ names missing from red. The latter saves $n^{3-t}$ of the $n^o$ name choices. For $t=2$ we can use $O(b^2)$ instead of $O(K)$: this is necessarily part 2, and both named positions on the cap must be the ones used in red by the prohibition on interior hits. They therefore occur on white rims. A pair of rim visits specifies at most one edge in a white piece, with at most two sides. This is an upper bound even when several visits represent the same old vertex.

Combining the naming and exponential factors of (7), the conditional face cost $p^{2k+1-s}$ and (5), we get, apart from the cap placement and factors $C_4^{1+\alpha'}$,
$$
                      n^{-1/2-\alpha'} e^{wo/\sqrt n}.
$$
Indeed $k-o=v'-3=O(J)$ and $s=O(J)$, so bounded tilts on this discrepancy cost $1+o(1)$. Sum the polynomial weights at each $o$: they are bounded by $C_5^g(1+o)^{-5/2}$ by selecting a largest term and summing the others freely. Here $o\le K+3$. By (1), (4), the remaining sum with $n^{-1/2} e^{wo/\sqrt n}$ is $O(L)$.

Unless $\alpha'=0$, we have now paid
$$
             O(L)\,n^{-\alpha'+O(a)(1+\alpha')}K^{\alpha'/2}
                \begin{cases}
                   O(K)&\text{other, }t\le1,\\
                   1&\text{otherwise}.
                \end{cases}                                         \tag{8}
$$
For $t=0$ in the other case, use also the sharper $\ell\le(\alpha'-5/2)/2$ from (6) in place of $\alpha'/2$. Thus $\alpha'\ge5/2$ gives part 1, including summation along the half-integer grid. In the other case with $t=1$ we have $\alpha'\ge3/2$; all remaining positive defects have $\alpha'\ge1/2$. These give part 2 as claimed, again by a geometric sum.

At $\alpha'=0$ the entire frame plus its cap occurs without splitting. In the competing sphere it is a sphere minus a face. Its complement is a proper cell with at least $k-J$ internal vertices. Hence $k<K/2$ by the cutoff on $\mathcal P$. The sum over $o$ then uses the small side of (4), absorbing the $n^{O(a)}$ overhead. This proves the lemma. $\square$

## 3. How many circuits are still delayed?

For fixed $m$ and distinct prescribed circuits $T_1,\ldots,T_m$ we need the quantitative estimate
$$
 \Pr\big(K_{T_i}(w)>K,\ 1\le i\le m\big)
              =e^{-m(\Psi_w(K)+\kappa)}(1+O_m(n^{-c})),               \tag{9}
$$
for some $c>0$, uniformly when $L\le\Psi_w(K)\le C_1 L$. We explain the strengthening of [M, §§4–8][M], where the relative error was $o(1)$. In particular one cannot simply use a constant-order truncation of the frame distribution to get a power error.

For the lower bound [M, (6)–(7)][M] already gives the power error. The complement cutoff there is $N_0=\lceil n^{1/10}\rceil$: the shape discrepancy costs $O(L N_0^{-1/2})$, the price errors cost $O(L(n^{-a/2}+p(N_0+J)))$, and (4) controls the earlier sizes. The frame price from sizes below $N_0$ is at most $\kappa+O_C(N_0/\sqrt n)$ by the raw sum; moving from sums to products by Harris costs $O_m(L^2/n)$ in the logarithm by the individual bounds there. Small discs have raw total probability $O(p)$.

For the upper bound order $\mathcal P$ **before** all embedded primitive frames of sizes up to $J$ on the same circuits, still avoiding $W_0$ internally, initially taking $W_0$ to consist of the prescribed names. As in [M, (9)][M], the upper bound on avoidance is the exponential of minus the sum of occurrence probabilities times the respective conditional probabilities of avoiding earlier neighbours. Neighbours share a required face. The $\mathcal P$ part contributes at least
$$
                             m\Psi_w(K)-O_m(n^{-c}).
$$
This is the no-frame estimate from [M, (10)–(11), §7][M]. To specify the uniformity: good first samples have proportion $\theta+O(n^{-c'})$ on $[K/2,K]$, and their conditional cost (10) there has error $O(n^{-a/2})$ in the logarithm. The earliest shared-face competitor costs a further relative $O(n^{-c'})$ by (11) there. The missing sizes are covered by (4). These estimates continue to hold with $|W_0|=O_m(J)$: first samples lose $O_m(KJ/n)$ by the extra forbidden names, replacement tests still exclude only $O_m(K)$ names, and the upper counts of competitor completions need only the original prohibition of internal uses of prescribed names. The good-sample and competitor estimates apply to positive sizes, which are all we use.

The frame price on each boundary is
$$
 \sum_{i=1}^J r_i (n-|W_0|)_i p^{2i}
                   =\kappa+O_m(J^{-1/2}+J^2/n+J/\sqrt n).
$$
Here $(z)_i$ is a falling factorial, and the shape counts satisfy $\sum r_i\rho^i=\kappa$, $r_i\rho^i=O(i^{-3/2})$ by [M, §4][M]. Conditional on a frame, the probability of an earlier neighbouring disc from $\mathcal P$ is $O(n^{-1/4})$ by Lemma 2. Distinct frames sharing required faces have total joint weight $O_m(n^{-1/3})$. Indeed for $v$ common vertices, $t$ common prescribed ones and $s'>0$ shared required faces, $d'=v-t-s'/2\ge1/2$. For $t\le2$ this is the planar bound, and for $t=3$ equality to zero would force both entire frames by the omitted-disc argument in Lemma 2. The common face list plus the exterior circuit recovers the missing triangle by mod-two boundary. To count patterns, restore both removed faces. The intersection value $v-\#\{\text{common restored faces, including ordinary ones}\}/2$ is at most $d'+t$. By [W, Lemma 4][W], with the holes marked, the number at a given required union size $f'$ costs at most $\Gamma^{f'/2}(C_6 J)^{O(1+d')}$. Restoration changes the union size by at most two. The same bound holds if the two restored discs are identical, by counting just one. Assigning names and charging $p^{f'}$ gives $n^{-d'}(C_7J)^{O(1+d')}$, since $6-t$ union names are prescribed. Summing over sizes and half-integer defects proves the claim.

This yields the required upper bound on absence of both families with power error. If any one frame occurs but the original fillings are all absent, add the frame names to $W_0$ and apply the no-frame bound to $\mathcal P$ at the $m$ original circuits and the new hole, using budget $K-J$. The hole has at least one new name and any such filling there would glue into the frame. Conditioning on frame occurrence cannot increase the joint avoidance by Harris. Since $\Psi_w(K-J)=\Psi_w(K)+O_C(JL/\sqrt n)$, the resulting term is $O_m(e^{-(m+1)\Psi_w(K)})$ after summing frame probabilities. This proves (9) by $L\le\Psi_w(K)$.

## 4. The cost of a sparse branching competitor

Use
$$
             w_1\le w_2,\qquad v\in I,\qquad w_1,w_2\in I .
$$
There is **no** ordering constraint on $v$ relative to these two times. Write $p_i=p(w_i)$, and suppose $1\le\Psi_{w_2}(K)\le C_1 L$. Fix one circuit $T$. Let $A$ be either the certain event or
$$
             A=\{K_T(v)>H\},\qquad 1\le\Psi_v(H)\le C_1 L.
$$
At any time consider the winner under the allowance $u\le n^{1/200}$ alone. For this choice minimize $f$, then the sum of rationally independent costs on vertices of the **link-separated capped image**, then $k$, as in [B, §5][B]. A winner is defined only when the minimum is finite; ties may be broken deterministically. When $T$ is present its one-face winner needs no discussion. Let $D$ be the event that somewhere in $[w_1,w_2]$ there is a winner with $u>0$ and $f\le 2K+1$.

**Proposition 3.** For an absolute constant $C_8$ we have
$$
             \Pr(D\cap A)\le \Pr(A)\ n^{-1/2+C_8 a+o(1)}.            \tag{10}
$$
The estimate holds also at a single time. We will not incur a cost proportional to the number of births in the interval.

### 4.1. The record bound

Recall the notation and results of [B, §§2–5][B]. Separating the vertex links gives a complex $Y$ with unchanged edges and triangles, containing the cap and having no edge of degree less than two. For a winner considered in $D$, put
$$
 d=(f+5)/2-\#V(Y),\qquad b=\sum_e(\deg_Y(e)-2).
$$
Then $d\ge1$ on the half-integer grid and $0<u\le b\le18d$. If $b=0$ the winner is edge-injective. The cut along the branch edges with private midpoints and a cone on each rim gives sphere or projective-plane pieces with total original boundary length $P\le3b$. A piece with $2m_i$ faces after this operation is counted by its unrooted mass with appropriate markings, and
$$
                          2\sum m_i=f+1+3P.
$$
A disc piece in the terminology here is a sphere with one rim before putting in the cone. All these properties are deterministic consequences of minimization at the time the winner exists.

For fixed $d,b,u$ and $M\le f<2M$ dyadic, the record sum with presence by $p_2$ is bounded before any rejection tests by [B, (9)][B]:
$$
 C_9^b u^P M n^{-1/2-d}
 \begin{cases}
        M^{-3/2}&\text{all pieces discs},\\
        (C_9(1+M/d))^{d-2}&\text{otherwise }(d\ge2),
 \end{cases}
 \quad\times\ \sup_f e^{(B+w_2) f/(2\sqrt n)}.                      \tag{11}
$$
One may bound the test term together with this supremum over the sizes in use. In particular the polynomial factors have paid already for summing the sizes. To count also with $A$, multiply (11) by $\Pr(A)$ by Harris even without a rejection estimate.

We have $u^P\le n^{0.27d}$, and $u^P=O_d(1)$ for bounded $d$. For $d>n^{4\eta}$, the power saving even in the second line of (11) is at least $n^{-0.2d}$ up to absolute exponential factors, using $M\le 2K+1$. It absorbs the tilt $e^{O_C(n^{2\eta})}$ and all polynomial overheads. For $f<\sqrt n$ we need no tests since the tilt is bounded. From now on take
$$
                    d\le n^{4\eta},\qquad \sqrt n\le f\le2K+1.
$$

### 4.2. Enough improving tests

We give the quantitative detail because the fixed-tolerance estimate of [B, (11)][B] is insufficient here. On each piece use the cells and scores of [B, §4][B]: disc sides of three-cycles, using an independent uniform auxiliary ordered face for the spherical pieces to specify the side away from it, excluding its circuit. The score on a cell of size $1\le j\le J$ is
$$
                \sum_{i=0}^{j-1}b_i+b_j U ,
$$
where $U$ is the probability that $j$ independent uniform costs give a smaller total than its interior. The following two estimates are under the unrestricted mass and independent naming experiment, **before** discarding incompatible shapes or markings. On a piece of size $m=m_i\ge 2n^{1/8}$ they fail with probability at most $\exp(-m n^{-6a}/3)$ and $\exp(-c n^a)$, respectively:
$$
   \left|\text{sum of scores}-(B/c_*)m\right|\le 3m n^{-a},
                 \qquad \max\deg\le n^a.                             \tag{12}
$$
On a sphere the first follows from [M, Lemma 2][M] at size $m-1$. For a projective plane use [B, §4][B]: if $U$ is replaced by $1/2$ the generating function in the exponential tilt $t$ on the deterministic scores is $\mathcal A_1(zP_t(z)^2)$, with $\mathcal A_1$ the projective-plane mass series and $P_t$ exactly the disc polynomial of [M, Lemma 2][M]. At $t=\pm n^{-3a}$ the latter proof gives the increasing inner argument up to $r$ satisfying
$$
          rP_t(r)^2=\rho,\qquad
      -\log(r/\rho)=t(B/c_*+O(J^{-3/2}))+O(t^2).
$$
The outer series is finite at $\rho$ by [B, (7)][B]. The positive-axis singularity argument there bounds the tilted coefficient by $O(r^{-m})$. The polynomial lower mass in that same estimate absorbs the prefactor in the exponential Markov bound, giving $\exp(-\Omega(m n^{-4a}))$ for error $m n^{-a}$. Change of one name affects at most $J$ cell interiors by nesting, and the mean tie error per cell is $O(J/n)$. Bounded differences as in [M] finish the estimate. For clarity, there are $O(m)$ cells by bounded degeneracy, valid also on the projective plane by the spherical double cover.

For the second estimate the single-centre ring insertion of [B, Lemma 4][B] suffices on both surfaces. At degree $d'>n^a$ choose $\lfloor d'/100\rfloor$ breaks on its link and insert the ring there. The $100^{\lfloor d'/100\rfloor}$ or more choices are recoverable given the centre; each additional vertex costs exponential growth $\Gamma<100$ with polynomial overhead by [B, (7)][B]. This gives the second error in (12), since $m$ is polynomial in $n$.

The experiment can be used inside (11) exactly as in [B, §6][B]. Conditional on shapes, the marking count was bounded uniformly, including cap choices. Fill out the free name experiment with independent dummy names at overwritten and prescribed positions; no cell touching these positions will be used. For each marking the completed name experiment has the same independent law. The auxiliary root can be averaged since every choice gives legitimate tests. Also except at probability $\exp(-\Omega(n^a))$ under this unrestricted law, at most $n^a$ free positions have names on $T$ by the binomial tail. Union over the $O(n^{4\eta})$ pieces in (12) is harmless. The exceptional fractions times even the raw tilt are smaller than any inverse power; they can be charged with $\Pr(A)$ as in §4.1.

Ignore pieces of size below $2n^{1/8}$. They cost $O(n^{1/8+4\eta})$ in size and score. On the others discard cells meeting any cone point, cone neighbour, auxiliary root position, actual cap position or position named on $T$, even on the cell boundary. There are $O(P+n^a)$ such positions. A degree-$d'$ vertex is on at most $2Jd'$ cell boundaries by nesting on each side of an edge; it is internal to at most $J$ scored cells. The additional loss is $O(n^{3a})$. Thus the sum retained is at least
$$
                          (B/c_*) f/2-O(f n^{-a}).
$$
At these cells take all cheaper embedded replacements with interior names off $Y$ and $T$, of size at most the old cell size. The bare alternative is included. By the image replacement in [B, §6][B], each preserves the branch allowance and strictly improves the prescribed order. The subdisc in $Y$ is tested once, **not** separately at every preimage. The test triangles are unexposed, with different cells having different boundary name triples. All vertices of each test avoid $T$. Since a winner at any time of our interval must reject them by $p_1$, their total price at that one time is at least
$$
                         B f/(2\sqrt n)-O(n^{-a/2}).                  \tag{13}
$$
Indeed the fresh-name loss before any cost restriction is $O(J(f+J)/n)$, and the tilt over a replacement is $1+O_C(J/\sqrt n)$. The ordered joint sum over distinct tests sharing faces is at most $n^{-1/3}$ by the proof of [M, Lemma 2(iii)][M], since we use $O(K)$ boundaries and a common forbidden set of $O(K)$ names.

### 4.3. Conditioning on a missing disc

Given a record, denote by $U$ the event that all tests from §4.2 fail at $p_1$. The event $A\cap U$ is decreasing in face availability, so its conditional probability given the whole record present by $p_2$ is at most $\Pr(A\cap U)$. The times in this last probability are **unconditioned**. We cannot simply multiply the two probabilities; the Harris bound between them is in the wrong direction.

Write the test events in any order as $E_i$, with $F_i$ their face sets. Starting with independent uniform times, multiply those in $F_i$ by $p_1$. This gives exactly the conditional product law given $E_i$. Let $A_i$ be $A$ together with failure of all preceding tests. When the original times satisfy $A_i$, the changed times still do unless one of the following happens:

* some earlier test sharing a face with $F_i$ becomes possible;
* a disc violating $A$ becomes possible, using at least one member of $F_i$.

Upper bound each exception by setting all times in $F_i$ to zero. These upper events, depending just on the other times, are increasing in availability, so their probabilities given $A_i$ are at most the unconditional probabilities by Harris. For the first, a union bound gives $\sum_{j<i:F_i\cap F_j\ne\varnothing}\Pr(E_j\mid E_i)$, since the test deadline is common. For the second use Lemma 2(1) with the budget and time defining $A$. Consequently, whenever $\Pr(A_i)>0$,
$$
 \Pr(E_i\mid A_i)=\Pr(E_i)\frac{\Pr(A_i\mid E_i)}{\Pr(A_i)}
 \ \ge\ \Pr(E_i)\left(
    1-O(n^{-3/2})-\sum_{j<i:F_i\cap F_j\ne\varnothing}\Pr(E_j\mid E_i)
                         \right).
$$
This comparison uses no ordering of the two deadlines in $A$ and $E_i$. Multiply the resulting avoidance bounds, using (13) and its joint sum. The total test price is $O_C(K/\sqrt n)$, so
$$
                 \Pr(A\cap U)\le
              \Pr(A)\exp\{-B f/(2\sqrt n)+O(n^{-a/2})\}.             \tag{14}
$$
Zero-probability branches of the conditioning give the same upper bound.

Together with (11) this leaves at most the factor
$$
              \sup_{f\le2K+1}e^{w_2 f/(2\sqrt n)+O(n^{-a/2})}
                      \le n^{5/4+O(a)+o(1)}
$$
by (4). In the all-disc line with $f\ge\sqrt n$ the cost per $d$ apart from this factor is bounded by $C_{10}^d u^P n^{-3/4-d}$ after dyadic summation. In the other line it is at most $u^P n^{-1-d/2+O(a)d+o(d)}$. Here we absorbed the choices of $b,u$ and dyadic ranges, using $b\le18d$. At bounded $d$ use $u^P=O_d(1)$, giving worst powers $-1/2+O(a)$ and $-3/4+O(a)$ respectively after the tilt. For $d\ge10$ use $u^P\le n^{0.27d}$, giving geometric tails smaller than these bounds. For $f<\sqrt n$ use dyadic summation of (11) directly, with bounded tilt: $\sum M^{-1/2}=O(1)$ on dyadic sizes and $\sum M(1+M/d)^{d-2}\le C_{11}^d n^{(d-1)/2}$ there for $d\ge2$. This proves (10). $\square$

## 5. Reusable faces and the whole clock

We recall the bounded-size part of [N, §4][N]. For some absolute $\delta>0$, except with probability smaller than any inverse power of $n$, **at every time** $w\in I$ and every circuit with $T$ absent, any irredundant diagram satisfying
$$
                      f\le 3n^{1/2+2\eta},\qquad s\le n^\delta
$$
also satisfies $u\le n^{1/200}$. Irredundant means that no other diagram decreases some image-face multiplicity without increasing another. To see the asserted uniformity, charge all such diagrams by presence at $p(C)$ only. In [N, (5)][N] (from [P, Lemma 3][P]) the expected record count at a circuit and given parameters is bounded by
$$
 C_{12} n^{-1/2}(f+1)^{-5/2} e^{(B+C)f/(2\sqrt n)}
             \binom{C_{12} f}{c}(s+2)^{A_0 g} n^{-g}.              \tag{15}
$$
Here $c$ is the number of ordinary components of the repeated portion of the source, $g$ is the excess identification count there above half the number of extra uses, $c\le g$ and $g\le (f-1)/2$. At $s=0$ take $c=g=0$, using the ordinary shape count. By [N, §§2,4][N], $u\le18d$ and $d\le g+w'$ for $w'$ the number of repeated name assignments after the identifications required in the record. There are $(f-1)/2-g$ free variables. This applies to diagrams whose cap is not used, even though $T$ could be present by the endpoint. Choose $\delta$ small enough for the last three factors of (15) to cost at most $n^{-0.4g}$ in the indicated range. For $u>n^{1/200}$ either $g\ge n^{1/200}/36$ or the unrestricted naming loses at least
$$
         \text{a factor }\left(C_{13}f^2/(n r)\right)^r,
                          \qquad r=\lceil n^{1/200}/36\rceil ,
$$
in the sense of multiplying the upper bound by this small quantity. This follows by revealing the variables in order and selecting the repeated positions. In either case the saving absorbs the tilt, since $4\eta<1/200$. There are polynomially many parameter choices and circuits. A diagram improving the minimum image price may always be taken irredundant by successively decreasing multiplicities; this cannot increase $s$ or $f$.

We now prove Theorem 1. It suffices to prove its first two assertions with any smaller tolerance $0<\tau<1/2$ in place of $\epsilon$. Use a deterministic grid from $n^{-\eta}$ to $C$, of spacing at most $L^{-2}$ in $\log w$, with $O_C(L^3)$ intervals. On each interval every summand of $\Psi$ through a budget with price in $[L,5L]$ at either endpoint changes by a factor $1+O_C(1/L)$ by (4), and the full price thus changes by $O_C(1)$. At each endpoint define the budget for a level to be the greatest integer having price at most that level. By (4) the rounding loss is $O_C(L/\sqrt n)$.

At the left endpoint of each grid interval take the budget $K$ at level $4L$. With high probability at all these endpoints every circuit has a filling by this budget by (9) and the union bound. It remains a valid upper bound on $K_T$ through that interval by monotonicity. At the right endpoint $\Psi_{w_2}(K)\le5L$. Thus (10) with the certain event gives, for any specified $T$, a bound
$$
                           n^{-1/2+O(a)+o(1)}                         \tag{16}
$$
on the probability of a branching winner through the indicated budgets somewhere in the grid intervals. We counted all intervals. On the simultaneous good event in the preceding paragraph the branch winner controls the entire union (2) at these sizes: if the image minimum under the branch allowance equals $2K_T+1$ in number of faces, nothing cheaper under the other allowance is possible either. Every diagram has $2k+1\ge f$, whereas an edge-injective diagram attains equality. Therefore in the absence of such a branching winner both prices for every permitted rule equal $K_T$. Markov's inequality on the count of the events in (16) proves the first assertion with tolerance $\tau$ when the width exponent is chosen sufficiently small.

If $T$ ever reaches the supremum in (3) with tolerance $\tau$ (or comes arbitrarily close), then at some **left** grid endpoint $v$,
$$
                  K_T(v)>H,\qquad
       H=\text{budget at level }(5/2+\tau/2)L\text{ there}.
$$
Indeed otherwise monotonicity of $K_T$ and the bounded price change would preclude such a supremum. At the endpoint the probability of this event is at most $n^{-5/2-\tau/2+o(1)}$ by (9). Use (10) with this event as $A$, allowing the offending branching winner at **any other or the same** interval, earlier or later. A union bound over at most $O_C(n^3 L^6)$ choices gives $o(1)$ on taking $a$ small compared to $\tau$. This proves the second assertion, since $D_T\le K_T$ also prevents any new circuit entering (3).

For the third assertion take $\tau=\epsilon/3$. At all right grid endpoints look at the level $(5/2+\epsilon/2)L$. The expected number above it is asymptotic to
$$
                    (e^{-\kappa}/6)\,n^{1/2-\epsilon/2}
$$
uniformly by (9), and the variance divided by the squared expectation is $O(n^{-c}+n^{-1/2+\epsilon/2})$ by (9) with $m=2$. Chebyshev's inequality thus works at all grid endpoints simultaneously. These circuits had at least their right-endpoint budgets throughout their interval. Each of their prices in the coordinate (1) stays above $(5/2+\epsilon/3)L$ by the bounded variation estimate applied at the deterministic right-endpoint cutoff. Hence throughout each interval there are more than $n^{1/2-2\epsilon/3}$ circuits covered by the second assertion and still above its cutoff. Every circuit tied with or exceeding the requested rank is covered; a permitted rule cannot raise any other price. This proves the third assertion.

For the stated consequences, fixed-window extremes and the sweep above any fixed centred height use only circuits in (3). This includes the circuits retained by the initial extreme cutoff of [T, Theorem 2][T], even on following them after a large fall. The ordinary specified trajectories agree with probability tending to one by (16) and the simultaneous good events, and the error on empirical path measures is at most the exceptional fraction. Thus the cited limits transfer without an extra independence assumption. $\square$

## References

* [B] [Filling discs with a sparse set of branch edges][B], §§2–7.
* [M] [The last triangle to obtain an edge-injective disc of bounded size][M], §§1–2 and 4–8.
* [N] [Which triangular circuits need a repeated face?][N], §§2 and 4.
* [P] [Polynomially many reusable faces in a random filling][P], Lemmas 2–3.
* [S] [Sweeping the edge-injective filling window][S], Theorem 1.
* [T] [Two clocks for the size of a triangular filling][T], Theorems 1–2.
* [W] [A polynomial window for simple connectivity, and a singular correction from pinched discs][W], Lemma 4.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.

[B]: branch-edges.md
[M]: edge-injective-extreme-window.md
[N]: first-repeated-face-law.md
[P]: polynomial-reuse.md
[S]: sweeping-the-edge-injective-window.md
[T]: edge-injective-in-time.md
[W]: simple-connectivity-window.md
[LP]: https://arxiv.org/pdf/1806.03351#page=3
