# The last triangle to obtain an edge-injective disc of bounded size

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 给随机二维复形中的每个三角圈限定相同的填盘预算。顶点可以重名，边不可以。最后几个超预算的圈在何时消失？下文给出泊松窗口和最大最小盘的精确分布，并把不限盘大小的临界点定位误差从 $o(1)$ 压到负幂。关键不是把所有相交的盘相加。先挑出与给定盘相交的最早竞争者，它自己的未共享部分也必须拒绝便宜替换。沿公共面切开，逐片计入这笔代价，才能抵消一个甚至可能超多项式的原始计数因子。结论中的下界只对边单射盘有效，不对任意连续填充断言同样的下界。

## 1. The window

Let $Y=Y_2(n,p)$ have the complete graph on $[n]$ with independent triangular faces of probability $p$. A diagram on an unordered three-cycle $T$ is a simplicial triangulation of the disc with that boundary in a fixed order, with vertices named in $[n]$. Require that all edges have two different names, no two edges have the same unordered pair of names, and every triangle maps to a present face. Vertex names can repeat. Write $K(T)$ for the least number of internal vertices in such a disc, counting positions, not names. It is zero if $T$ is present and infinite if no diagram exists. Put
$$
 \Gamma=256/27,\quad \rho=1/\Gamma,\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\quad L=\log n,\quad
 p=c_* n^{-1/2}\exp(x/(2\sqrt n)),\quad w=x-B.
$$
Use the disc numbers and two constants
$$
 a_j=\frac{6(4j+1)!}{j!(3j+3)!},\qquad
 b_j=a_j\rho^j,\qquad
 \theta=27/64,\qquad \kappa=37/64 .
$$

**Theorem 1.** There is an absolute $\eta>0$ with the following properties. Let $n^{-\eta}\le w\le C$, where $C$ is any fixed positive constant. For an integer budget $K$ define
$$
 \Psi(K)=\theta p\sum_{j=0}^K b_j e^{w j/\sqrt n}.
$$
If $\Psi(K)=3L+\xi+o(1)$ for fixed real $\xi$, then
$$
 \#\{T:K(T)>K\}\ \Longrightarrow\
         {\rm Poisson}\!\left(e^{-\xi-\kappa}/6\right).                \tag{1}
$$
Thus the probability that the budget suffices simultaneously tends to $\exp(-e^{-\xi-\kappa}/6)$. With $z=wK/\sqrt n$, the tuning condition is equivalently
$$
 \frac{9}{64\sqrt{2\pi}} n^{-5/4} w^{3/2} e^z z^{-5/2}
                   \left(1+\frac5{2z}\right)=3L+\xi+o(1),
 \qquad z\longrightarrow\infty .                                    \tag{2}
$$
In particular
$$
 z=\tfrac54 L+\tfrac32\log(1/w)+\tfrac72\log L+O_C(1).
$$
A unit of $\xi$ corresponds asymptotically to $\sqrt n/(3wL)$ internal vertices. At the other side, for $x=B-n^{-\eta}$ the fraction of circuits admitting any such disc, of **unbounded** size, is $(32/27+o_{\mathbb P}(1))p$. In the process with independent uniform birth times on the faces, the first time when all circuits admit diagrams, expressed in the coordinate $x=\sqrt n\log(\Gamma np^2)$, consequently lies in $B\pm n^{-\eta}$ with probability tending to one.

The all-circuit upper bound implies simple connectivity since conjugates of triangular circuits generate the fundamental group of the graph. There is no converse asserted here. [Luria–Peled][LP] treated the leading threshold for embedded discs. At fixed $x>B$, [E] obtained $K(T)\sim 5\sqrt n L/(4w)$ in probability at a single specified circuit and an order bound simultaneously. That result used a second moment followed by gluing. Here we need the relative probability of simultaneous avoidance on a bounded number of specified circuits, accurate even at polynomially small probabilities. The overlap estimate used for embedded discs in [D] cannot be applied to the raw counts: here they can grow as $\exp(\Omega(n^\eta))$.

Our companion references, all in the same directory, are:

* [D] [The fine window for triangular discs](triangular-disc-poisson-window.md);
* [S] [Simple connectivity strictly before all triangular discs](separated-filling-windows.md);
* [E] [The threshold and minimum size for edge-injective discs](edge-injective-disc-threshold.md);
* [V] [The first vertex collisions in a random triangular filling](first-vertex-collision-law.md);
* [W] [A polynomial window for simple connectivity](simple-connectivity-window.md).

We recall some details. [Luria–Peled, Theorem 2.1][LP] gives $a_j$ before assigning internal names, dividing out $j!$. The boundary is ordered; its pointwise stabilizer is trivial by propagation over faces. We use
$$
 b_j=\frac89\sqrt{\frac2{3\pi}}\,j^{-5/2}(1+O(1/j)),\qquad
 \mathcal A(z)=\sum a_jz^j,\qquad \mathcal A(\rho)=32/27,
 \qquad\mathcal A(\rho)+2\rho\mathcal A'(\rho)=64/27                 \tag{3}
$$
by Stirling and [D, (5)]. The raw weight for size $k$ is $M_k=p b_k e^{x k/\sqrt n}$: a uniform sample consists of a uniform shape and independent uniform internal names. Filter the valid choices before charging their probability $p^{2k+1}$. Indeed an edge-injective diagram of positive size has distinct triangles even on restoring the exterior triangle as cap; identical triples would use the very same edges. The complete named list recovers the sphere with cap: split each link into its cycles, one per occurrence of that name. Edge injectivity makes these cycles disjoint. The one-face disc is handled directly.

For $1\le\Psi(K)\le C_1 L$ we have $z\asymp L$ and (2) with right side $\Psi(K)+o(1)$. Indeed terms through $\sqrt n/w$ contribute $O(p)$. For $z\to\infty$ the remaining sum is obtained by integrating $e^u u^{-5/2}$ from 1 to $z$ on mesh $w/\sqrt n$, with relative error $O_C(n^{-1/2})$ by monotonicity on either side of $5/2$ and (3). Two integrations by parts give the factor in (2) with an additional $O(z^{-2})$ inside the parentheses. These estimates first give $z\asymp L$, then the stated error and expansion. The converse is the same calculation. The difference per step at this scale is asymptotic to $\Psi(K)w/\sqrt n$ by (3); such integer budgets always exist. We use
$$
 n^{1/2}\le K\le n^{1/2+2\eta},\qquad
             \sum_{k<K/2}p b_k e^{wk/\sqrt n}=o(1)                  \tag{4}
$$
on this range, by the same bounds.

## 2. Uniform prices for replacements

Choose a sufficiently small absolute $a>0$, and put $\eta=a/100$, $J=\lceil n^a\rceil$. All constants in exponents $O(a)$ below are absolute, independent of $a,\eta,C,C_1$ and the number of prescribed circuits. One may first require $a<10^{-5}$, then decrease it so that the finitely many costs $n^{O(a)(1+d)}$ in the overlap and candidate counts below are bounded by $n^{(1+d)/100}$. These costs come from fixed polynomial estimates, not from truncating a number of pieces at an $a$-dependent constant. Throughout the proof $|x|$ is bounded.

Use fixed rationally independent real costs on $[n]$. Order diagrams first by size, then by total internal cost, with any remaining ties broken deterministically. A **cell** is the side away from the cap of any three-cycle except the cap circuit. Its size is its internal vertex count. Cell interiors are nested or disjoint by planarity. The number of cells is $O(k)$ by planar degeneracy, and any given position is internal to at most $J$ cells of positive size at most $J$, by nesting. A **test** at such a cell is any embedded strictly cheaper replacement (smaller size, or equal size with strictly smaller total), using only fresh internal names, i.e. absent from the diagram and from any further designated set of names. A bare triangle is allowed. These tests require entirely unexposed faces: a positive-size replacement has a fresh vertex on every face; the bare triangle of a positive proper cell cannot occur on either side by edge injectivity. Every replacement preserves edge injectivity. It changes no old three-cycle outside the replaced region, and any three-cycle using a new position is contained in the replacement.

For each cell $A$ of size $j$ put $U_A=\Pr(\text{sum of }j\text{ independent uniform costs is smaller than the sum in }A)$, using names sampled with replacement. Define
$$
 H_J=\sum_{1\le |A|\le J}\left(\sum_{i<|A|} b_i+b_{|A|}U_A\right),
 \qquad m=B/c_*=(32/27)^2-1 .
$$
Here and below sums over new sizes start at zero.

**Lemma 2.**

(i) For the unrestricted shape-name sample at $k\ge n^{1/8}$, $k\le n^2$, the probability that $|H_J-mk|>k n^{-a}$ is at most $\exp(-k n^{-6a})$ for large $n$.

(ii) At $k\le K$, with at most $O(K)$ forbidden names including the old ones, the sum of test probabilities differs from $pH_J$ by $O(n^{-1/3})$, also for a sublist retaining all the tests of selected cells and only those. On the nonexceptional samples of (i) the full price is $Bk/\sqrt n+O(n^{-a/2})$.

(iii) For one or two lists on $O(K)$ **different** boundaries, each of sizes at most $J$ for the new fillings, take all internal names outside a common set containing all the boundaries. Conditional on any exposed faces not used by the tests, the probability of avoiding all listed tests of total price $P$ is between $\exp(-P/(1-p))$ and $\exp(-P+n^{-1/3})$. Use each alternative at most once on its own boundary.

**Proof.** For (i) replace $U_A$ by $1/2$ to get $H^0$. We quantify [E, Lemma 2]. Put $g_j=\sum_{i<j}b_i+b_j/2$, and let $\mathcal A_t$ weight shapes by $\exp(tH^0)$. As in [E, (4)], marking cells and contracting the outermost marked ones gives
$$
 P_t(z)=1+\sum_{j=1}^J(e^{tg_j}-1)z^j[z^j]\mathcal A_t(z),\qquad
 \mathcal A_t(z)=1+P_t(z)(\mathcal A(zP_t(z)^2)-1).
$$
For $t=\pm n^{-3a}$ and $0\le z\le\rho(1+C_2|t|)$, with $C_2$ a large fixed constant,
$$
 P_t(z)=1+O(|t|),\quad P_t'(z)=O(|t|),\qquad
 P_t(\rho)=1+t\sum_{j=1}^J b_j g_j+O(t^2).
$$
Indeed $H^0=O(j)$ on size $j$, $|t|J=o(1)$ and $\sum (j+1)b_j<\infty$. Thus $zP_t(z)^2$ increases up to $\rho$ at a unique positive $r$ in this interval, with
$$
        -\log(r/\rho)=t\big((\sum_{j=0}^J b_j)^2-1\big)+O(t^2)
                     =t(m+O(J^{-3/2}))+O(t^2).
$$
The series on the left has positive radius by the linear score bound and cannot have its first positive singularity before $r$ by the displayed continuation. Nonnegative coefficients give radius at least $r$ (the positive-real singularity principle; see [E, Lemma 2]). Its value from below at $r$ is bounded by an absolute constant by (3). Bounding coefficients there, dividing by $a_k$, and applying exponential Markov gives tails $O((k+1)^{5/2})\exp(-c k n^{-4a})$ for deviation $kn^{-a}/3$ of $H^0$ from $mk$. Given the shape, each $U_A$ has mean $1/2+O(J/n)$ since ties require the first fresh name to hit the old cell. The bounded differences inequality with changes $O(J)$ gives the rest.

For (ii) the tilt on each size is $e^{xi/\sqrt n}=1+O_C(J/\sqrt n)$. For a fresh sample of $i$ positions, repetitions and forbidden hits cost an absolute fraction $O(J(K+J)/n)$. Multiply by $p$, sum (3) at each of $O(K)$ cells and use (4).

For (iii) the lower bound is Harris's inequality. For a pair of distinct alternatives sharing $s>0$ faces with $v$ shared vertices and $q$ common boundary vertices, write $d=v-q-s/2$. By [D, (18)] we have $d\ge0$ on the same boundary and $d\ge1/2$ on different boundaries; the argument is included in §3 below in a form that also treats less restrictive choices. By [W, Lemma 4, (6)][W] the number of union patterns including both constituents and indicated boundaries, at fixed total number $f$ of distinct faces, is at most
$$
                  \Gamma^{f/2}(f+2)^{O(1+d)} .
$$
Indeed the intersection has vertex-minus-half-face value $q+d$. Assigning names on the union and using $p^f$ costs, for the given boundaries, at most $J^{O(1+d)}n^{-1-d}$ after summing over sizes and $f$: all $6-q$ boundary names are prescribed, and the tilt is bounded. There are $O(K)$ equal and $O(K^2)$ different boundary pairs. Summing geometrically gives at most $n^{-1/3}$ for the ordered joint sum of distinct dependent pairs. Apply [Janson's inequality][Z], Theorem 8.1.2, with the ordered sum divided by two in the exponent. $\square$

## 3. The other side, including arbitrarily large discs

Here we do not impose the budget restriction (4). We give the polynomial-accuracy version of [E, Lemma 4]. Uniformly for $\sqrt n\le k\le C_0n^{3/2}$ the expected number of minimum diagrams at one circuit, with our order and size $k$, is at most
$$
 M_k\left(\exp\{-(B-O(n^{-a}))k/\sqrt n\}
                      +\exp(-k n^{-12a})\right).                       \tag{5}
$$
Beyond this range the entire raw count of valid occurrences is superpolynomially small for $C_0$ sufficiently large depending on the bound for $|x|$.

To see this, use embedded replacements with distinct internal names off their own boundaries. Instead of requiring full freshness, require that no edge other than the three boundary edges is used anywhere in the old diagram. As in [E], this makes every new face unexposed and permits each replacement in a minimum test. Set $D=\lceil n^{5a}\rceil$, $\delta=n^{-3a}$, and call a name heavy if it sees at least $\delta n$ edges. A position of degree $d$ meets at most $2Jd$ scored boundaries, by nesting on each side of each incident edge. Discard vertices of degree at least $D$ with a total-degree allowance of $kn^{-3a}$. Exceeding the allowance has probability at most $\exp(-c k n^{-3a})$. Indeed the proof of [E, Lemma 3] inserts $u\ge c k n^{-3a}$ fresh ring vertices at independent centres (independent in the planar graph), gaining $100^u$ choices against $\Gamma^u$ growth. Marking the centres and the former cap costs at most $\exp(O(kD^{-1}\log D+\log k))$, including the size parameters. This proves the advertised uniform version.

There are at most $6(k+1)/(\delta n)$ heavy names. Outside an exceptional fraction at most $\exp(-c k n^{-8a})$, fewer than $kn^{-8a}$ internal positions take those names. Indeed take a union bound over possible sets at cost $\exp(O((1+k/(\delta n))L))$; the per-position hit probability is $O_{C_0}(n^{-1/2+3a})$ on an unrestricted naming. Include the three outer positions separately. Hence deleting all scored boundaries through heavy names or high-degree positions costs $O(kn^{-a})$ in score. For any remaining test the fraction lost in forming an admissible new filling from independent names is at most
$$
                    O(J^2/n+J\delta+J k/n^2)=O(n^{-a})
$$
by checking the edges individually. By Lemma 2(i) the retained price is at least $(B-O(n^{-a}))k/\sqrt n$ up to the exceptional fraction in (5).

For the ordered dependence sum take two embedded alternatives with $q$ common boundary vertices, sharing $s>0$ faces, with $v$ common vertices (including any extra isolated ones). Their pure common face subcomplex satisfies $v-s/2\ge5/2$: on each component there are at most $3v'-6$ edges, at least three of them on only one face by the nonzero mod-two boundary. If both have the same boundary, $v-s/2\ge3$ for distinct alternatives by [W, Lemma 4]. Equivalently, equality in the planar bound would put all three boundary vertices on faces, each needing at least two exposed sides there by its link path. This forces the three exposed sides to be precisely that boundary, so the common faces fill both discs by uniqueness modulo two. On different boundaries these inequalities give $v-q-s/2\ge1/2$, as used in Lemma 2.

The pattern estimate from Lemma 2(iii) still applies, now allowing common vertices that are prescribed on just one side. For each boundary pair it contributes at most
$$
 \begin{cases}
 n^{-1-5/2+q+O(a)}, & q=0,1,2,\\
 n^{-1+O(a)}, & q=3 .
 \end{cases}
$$
There are respectively $O(k^2),O(Jkn),O(Jk),O(k)$ boundary pairs: a given edge belongs to at most $2J$ tested boundaries and at most $n-1$ edges use any name. The total is $O(k n^{-1+O(a)})$. Applying [Janson's inequality][Z] proves (5). For the last tail use [E, Lemma 4]: off an exponentially small exceptional set there is a matching of $\Omega(k)$ edges off the outer positions in the source. Its independent unordered pairs are all distinct and nonloop with probability at most $\exp(-c'k^2/n^2)$ by the birthday bound, sufficient against $e^{x k/\sqrt n}$. Edge injectivity bounds $3k+3$ by $\binom n2$.

At $w=-n^{-\eta}$ the factors in (5) give total $O(n^{-5/4})$ per boundary over $k\ge\sqrt n$. For smaller sizes use the raw count, which after stopping at any fixed $j_0$ gives remainder $O(p\sum_{j>j_0}b_j)$. Up to $j_0$ the embedded witnesses alone reach fraction $p\sum_{j\le j_0}b_j+o_{\mathbb P}(p)$ by [E, §4]: at a given circuit distinct bounded-size embedded occurrences have total pair mass $O_{j_0}(n^{-1})$, and the global overlapping sum is $O_{j_0}(n^{5/2})$ by the same $v-s/2\ge5/2$ bound. These arguments are uniform for bounded $x$. This proves the asserted subcritical statement by (3) and Markov's inequality.

## 4. Roots and the lower bound on avoidance

Return to $n^{-\eta}\le w\le C$ and assume $1\le\Psi(K)\le C_1L$. Keep any bounded number of distinct prescribed outer circuits. The **root** of a positive-size disc is obtained by contracting every maximal positive proper cell to a triangular face. Each root face has a decoration of some size $j\ge0$, with the face itself corresponding to zero. The root is unchanged by replacing a positive cell, retaining its three boundary names; see [D, §3]. A primitive frame is a positive-size disc with one face removed, with no proper three-cycle enclosing that face except its own boundary. Its size $i$ is the number of internal positions before removal. If a decoration in a disc of size $k$ has size $j>k/2$, deleting it leaves a primitive frame of size $i=k-j$. From [D, (7)–(8)] the primitive frame counts $r_i$ satisfy
$$
 \sum_{i\ge1}r_i\rho^i=\kappa,\qquad r_i\rho^i\le(2i+1)b_i .
$$
The proportion of shapes of size $k$ that are balanced, meaning every decoration has size at most $k/2$, is $\theta+O(k^{-1/2})$.

At one boundary let $\mathcal C$ denote the family of edge-injective diagrams of size $1\le k\le K$ with
$$
                 k-j\ge N_0=\lceil n^{1/10}\rceil
               \quad\text{for every root decoration size }j.
$$
The letters in this family can repeat without restriction beyond the edge condition. Group members by their labelled root, including the combinatorial structure with all its position names. For each group let its event be that at least one member occurs. We claim that
$$
          \sum_{\text{groups}}\Pr(\text{event})\le\Psi(K)+o(1).         \tag{6}
$$

Indeed an earliest member within its group rejects every test that stays in the group. For $k>3N_0$ a test can leave the group only by decreasing a decoration **other** than one with $k-j<N_0+J$. At most one such large decoration exists, and if it exists there are $O(N_0+J)$ positive cells in all the other decorations by planarity. Discarding all their tests costs $O(p(N_0+J))$. Lemma 2 thus gives a probability at most $\exp(-Bk/\sqrt n+O(n^{-a/2}))$ of rejecting the remaining tests conditional on occurrence, for every sample at $k\ge K/2$ outside the exceptions there. The same estimate holds for $n^{1/8}\le k<K/2$ since these sizes exceed $3N_0$ eventually. All exceptional raw contributions are negligible by Lemma 2(i), and through $n^{1/8}$ the raw sum is $O(p)$. Now use (4) for the other smaller sizes. For $k\ge K/2$ the proportion in the shape class is at most
$$
             \theta+O(k^{-1/2})+
                \sum_{N_0\le i<k/2}r_i a_{k-i}/a_k
              \le \theta+O(N_0^{-1/2})
$$
by (3). All relative errors are $o(1/L)$, which proves (6). The largest group probability is $O(L/n)$: the root has an internal vertex and some name off the boundary by edge injectivity. Relabelling gives at least $n-3$ distinct groups of equal probability since an ordered root has trivial stabilizer.

Every positive-size disc not in $\mathcal C$ gives an occurring primitive frame of size $i<N_0$ unless $k\le 2N_0$, a range of raw sum $O(p)$. Sum the probabilities of these frames using at most $n^i$ namings and $2i$ distinct required faces each. The result is at most
$$
                   \sum_{1\le i<N_0}r_i\rho^i e^{xi/\sqrt n}
                          \le\kappa+o(1).
$$
Each individual probability is $O(p^2)$. All group and frame events and the small-disc events are increasing. By Harris applied to their avoidances, at any fixed $m_0$ distinct boundaries,
$$
 \Pr(K(T)>K\text{ for all of them})
                 \ \ge\ \exp\{-m_0(\Psi(K)+\kappa)+o(1)\}.              \tag{7}
$$
This includes the bare triangle among the small discs. The errors in the logarithm are uniform in the boundary labels.

## 5. Ordered avoidance and an oriented interface count

Let $W_0$ be a bounded set containing all names on the $m_0$ prescribed circuits. Write $\mathcal P$ for the family on those circuits with $k\le K$, no internal occurrence of any name from $W_0$, and
$$
                      \text{every proper cell of size }\le K^{4/5}.
$$
As always require edge injectivity. Order this family by the order of §2, across all boundaries. For a fixed integer $j_0\ge0$ we may also put **before** it all primitive frames of sizes $1,\ldots,j_0$ with all vertices distinctly named and all internal names off $W_0$. Denote that additional family by $\mathcal Q$ and write $\kappa_{j_0}=\sum_{i=1}^{j_0}r_i\rho^i$.

**Proposition 3.** Uniformly at any such fixed number of boundaries and extra forbidden names,
$$
         \Pr(\text{no member of }\mathcal P\cup\mathcal Q
                      \text{ occurs})
               \le\exp\{-m_0(\Psi(K)+\kappa_{j_0})+o(1)\}.              \tag{8}
$$

Here is the probability comparison we will use. If $A_D$ specifies occurrence of the required faces of a member $D$ and neighbours share at least one such face, then
$$
 \Pr(\text{avoid all})\le
 \exp\left(-\sum_D\Pr(A_D)
          \Pr(\text{avoid earlier neighbours}\mid A_D)\right).          \tag{9}
$$
This is [D, (2)]: given $A_D$, avoidance of earlier neighbours is positively correlated with avoidance of earlier nonneighbours by Harris; the latter event is independent of $A_D$. Multiply the resulting conditional survival bounds.

We take positive contributions for $\mathcal P$ only at the following good first diagrams $D_1$ of sizes $K/2\le k_1\le K$:

* their score passes Lemma 2(i); no name occurs more than twice, and at most $\lceil n^{6\eta}\rceil$ names occur twice;
* the capped degree is at most $L^2$, and at most $k_1 n^{-a/2}$ proper cells have size $>J$;
* each four-cycle has one side of at most $10K^{4/5}$ faces; at most $K^{1/10}$ four-cycles have the cap on the smaller side.

They form proportion $\theta+O(n^{-c})$ of all shape-name samples at each of these sizes, for some absolute $c>0$. Indeed [D, §3] or [S, §3] gives the shape proportion, using (3) and the mean $(2(k_1-j)+1)a_{k_1-j} a_j/a_{k_1}$ of the number of proper cells of size $j$. On balanced shapes the expected count with $j>J$, weighted under the original law, is $O(k_1J^{-3/2})$. Four-cycles cut polygons with $s,t$ internal vertices, $s+t=k_1-1$, each count bounded by $C\Gamma^s(s+1)^{-5/2}$ or its $t$ analogue by coning. Taking $s\le t$, the marked cap costs $O(k_1)$ choices, or $O(s+1)$ on the smaller side. Summing with $s>K^{4/5}$ in the first case and from zero in the second gives respectively $O(K^{-1/5})$ and bounded expectation. The degree bound follows from the uniform exponential tail at the root of a simple triangulated sphere [Angel–Schramm, Lemma 4.1][AS], with the degree bias as in [D]. On these shapes name or edge failures cost $O_{W_0}(K/n+K^3/n^2+KL^2/n+K^2/n^2)$ apart from the count of double names, whose mean upper bound is $O(K^2/n)$ by counting pairs.

Take all §2 tests on $D_1$ with fresh names also off $W_0$, and let $U_1$ mean avoidance of them. Since $J<K^{4/5}$ they stay in $\mathcal P$ and give earlier neighbours. By Lemma 2,
$$
          \Pr(U_1\mid A_{D_1})
                     =\exp(-Bk_1/\sqrt n+O(n^{-a/2})).                \tag{10}
$$
For (8) we will show that for some $c'>0$,
$$
 \Pr(U_1,\ \exists\text{ earlier neighbour from }\mathcal P
                          \mid A_{D_1})
                     \le n^{-c'} e^{-Bk_1/\sqrt n}.                    \tag{11}
$$
We emphasize the order of quantifiers. If there is such a neighbour, choose the earliest $D_2$ among the earlier neighbours from $\mathcal P$. It rejects **each test within a piece of nonshared faces** whose interior and faces lie on that side, provided the replacement is fresh off $D_2$ and $W_0$. The result of the replacement remains in $\mathcal P$, is earlier, and still shares a required face with $D_1$. We use this also for bare triangles. We do not require the replacement to be good. In particular the competing size $k_2$ is at most $k_1$; no other good-sample conditions on $D_2$ are automatic.

### 5.1. Both boundary conventions

For such a pair write $s>0$ for the number of shared required faces. On each capped sphere colour those faces red. For the same outer circuit colour both caps red; for different circuits colour both caps white. All other faces are white. In the same-circuit case red cannot fill either sphere, since its zero mod-two boundary would force the full sphere in the other diagram by edge injectivity and connected duality. That would give identical diagrams by link recovery. In particular a one-face second diagram at the same circuit cannot share a required face. Nor can it at a different circuit, by the ban on internal names in $W_0$. Hence we deal only with actual spheres.

The interface $H_i$ of diagram $i$ consists of edges between the two colours, ignoring isolated vertices. It is a nonempty simple even graph, and the two sets of interface edge **names** are identical by the mod-two boundary. Let $b$ be their common size. Let $h$ count the connected components of this named graph, and $h_i$ those of $H_i$. Thus $h\le h_i$. This convention is important: $D_1$ stays first regardless of which $h_i$ is smaller. Split the white pieces into genus-zero surfaces at vertex fans, retaining every side adjacency between white faces, as in [S, §4]. Let $r_i$ count the boundary circles, $g_i$ the pieces, $\ell_i=r_i-g_i$, $v_i$ the number of red vertices including mixed ones, $o_i=k_i+3-v_i$ the white interior count. Put
$$
 u=r_2-h,\qquad q=b-3r_2,\qquad \ell=\ell_2,\qquad R=u+q+\ell .
$$
All are nonnegative: each interface component supports a boundary walk and each such walk uses at least three different edges. Euler's formula $2(2g_i-r_i)=2o_i+b-\#\{\text{white faces}\}$ gives
$$
 \begin{array}{ll}
 2(v_i-3-s/2)=-1+b-2r_i+4\ell_i &\text{same circuit},\\
 2(v_i-s/2)=4+b-2r_i+4\ell_i  &\text{different circuits},
 \end{array}
 \quad b=3h+3u+q.                                                     \tag{12}
$$

Mark every component of $H_1$ meeting a repeated name of $D_1$. Also mark a triangle component if the proper cell it cuts off away from the cap has size at most $J$ and a repeated name inside. If $a'$ components are marked, put $t=a'-(h_1-h)\ge0$: only marked components can merge. Write $h_0$ for the number of unmarked triangles. We have
$$
     0\le h-h_0-t\le 3u+q,\qquad a'\le t+3u+q ,
$$
since the excess length above three per first component is at most $3u+q$ and $3(h_1-h)\le 3u+q$. The total length of the nontriangle components is $O(R)$.

### 5.2. Raw enumeration with the second size free

We detail the counting as it will be used with exponential weights. Fix $D_1$, condition only on $A_{D_1}$, and sum over second diagrams. For now ignore the cap placement on the second side in the different-circuit case. We will supply that factor explicitly. At given $h,h_0,t,u,q,\ell$ the following are upper counts; filter for validity and exact colour sets before charging the given occurrence probabilities.

1. Choose $H_1$ at cost
$$
             C_2^b\,n^{O(a)(R+t)}\frac{K^{h-t}}{h_0!}.
$$
Indeed there are $O(K)$ triangles in all and only $n^{O(a)}$ possible marked triangles, by the degree, chain and repetition bounds. A nontriangle component is traced by an Euler tour with $O(K)$ starting choices, or only $n^{O(a)}$ for a marked one since we start at a repeated position. The remaining steps cost at most $L^2$ each. Ordering the tours as a list and composing their lengths costs at most $C_2^b$ in this count. The graph and the colour of the cap determine the colours by propagation.
2. Pair half-edges at each name to specify the boundary walks on side two. At names off the nontriangle components there are at most four incidences, and the names touching those components have total degree $O(R)$, since there are at most two occurrences of any name on the first side. Maximum degree in names is at most $2L^2$. This costs $C_2^b L^{O(R)}$. Group the circles with $\ell$ mergers at cost $r_2^{2\ell}$. No identification data on the red side must be paid again: the complete named triangle list with the second cap recovers the diagram.
3. For a white piece of $b'$ boundary edges on $j$ rims and $z'$ internal vertices, cap the rims by private cone vertices. This gives a simple sphere (splitting fans duplicated no edges and the boundaries have been separated). Root it on a specified cone face using one fixed traversal of its rim, and mark each other cone with a directed side at cost $O(K)$ per additional rim. The shape count is bounded by
$$
                C_2^{b'} K^{j-1}\Gamma^{z'}(z'+1)^{-5/2}.             \tag{13}
$$
Indeed the sphere has $z'+b'+j$ vertices and (3) applies to the full rooted sphere. Traversal directions can be recorded at constant cost per circle. Along with mergers we have paid at most $(C_2 K)^{3\ell}$. The $o_2=\sum z'$ new positions can be named independently from $[n]$, subject to the extra cap conditions below. The red list fixes $s$ and (12) fixes $v_2$, so each size vector allows **just one** $k_2$. There is no extra factor $K$ from summing over competing sizes.

In the different-circuit case, let $t_0\le2$ of the second outer names occur on red faces. These must be among the common outer names by the restriction involving $W_0$. Pay $O(K)$ to mark the second ordered white cap, and save $n^{-(3-t_0)}$ in free names by fixing its other vertices. For $t_0>0$ we will improve the marking cost after discarding exceptions in §6.

On the same circuit, the factors $\Gamma^{o_2}n^{o_2}p^{2k_2+1-s}$ contribute
$$
       (\Gamma n)^{-(h+u+q+4\ell)/2}
                       \exp\!\big(x(2k_2+1-s)/(2\sqrt n)\big).
$$
On different circuits, before marking the cap and prescribing its names, the same expression holds with the extra factor $(\Gamma n)^{1/2}$, by the second line of (12). The net $n$ power on combining with $K^{h-t+3\ell}$ and suppressing factors $(K/\sqrt n)^{h-t+3\ell}$ is therefore
$$
 \begin{cases}
 -(R+t)/2 &\text{same circuit},\\
 -(R+t)/2-5/2+t_0 &\text{different circuits},
 \end{cases}                                                         \tag{14}
$$
where in the latter line the name cost is included but not the cap marking. The suppressed factors are at most $n^{O(a)(R+t)}(n^{2\eta})^{h_0}$. Moreover $b\le3h_0+O(R+t)$, and for fixed $R,t,h_0$ the number of remaining parameter choices is polynomial in $1+R$. We may increase constants per piece and per unit of defect.

Summing $(z'+1)^{-5/2}$ independently in each piece now gives the crude conditional bound
$$
       n^{O(1)} e^{O_C(n^{2\eta})}
       n^{-(R+t)/2+O(a)(R+t)}
                  \frac{(C_3 n^{2\eta})^{h_0}}{h_0!}.                \tag{15}
$$
It follows, even relative to (10), that we may discard at superpolynomially small cost all terms with
$$
                   R+t>n^{4\eta}\quad\text{or}\quad h_0>n^{4\eta}.
                                                                         \tag{16}
$$
Use the geometric bound on defects and the factorial tail. In the sequel $b=O(n^{4\eta})$.

## 6. Paying for the second white pieces

The two exposed diagrams are not independent. In order to recover the correct exponent in the whole range of $w$, we need a bound on survival of the **unshared part** even when it occupies a nontrivial proportion of the second diagram. This is the point of using $h$ from the named graph and keeping the order in §5, adapting [V, §§3–5].

### 6.1. Exceptional shapes and labels in the completion sum

In the enumeration just given we may assume the following, at total discarded cost $o(n^{-10})$ relative to (10).

* Every sphere in (13) has degree at most $n^a$. On each with $z'\ge n^{1/8}$ the score $H_J$ of the rooted sphere, for independent internal names except for prescribed vertices, is at least
$$
                  m z'-O(z'n^{-a}+J(b'+j+3)).
$$
Here the root face is the specified cone face and the score is computed away from it. The letter $m$ is from §2.
* Among all free positions on the second side, there are at most $\lceil n^{7\eta}\rceil$ hits on first names or repetitions of an earlier free name. The boundedly many names prescribed by the second cap are not free.

Indeed (13) counts by the full uniform rooted sphere, with only a polynomial number of markings per extra rim. The exceptional degree fraction there is at most $O(K^2)\exp(-c n^a)$ by [Angel–Schramm, Lemma 4.1][AS]. For the score insert independent temporary names at all nonroot positions. Overwriting the $O(b'+j+3)$ positions on rims, cones and a possible white cap costs $O(J(b'+j+3))$ by the chain bound. Lemma 2(i) applies to the temporary sample. These savings multiply (13) with its full upper bound on possible markings; one does not assert a uniform law after conditioning on any rims or their degrees. Similarly the independent free assignments have conditional hit probabilities $O(K/n)$ and total mean bound $O(n^{4\eta})$, hence a tail $\exp(-\Omega(n^{7\eta}L))$. Union over pieces and the polynomial cap marking cost is harmless. All these exponential savings absorb the entire sum of (15) and the reciprocal of (10), since $a=100\eta$.

For different circuits with $t_0>0$, the cap marking in (14) now costs $n^{O(a)}$, not $O(K)$. Indeed one of the specified names is mixed on both sides: it occurs on a red face, occurs just once in each diagram and is on the white cap. Its occurrences on the split white rims are prescribed with the interface. Through them are at most $O(b n^a)$ white faces. Also, on the first side we may anchor the interface component containing this mixed vertex. If it was not marked, this saves a factor $K$ up to $n^{O(a)}$ in the first count, by starting the tour or choosing the triangle there. A lost factor $h_0$ from the factorial can be included in $C_2^b$. If it was marked, $t\ge1$ already. In particular for $t_0=2$ we have either this extra saving or $t\ge1$.

### 6.2. Joint survival on the retained completions

In the first list keep only replacements fresh also off the second diagram and $W_0$. If a retained bare test is forced, joint survival is impossible; otherwise all tests still use unexposed faces. By Lemma 2 the price is $Bk_1/\sqrt n+O(n^{-a/2})$.

On a second white piece with $z'\ge n^{1/8}$ use the cells contributing to its score in §6.1, excluding those meeting a cone, any rim or any vertex of the possible second cap, in their closed subdiscs. Each excluded position costs at most $O(J+n^{2a})$ cells: use nesting for internal positions and degree for incidences. The remaining cells are proper cells of $D_2$ entirely in its white part. Indeed nothing in their closures is involved in splitting or in capping. They are on the side away from the actual cap since they omit it. Also drop cells whose boundary uses a first name or a name of $W_0$. The latter can only be cap names by the family restriction. Hits on first names cost $O(n^{7\eta+2a})$ more cells by §6.1. Use all tests on the remaining cells with internal names fresh off both diagrams and $W_0$.

These tests cannot meet required faces of the first diagram, even when bare. The bare tests cannot meet required faces of the second diagram by edge injectivity. The two lists have distinct boundary triples, since all first boundaries use first names and the retained second ones do not. All second tests must be rejected by the earliest-neighbour property. The dropped small pieces have at most $O(b n^{1/8})$ internal vertices in total. The aggregate additive price lost to the exclusions and overwrites, other than the $O(pKn^{-a})$ tolerance on the scores, is
$$
 O\left(p\left(b n^{1/8}+(b+1)(J+n^{2a})+n^{7\eta+2a}\right)\right)+O(n^{-1/3})=o(1).
$$
Thus by Lemma 2(ii)–(iii), conditional on the two occurrences the probability of the required avoidances is at most
$$
              \exp\{-B(k_1+o_2)/\sqrt n+o(1)\}.                       \tag{17}
$$
This bound is used on each actual pair in the retained count. When inserted into (14) and divided by $e^{-Bk_1/\sqrt n}$, it replaces the tilt there by at most
$$
                         e^{w o_2/\sqrt n+o(1)}                        \tag{18}
$$
since $2k_2+1-s=2o_2+O(1+b+\ell)$. We use (18) also when we relax the restrictions in the upper enumeration.

### 6.3. Paired triangles

We next control the factorial term in (15). First $\ell_1=O(R+t)$. Every all-red vertex of the first diagram has a complete red link cycle, which stays a separate link on side two by distinct edge labels. Mixed vertices of the first diagram with unique names each require a further position on side two. Only $O(R+t)$ positions on $H_1$ have repeated names, by marking and the length bound. Thus $v_1\le v_2+O(R+t)$. Since $h\le r_i\le b/3$, (12) proves the assertion.

An unmarked triangular component has three unique names on side one. They force that same triangle to be a separate interface component on side two, since its two incident edges at each name cannot split into odd degrees. On each side it supplies one complete white boundary walk. Components with more than one rim use in all at most $2\ell_i$ rims, and at most one additional white disc contains the cap when it is white. Consequently all but $O(R+t)$ of the $h_0$ triangles, or $O(1+R+t)$ on different circuits, bound **paired white discs away from the cap**. Each such disc is the full proper cell on its side: the mod-two filling of that boundary avoiding the cap is unique on a sphere. The entire disc is excluded by $s>0$. On each sphere their interiors are disjoint.

For these paired triangles use the three-list argument of [S, §6] with the localized collision estimate [E, (9)]. It applies to the earliest neighbour rather than two preselected successes:

1. First size $>J$: choices per triangle are at most $K n^{-a/2}$.
2. First size $\le J$, second size $>J$: the second piece gives $O(J^{-3/2})$ on summing its polynomial weights $(z'+1)^{-5/2}$.
3. Both sizes $\le J$: for $z''>0$ such pairs, a fraction at most $n^{-z''/6}$ of free assignments can contribute.

For the third item, the first interior names occur only there and are outside the red list and $W_0$, by marking and the first family conditions. If there is no repeated name within the second interior, it has no hit on first names, and no free name of the second diagram hits that first interior, one of the two discs supplies a cheaper replacement for the other. Equal positive sizes cannot tie by the disjoint names; both cannot be zero since then the face would be shared. Replacing on side two preserves all shared required faces, and is therefore forbidden also by the earliest-neighbour property. Each pair thus has at least one exception. Expose the free positions in order, using the later position for an internal repetition. A position can account for at most two exceptions, one by its location and one by its name. The sum of deterministic conditional bounds for hits on any of the listed requirements is at most
$$
              z''J(K+3+J)/n+o_2 z''J/n\le n^{-1/2+O(a)}
$$
by (16). Taking products along subsets of at least $\lceil z''/2\rceil$ positions gives the claimed bound. This argument concerns fractions of all assignments, so remains a valid saving alongside the uniform probability bound (17).

We give details on summation, to distinguish the effect of a large white piece from the cost of many small pieces. For a fixed total $o=o_2$, choose one largest piece for the bound
$$
                    (z'+1)^{-5/2}\le g_2^{5/2}(o+1)^{-5/2}.
$$
Its size is determined by the others; sum the polynomial weights of all other pieces freely. Pay $C_4^{b}$ for the designation, the power of $g_2$ and the ordinary sums. Allow the largest piece to be exceptional, losing a list-2 saving there if necessary. Apply (18) and
$$
            \sum_{0\le o\le K}(o+1)^{-5/2}e^{wo/\sqrt n}
                          = O_{C_1}(\sqrt n L),                       \tag{19}
$$
which follows from (3) and the definition of $\Psi$. This bound is $O(1)$ if restricted to $o\le n^{0.45}$. Classify before summing, as an upper enumeration, the $O(1+R+t)$ exceptional triangles and the three remaining lists. For each list choose unordered triangles on the first side, applying the second-size and assignment filters in the completion sum. A designated exceptional triangle costs at most $C_4 n^{2\eta}$ in place of its factorial-series factor, and the same allowance covers splitting lists at a distinguished triangle. The remaining factorial sum is bounded by
$$
 \exp\left(C_4 n^{2\eta}
       (n^{-a/2}+J^{-3/2}+n^{-1/6})\right)=1+O(n^{-a/3}).             \tag{20}
$$
There is no need to know which triangles are exceptional before completing: enumerate the allowed number as an additional list and filter afterwards. The parameter costs of these exceptions, including summing their possible numbers, are at most $n^{O(a)(1+R+t)}$. If $o\le n^{0.45}$, one can dispense with the largest-piece designation entirely: (18) is then bounded, and all polynomial weights can be summed freely. In that case on the same circuit with $R=t=0$ **there is no exceptional triangle and no extra $n^{O(a)}$**.

## 7. The remaining defects and the ordered estimate

We prove (11) in units $e^{-Bk_1/\sqrt n}$. Use (14), (17)–(20) and sum the geometric defect costs, allowing $n^{O(a)(1+R+t)}$ as above.

For different circuits and $t_0=0$, pay $O(K)$ for the cap, and for $t_0>0$ pay $n^{O(a)}$ as in §6.1. The $O(\sqrt n L)$ of (19) is affordable even when $t_0=2$: in that case we gain $K^{-1}$ or have $t\ge1$. Indeed the largest power ignoring the small costs is $-5/2+2+1/2-1/2=-1/2$. This proves the different-circuit contribution.

On the same circuit $R+t\ge2$ is sufficient even with (19). For $R+t\le1$ consider the following cases.

* If $q=\ell=0$, all second white pieces are discs with three-edge boundaries. They occupy proper cells of size at most $K^{4/5}$ by the definition of $\mathcal P$. This remains true if triangular rims touch before splitting: each is a three-cycle and the filling away from the cap is unique. Thus $o_2=O(n^{4\eta}K^{4/5})\le n^{0.45}$. If $R+t=1$ we are done. If $R=t=0$ all interface components are paired triangles. Here $h_0\ge1$ because the interface is nonempty. Hence **subtract 1** in (20), with no exceptional cost by the last observation of §6.3. This gives the required power saving.
* Otherwise $R=1$, $u=t=0$, $q+\ell=1$. Since $3(h_1-h)\le3u+q$, no first components merged. They are disjoint triangles and possibly one quadrilateral. Each has a small side with at most $O(K^{4/5})$ faces in the good first sphere. For a triangle other than the cap boundary this is the cell away from the cap. The mod-two sum of these small sides is either the white set or the red set by connected duality. If it is white, then $o_1=O(n^{4\eta}K^{4/5})$, so $o_2\le o_1+O(1)\le n^{0.45}$ by $v_1\le v_2+O(1)$ and **the order $k_2\le k_1$**. Again we are done. If it is red, one of these small sides contains the cap. This fixes one triangle to the cap boundary or restricts the quadrilateral to $K^{1/10}$ choices. None is marked, so we save $K^{-9/10}$ or better up to factors $n^{O(a)}$ in the interface count. We may designate this component as exceptional. This pays even for the full sum (19).

All bounds give a negative power after choosing $a$ as in §2. Thus (11) holds.

It remains to deal with the fixed-size frames in (8). Their summed probability at each circuit is $\kappa_{j_0}+o(1)$, with joint probability sum $o(1)$ for distinct overlapping frames by [D, §7]. We recall the reason. With a common outer circuit, shared faces together with the outer boundary and common vertices have vertex-minus-half-face value at least three by the omitted-disc argument of [W, Lemma 4]. Equality forces one omitted triangular cell on each side, containing the removed face. By primitivity and nonempty sharing this must be just the removed face. The entire frame is then common and is recovered by its boundary and its triangles. For different outer circuits use the planar $5/2$ inequality in §3 with at most two prescribed vertices in common. Both strict estimates save $n^{-1/2}$ at bounded sizes.

We also need to charge earlier frames conditional on a good first diagram. For a nonempty shared face pattern in a frame let $v$ be its vertex count, $s$ its face count, and $t'$ the number of those vertices prescribed on the frame boundary. A prescribed vertex must be on the first outer boundary, by $W_0$. Let $j$ count the vertex-connected components of this pattern disjoint from the prescribed vertices. Place the pattern in $D_1$ with $O_{j_0}(K^j L^{O_{j_0}(1)})$ choices, starting anchored components at fixed names and following incident faces using degree and multiplicity. The remaining completion weight is $O_{j_0}(n^{-v+s/2+t'})$, by assigning the unspecified internal names and charging the unshared faces. Every unanchored component contributes at least $5/2$ to $v-s/2$. The anchored part if present contributes at least $5/2$, sufficient for $t'\le2$. If $t'=3$ it contributes at least three, and strictly more unless it is the entire frame by the same omitted-disc argument. That last placement is impossible: restore the common ordered cap to the frame inside the first sphere. The frame plus cap is a sphere minus one face. At every vertex its link is a cycle or a single path; the edges therefore lift to the same occurrence of that name in the first diagram, even though other occurrences are allowed. This is an actual subdisc of the first sphere, leaving on the other side of its hole a proper cell of size $k_1-O_{j_0}(1)$, contrary to the imposed cutoff. In particular no entire frame is hidden by identifications. The sum is $n^{-1/2+o(1)}$ or smaller. Given $A_{D_1}$, frame occurrence is increasing and $U_1$ decreasing, so Harris allows multiplying this error by (10).

Finally sum (9). Frames give $m_0\kappa_{j_0}-o(1)$ using their mutual estimate. Good first diagrams contribute, by (4), (10), (11) and their shape-name proportions,
$$
  m_0\sum_{K/2\le k\le K}
         (\theta+O(n^{-c''})) M_k e^{-Bk/\sqrt n}
                        =m_0\Psi(K)+o(1)
$$
as a lower bound for the hazard sum, for some $c''>0$. This proves Proposition 3. $\square$

## 8. The last circuits

Suppose $\Psi(K)=3L+\xi+o(1)$. Write $\mathcal U$ for the event in (7). If no frame from $\mathcal Q$ occurs, Proposition 3 applies directly. Otherwise one such frame occurs at a prescribed circuit and leaves a hole with a new boundary: it contains an internal name off $W_0$, since the removed face cannot be the exterior circuit. Use $W_0$ initially equal to the union of all prescribed names. Add the frame names to $W_0$. There can now be no member of the new $\mathcal P$ with budget $K-j_0$ on any of the original circuits or on this new circuit. On the new circuit any one would glue into the frame to give an admissible filling within budget: the source is a disc and all new internal names are fresh off the frame. This also holds for a bare filling. We have $\Psi(K-j_0)=\Psi(K)+o(1)$ by (2). Apply Proposition 3 with no further frames at these $m_0+1$ circuits. Harris again bounds the probability of this joint avoidance given the indicated frame by the unconditional probability. The sum of occurrence probabilities of all the possible frames is bounded. Thus
$$
 \Pr(\mathcal U)\le
    e^{-m_0(\Psi(K)+\kappa_{j_0})+o(1)}
                   + O_{j_0,m_0}\left(e^{-(m_0+1)\Psi(K)+o(1)}\right).
$$
Let $n$ tend to infinity and then $j_0\to\infty$. With (7) this proves
$$
                \Pr(\mathcal U)=(1+o(1))e^{-m_0(\Psi(K)+\kappa)}
$$
uniformly, including when the prescribed circuits share edges. There are $(\binom n3)_{m_0}$ ordered choices of distinct circuits. All factorial moments converge to the Poisson moments in (1), proving the distributional assertion.

At $w=n^{-\eta}$ first use (1) at arbitrary fixed $\xi$, then let $\xi$ increase without bound. Every circuit admits some diagram with probability tending to one. The other endpoint was proved in §3. The process claim follows by monotonicity. $\square$

## External references

* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorems 1.1–1.2 and 2.1.
* O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Lemma 4.1.
* Y. Zhao, [Probabilistic Methods in Combinatorics, Chapter 8][Z], Setup 8.1.1 and Theorem 8.1.2.

[LP]: https://arxiv.org/pdf/1806.03351
[AS]: https://arxiv.org/pdf/math/0207153#page=19
[Z]: https://yufeizhao.com/pm/8.pdf#page=2
[W]: simple-connectivity-window.md
