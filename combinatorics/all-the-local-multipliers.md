# All the local multipliers
## Periodic equivalents at a noncomputable rate, and the number of holes in a rare cluster

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 两种重用预算的分歧，先前只能在第一段相位算出概率的等价式。本文处理任意固定的对数窗，连相变附近两个贡献同时起作用的区域也包括在内。最棘手的是计重：一份支撑可能对不止一个三角圈有效，而按圈求和并不是算存在概率。我们证明这种歧义集中在一个极小支撑上。大块虽有很多三角形，可作另一顶帽子的圈通常都能在有限邻域里找到。把这个局部事实和有理锥上有多个尺度的格点和结合起来，得到真正的周期乘数。它们按每个固定窗存在，不是一个随窗大小统一运行的算法。

## 1. Results

All edges on $[n]$ are present. Each unordered triple is a face independently with probability $p=c/\sqrt n$, or exactly $\lfloor p\binom n3\rfloor$ faces are chosen uniformly. Put
$$
    c_*=\sqrt{27/256},\qquad 0<c<c_*\ \text{ fixed},\qquad
    \xi=\log(c_*/c),\qquad j\to\infty,\quad x_n=\xi j/\log n\le L
                                                                    \tag{1}
$$
for integer budgets $j$ and any fixed $L>0$. We can give the faces their original uniform times or permutation ranks, as in [G, §1][G].

Use unordered triangular circuits $T$. A filling is a simplicial triangulated disc on this boundary, with vertex names in $[n]$, each face mapped nondegenerately to a present triple. Names and faces may repeat. Write $K$ for the number of distinct triples used and $a_e$ for their multiplicities. Put
$$
      s=\#\{e:a_e\ge2\},\qquad r=\sum_{e:a_e>0}(a_e-1).
$$
The set $D_j$ consists of the circuits admitting a filling with $s\le j$ but none with $r\le j$. The event under study is $\mathcal E=\{D_j\ne\varnothing\}$. These definitions impose two different restrictions, not a test of unrestricted nullhomotopy.

We recall the finite scheme data of [A, §§2–3][A] and [B, §1][B] in §2. A scheme $\sigma$ has intercept $b_\sigma$, efficiency $\theta_\sigma$, face exponent $\gamma_\sigma$ and flag exponent $\ell_\sigma$. Use the finite list
$$
   \mathcal D_L=\{\sigma:b_\sigma\le 1/2+L/3,\ \theta_\sigma\ge3\},
   \qquad
   W_\sigma=n^{-b_\sigma}e^{-\xi j/\theta_\sigma}
                       j^{\gamma_\sigma}(1+\log j)^{\ell_\sigma}.    \tag{2}
$$
Take each scheme once up to isomorphism, including the choice of marked piece. The rate function $R(x)$ of [A] on this interval is the lower envelope of $b_\sigma+x/\theta_\sigma$. This is a finite list for each $L$ but not one we assume can be found uniformly in $L$.

**Theorem 1.** There exists a positive integer $P$ depending only on the list, and for each $\sigma\in\mathcal D_L$ and residue $z\bmod P$ there are positive finite numbers $U_{\sigma,z}(c),V_{\sigma,z}(c)$, such that, with $z=j\bmod P$,
$$
 \boxed{\begin{split}
   \Pr(\mathcal E)&\sim \sum_{\sigma\in\mathcal D_L}
                                   W_\sigma U_{\sigma,z}(c),\\
   \mathbb E|D_j|&\sim H(c)\sum_{\sigma\in\mathcal D_L}
                                   W_\sigma V_{\sigma,z}(c),\\
   H(c)&=(1+v)^3,\qquad c^2=v/(1+v)^4,\quad 0<v<1/3 .
 \end{split}}                                                       \tag{3}
$$
Both equivalents apply along **every** sequence in (1), with the same coefficients for the two sampling rules. In particular no choice of side is needed in a transition region. The coefficients are convergent power series in $(c/c_*)^{1/P}$ with nonnegative real coefficients. A common period and common denominator may be used by enlargement. In (3), $U\le V$; we do not assume uniqueness of the missing triangle on an arbitrary support.

Here is more precise information on these series. A record $(X,T)$ consists of the distinct required faces of an irredundant filling (no coordinatewise strict improvement of its multiplicities, **zeros included**) with its circuit. It is positive at $j$ if some irredundant realization has $s\le j$ and no filling of $T$ on $X$ has $r\le j$. A nonbare irredundant filling cannot use the face $T$. Call a record **normal** when all vertex links are connected after restoring the cap $T$; call its face list **primitive** when
$$
    \mu(I)>\mu(X)\quad(\varnothing\ne I\subsetneq X),\qquad
               \mu(I)=v(I)-|I|/2,
$$
where $v(I)$ counts incident vertices. For a primitive list $C$ put
$$
             m_j(C)=\#\{T:(C,T)\text{ normal and positive at }j\}.
$$
We call these circuits its holes. This is not a count of all missing faces on its vertex set.

For each scheme there are constants $a_{\sigma,z}(u,m)\ge0$ on the discrete indices $u\in P^{-1}\mathbb Z_{\ge0},\ m\in\mathbb Z_{\ge1}$ such that
$$
 \begin{split}
    U_{\sigma,z}(c)&=\sum_{u,m}(c/c_*)^u\,a_{\sigma,z}(u,m)/m,\\
    V_{\sigma,z}(c)&=\sum_{u,m}(c/c_*)^u\,a_{\sigma,z}(u,m).
 \end{split}                                                        \tag{4}
$$
One intrinsic specification, not involving the random $n$-vertex sample, is
$$
 a_{\sigma,z}(u,m)
   =\lim_{\substack{j\to\infty\\j\equiv z\bmod P}}
    \frac{1}{j^{\gamma_\sigma}(1+\log j)^{\ell_\sigma}}
        \sum_{[C,T]}
                  \frac{c_*^{|C|}}{|\operatorname{Aut}(C,T)|}.       \tag{5}
$$
Sum over primitive normal positive records of scheme $\sigma$, counted up to isomorphism, $|C|=j/\theta_\sigma+u$ and $m_j(C)=m$. Here $\operatorname{Aut}(C,T)$ preserves $T$ setwise. We prove convergence in the $m$ coordinate with no escape, and summable control in $u$.

**Theorem 2.** Given $\mathcal E$, with probability tending to one there is a unique present primitive list $C$ with $m_j(C)>0$. Choose one of its holes uniformly. Its scheme $\sigma$, overshoot $u=|C|-j/\theta_\sigma$ and number of holes $m$ have joint law within $o(1)$ in total variation of the normalized weights
$$
                         W_\sigma (c/c_*)^u a_{\sigma,z}(u,m)/m .   \tag{6}
$$
The conditional law of the terminal number $|D_j|$ can be included in this approximation by taking the **sum of $m$ independent Borel variables**, each with probabilities
$$
      \Pr(Z=l)= e^{-El}(El)^{l-1}/l!,\qquad
                   E=1-1/H(c),\quad l=1,2,\ldots .                  \tag{7}
$$
In either time model, with high conditional probability the process of $D_j$ through the terminal time is empty up to a single jump and then constant, with unlimited price. For the birth time $\tau$ as a fraction of the terminal time, include $j(1-\tau)$ in this approximation by taking $\theta_\sigma G$, where $G$ is an independent mean-one exponential. For this real coordinate use bounded Lipschitz tests, not total variation in the rank model. The joint ordinary Gaussian background of [G] stays asymptotically independent.

In the first phase the explicit lists give $m=1$ and agree with [G]. We do not claim that any later minimizing scheme has multiple holes.

## 2. Scheme inputs and reduction to primitive lists

For a nonbare record restore the cap and normalize by splitting vertex links into components to get $Y$. With $w=v(Y)-v(X)$ and $b=-\mu(Y)-1/2$ one has $\mu(X)=-b-w$; normal means $w=0$. We use the following facts, with their scope indicated.

* By [T, §2][T] and [B, Lemma 3][B], cutting $Y$ along the graph $\Gamma$ of edges of degree at least three, separating the visits at its vertices, gives planar surface pieces with boundary when the graph is nonempty. The pieces are the components of face adjacency across ordinary (degree two) edges. Total boundary length is bounded for bounded $b$. There are no isolated vertex identifications left over. We need only records with a third use of some face, where $\Gamma\ne\varnothing$ and $b\ge1/2$ by [F, Theorem 1][F]. Every positive record has such a use.
* Retain the graph, the surfaces with their rim maps, and the piece containing the cap (index zero); there are finitely many such schemes at bounded intercept. Use only realized schemes as in [A]; in particular the same data can be realized with distinct names on the normalized vertices. Let $f_i$ denote piece sizes **including** the cap in $f_0$, $i=0,\ldots,h$, and write $f=(f_i)_{i>0}$. Then $K=f_0-1+\sum f_i$. A boundary component for this purpose is one rim in the cut surface, even when its image repeats edges.
* Puncture once per piece, at the cap in piece zero. In the punctured space consider expressions of the marked meridian as a product of conjugates of meridians and inverse meridians of the other punctures. The coordinatewise minimal count vectors $l$ of such expressions, zeros allowed, form a finite set by Dickson's lemma. Make the finite matrix $B_\sigma$ with rows $((l_i-1)_+)_{i>0}$. Then [A, (2)][A] gives
$$
    r_{\min}(X,T)=\min (B_\sigma f),\qquad
    \theta_\sigma=\max_{\alpha\ge0,\ {\bf1}^t\alpha=1}
                                           \min(B_\sigma\alpha).
                                                                    \tag{8}
$$
Here $r_{\min}$ allows omission of faces and $\min$ means least entry. Irredundant vectors with exactly this support have count one throughout the marked piece and constant counts per other piece, precisely the **strictly positive** members of the minimal set. In particular the mark can be moved within its piece or the piece interiors retriangulated, provided all incidence and normality conditions are preserved. One can use (8) as a test when trying a new cap: check that the resulting complex is simplicial with connected links, degrees at least two, connected face adjacency and the stated pieces. The puncture argument does not presuppose existence for that candidate. A meridian expression gives a diagram with the indicated individual upper bounds by opening each piece along a dual tree; conversely a diagram gives an expression by puncturing at minimum-use faces. A first-piece face has odd multiplicity by propagation from the cap. Thus a strictly positive minimal member gives an irredundant realization on the list. These are exactly the two implications of [A, §2][A]. If no such member exists the candidate fails. In particular no converse to a mere homology test is used.

For $k_i$ rims of piece $i$ use the exponents of [B]:
$$
 \begin{split}
    p_i&=k_i-7/2,\qquad
    F=\{\alpha\ge0:\ {\bf1}^t\alpha=1,\ 
                           B_\sigma\alpha\ge\theta_\sigma{\bf1}\},\\
    q(D)&=\dim D+\sum_{i\in S(D)}p_i,\qquad
    \gamma_\sigma=\max_{D\ne\varnothing}q(D).
 \end{split}                                                        \tag{9}
$$
Here $D$ ranges over faces of $F$ including $F$, and $S(D)$ consists of the coordinates not identically zero there. Let $\ell_\sigma$ be the length in strict inclusions of a longest chain of maximizing faces. Both $F$ and $\theta_\sigma$ are rational.

### The common core, without a uniqueness assumption on the cap

**Lemma 3.** Every normal positive record $(X,T)$ has a unique smallest nonempty subset $C$ of its own level $\mu(X)$. This list is primitive and has at least one hole. The record comes from a unique such hole by inserting an ordinary triangulated triangle with fresh interior names and omitting a marked face of that disc as the new cap. Conversely every such insertion works, preserving the scheme, $r_{\min}$ and the repeated multiplicities. For each scheme the inverse-automorphism mass at weight $c^K$ of all normal positive records is exactly $H(c)$ times that of the primitive marked ones.

**Proof.** For every nonempty face subset $I\subseteq X$, apply [F, §2, attachment fact][F] in $Y=X\cup\{T\}$. This gives $\mu(I)\ge\mu(X)$ and at equality the complementary faces in $Y$ form a triangular disc with fresh interior attached exactly along its simple rim. The fact applies to arbitrary normalized irredundant capped images, not only the first level. Since $\mu(X)<0$, intersections of two equality subsets are nonempty and again have equality by
$$
       \mu(I\cap I')+\mu(I\cup I')\le\mu(I)+\mu(I').
$$
This proves the smallest-list assertion.

The complementary disc for $C$ contains the cap and is in the marked piece: its interior edges have degree two. Its rim is not a face of $C$. Otherwise that face and the disc with the cap removed give a face-injective filling, contrary to positivity. Contract the disc to one triangular face on its rim. At each rim vertex one link path becomes an edge and connectedness is preserved. The disc lifts inside the cut piece because consecutive fan corners there are joined by ordinary edges. Its three rim vertices are distinct. This operation preserves the scheme, replacing the marked puncture by the new cap, and changes only the size of the first piece. By (8) the record remains positive. Conversely insert a disc with fresh interior names, omitting any one of its faces. The new list contains $C$ at equality, so has it as smallest subset by the first part. In any nontrivial insertion the omitted triangle has at least two edges not on the old rim. These have degree one on the open list, forcing the new cap even without a mark. The starting circuit is recovered as the boundary of the complementary disc after restoring that cap. For a trivial insertion it is just the specified mark. This proves uniqueness on **marked** records.

For $i$ interior vertices the number of inserted discs on ordered rim names with one face marked and with a specified set of $i$ interior names is $(2i+1)t_i i!$,
$$
         t_i=\frac{6(4i+1)!}{i!(3i+3)!}.
$$
The ordered rim kills all automorphisms. Count with all vertices named and divide by the vertex factorial, then use $\sum_i(2i+1)t_i c^{2i}=H(c)$ as in [N, §3][N]. This proves the mass assertion. $\square$

### Size controls

From [B, Lemmas 4–5 and §6][B], at each $\sigma\in\mathcal D_L$ the total **marked** mass of normal positive records at weights $c^K$ is comparable to
$$
             e^{-\xi j/\theta_\sigma}
                    j^{\gamma_\sigma}(1+\log j)^{\ell_\sigma}.       \tag{10}
$$
Indeed the upper bound uses $B_\sigma f>j{\bf1}$ and sums the first piece with an exponential tilt. The lower family there has $K=j/\theta_\sigma+O(1)\le j$ and so automatically meets the $s$ condition. The mass with $u=K-j/\theta_\sigma\ge l$ is at most a constant times (10) times $e^{-\xi l/2}$. By Lemma 3 the same comparison and tail bound hold for primitive marked mass. Since $f_0-1\le u$, we need only fixed marked pieces and fixed $u$ in proving (5). For these $K\le j$ for large $j$, so the positive test on any mark is just existence of a full irredundant record and $r_{\min}>j$.

## 3. Lattice limits at the face and flag exponents

Fix a scheme, write $\theta=\theta_\sigma,\ \gamma=\gamma_\sigma,\ \ell=\ell_\sigma$, and consider
$$
     f\in\mathbb Z_{\ge0}^h,\qquad
     {\bf1}^tf=j/\theta+d,\qquad B_\sigma f>j{\bf1},                 \tag{11}
$$
where $d$ is a fixed rational constant. In the application $d=u-f_0+1$. At bounded $d$ the sum of $\prod_i(1+f_i)^{p_i}$ over (11) is $O(j^\gamma(1+\log j)^\ell)$ by [B, Lemma 5][B], taking any fixed positive tilt. Here and in this section the product is over $i>0$.

**Lemma 4.** Allow further finitely many rational affine inequalities, strict or weak, in $(j,f)$, and congruences on coordinates modulo a fixed integer. Let each factor $b_i(l)$ on nonnegative integers be bounded by $C(1+l)^{p_i}$ and have $b_i(l)/(1+l)^{p_i}$ convergent on each residue class of the fixed modulus. Then
$$
        \frac{\sum_f \prod_i b_i(f_i)}
                      {j^\gamma(1+\log j)^\ell}                    \tag{12}
$$
converges along residue classes of $j$ modulo a fixed period. If the coefficient rows of the inequalities range over a fixed finite set, one period works for all choices of additive constants, including $d$, and all finite Boolean combinations. Include $j\ge1$.

**Proof.** Clear denominators and convert strict inequalities to weak ones on the lattice. A Boolean combination can be made disjoint by signs of its defining rows. Split into coordinate residue classes. In each resulting polyhedron the lattice points are a finite disjoint union of sets
$$
           (j,f)=v_0+\sum_{\alpha=1}^r t_\alpha v_\alpha ,
               \quad t_\alpha\in\mathbb Z_{\ge0}.                  \tag{13}
$$
Here $v_0$ is a feasible point, and the nonzero integral steps are linearly independent nonnegative recession rays, with coordinates divisible by the fixed modulus. For completeness homogenize with a new nonnegative coordinate $s$, taking the section $s=1$ at the end. The cone is pointed by nonnegativity. Triangulate it using its extreme rays by triangulating a compact positive-sum section, partitioning into relative interiors of all simplices. Such a triangulation can be obtained by pulling the first vertex of a common ordering, recursively triangulating facets missing it, and coning; the induced triangulations agree on common faces by the same order. In a relative interior every coefficient is positive. Scale rays at $s=0$ to the stated lattice steps; write their coefficients uniquely as a nonnegative integer plus a remainder in $(0,1]$. Coefficients on all other rays are bounded on $s=1$, so the remaining lattice points form a finite set of possible $v_0$'s, with residues preserved. The $s=0$ rays are extreme rays of the recession cone; their possible directions depend only on the coefficient rows. Terms with no steps disappear at large $j$.

Let $a_\alpha>0$ be the $j$-coordinate of $v_\alpha$; positivity follows from nonnegativity and the homogeneous sum equality. Its other coordinates, divided by $a_\alpha/\theta$, give a point of $F$. Order the parameters $t_1\ge\cdots\ge t_r$, considering all orders with a fixed tie rule. Assign each coordinate $i$ of $f$ with nonzero variation to the first step having positive $i$-entry. Let $w_l$ be the sum of $p_i$ for the coordinates assigned to step $l$. For the first $l$ steps put
$$
                      q_l=l-1+\sum_{i=1}^l w_i .
$$
The smallest face containing their $l$ points of $F$ has dimension at least $l-1$ by independence. Its support is their union of supports (the mean point lies in its relative interior). Thus $q_l\le\gamma$. At equality that face has dimension $l-1$ and is maximizing. Consequently the equality indices $l_1<\cdots<l_k$ have $k\le\ell+1$.

Here are estimates justifying the limiting integral in this ordered sum. Put $M=\lfloor\log_2 j\rfloor$, $d_i=\lfloor\log_2(1+t_i)\rfloor$. We have $d_1=M+O(1)$ by the fixed sum $\sum a_i t_i=j-(v_0)_j$, where $(v_0)_j$ denotes the first coordinate. For fixed scales the contribution in absolute value is at most a constant times
$$
   2^{\sum_i d_i w_i+\sum_{i\ge2}d_i}
     =2^{\sum_{i=1}^r q_i(d_i-d_{i+1})},\quad d_{r+1}=0 .           \tag{14}
$$
Indeed $t_1$ is determined, and a varying coordinate assigned to $i$ has one plus its size comparable to $1+t_i$. With $k=0$ the ratio in (12) vanishes. For $k>0$ sum geometrically over all nonmaximizing gaps and by compositions over the $k$ remaining ones. This gives $O(j^\gamma(1+\log j)^{k-1})$, so only $k=\ell+1$ matters.

Partition the first $l_k$ steps into consecutive blocks ending at $l_1,\ldots,l_k$. After normalization we may restrict, with arbitrarily small upper error, to:

* bounded tail parameters $t_{l_k+1},\ldots,t_r$, and largest-to-smallest ratio of $1+t_i$ in each block bounded by a fixed large $R$;
* if $k>1$, the logarithms to base $j$ of the **first** parameters of blocks $2,\ldots,k$ strictly decreasing between $1$ and $0$, with all successive gaps, including the end gaps, at least a fixed small $\varepsilon>0$.

For the first assertion any violation forces a large nonmaximizing gap, with summable geometric cost in (14). For the second, after fixing the first cutoff, a violation puts one of the maximizing gaps below $\varepsilon M+O_R(1)$. This costs a fraction $O_R(\varepsilon+1/M)$ by the same compositions. For $k=1$ there is no such cut. All block variables now grow, and later blocks are negligible compared to earlier ones.

Fix the tail parameters and residues of $t_2,\ldots,t_{l_k}$ modulo $a_1$. Use the period divisible by $a_1$ so the integrality test for $t_1$ is constant. On passing that test, scale the first block by $j$, eliminating $t_1$ by the sum equality. Its limiting domain lies on $\sum_{i\le l_1}a_i x_i=1$. On each later block fix its first parameter $H$ and scale the others by $H$; the first coordinate is then one. The ordered domains with the ratio bound are compact away from zero. In each coordinate assigned to a block the size divided by that scale tends uniformly to the corresponding linear form in the **same block**, strictly positive there. Earlier steps had zero coefficient there. The fixed tail gives exact factors on all other coordinates. Residues of the $f_i$ do not vary. Thus after extracting the powers of the scales, the weights converge uniformly to continuous functions on these domains. Boundaries of the ordering and ratio conditions have measure zero in the free coordinates, and a singleton block simply has no such integration. This also deals with ties, retaining the prescribed rule in the bounded tail.

Ordinary Riemann sums on the indicated residue grids now give a factor $j^{q_{l_1}}=j^\gamma$ from the first block, including its free dimensions. A later block ending at $l_s$ gives
$$
                        H^{q_{l_s}-q_{l_{s-1}}-1}=H^{-1}
$$
before summing $H$. The Riemann limit is uniform on the truncated scale ranges: the omitted terms in the first-block hyperplane are $o(j)$ uniformly, and scaled mesh sizes tend uniformly to zero. Each varying $H$ in its fixed progression contributes, after division by $\log j$, Lebesgue measure divided by $a_1$ in its logarithmic coordinate. This follows by summing $1/H$ on any power interval; products apply on the truncated ordered region since its boundary has zero measure. The resulting power is $(\log j)^{k-1}$. This proves convergence after both cutoffs. Removing them by (14) proves the lemma. All needed moduli divide a common multiple of the first coordinates of the finitely many possible steps (and the original modulus). $\square$

## 4. Several observation points on a sphere

A flag is a face, an edge of it and an endpoint. Use the inverse-automorphism law on simple triangulations of the sphere of a given size. Equivalently root at a uniform flag and forget it. We may orient the sphere uniformly and use independent uniform directed edges, reading the incident face on the specified side.

**Lemma 5.** For a fixed number of independent uniform directed edges on an oriented sphere as above, the neighbourhoods converge jointly to independent copies of the one-root neighbourhood of the simple uniform infinite planar triangulation. One can record full stars to any fixed graph distance. For each fixed radius and error tolerance, with probability at least one minus that tolerance for all sufficiently large sizes, the indicated neighbourhoods can be surrounded by pairwise vertex-disjoint closed triangulated discs, of bounded size, with the observations strictly inside. The finite disc data can be chosen with a limiting law, with a failure symbol allowed.

**Proof.** Single-root convergence to a locally finite triangulation of the plane is [Angel–Schramm, Theorems 1.8 and 1.10][AS] for type III. We use also their polygon count in §2.1: the number $T_s(n)$ of triangulations of an ordered simple $s$-gon with $n$ interior vertices is asymptotic to $C_s c_*^{-2n}n^{-5/2}$ for fixed $s\ge3$, with $C_s>0$. Use the null digon of weight one only at size zero.

Fix a bounded test of a window of fixed **dual** radius at a directed edge, recording the triangles, vertex identities, and side order inherited from orientation. Let $F$ be the average of that test over the directed edges, with missing windows touching the rim in a polygon assigned zero. We can use the left face as origin and count its three directed sides, so denominators differ from six times the number of interior vertices by $O_s(1)$ in a polygon. Cutting along a bounded number of edges changes only a bounded number of the tested windows. In particular the expectation on triangles of size $n$ tends to the single-root mean $p_F$ by closing with one face.

In fact $\mathbb E F\to p_F$ on every fixed polygon. To verify this inductively, peel the face on the first rim edge $AB$ of the $s$-gon. When its third vertex is on the rim we have two smaller polygons, allowing a null digon. When it is new we get an $(s+1)$-gon with $n-1$ interior vertices **excluding** the chord $AB$. The unrestricted count there is diminished by the product convolution for that chord, a triangle and an $s$-gon. In every convolution all but a tight number of vertices are in one polygon at leading order: the weight of both sizes above $R$, normalized by $c_*^{-2n}n^{-5/2}$, is $O_s(R^{-3/2})$ by splitting at half. Thus all convolution terms weighted by the average test are $p_F$ times their counts up to $o(c_*^{-2n}n^{-5/2})$ by induction, since the giant polygon supplies the average. The same identity with the bounded cutting errors therefore gives the asserted mean on the unrestricted $(s+1)$-gon. It also gives the corresponding leading-order statement with any fixed set of forbidden chords, by inclusion-exclusion: specified noncrossing chords split the polygon into finitely many fixed polygons and crossing chords are impossible. The error statement for a restricted class here is absolute on the unrestricted scale, even if the leading count vanishes.

To see concentration on spheres, start at a rooted face. Maintain an explored closed disc with simple boundary. Expose a triangle across a boundary edge needed by a dual breadth-first search. A fresh third vertex grows the disc; a third vertex elsewhere on the rim splits the exterior into two polygonal regions. Expose the entire smaller one as well, using face count and a fixed tie rule. The union is again a disc with one simple boundary, until exhaustion. In particular for a fixed number of steps the exposed sizes are tight as sphere size grows. Given any fixed prefix of bounded size, the remaining disc is a fixed polygon with forbidden chords for edges already used; previous decisions concerning the smaller side are automatic for sufficiently large exterior size. The two-large-parts estimate above bounds the probability of a large swallowed piece on that prefix (one can simply bound **joint** probabilities against the whole sphere count). Induction proves tightness, with finitely many possible bounded prefixes at each stage.

After a bounded number of steps one has the required dual window, by bounded face adjacency degree. On each fixed prefix determining it, the expectation of the empirical average times the prefix indicator differs from $p_F$ times that probability by $o(1)$, by the forbidden-chord result and the bounded number of changed windows. Truncate to bounded prefixes and remove the truncation. Thus $\mathbb E F^2\to p_F^2$, since the test at the initial uniform edge has conditional mean $F$. This reasoning works with orientation read from the rooted sphere: a directed edge with left face specifies a flag and conversely the flag fixes the compatible orientation. Conditional on the oriented sphere, the multiple roots are independent samples from the empirical law. Applying concentration to all fixed dual-window indicators proves the joint assertion for those windows.

By single-root local finiteness and convergence one can capture full stars to any fixed graph radius inside a bounded dual radius with arbitrarily high probability. Indeed expand complete finite stars in succession; in the limit this terminates after finitely many triangles, and any bounded completed exploration is certified by a finite dual window. Such balls around different roots are disjoint with probability tending to one: the ball of any fixed larger radius at one root has a tight number of incident directed edges. The disc exploration above encloses the desired windows by increasing the radius to include the full stars of the observed vertices. For a deterministic finite-data version, search in bounded dual radius for a triangulated closed disc containing the prescribed stars strictly inside, testing the disc and its incidences from the displayed triangles, and take the first in a rooted ordering. Such a disc exists with arbitrarily high probability on increasing the bound by the tight exploration construction. This is a finite-window test, hence admits the asserted joint limit. $\square$


## 5. Locality of the other holes

Fix $\sigma,u,f_0$ and put $d=u-f_0+1$. Work on (11). Number the vertices and edges of the abstract branch graph, the piece slots, and all rim positions; fix directions and starts on the rims, respecting the surface orientations (which may be chosen separately on the pieces). We use a representative of the scheme with this information. Thus in assigning a complex to the slots we choose an isomorphism of its scheme to that representative, **before** using any of the extra numberings to read the positions. Equivalently we count on the fixed template and divide by its finite automorphism count $d_\sigma$ without the extra numberings. This automorphism group acts on the graph, pieces and positions, preserving the rim words and orientation compatibility, allowing reversal of all rim directions on a piece. We count only the induced permutations, not homeomorphisms inducing the identity. Order at a rim includes the incident sides even for a rim of length two. Any simplicial automorphism acting trivially on these slots is trivial by propagation from a boundary side in each piece. Consequently this prescription gives exactly inverse-automorphism mass by orbit-stabilizer. When symmetries permute the sizes we sum over all ordered vectors in (11), not just one per orbit.

Let $M_j(f)$ be the vector of the contributions, indexed by $m\ge1$, with these sizes to the **unnormalized** sum in (5), using the slot prescription. We claim the following.

**Lemma 6.** For any $\delta>0$, $M_j(f)$ can be approximated with $\ell^1$ error at most
$$
                          \delta\prod_{i>0}(1+f_i)^{p_i}             \tag{15}
$$
by a finite sum of fixed finitely supported vectors times scalar weights of the form in Lemma 4, with the indicated affine and congruence tests. This holds for all sufficiently large $j$ in (11). The modulus can be two for the input coordinates, and the possible coefficient rows for the tests belong to a fixed finite set independent of $u,f_0,\delta$.

**Proof.** Enumerate the first piece with its marked face exactly; its size is fixed. For each other piece with $k=k_i$ rims of total length $l$, make the spherical coding of [B, Lemma 4][B] precise. Subdivide each rim edge once, with a private midpoint, splitting its unique incident triangle in the current patch, using one fixed slot order. Cone each doubled rim to a private centre. This is a simple sphere with
$$
                              F_i=f_i+3l
$$
faces. Indeed only copies of boundary edges can have been parallel, since the incidence away from the cut is that of the original simplicial complex. The doubled rims are disjoint simple cycles of lengths at least four. Use a uniform orientation, required to agree with the template, and one ordered directed edge from each centre to its specified initial rim vertex. Here and below an ordered list of these directed edges is meant. The orientation convention fixes the rim traversals. The exact scalar mass before the geometric tests, including the tilt at $c_*$, is
$$
           b_i(f_i)=c_*^{f_i}\ 2(3F_i)^k\,\frac{t_{F_i/2-1}}{6F_i}
               \quad(F_i\text{ even},\ F_i\ge4),                    \tag{16}
$$
and zero otherwise. The factor $6F_i$ counts flags, and deleting the flag face with its ordered boundary gives the rooted triangular disc. The factor $2(3F_i)^k$ counts orientations and sites. No symmetry can fix the orientation and a directed edge nontrivially. Inverting the construction, retain only spheres having the prescribed disjoint cone stars and midpoint pattern which undo the subdivisions in reverse order and reproduce the marked sphere on redoing them. Restore the rim slots and then their template identifications. Temporary parallel rim edges when undoing subdivisions are allowed. This is a bijection on successful slot data. In particular there is no conditioning factor from requesting several disjoint cones.

By Stirling's formula (16) obeys the hypotheses on $b_i$ in Lemma 4, with exponent $p_i$. It remains to take an expectation under **unrestricted**, independent sphere laws with the marks in (16). Each outcome for each first-piece choice contributes a zero vector or a single unit vector at the appropriate $m$, times the fixed $c_*^{f_0-1}/d_\sigma$. Accordingly errors of small absolute probability in these laws suffice, even when very few spheres pass the tests.

### The bounded tests before moving the cap

The cone and subdivision tests use bounded-radius incidence data about the marked edges, allowing full stars. So do simplicity, correct attachment and the vertex-link tests after gluing: only restored edges, rim vertices and their stars are affected. In particular a repeated edge or face not already visible inside one of the initial spheres would have to involve changed or identified vertices. One may expand all stars at the finitely many affected positions before performing the operation. We check the specified cut and component data as well. The schematic meridian test and (11) then check the given mark by (8), since $K\le j$ eventually. To test primitivity we need only the finite first piece with its attaching data. In fact Lemma 3 and its proof show that failure is equivalent to a triangular disc there containing the cap and at least one more face, with fresh interior, meeting the remaining nonempty list exactly in its rim. Conversely such a disc has the required equality by its number of faces. This can be checked on the first piece with the rim incidences; no interior vertex or edge away from the identified positions has unknown attachments to other pieces.

### Where else can the cap be?

A hole must consist of three edges of the list. Any triangle involving a graph vertex of $\Gamma$ is visible from its full star and a further step in the edge graph. Triangles passing between pieces must touch $\Gamma$. All triangles of the first piece itself can be listed. In another piece consider a triangle away from the bounded-radius surgery regions. It is a simple three-cycle in the corresponding sphere. Unless it separates the marked sites, one side survives unaltered as a disc of required faces, and gives a filling with $r=0$. Here we have taken enough margin that each cone and its whole surgery region is on the same side as its site. Even if some of the names were to be identified on gluing, the disc would still give a filling, since the list passed the simplicity tests.

For fixed $k$ the probability that there is any such separating triangle with **both** sides having more than $R$ interior vertices is $O_k((1+R)^{-1/2})$. For $k=1$ there is none. Otherwise cut the marked sphere along a three-cycle, ordering its vertices, and assign $a$ sites to one side, $k-a$ to the other, $1\le a<k$. The interior sizes $s,t$ satisfy $s+t=F_i/2-1$. By the disc count, after removal of the common exponential and up to bounded factors the upper charge is
$$
            \sum_{s,t>R}(1+s)^{a-5/2}(1+t)^{k-a-5/2},
$$
with that fixed sum, against total mass comparable to $F_i^{k-7/2}$. The ordering of the cycle kills the stabilizers on its two sides, and allowing the sites anywhere on the assigned sides is an upper bound. On $s\le t$ the ratio is $O((1+R)^{-1/2})$ when $a=1$, and $O(F_i^{-1/2})$ when $a\ge2$; the other order interchanges the two counts. A side with at most $R$ interior vertices and a site puts the whole triangle within a bounded distance of that site.

Consequently, up to an arbitrarily small absolute failure probability, every possible hole can be found in finite-radius observations at the original marked edges, together with the first piece. It is harmless to test more candidates. In particular these observations can be taken before any identifications, enlarging the radius by a fixed margin for the surgery. Across different patch slots all names that are to coincide are already specified by the template.

### Testing a candidate on the whole complex

By Lemma 5 take larger disjoint disc neighbourhoods, of bounded size, enclosing the observations with full-star margin on each large sphere. They contain all surgery, including all incidences changed by restoring a candidate instead of the old cap. Keep all pieces below a fixed size cutoff in their entirety. The cutoff may be taken **after** choosing the error, observation radii and disc bounds: the number of sites is bounded by the template, and the other small pieces supply no extra sites within a large sphere.

The unexposed remainder of a large sphere, retaining its interface cycles, is a connected planar surface with $k$ holes. It is joined by ordinary face adjacency throughout its interior. None of the interface edges is changed or becomes a branch edge in any candidate test. Represent the remainder by this topological placeholder, with the indexed oriented cycles and face count $f_i$ plus a known integer offset. This suffices for all the tests. To see this, add the candidate triangle to the **open** list, check simpliciality, connected links, edge degrees at least two and connected face adjacency; the affected stars were exposed. Recut at the new branch edges. The pieces and their boundary maps are obtained by gluing the displayed regions with the placeholders. Their topological types, including orientation compatibility, do not depend on the triangulation of a placeholder: labelled oriented boundary cycles on a sphere with discs removed determine it up to a homeomorphism respecting the parametrizations. In particular the same is true if the displayed gluings produce a nonorientable surface, which can be rejected by [B, Lemma 3][B]. Each new piece size is a fixed integer plus a sum of a subset of the large $f_i$'s, with disjoint subsets, because each remainder remains whole.

A successful new cap must have the same intercept $b=-\mu(C)$. Thus it suffices to use the finite universe of realized normal schemes at that intercept with some third use (including efficiencies below three). Candidates outside it cannot be positive; within it the full irredundant test and (8) are exact. These are existence data, not a demand to decide their realizability uniformly. The tests are affine in $(j,f)$; their linear parts come only from the finite family of matrices at $b$ and assignments of the remainders to pieces. Include also coordinate cutoffs and parity tests. This proves the assertion on the rows.

Finally, take the initial small-probability tolerances sufficiently small for (15), using the fixed first-piece count and the upper bounds in (16). Truncate to successful disc observations as above, assigning zero on failure, and count candidate marks only in the observations. The omission of any successful candidate is covered by the separation estimate. For each choice of small and large pieces, the finite observation probabilities on the large ones may be replaced by their limits by increasing the size cutoff once more, uniformly for all sizes above it. The small pieces are handled by fixing their individual sizes and summing exactly. The probability errors are in total variation on finite data, so this replacement does not incur a factor for the number of small-piece configurations. On these data the vector at $m$ is given by a finite Boolean combination of the indicated tests, with finite support in $m$. This proves the lemma. $\square$

### Existence and positivity of the coefficients

Sum the approximation of Lemma 6 over (11), dividing by $j^\gamma(1+\log j)^\ell$. Its $\ell^1$ error is $O_d(\delta)$ by the estimate before Lemma 4. Lemma 4 gives convergence of each approximation on a common period independent of the precision and the constant offsets. We take a common multiple over the finite list, including denominators of all $1/\theta_\sigma$. For fixed $u$, the finitely many choices $f_0\le u+1$ therefore give an $\ell^1$ Cauchy sequence along each progression, proving (5) with convergence in the $m$ coordinate. The tail bound after (10) gives convergence also over $u$ after weighting by $(c/c_*)^u$, for every fixed $c<c_*$. This proves the power-series assertion, including convergence throughout the open unit disc in the stated variable. The lower bound in (10) and Lemma 3 imply $V_{\sigma,z}(c)>0$ in every residue. Hence $U_{\sigma,z}(c)>0$ as well.

## 6. Passing from marked to unmarked probabilities

Write $S_n=\sum_{\sigma\in\mathcal D_L}W_\sigma$. It tends to zero and is bounded below by a fixed inverse power of $n$ by the first line $b=1/2,\theta=3$. All constants are for fixed $L,c$. By [B, §6][B], the following discards have total expected positive-record count $o(S_n)$:

* $K>C_0\log n$ or $b+w>B_0$, choosing the constants large;
* nonnormal records and schemes not in $\mathcal D_L$.

After the arbitrary inverse-power cutoffs of [A, §4][A], use its polynomial in $K$ times $n^{-b-w}e^{-\xi K}$. Compare identifications with the corresponding normalized line; for $\theta<3$ sum from $K>j/\theta$ to get exponential suppression even for slowly growing $j$. See [B, §6][B] for details. For the deterministic masses the same size cutoff suffices by (10).

Denote by $\mathcal L_n$ all positive records present, with names and times, as in [G]. For a normal record, the expected number of its distinct named copies is
$$
                  (1+o(1))\,\frac{n^{-b}c^K}
                                  {|\operatorname{Aut}(X,T)|}       \tag{17}
$$
uniformly under the size cutoff. This uses $(n)_{v(X)}$ injective namings and the uniform-order estimate [G, (14)][G] or independence. By (4)–(5), Lemma 3 and the summable convergence proved in §5,
$$
       \mathbb E|\mathcal L_n|
          =H(c)\sum_{\sigma\in\mathcal D_L}W_\sigma V_{\sigma,z}(c)
                     +o(S_n).                                       \tag{18}
$$
By [G, Theorem 1][G] this proves the expectation equivalent of (3), and to the same accuracy we can study nonemptiness of the positive list for the probability. This controls outside help by the fixed-circuit half-power loss of [G, (11)][G].

Let $Z$ count present **distinct primitive lists** with $m_j(C)>0$ under the size and intercept cutoffs, including all their normal positive marks irrespective of efficiency. Count each such list via its marks with weight $1/m_j(C)$ per mark. This is exact on named copies, even when the marks lie in different orbits. Consequently (17) and (5) give
$$
                  \mathbb E Z
                       =\sum_{\sigma\in\mathcal D_L}
                             W_\sigma U_{\sigma,z}(c)+o(S_n).        \tag{19}
$$
Marks outside the scheme list cost $o(S_n)$ by the same first-moment bounds; this does not mean we remove them in defining the divisor $m_j(C)$. Both right sides in (18)–(19) are comparable to $S_n$ by positivity on finitely many progressions.

For two different lists contributing to $Z$, order them so that $\mu(C)\ge\mu(C')$. If $I=C\cap C'$ as face sets is nonempty and proper in $C$, then
$$
                 \mu(C\cup C')-\mu(C)\le\mu(C')-\mu(I)\le-1/2 .
$$
If $I=C$, the same bound follows from primitivity of $C'$. Thus the free-circuit charge of [A, (7)][A] or [G, (11)][G] with the additional level loss applies. Given a first list the conditional sum over overlapping second lists is $O(n^{-1/2}(\log n)^C)$, using the logarithmic cutoff as in [B, §5][B] and allowing all second marks. The binary second Betti number of the old list is bounded, by propagation across ordinary edges after extension by zero on its cap. The conditional law here forces only presence of the first list. Disjoint face sets give product upper bounds, including in the uniform model. Hence
$$
                     \mathbb E[Z(Z-1)]=o(S_n).
$$
By Lemma 3 a nonempty positive list entails a primitive occurrence except for the discards, and each counted occurrence supplies a positive item. We obtain $\Pr(\mathcal E)\sim\mathbb E Z$, proving Theorem 1 and the uniqueness assertion of Theorem 2.

More precisely, conditional on $\mathcal E$ we can work to $o(1)$ total variation error in this experiment:

1. sample one named primitive list in the cutoffs proportionally to its occurrence probability, and choose a uniform hole on it;
2. sample the whole original process conditional only on the presence of that list.

Indeed the process marginal has density $Z/\mathbb E Z$ relative to the original law, and the mass at multiple occurrences is negligible by the factorial estimate. The event $\{Z>0\}$ differs from $\mathcal E$ with probability $o(S_n)$. This also justifies carrying along the uniform choice of hole by the same randomization. Summing (17) for the selected marks with the reciprocal weights, and using the joint $\ell^1$ convergence in §5 for each of the finitely many schemes, proves (6).

## 7. A forest on a common list

Work in the preceding experiment; first bound $m=m_j(C)$ by a large constant, with arbitrarily small loss by (6). Each positive normal extension corresponds by Lemma 3 to a marked triangulated triangle on one of these $m$ starts. An insertion with $i\ge1$ interior vertices needs $2i$ new faces, the **shell** with the marked terminal face omitted. By [N, §5][N] it decomposes uniquely along nested separating triangles between the two ends, into elementary shells with no such intermediate triangle. Use an ordering on each start, for instance by name. The single-start calculation is [G, §5][G]; we check why the limit consists of independent trees even if the initial circuits have common vertices or edges.

Use the bounded pattern calculation of [G, §5][G] with all starts fixed. Identify identical prefixes within each start. Separated placements, introducing only fresh names across the whole forest, give factorial factors $c^{2i}$ per elementary shape on $i$ fresh vertices, by [G, (14)][G]. No introduced name on any path can be in $C$.

For every nonempty proper selection of requirements in an elementary shell the number of their vertices off its initial rim exceeds half their count by at least a half, with equality to half for the whole shell [N, (14)][N]. Expose shells in parent-before-child order. Thus a first partial overlap of requirements loses at least $n^{-1/2}$, a name collision alone loses $n^{-1}$, and later steps cannot gain a power. There are only boundedly many potential matches across paths apart from fixed initial names. A first wholly old shell is impossible, as follows.

Its path from an initial circuit $T$ would select old requirements from the separated forest with relative level zero: the path as a single insertion uses exactly twice as many faces as new vertices outside $C$. Summing the selection inequality on the disjoint sets of introduced vertices forces the selection to consist of whole shells. Their binary boundary is $T+S$, with $S$ the terminal circuit of the proposed path. The last selected shell has two fresh terminal edges not in any earlier shell, so its terminal must be $S$. Add modulo two the unique existing path to this terminal, starting at some $T'$. Any nonempty remaining selection of whole shells would still have fresh terminal edges from its last member, whereas its boundary $T+T'$ is entirely on old vertices. Therefore $T=T'$ and the two paths use the same requirements. Restoring the terminal gives the same planar disc, with the same unique elementary decomposition. This contradicts a new child. In particular we did not require binary independence of the initial circuits.

Thus [G, §5][G] gives independent Poisson trees of these means in total variation, by the same moment argument (at fixed path-size cutoff the total population is still moment-determinate; the mixed moments with subtree counts determine the forest). The tail of paths of size above $l$ has expected count at most $m\sum_{i>l}(2i+1)t_i c^{2i}=o_l(1)$ at bounded $m$, by counting the single inserted disc, also in the limit tree. Remove both cutoffs. The offspring mean is $E=1-1/H(c)$ by nested decomposition. Thus we have (7), with distinct terminal circuits since each new one brings a fresh vertex. By the discards, uniqueness, and [G, Theorem 1][G], this gives the claimed law for $|D_j|$.

All starts occur upon completion of the same $K$-face list. As in [G, §5][G] its maximum normalized timestamp is a maximum of $K$ independent uniforms up to negligible rounding and tie errors, independent of available off-list faces conditional on that list. A present path with $2i$ additional requirements has a later timestamp with probability $2i/(K+2i)$ given joint presence. Sum first at bounded $m,i$, then remove the cutoffs by the same controls. Since $K=j/\theta_\sigma+u$ with $u$ tight, this proves simultaneity and the asserted scaled birth law. The all-time reading and background decoupling of [G, Theorem 1][G] apply to these observables of the list with timestamps, averaging the auxiliary uniform choice. $\square$

## References

* [A] [A noncomputable rate function][A], §§2–4.
* [AS] O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Theorems 1.8 and 1.10, §2.1.
* [B] [The powers beside the rate][B], §§1–6.
* [F] [When a third use is forced][F], §2 and Theorem 1.
* [G] [The growing budget clock][G], Theorem 1 and §§3–5.
* [N] [The first negative level law][N], §§3–5.
* [T] [A third Brownian family and all the mean coefficients][T], §2.

[A]: a-noncomputable-rate-function.md
[AS]: https://arxiv.org/pdf/math/0207153
[B]: the-powers-beside-the-rate.md
[F]: when-a-third-use-is-forced.md
[G]: the-growing-budget-clock.md
[N]: the-first-negative-level-law.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
