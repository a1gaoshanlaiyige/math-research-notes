# Two clocks for the size of a triangular filling
## A branching shift, time reversal and the fall of the last circuits

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在同一批随机三角面陆续出现的过程中，盯住一个指定的三角圈，和盯住填起来最费事的那个圈，看到的是两种不同的跳跃。前者的时间尺度长约 $3\log n$ 倍，还带有一个不随局部时间刷新的随机环境。把这个环境平移扣掉，两个过程恰好相差镜像和时间反演。一个极慢的圈跌出榜单时，预算下降的量级又从极值尺度跳回普通尺度。本文给出这些过程的联合极限。允许顶点重名，不允许边重名。

## 1. The two processes

In the complete graph on $[n]$, give each triangle an independent uniform birth time in $[0,1]$. A filling of a three-cycle $T$ is a simplicial triangulated disc mapped to this complex with the given boundary, distinct nonloop image edges, and all faces present. We allow vertex identifications and count **positions** in the disc. Use
$$
 \begin{gathered}
 L=\log n,\quad \rho=27/256,\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\qquad p(v)=c_* n^{-1/2}e^{(B+v)/(2\sqrt n)},\\
 \theta=27/64,\qquad \kappa=37/64,\qquad
 b_k=\frac{6\rho^k(4k+1)!}{k!(3k+3)!},\qquad
 \Psi_v(K)=\theta p(v)\sum_{k=0}^K b_k e^{vk/\sqrt n}.
 \end{gathered}
 \tag{1}
$$
Let $K_T(v)$ be the least number of interior positions in a filling at $p(v)$, with infinity for nonexistence. We use the counting estimates of [M] and the mixed-deadline bound of [S]. No necessity assertion is made for arbitrary continuous fillings.

Fix any deterministic $w=w_n$ in $[n^{-\eta/2},C]$, with $\eta$ as in [S] and $C>0$ fixed. For $h=1$ or $3L$ set
$$
 d=\sqrt n/w,\qquad
 k_h=\max\{k:\Psi_w(k)\le h\},\qquad z_h=k_h/d,\qquad
 w_h(t)=w(1+t/(h z_h)).
 \tag{2}
$$
In particular $z_h=(5/4)L+(3/2)\log(1/w)+O_C(\log L)$ in both cases. Use times $t$ in any fixed compact interval. We consider
$$
 X_{n,T}(t)=t+\frac{K_T(w_1(t))-k_1}{d},\qquad
 H_n(t)=t+\max_T \frac{3L}{d}\big(K_T(w_{3L}(t))-k_{3L}\big).
 \tag{3}
$$
The maximum uses all $\binom n3$ unordered circuits. Paths are right-continuous. Events of any infinities in these windows have probability tending to zero by [M, Theorem 1][M] and monotonicity; one may reset paths to zero on that exceptional event.

Here is a single stationary process from which both limits are obtained. On $\mathbb R^2$ take a Poisson process of points $(q,s)$ with intensity $e^{-q-s}\,dq\,ds$ and put
$$
       M(t)=t+\max\{q:s>t\}.
 \tag{4}
$$
Its marginal is standard Gumbel. Write $M(x-)$ for its left limit. Let $N$ be the total population, counting the ancestor, of a Galton–Watson tree with Poisson$(\kappa)$ offspring; $N$ is independent of $M$.

**Theorem 1.** On compact intervals in the Skorokhod $J_1$ topology,
$$
 \begin{aligned}
          H_n(t)&\Longrightarrow \log(e^{-\kappa}/6)+M(t),\\
          X_{n,T}(t)&\Longrightarrow -\log N-M((-t)-).
 \end{aligned}                                                        \tag{5}
$$
The convergences hold jointly with **independent copies** for the maximum and for any fixed number of vertex-disjoint specified circuits. The empirical probability measure of the paths $X_{n,T}$ over all $T$ converges weakly in probability to their limiting law.

In particular the probability that a single limiting path is above $y$ at a fixed time is the unique $q\in(0,1)$ with
$$
                             q=\exp\{-e^y+\kappa(q-1)\}.
 \tag{6}
$$
The random translation in (5) is shared by the entire typical path. It is not an extra independent noise at each time.

There is a marked version at the extreme scale. Fix $a<b$ and $q_0\in\mathbb R$. Put
$$
 Q_{n,T}(t)=3L\big(K_T(w_{3L}(t))-k_{3L}\big)/d,\qquad
 V_{n,T}(t)=Q_{n,T}(t)/(3L).
$$
Retain just the circuits with $Q_{n,T}(a)>q_0$.

**Theorem 2.** The finite point process of triples
$$
 \left(Q_{n,T}(a),\ \max(q_0,Q_{n,T}(\cdot)),\ V_{n,T}(\cdot)\right)
 \tag{7}
$$
converges on $[a,b]$ to the following marked Poisson process, with the two paths using a common $J_1$ time change.

* Initial heights $q>q_0$ have intensity $(e^{-\kappa}/6)e^{-a-q}dq$.
* Independently for each such point take a Poisson process $\mathcal D$ on $(a,b]\times(-\infty,0)$ of intensity $ds\,e^u du$. Start the first path at $q$ and the second at zero. The first stays at $q$ until the first point of $\mathcal D$, then stays at $q_0$. The second is the running minimum of zero and the $u$-coordinates so far.

Thus the first fall has waiting time exponential of rate one and depth on the $d$ scale independently exponential of rate one, subject to the observation horizon. The visible fall is not of order $d/(3L)$, the initial spacing of rivals. More precisely, the first time of hitting $Q_{n,T}\le q_0$ and the value of $V_{n,T}$ there also converge as marks, recording no hit on the interval when appropriate.

We first prove a common arrival estimate on labelled roots, then account for the small changes of boundary that produce $N$. At the extreme scale these same changes instead thin the point process by $e^{-\kappa}$.

## 2. Labelled roots as clocks

Fix distinct prescribed circuits, not necessarily vertex-disjoint, and a bounded set $W_0$ containing all their vertices. Use a fixed order on each boundary. Choose a fixed real $D>0$ and a common horizon in size
$$
                        K=\lfloor k_h+Dd\rfloor .
$$
For $t\in[a,b]$ the probes $(w_h(t),K)$ satisfy [S, (4)][S] with suitable fixed constants by [M, (2)–(4)][M]. We use the class $\mathcal P$ in [S, §2][S]: positive-size fillings through size $K$ with interior names off $W_0$ and all proper cells of size at most $K^{4/5}$. A proper cell is the side away from the outside of a three-cycle other than the exterior. Contracting the maximal positive cells gives a root with no positive cells; the full disc is recovered uniquely by decorating its faces with discs, possibly of size zero. Labelling the root by its position names specifies a group $G$. If the root has $\ell$ internal positions assign to the entire group the coordinate
$$
                              u_G=(2\ell-k_h)/d .
$$
Its birth in the window is the first time any member is present, putting all births by $a$ in an initial bin. Ignore groups not present by $b$.

**Lemma 3 (accuracy of the coordinate).** Except with probability $o(n^{-A})$ for every fixed $A$, all members present by $b$ with $k\ge K/2$ have
$$
                           |k-2\ell|\le n^{0.49}.                       \tag{8}
$$
The same assertion holds for total raw occurrence weight of the exceptional samples.

**Proof.** Write $A_0=\sum b_i=32/27$. Under critical weights the $2\ell+1$ decorations of a given root can be sampled independently with probabilities $b_i/A_0$. Their common mean is $1/2$ by [D, (5)][D]. To see the normalization directly, if $a_\ell^\circ$ counts undecorated root shapes, the mass factor at fixed $\ell$ before sampling decorations is $a_\ell^\circ\rho^\ell A_0^{2\ell+1}$. Summing this over positive $\ell$ gives $A_0-1$ by the unique decomposition. To condition on total size $k$ one divides by $b_k$.

Replace a sampled size above $K^{4/5}$ by zero. This leaves all allowed samples unchanged, changes its mean by $O(K^{-2/5})$, and gives variance $O(K^{2/5})$, since $b_i=O((1+i)^{-5/2})$. At any $\ell\le K$, the total mean error including the extra half unit is $O(1+K^{3/5})$. Bernstein's inequality bounds the fraction violating (8) on allowed shapes, relative to all size-$k$ shapes, by
$$
 O(K^{5/2})\exp\{-c\min(n^{0.98}K^{-7/5},n^{0.49}K^{-4/5})\}.
$$
Here and below $K\le n^{1/2+2\eta}$, with $\eta<10^{-7}$ if necessary. This absorbs the full raw factor $\exp(O_C(n^{2\eta}))$ on summing over sizes and assigning unrestricted names. $\square$

For a group use the weight
$$
                W_G(t)=\sum_{D'\in G}p(w_h(t))^{2k+1}e^{-Bk/\sqrt n}.
$$
Sums below are per prescribed circuit. For $u<D$ in a fixed compact subset of $(-\infty,D)$ set $W(t,u)=\sum_{u_G\le u}W_G(t)$. Uniformly there,
$$
       W(t,u)=\Psi_{w_h(t)}(\lfloor k_h+ud\rfloor)+o(1).
 \tag{9}
$$
Indeed in full sizes the shape-name proportion in $\mathcal P$ is $\theta+O(n^{-c})$ at $k\ge K/2$ by [S, §3.1][S]; smaller sizes have discounted mass $o(1)$. By (8) a mismatch up to either side of the cutoff costs at most $O_C(L n^{0.49}/d)=o(1)$ with constants also depending on the fixed compact ranges. Here we used the step estimate of [M, §1][M]. Consequently
$$
 \begin{array}{ll}
 h=1: & W(t,u)=e^{t+u}+o(1),\\
 h=3L: & W(t,q/h)=h+t+q+o(1)\quad(q\ \text{bounded}),\\
       & W(t,u)/h=e^u+o(1),\qquad
                  W(t,u)-W(a,u)=(t-a)e^u+o(1).
 \end{array}
 \tag{10}
$$
To verify the small differences in the last two lines, the last summand of (1) divided by its sum is $(1+o(1))/d$ on these windows. In the $t$ derivative each summand acquires the factor $(k+1/2)/(d h z_h)$; the weighted mean of $k/k_h$ tends uniformly to one, by the integral estimate [M, §1][M]. At $t=u=0$ the error from the integer cutoff is $O(h/d)=o(1)$. Integrating, or taking the corresponding size differences in (9), gives (10).

### A generating-function device

Partition any selected groups into finitely many deterministic classes, for instance by $u_G$. Use a grid $a=t_0<\cdots<t_m=b$. For a class take numbers $0<z_0'<\cdots<z_m'<1$. For each group independently draw one deadline from the grid or choose no test, so that the probability of **not testing** a group born in bin $i$ (by $a$ for $i=0$, in $(t_{i-1},t_i]$ otherwise) is $z_i'$. Namely choose no test with probability $z_0'$, time $t_i$ with probability $z_{i+1}'-z_i'$ for $i<m$, and $t_m$ with remaining probability $1-z_m'$. Averaging the no-occurrence probability therefore gives the joint probability generating function for numbers of first births of groups, not numbers of diagrams. By [S, Proposition 2 and (10)][S] the exponent of this generating function is
$$
      \sum_{\text{classes}}\sum_{i=0}^m (z_i'-1)
                       \sum_{G\ {\rm in\ class}}\Delta_i W_G +o(1),
 \tag{11}
$$
where $\Delta_0 W_G=W_G(a)$ and $\Delta_i W_G=W_G(t_i)-W_G(t_{i-1})$ for $i>0$. Independent uniform variables for the triangle births are essential here; testing the very same root at several increasing times is not independent.

One can also condition on no tests succeeding at $a$ in specified classes. For these, force a deadline at least $a$ in the randomization (put $z_0'=0$), divide by the baseline avoidance, and delete the $i=0$ term for those classes in (11). This remains valid if the conditioning includes absence of the fixed embedded frames in [S, (7)][S] by any one of these times, including $a$. The log errors are uniform even for baseline prices of order $L$. If the retained sums of increments have finite limits, the bin counts thus converge to independent Poisson variables of the indicated means. Indeed taking all generating arguments close to one gives tightness by bounding the tail using $1-\mathbb E z^X$; the limiting generating functions on an open set determine the law by analyticity. Equal or endpoint arguments can alternatively be obtained by the randomization itself.

For $h=1$, (10)–(11) give, independently for each circuit, the following arrivals with $u<D$:
$$
       e^{a+u}\,du\quad\text{initially},\qquad
       e^{t+u}\,dt\,du\quad\text{later}.                              \tag{12}
$$
The point processes converge on strips bounded above strictly below $D$, including the lower tail down to $-\infty$: by (10), (11) the chance of any point with $u<-A$ tends to zero as $A\to\infty$ after $n\to\infty$. On compact rectangles convergence follows by bin counts and refinement, since the limiting counts are finite and boundaries of noninitial bins have zero intensity. The initial bin is treated separately. These statements apply also with the fixed frame conditioning just described.

## 3. The tree of small changes of boundary

Work for now at $h=1$. Fix $j\ge1$. Make a graph on three-cycles by joining $U,V$ for each **embedded primitive frame** of size $i\le j$ present at $p(w_1(a))$. As in [D, §3][D], this is a labelled simple triangulated sphere with distinct names and two distinguished faces, on $U,V$. Remove the two faces and require just the $2i$ remaining triangles. No three-cycle other than the two marked ones separates their interiors. Thus the relation is reversible. Keep track of which frame gives an edge. Write
$$
 \kappa_j=\sum_{i=1}^j r_i\rho^i,\qquad
 \sum_{i\ge1}r_i\rho^i=\kappa,\qquad r_i\rho^i=O(i^{-3/2}),            \tag{13}
$$
where $r_i$ is the count at a fixed ordered outside triple before assigning interior names [D, (7)][D].

**Lemma 4.** The components at any fixed number of vertex-disjoint specified circuits converge jointly to independent finite rooted trees with Poisson$(\kappa_j)$ offspring. The components are unchanged through $b$ with probability tending to one. More precisely their frames can with that probability be grown with all $i$ newly introduced names fresh at every step. At every node take the arrivals of §2 with $W_0$ the names of the whole observed forest. Their joint conditional limit for each fixed finite forest shape is (12), independently at all nodes.

**Proof.** Consider a fixed such growth, with the fresh labels specified. Let $\mathcal R$ be the union of its required faces and call the node triangles marked, including the initial ones. A frame is attached by its parent triangle and introduces a new marked triangle. Different spheres meet only through the marked triangles along the connecting path: indeed the set of stages containing any one name is connected in the incidence tree of nodes and frames, with a name at a node meaning membership in its triangle. This follows inductively by freshness. The configuration is therefore fresh also when grown from any other node in the same tree. Required faces of different frames are disjoint. The three edges of a marked triangle are included in the skeleton even when not incident to a required face.

We check that $\mathcal R$ forces no unexpected frame at a node. The marked boundaries are independent as mod-two one-chains, since a new mark always has a fresh vertex. Any chain in $\mathcal R$ with boundary supported on marked edges is constant over the required faces of each frame. In fact the only edges joining a given frame to other spheres are on its two marks; the dual graph of a triangulated sphere stays connected on deleting two faces. For the latter observation any proper nonempty face set has at least three boundary edges by mod-two parity. If deleting two dual vertices disconnected the cubic dual, each remaining component would have at least three edges to the deleted pair, so there would be exactly two components and no edge between the deleted vertices. One deleted vertex meets a component at least twice. Adding that vertex to that component gives a cut of size at most two, impossible. Thus the asserted constancy holds. The boundary of a chain constant on frames is the sum of the pairs of marked boundaries corresponding to the selected tree edges. It cannot be a single marked boundary, and for two given marks it determines the unique path if one exists.

Suppose a further frame from a marked $U$ were fully present in $\mathcal R$, with other triangle $V$. Its mod-two boundary shows that all three edges of $V$ belong to the skeleton. Every three-clique there is contained in one of the original spheres or initial triangles, since each sphere attached along a clique. If $V$ were unmarked, in its sphere the two marked faces would lie on one side of $V$ by primitivity. The other side would fill $V$ using $\mathcal R$, yielding a chain filling $U$, impossible. If $V$ is marked the required faces must be exactly those of the path. Gluing the path spheres along the intervening marked triangles produces a simple sphere by freshness. A path of length greater than one has a separating marked triangle in this sphere. Its complex is determined by the listed faces with $U,V$ restored, so it cannot be primitive. Hence only the designated edges are forced.

Condition now on all of $\mathcal R$ by $a$. At the nodes consider additional frames through time $b$. First take embedded frames with interior names off $W_0$. These and all the $\mathcal P$ diagrams used in §2 have required faces disjoint from $\mathcal R$, since every required face uses an interior name. Hence [S, Proposition 2][S] and (11) apply directly to their joint avoidance and generating functions. For the other embedded frames at a node, fix size $i\le j$, and let $s$ be the number of required faces shared with $\mathcal R$, $t$ the number of interior names in $W_0$. The total conditional price of each such pattern is $O(n^{-t+s/2})$. When $s=0$ we have $t\ge1$. For $0<s<2i$ we have $t-s/2\ge1/2$ by the omitted-region argument of [D, §7][D] or [W, Lemma 4][W]: join the shared faces to the outside circuit in the frame disc. Equality to zero would force the omitted part to be a single triangular cell containing the marked hole; by primitivity this is only that hole, contrary to $s<2i$. The case $s=2i$ was just dealt with. All numbers of patterns are bounded. Moreover the expected number of fresh frames at the nodes appearing between $a$ and $b$ is $o(1)$ by (13) at fixed $j$ and the ratio of the two densities tending to one.

For clarity, order the children of each vertex uniformly at random. For a fixed finite plane forest with prescribed edge sizes let $t_0$ be the sum of those sizes, $m_0$ the number of prescribed initial triples, $d_v$ the number of children at node $v$. The number of choices before ordering probabilities is
$$
                      (n-3m_0)_{t_0}\prod_e r_{i(e)}.
$$
The joint probability of the required faces by $a$ is $p(w_1(a))^{2t_0}$. Excluding further frames through $b$ costs $e^{-\kappa_j}$ per node in the limit by the preceding argument. Including the ordering factors gives
$$
           \prod_v \frac{e^{-\kappa_j}}{d_v!}
                            \ \prod_e r_{i(e)}\rho^{i(e)} .            \tag{14}
$$
Each ordered realized forest has just the indicated description: the marked faces, their required face lists and the fixed outside orders recover the frames. Formula (11) supplies the additional independent arrival laws. These limiting weights already sum to one since $\kappa_j<1$, with edge size probabilities $r_i\rho^i/\kappa_j$. Taking finite sets of trees with arbitrarily high total limiting mass proves tightness and the lemma. $\square$

## 4. Terminal fillings cannot profit from the exposed tree

We need a conditional observation. The terminal disc at a node of the tree may in principle reuse names or even faces of the tree. We may not treat those faces as independent.

**Lemma 5.** Fix a finite fresh forest as in Lemma 4. Conditional on $\mathcal R$ present by $a$, with probability $1-o(1)$ there is no positive-size edge-injective disc at a node $U$, present by $b$, of size $\le K$, with proper cells of size at most $K^{4/5}$, using any name of $W_0$ internally. This is uniform over assignments of the forest names.

**Proof.** For any nonempty set $F\subseteq\mathcal R$ let $s=|F|$, $v$ be the number of names incident to $F$, and $t'$ the number of these on $U$. Let $j'$ be the number of vertex-connected components of $F$ missing $U$. Then
$$
                  v-t'-s/2\ge (5/2)j'.                              \tag{15}
$$
For the portions meeting $U$, grow the tree from $U$. The faces selected in a frame use at least half their number in new names by the omitted-region inequality in Lemma 4, and these new names are disjoint between stages. Equality for any frame with faces selected requires the entire frame. If equality holds for a nonempty anchored portion as a whole, some entire frame incident to $U$ is selected: otherwise a first selected frame along a branch also uses all the vertices of its parent triangle, including a new name from an omitted stage, giving a strict gain. For a vertex-component missing $U$, charge the first contributing frame in growth order at the full price of its incident vertices. A nonempty subset of an embedded frame has vertex count minus half the face count at least $5/2$, by the simple planar edge bound and at least three edges on its mod-two boundary. Subsequent contributing frames have nonnegative incremental price. This also works in other trees. Applying these arguments separately to the disjoint vertex-components proves (15).

If the event occurs, take the earliest witness at $U$ in the size-cost order of [M, §2][M], and protect one particular internal occurrence of a name in $W_0$. Reject fresh tests by $a$ on positive cells of size through $J=\lceil n^{a_{\rm loc}}\rceil$, where $a_{\rm loc}$ is the exponent in [M, §2][M], not the left time endpoint. Exclude only cells containing the protected position internally (at most $J$ by nesting) and cells whose bare test is in $\mathcal R$ (at most $|\mathcal R|$). All remaining tests use no exposed faces, since we take fresh names off the witness and $W_0$. As in [S, (11)][S] the conditional screening cost, given also that the witness occurs, is at most
$$
                           e^{-Bk/\sqrt n+O(n^{-a_{\rm loc}/2})}        \tag{16}
$$
outside the exceptional score samples for $k\ge n^{1/8}$. One can choose the protected occurrence by a fixed rule on each candidate; there is no counting factor for it. Below that size the factor $e^{-Bk/\sqrt n}$ can be inserted at cost $1+o(1)$.

At fixed size compare to the unrestricted sample of all shapes with independent uniform names. For a particular intersection $F$ with $\mathcal R$ the raw price relative to unconditional occurrence by $b$ increases by at most $O(n^{s/2})$. As $s$ is bounded, this does not matter for exceptional scores with their exponential estimate in [M, Lemma 2][M]. Nor does it matter for degrees above $L^2$ after discount: the degree tail in [M, §5][M] is superpolynomially small. The total discounted mass of all sizes is bounded here by (1), (2) at $h=1$. If $s=0$, the chance in the name sample of a hit on $W_0$ is $O(K|W_0|/n)=o(1)$.

For $s>0$ split the $v$ names on the selected triangles into their actual occurrences in the disc, adding the prescribed outer position for each of the $t'$ names if not already used. Let $v'$ count all these positions. There are only boundedly many splitting patterns. The number of unanchored components in positions is at most $j'+v'-v$, counting an added outer position as anchored. Hence at degree at most $L^2$ there are at most
$$
                  O\big(K^{j'+v'-v} L^{O(1)}\big)
$$
placements in a given shape by following incident faces from a chosen starting position in each component. The name price is $n^{-(v'-t')}$. After multiplication by $O(n^{s/2})$ this gives a power saving by (15) and $K\le n^{1/2+2\eta}$, unless $j'=0$, $v'=v$ and (15) is equality.

In this last case the placed faces include an entire frame incident to $U$, with no splitting. Capping the disc at $U$ gives a sphere containing this frame and its cap, a sphere minus the opposite open face. The complementary cell therefore has size $k-O(1)$, violating the proper-cell cutoff for $k\ge K/2$. At smaller sizes the discounted weight through $K/2$ is polynomially small by the integral estimate [M, §1][M] (indeed the exponential endpoint factor has been at least square-rooted). It absorbs the polylogarithmic placement factors left in the equality case. Summing the boundedly many patterns proves Lemma 5. $\square$

## 5. The ordinary clock

We now justify why a tree suffices, even though the filling being minimized ranges over all diagrams. Continue with $h=1$ and a fixed large $D$. At each time $t\in[a,b]$ with a filling of size at most $K$, take its first such disc in the size-cost order. It is enough to count candidates that can be first **at any time in this interval**. Each must be present by $b$ and reject all cheaper fresh tests by $a$. Thus their probabilities are bounded in the unrestricted sample by the discounted price (16), with the score exceptions negligible and the small-size convention of §4. In particular with probability $1-o(1)$ none is of size below $K/2$. This argument does not require a union bound over times.

For sizes $K/2\le k\le K$ in the shape sample, strip off primitive frames successively as follows. A decoration larger than half the current size is unique and its removal yields a primitive frame of the complementary size $i$; continue in the decoration. In the absence of such a decoration the remaining shape is balanced. Stop and count a failure if we would use a frame larger than $j$ or have already used $m$ frames, for fixed $j,m$. The probability bounds below are for unrestricted shapes, so they may be used to charge any failures of possible first diagrams by (16).

* At depth at most $m$ before such a failure the remaining size is at least $K/2-mj$. For any prescribed sequence of removed sizes $i_1,\ldots,i_s\le j$ the shape fraction equals
$$
                    \left(\prod_{\nu=1}^s r_{i_\nu}\rho^{i_\nu}\right)
                    b_{k-\sum i_\nu}/b_k
$$
by [D, (8)][D] and uniqueness of the decomposition. The ratio is bounded by an absolute constant for large $n$. Hence the probability of reaching depth $m$ is $O(\kappa^m)$. A first oversized frame contributes $O(m\sum_{i>j} r_i\rho^i)$, using $b_{k'-i}/b_{k'}=O(1)$ for $i<k'/2$ in the residual size $k'$.
* A balanced terminal disc with some cell larger than $K^{4/5}$ costs $O_m(K^{-1/5})$ by the mean of the proper-cell counts [D, §3][D]. The at most $mj$ removed positions have distinct names off the initial circuit with probability $1-O_{m,j}(1/n)$ in the unrestricted name sample.

These fractions multiply bounded total discounted prices, with constants allowed to depend on $D,a,b$. Consequently on first taking $n\to\infty$, then $j\to\infty$, then $m\to\infty$, the failure probability tends to zero. The stripped prefix now gives an actual path of the component in Lemma 4: all its frames are embedded and born by $b$, and those components are unchanged from $a$. The terminal disc is in $\mathcal P$ at the last node by Lemma 5, with high probability. To justify this application, for each fixed $j$ first restrict to finitely many tree shapes of arbitrarily high limiting probability. For each such shape the expected count of specified forests realized by $a$ is bounded by the counting before (14), even without the exclusion of further frames. Thus the uniform $o(1)$ of Lemma 5 is summable here. Conversely any member of $\mathcal P$ at any node of the component can be glued back along the path to give an admissible filling. All attaching triangles are distinct in the successive spheres, the path is fresh, and the new internal names avoid the entire forest. Its size increases by at most the sum of the frame sizes, bounded on the finite shape restriction.

The total discounted weight of $\mathcal P$ below $K/2$ is $o(1)$; in fact **existence** of such a disc at the nodes has probability $o(1)$ by taking group minima restricted to these sizes as in [S, §3.1][S]. Conditional on the forest faces it has the same law before the extra frame exclusions. The size discrepancy (8) therefore applies to all relevant arrivals. Up to an error tending to zero uniformly after division by $d$, the running minimum at the initial circuit is the minimum of the group coordinates born so far at any node, with $t$ added. Here it suffices that at least one initial group has $u<D-1$: then it and its path fit below the horizon $K$ even with the bounded gluing cost. The probability of lacking this at the initial node tends to $\exp(-e^{a+D-1})$ by (12). We let $D$ grow last. All these estimates concern the paths on the whole fixed interval.

For a tree of size $N_j$ the superposition of (12) is a Poisson process of intensity $N_j e^{s+u}ds\,du$ with all points at $s\le a$ read at $a$. The running minimum is a continuous operation into $J_1$ at finite configurations with distinct times after $a$, no endpoint atom at $b$, and distinct levels: under small perturbations match the finitely many record times by a piecewise linear increasing time change. One may restrict to finite configurations by the upper and lower truncations of §2. The uniform size discrepancy also covers the possibility that a group later supplies a second cheaper diagram. Since $N_j$ tends in law to $N$ by (13)–(14) (or by thinning a single finite Poisson$(\kappa)$ tree), the successive error bounds prove convergence to
$$
        t+\min\{u:s\le t\},\qquad
        (s,u)\ \text{Poisson with intensity }N e^{s+u}\,ds\,du
        \ \text{conditional on }N .                                  \tag{17}
$$
In (4) put $s_{\rm birth}=-s$ and $u=-q-\log N$. This gives exactly (17) in law, with the left limit in (5) because births at the current time are included. This proves the ordinary path limit, jointly and independently at disjoint initial circuits. The one-time tail is $\mathbb E e^{-N e^y}$; the branching recursion gives (6), with uniqueness since the right side is a contraction on $[0,1]$.

## 6. The initial extreme and its next competitors

Switch to $h=3L$. Fix $m$ distinct circuits $T$, now allowing shared vertices, and a fixed $q_0$. Let
$$
                   E=\{Q_{n,T}(a)>q_0\text{ at all }m\text{ circuits}\}.
$$
The budgets are $\lfloor k_h+dq_0/h\rfloor$. By [S, Corollary 3][S] and (9)–(10),
$$
                  \Pr(E)=\exp\{-m(h+a+q_0+\kappa)+o(1)\}.             \tag{18}
$$
All estimates below for fixed $m$ are uniform over the distinct circuits. Work with a fixed horizon parameter $D>0$ and $W_0$ equal to all their vertices.

Let $B_j$ exclude the embedded frames of sizes $1,\ldots,j$ off $W_0$ at these circuits by $a$, and exclude every group birth by $a$ with $u_G\le q_0/h$. Then
$$
                 \Pr(B_j)=\exp\{-m(h+a+q_0+\kappa_j)+o(1)\}
 \tag{19}
$$
by [S, Proposition 2][S]. We claim that, for fixed $j$,
$$
                            \Pr(E\setminus B_j)=o(\Pr(E)).
 \tag{20}
$$
An embedded frame here gives another circuit with a fresh name; absence of fillings there with the budget decreased by $j$ is necessary for $E$ if we restrict its filling interiors to avoid all prescribed and frame names. By [S, §4][S], imposing the analogous restrictions at the original circuits too gives a total upper bound $O_j(e^{-(m+1)(h+a+q_0)+o(1)})$ for $E$ together with any such frame. For the grouping cutoff, increase $q_0$ by $2h n^{0.49}/d=o(1)$ in $E$. This changes its probability by $o(\Pr(E))$ by (18); formula (18) is uniform also for this perturbation. The stronger event precludes all the indicated groups by (8), apart from a superpolynomially small error. A smaller member below $K/2$ would already violate $E$. This proves (20).

We can therefore analyze any bounded statistic conditionally on $B_j$ in place of $E$ with total variation error tending to zero as $n\to\infty$ then $j\to\infty$, by (18)–(20). We use **one** group birth per root, regardless of how many diagrams it subsequently supplies. Form the following point processes at each circuit:
1. For groups present by $a$ with $h u_G>q_0$, place an initial point at $h u_G$.
2. For groups first present in $(a,b]$ with $u_G<0$, place a point at their birth time and $u_G$.

On bounded initial height intervals above $q_0$ the first process converges, conditionally on $E$, to a Poisson process of intensity $dq$. The second converges to $\mathcal D$ in Theorem 2. All limits are independent, including across the circuits.

To see this, first use (11) given $B_j$. In the strips $q_0<h u_G\le A$ the initial increments tend by (10) to the lengths of their height intervals. All subsequent increments in such bounded strips tend to zero, since the terms $t-a$ cancel between their two ends in (10). Below $u_G\le-\varepsilon$ the baseline excludes all births through $a$ for large $n$; the future increments give exactly the integrals of $ds\,e^u du$. For the band $-\varepsilon<u_G\le q_0/h$ the subsequent count has limiting mean parameter $(b-a)(1-e^{-\varepsilon})$, hence vanishing probability of nonemptiness as $\varepsilon\downarrow0$. The portion between $q_0/h$ and zero, when $q_0<0$, is covered by the bounded strips. Similarly the limiting late count at $u_G<-A$ has parameter $(b-a)e^{-A}$. This proves the assertions by (11), truncation and (20). In particular new births in any fixed strip $q_0<h u_G\le A$ are negligible **even if other groups in the strip were already present**.

It remains to check that conditional on $E$, these are really the competitors for the minimum. For increasing bad events up to time $b$ the unconditional upper bounds continue to hold given $E$ by Harris. We deal separately with a frame arriving strictly after $a$.

* Any diagram at a prescribed circuit below $K/2$ costs $o(1)$ by (16) on the first witness and the small-size estimate [M, (4)][M]. Likewise a positive-size diagram through $K$ satisfying the cell cutoff but hitting $W_0$ internally costs $o(1)$ by protecting one hit as in Lemma 5, now without any exposed faces. The extra name factor $O(K|W_0|/n)$ multiplies only $O(L)$ discounted mass.
* A diagram through $K$ with some proper cell larger than $K^{4/5}$ is handled as follows. Below $K/2$ it is already covered by the preceding event. At larger sizes, if some root decoration has complement size $i<N_0=\lceil n^{1/10}\rceil$, it exhibits a primitive frame. The probability of a frame in $j<i<N_0$ is at most $(1+o(1))\sum_{i>j}r_i\rho^i$ per circuit by raw counting, including nonembedded names with distinct image edges. At $i\le j$, internal repetitions or hits on $W_0$ cost $O_j(1/n)$. The event that a frame first arrives during $(a,b]$ is not increasing. Write $p_s=p(w_h(s))$. Designate one required face arriving in $(p_a,p_b]$ and expose every other birth time. Given these times and $E$, the chance for the designated face to do so is at most $(p_b-p_a)/(1-p_a)$: $E$ can at most require that its time exceed $p_a$. The remaining $2i-1$ faces all arriving by $p_b$ is increasing in the face sets, so has conditional probability at most $p_b^{2i-1}$ by Harris. The total for $1\le i\le j$ is thus $O_j(\sum_i n^i(p_b-p_a)p_b^{2i-1})=o(1)$. For the remaining small frames present by $a$ use (20) directly, not an unconditional small-probability claim.
* Finally consider any diagram through $K$ with all decoration complements at least $N_0$ but some root decoration larger than $K^{4/5}$. Take the first witness to these two restrictions, without imposing a lower size cutoff. As in [S, §4][S], avoiding loss of the complement condition requires discarding tests on $O(N_0+J)$ positive cells. Protect one of the large decorations as well: only if its size is within $J$ above $K^{4/5}$ need one discard tests in it, at cost $O(p(w_h(b))(K^{4/5}+J))=o(1)$ in price. The root is unchanged by the other tests. Thus (16) still applies with $o(1)$ error in the exponent. At sizes $k\ge K/2$ the shape fraction under these restrictions is
$$
                  O(K^{-1/5}+N_0^{-1/2}).
$$
The first term bounds the balanced case by proper-cell counts, the second uses (13) and $b_{k-i}/b_k=O(1)$ for $N_0\le i<k/2$. This pays even for $O(L)$ discounted mass. The smaller sizes cost $o(1)$ as before.

All other diagrams through $K$ are in the groups just analyzed. The exceptions in (8) are negligible even relative to (18). Thus as soon as an initial point is found by some fixed height $A>q_0$, the path minima can be read from the smallest group coordinate born so far, up to $h n^{0.49}/d=o(1)$ in the $Q$ scale, and the horizon never binds. The conditional probability that no such point is found on a specified circuit tends to $e^{-(A-q_0)}$; let $A$ grow. The first initial point has height $q_0+\mathrm{Exp}(1)$; it exceeds the floor by a positive amount. After time $a$ no relevant new competitor arrives in the bounded $h u_G$ strip, with high probability. Each late point remaining after the truncation $u_G\le-\varepsilon$ is below the floor by a diverging amount on that scale. All the diagrams in an earlier group have almost the same scaled cost by (8). As a result the first hit of the floor, if any, is **at the birth of the first such late group**, and the actual depth on the $V$ scale then differs from its coordinate by $o(1)$. The joint path conclusion conditional on $E$ follows by matching record times, then removing truncations as for (17). This also proves convergence of the stated hitting marks, which would not follow merely from convergence of the clipped paths.

## 7. The last circuits and the reversal law

For each fixed $m$, multiply the uniform conditional limit of §6 by (18) and sum over ordered distinct circuits. Since
$$
               \left(\binom n3\right)_m e^{-mh}\longrightarrow 6^{-m},
$$
the resulting factorial measures converge to the $m$-fold products of the finite measure specified in Theorem 2. This proves convergence of the marked point process. More explicitly, the count is tight by the first moment, as are the marks by the single-circuit conditional limit. Joint factorial moments on any disjoint continuity sets converge to the independent Poisson moments; these determine the law. This proves Theorem 2.

For the maximum, the clipping in (7) can be removed by taking $q_0$ sufficiently negative. Indeed the chance in the limit that there is no point surviving above this floor to $b$ is
$$
                       \exp\{-(e^{-\kappa}/6)e^{-b-q_0}\}.
$$
All circuits not retained are below the floor throughout, by monotonicity before adding $t$. For fixed floor the clipped maximum with $t$ added is continuous as a path operation at the limiting finite configuration almost surely: the death times in the open interval are distinct, and we can use one time change to align them all. In detail, take disjoint small neighbourhoods of the limiting jump times. On each use the matching for the jumping path there and interpolate to the identity in the unused portions of the neighbourhood; all other limiting clipped paths are constant there. The surviving initial points of intensity $(e^{-\kappa}/6)e^{-a-q}dq$ have independent death delays exponential of rate one. Their joint intensity in height and actual death time, for deaths after $a$, is $(e^{-\kappa}/6)e^{-q-s}dq\,ds$. Letting the floor decrease gives (4) with the shift in (5).

For the empirical assertion, the mean of the empirical integral of any bounded continuous path function converges by §5. Its variance tends to zero by the disjoint two-circuit limit, since pairs sharing a vertex have proportion $O(1/n)$. A countable convergence-determining class on the path space gives weak convergence in probability. For a fixed number of disjoint circuits their joint law with $H_n$ is unchanged on a uniform ordered choice of such circuits by permutation symmetry. This choice differs by $O(1/n)$ in total variation from independent uniform choices with replacement. Conditional on the complex process the latter paths have the empirical product law. Since that law converges in probability to a deterministic measure, the joint limit factors. This completes Theorem 1. $\square$

The two Markov descriptions behind (5) are useful. In the maximum process remove the constant shift and put $Z(t)=e^{-M(t)}$. The change $x=e^{-q}$ turns the survivors at time $t$ into a homogeneous Poisson process on $(0,\infty)$ of rate $e^{-t}$. Multiplying their positions by $e^{-t}$ gives unit rate, and $Z$ is the smallest position. Between deaths it obeys $Z'=-Z$. Conditional on the current minimum, higher positions form a fresh unit-rate process above it. Until the minimum dies, thinning by independent survival and shrinking positions preserve this description. At death the new gap is therefore independently exponential of rate one. By induction, $Z$ has unit-rate jumps of independent exponential sizes and exponential decay between them. This also shows directly why its one-time law is exponential.

By contrast the typical process conditional on $N$ has slope $+1$ between jumps, with instantaneous jump rate $N e^x$ at value $x$ and downward jumps of independent exponential sizes. This follows by restricting (17) to new points below the current record. The equality of its law with the negative of the time-reversed maximum, up to translation, is a path identity in distribution, not just the matching of two marginal formulas.

## 8. What is shared between distant windows?

The same method distinguishes the effect of a long-lived local tree from the independent high-cost arrivals.

**Corollary 6.** Use a bounded number of centres $w^{(i)}$ in the range of (2), each with its own $d,k_h,z_h,w_h(\cdot)$ and the same compact time interval.

1. If $L|\log(w^{(i)}/w^{(j)})|\to\infty$ for every different pair, the ordinary processes at a single specified circuit converge jointly to (5) with the **same** $N$ but independent copies of $M$.
2. If only $L^2|\log(w^{(i)}/w^{(j)})|\to\infty$, the corresponding maximum processes converge jointly to independent copies of their limit.

**Proof.** For the first assertion the embedded frames of any bounded forest can be tested at the earliest density, with $o(1)$ cost to require no change all the way to the latest. The ratio of these densities tends to one. The horizon cutoffs for proper cells in the root argument may all be taken to be the common largest $K^{4/5}$. In (8) use this largest $K$ for truncating decorations; the proof is uniform. Every smaller horizon is still much larger than this cutoff. All estimates of §§3–5 apply separately with that convention: in particular at size $k$ in a smaller top band the balanced-shape exception is at most $O(kK^{-6/5})$.

The root bands $|2\ell-k_1^{(i)}|\le A d^{(i)}$ for any fixed $A$ are disjoint for large $n$. In fact $k_1$ decreases with $w$, and the endpoint integral in [M, (2)][M] at price one gives
$$
             z_1-\tfrac52\log z_1=
             \tfrac54 L+\tfrac32\log(1/w)+c_0+o(1)
$$
for a constant $c_0$. For $w^{(i)}<w^{(j)}$ we therefore have $z_1^{(i)}\ge z_1^{(j)}-o(1)$, while $(1-w^{(i)}/w^{(j)})z_1^{(j)}\to\infty$. This proves the separation. Apply (11) simultaneously, assigning each group deadlines only in its own band. Let $A$ increase after taking the limit, using the tail bounds of §2. Lemma 4 now gives precisely the common tree and the independent arrivals conditional on it.

For the second assertion one may start by testing the joint initial heights and paths of the marked processes (7) at the several centres. Tuples with all circuits distinct use exactly §6 simultaneously, with the largest horizon and the common cell cutoff as above. In the test of a given group use only its own circuit's deadlines. Thus the factorial measures for these tuples factor into the individual limits. To bound tuples repeating a circuit at different centres, it suffices to retain the initial exceedances. Each such probe has price $3L+a+q_0+o(1)$ with clock coordinate $w^{(i)}_{3L}(a)$. For two different centres the clock separation in [S, (2)][S] goes to infinity by hypothesis (the endpoint adjustments change it by $O(1)$). The two-probe estimate [S, (15)–(16)][S] applies without the sweeping centering: use a common price level $3L+a+q_0-1$ in its proof, which needs only $V=(3+o(1))L$. Hence the total price at this repeated circuit is $3L+\omega(1)$. Each other distinct circuit costs at least $3L-O(1)$. By [S, Corollary 3][S] this gives $o(1)$ after counting the choices of all distinct circuits in the tuple. The proof of §7 now gives the second assertion. $\square$

## References

* [D] [The fine window for triangular discs][D], §§3, 7.
* [W] [A polynomial window for simple connectivity, and a singular correction from pinched discs][W], Lemma 4.
* [M] [The last triangle to obtain an edge-injective disc of bounded size][M], §§1–2, 4–8.
* [S] [Sweeping the edge-injective filling window][S], §§2–5.

[D]: triangular-disc-poisson-window.md
[W]: simple-connectivity-window.md
[M]: edge-injective-extreme-window.md
[S]: sweeping-the-edge-injective-window.md
