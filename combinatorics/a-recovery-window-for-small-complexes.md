# A recovery window for small complexes
## Uniform relative cost, Gevrey bounds and finite blocks of coefficients

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 固定一份至多 $k$ 张面的旧表，再添加随机三角面。只要环境规模 $n$ 是 $k$ 的充分大次幂，无论旧表有多复杂，整份随机复形的分歧判值都很可能保持旧表的答案。这不是单调性：原来的分歧可能被新填盘消除，原来没有分歧也可能生出新的分歧。关键是相对于任意旧表，新加的几何复杂度只由这一步的亏损控制，不取决于旧表的二阶同调。由此既得到可以随 $n$ 增阶的渐近展开，也得到一个有限解码器。一次读取前 $2k$ 个系数、每个 $O(k\log k)$ 位精度，就足以恢复至多 $k$ 张面的全部输入的真假表；反向只需至多 $O(k)$ 张面的判值，且能算到任意精度。即使只问一个标量概率，在下述多项式尺寸上，恢复整张表所需的精度也恰为 $\Theta(k\log k)$ 位。没有运行时间保证。

## 1. Main results

On the complete graph on $[n]$ take the random face set $X$ in either of two models:
independent triples of probability $p=c/\sqrt n$, or a uniformly random set of $\lfloor Np\rfloor$ triples, $N=\binom n3$. A filling of a triangular circuit is a triangulation of a disc on that boundary with vertex names, taking each face nondegenerately to a present triple. Write $s$ for the number of distinct face images used more than once and $r$ for the number of faces of the disc minus the number of distinct images. For an integer $j\ge0$, $f_j(X)$ is one if some triangular circuit has an $s\le j$ filling on $X$ but no $r\le j$ filling there. Otherwise it is zero. Only vertices incident to the given faces are used in evaluating $f_j$.

Set
$$
     c_*=\sqrt{27/256},\qquad x=n^{-1/2},\qquad
     \sigma=\min(1,\log(c_*/c)),\qquad \tau=\{Np\}.
$$
Logarithms are natural unless marked. Write $a_l(j,c,\tau)$ for the formal coefficients in §2 for the chosen model, independent of $\tau$ in the independent model. Use $\tau=0$ when $c=1/4$, $n=4^m$, $m\ge3$.

**Theorem 1.** There exist absolute constants $a>0$ and $C\ge1$ such that the following hold uniformly for sufficiently large $n$, in both models, over
$$
            0\le j\le n^a,\qquad 1/8\le c<c_*,
                          \qquad \sigma\ge n^{-a}.
$$

1. For **every** specified old set $Z$ of at most $n^a$ faces,
   $$
   \Pr\{ f_j(X)\ne f_j(Z)\mid Z\subseteq X\}
      \le C n^{-1/2}(1+|Z|+\sigma^{-1})^C\le n^{-1/3}.              \tag{1}
   $$
   We prescribe presence, not absence. The estimate is uniform in the choice of $Z$, not a simultaneous assertion on one draw of $X$.
2. At every $1\le L\le n^a$,
   $$
    \left|\Pr\{f_j(X)=1\}-\sum_{l=1}^L a_l(j,c,\tau)x^l\right|
       \le x^{L+1}\left(\frac{C(L+1)}{\sigma}\right)^{C(L+1)} .      \tag{2}
   $$
   We can take $a$ small enough that at $L=\lfloor n^a\rfloor$ this is at most $\exp(-n^a\log n/5)$. The coefficients themselves satisfy
   $|a_l(j,c,\tau)|\le(Cl/\sigma)^{Cl}$ for every $l\ge1$, without a size restriction on $j$. In particular this is a finite-order Gevrey bound at fixed $c$.

For a deterministic interpretation let $F_{k,j}$ be the table of $f_j(Z)$ for all unlabelled sets of at most $k$ faces in a fixed effective order. Our second statement gives quantitative versions of the degree comparison in [The coefficients know halting][A].

**Theorem 2.** There exist absolute positive integers $D,D'$ with the following properties for all sufficiently large $k$ and $J\le j\le k$, where $J$ is the constant in [The information in a reuse budget][H]. Fix $c=1/4$, use either model and put
$$
 m=\lceil D\log_2(k+2)\rceil,\qquad n=4^m,\qquad
                         t=(m+3)k+8 .
$$

* A single rational approximating $\Pr\{f_j(X)=1\}$ at this $n$ to absolute error $2^{-t}$ suffices to compute $F_{k,j}$ from $k,j$.
* Alternatively it suffices to give rational approximations to $a_1,\ldots,a_{2k}$ at this same absolute precision per coefficient. **All queries are fixed in advance.**
* Conversely, from the single table $F_{D'k,j}$ one computes the first $2k$ coefficients **to arbitrary Cauchy precision**, and in particular an approximation to the probability at the stated precision.

These are uniform algorithms with promises on the approximations. No claim is made that the decoder terminates on invalid answers. The precisions are absolute binary precisions, not bounds on the running time or on the encoding length of an arbitrarily chosen rational. Dyadics suffice. The choice of $n$ is polynomial in $k$. In particular a single answer of the first kind also gives every precision of a positive constant times $k$ initial coefficients, as made explicit in §7.

**Theorem 3.** With $k,j$ supplied, each of the following has shortest plain description length $\Theta(k\log(j+2))$ in the range of Theorem 2:

* a rational meeting the first precision requirement;
* a rational block meeting the second;
* a program giving a Cauchy name for the first $2k$ coefficients.

The lengths refer to the shortest valid choice in each case. Moreover the orders of **precision** and **prefix length** in the first two reductions cannot be improved. For some $\delta>0$, no fixed decoder can recover $F_{k,j}$ for every valid answer at infinitely many such pairs $(k,j)$ using either

* a single approximation of the same probability, at only $t'\le\delta k\log_2(k+2)$ bits of absolute precision; or
* a prefix of at most $\delta k$ coefficients, even with access to arbitrary Cauchy precision there.

The decoder may also be told $t'$ or the prefix length. This is a worst-case guarantee over valid names, not a restriction on extra information encoded in a specially selected name.

## 2. The algebra of the expansion

For finite face sets put $v(U)$ equal to their number of incident vertices,
$$
 q(U)=|U|-2v(U),\qquad
 b(U)=\sum_{V\subseteq U}(-1)^{|U|-|V|} f_j(V).
$$
No triangle is marked in taking $|\operatorname{Aut}U|$. With $v=v(U)$ and $k=|U|$, define
$$
 R_{v,k}(x)=\prod_{i=0}^{v-1}(1-i x^2)\cdot
 \begin{cases}
 1,&\text{independent},\\
 \displaystyle\prod_{i=0}^{k-1}
    \frac{1-6(i+\tau)x^5/[c(1-x^2)(1-2x^2)]}
         {1-6i x^6/[(1-x^2)(1-2x^2)]},&\text{uniform}.
 \end{cases}
$$
Hold $c,\tau$ fixed when taking Taylor coefficients. Then
$$
 a_l(j,c,\tau)=
   \sum_{q=1}^l\ \sum_{[U]:\,q(U)=q}
      \frac{b(U)c^{|U|}}{|\operatorname{Aut}U|}
                       [x^{l-q}] R_{v,|U|}(x).                      \tag{3}
$$
Indeed the term of a given type in the **finite** inversion of the probability is $b(U)c^k x^{q(U)}R_{v,k}(x)/|\operatorname{Aut}U|$ for $v\le n$, by the injective labellings and the falling factorial of the sample size. Our task is to justify quantitative truncation.

We recall the deterministic response rule of [A, §§2–3][A]. Suppress the index $j$ on $f$ for now. At a state $Q$, if $f(Q)=0$, take all minimal nonempty additions $R$ giving value one. If $f(Q)=1$, specify one discrepant circuit of $Q$, and take all minimal additions giving an $r\le j$ filling there. Additions consist of faces outside $Q$. If the value changes on passing to any superset, that superset contains one of these responses.

Each response has a generator, a record $W\subseteq Q\cup R$ with $W\setminus Q=R$. A record consists of the required triples of a filling irredundant in all individual face counts, zeros included, together with its circuit. Descent gives the generator by minimality of $R$. In the first case the record at a discrepant circuit is heavy, meaning that a face is used at least three times; in the second case the circuit is fixed on the old names.

We use [A, Lemma 2][A]:
$$
                h=q(Z\cup R)-q(Z)\ge1
            \qquad (Z\supseteq Q,\ R\not\subseteq Z).               \tag{4}
$$
Recall why. A fixed-circuit record costs at least one unit when it adds faces. A heavy record with no common face has $q(W)\ge1$. In the remaining case the only possible exception is equality of the two levels. By [Logarithmic islands, Lemma 3][I] the new part is then a triangular disc with fresh interior and one omitted face. Its initial rim has an $s\le j$ filling on $W\cap Z$. But $Q\cup(R\cap Z)$ still has value zero, so on that set the initial rim has an $r\le j$ filling. The fresh part added once gives this latter bound at the discrepant terminal circuit in $Q\cup R$, a contradiction. Strictness holds even if $Z$ contains faces that have nothing to do with $Q$.

## 3. The boundary charge is relative

Here is the geometric estimate that keeps the constants in (1)–(2) independent of old topological complexity. For a nonbare record restore the cap at its circuit and normalize by splitting each vertex according to components of its link. The closed image $Y$ has the same edges and faces bijectively. Its links and face adjacency across edges are connected, every edge has degree at least two, and the interface of **every** proper partition of its faces into two nonempty parts contains a cycle. These facts are recalled in [A third Brownian family, §2][T]. The interface rule follows by pulling the partition back to the source sphere: a simple circuit on the interface in the source mapping to a forest could be erased at zero face cost. We also use planarity of the pieces cut on edges of degree greater than two, with vertex visits separated, by [The powers beside the rate, Lemma 3][B].

Colour any nonempty proper subset of the faces red, the rest white. Red edges and vertices are those incident to red faces. Call the remaining edges fresh. Let $v_0,f_0$ count nonred vertices and white faces. Define
$$
    L_0=\#\{\text{white side incidences on red edges}\}
               +\sum_{\text{fresh }e}(\deg_Y(e)-2).
$$

**Lemma 3 (relative boundary charge).** One has
$$
                          L_0\le18(f_0/2-v_0).                     \tag{5}
$$
In particular there is no additive term involving the branching in the red part.

**Proof.** We combine the filtrations in [Filling discs with a sparse set of branch edges, §2][D] and [T, (12)][T]. Over $\mathbb F_2$ let $\beta$ be the relative second Betti number with respect to the red subcomplex. Thus the relevant chains are sets of white faces whose boundaries lie on red edges. By the relative Euler formula and vanishing of relative $H_0$,
$$
                        v_0-f_0/2\le\beta-L_0/2 .                  \tag{6}
$$
It suffices to show $\beta\le4(L_0-2\beta)$.

Take the union of all supports of these relative cycles, called the core. Split it into components by adjacency across fresh edges. A cycle restricted to one component is again a relative cycle. In each component first take a minimal nonempty relative cycle support, touching a red edge if the component does. Thereafter take a minimal nonempty support in the restriction of the cycle space to the as yet untaken faces of the component, always touching a fresh edge used earlier. This is possible by connectivity and because a binary subspace is spanned by its minimal supports: subtract smaller supports until minimal. Each step increases by one the cycle dimension on the taken faces. In fact restriction to the new step has kernel the old supported space and the new support admits only one nonzero restriction supported inside it.

At a step call red and previously used edges old. Any newly used edge has at least two incidences in the step by parity. The number $t$ of side incidences on old edges is either zero or at least two; when two they are on the same edge, since the binary boundary cannot consist of one or two distinct edges in a simple graph. Let $h_0$ be the number of steps with $t=0$, exactly the starts of components having no red contact. Let $N_2$ count the steps with $t=2$, $D_0=\sum(t-2)_+$, and let $r_0$ count incidences of noncore white faces on red or core edges. All incidences on old edges are paid for in $L_0$: on a fresh edge the first step using it already contributed at least two sides. Thus
$$
               L_0\ge 2(\beta-h_0)+D_0+r_0,\qquad r_0\ge3h_0 .
$$
For the latter inequality each component with no red contact has a cyclic interface with the rest, necessarily on fresh edges met by noncore faces, with distinct charges between components.

At a two-incidence step at least **two distinct** newly used edges must be touched later or by noncore faces, by the interface rule on this step. Charge them to the step first using them. A later two-incidence step can meet at most one such edge; all steps with $t\ge3$ together pay at most $3D_0$. Therefore
$$
                   2N_2\le N_2+3D_0+r_0,\qquad
                   \beta\le h_0+4D_0+r_0 .                   \tag{7}
$$
Now $L_0-2\beta\ge D_0+r_0/3$ and $\beta\le4(D_0+r_0/3)$. This proves (5) via (6), including the empty core case. $\square$

### Counting only the difference

At a response $R$ of any state $Q\subseteq Z$ write $D=R\setminus Z$, $\ell=|D|\ge1$, $z=|Z|$. In this paragraph count the possible **sets $D$**, not generators, responses, or old subsets.

**Lemma 4.** At prescribed $\ell$ and $h=q(Z\cup D)-q(Z)$ the number of these differences up to permutations of names outside the old vertices is at most
$$
                 c_*^{-\ell}[C(1+\ell+z)]^{Ch}.                    \tag{8}
$$
This holds even for the union of the choices over all the states $Q\subseteq Z$ and all possible fixed circuits. On $[n]$ it is enough to multiply (8) by $n^{(\ell-h)/2}$.

**Proof.** For a generator $W$ we have $D=W\setminus Z$. A new bare face is immediate, since the names of the specified killed circuit are old. Otherwise on $Y$ colour the shared faces red and the other required faces white. Colour the cap white in the free case and red for a specified circuit, with respective indicators $\iota=1,0$ for a white cap. When both colours occur, let $t$ count hits among the $v_0$ vertices on old names or names already used earlier among those vertices in any one order. Red vertices have old names, and every off-red vertex lies on a white required face: even at a white cap its edges have degree at least two. Therefore
$$
                       h=f_0-\iota-2(v_0-t),
          \qquad L_0\le9(h+\iota-2t).                               \tag{9}
$$
In particular $t\le(h+1)/2$.

Take just the new required triangles, pairing sides only across fresh degree-two edges with both faces retained. On separating the visits this gives planar surfaces with boundary: they are regions of the pieces cut along branch edges, with the omitted faces removed and with visits separated, as in [T, §3][T]. A slight inward displacement realizes the regions as subsurfaces. No component can lack boundary, by connectedness across edges to the omitted cap. The exposed side count is at most $3L_0+3$, since on a fresh branch edge $\deg e\le3(\deg e-2)$ and removing a white cap leaves at most three additional exposed neighbours across ordinary edges.

Every interior vertex here comes from a nonred normalized vertex, and no normalized vertex with such an interior visit can have a second visit. Indeed its uncut link circle is already a whole connected link of $Y$. Consequently the surplus of the number of surface vertices over the number of **new names** is at most $3L_0+3+t$, by bounding the boundary visits by the number of exposed sides. This treats identifications as well as hits on old vertices.

In the remaining free case without shared faces, use $d,w$ as in [T, (8)][T], so $d+w=(5+q(W))/2$. If $t'$ counts the distinct old names hit, then $d+w+t'=(5+h)/2$. The total branch degree is at most $54d$ and we again expose at most three more sides for the cap. The same vertex surplus is at most $54d+3+w+t'$. Thus in all cases the number of exposed sides, the number of connected pieces, and the vertex surplus are each at most $200h$.

For completeness the encoding of [A, Lemma 4][A] now costs only a linear number of indices in $h$. Subdivide every exposed side once with a private midpoint and cone every doubled boundary circle to its own apex. We obtain simple triangulated spheres of total face count $\ell+O(h)$; the only possible duplicated edges before subdivision were copies of cut edges. An unlabelled sphere of $F=2i+2$ faces, after marking and removing an ordered face, is counted by at most
$$
                   \frac{6(4i+1)!}{i!(3i+3)!}\le c_*^{-F}
$$
choices by the triangular-disc formula in [T, §1][T]. Order the pieces, specify sizes, apices and the midpoint reversals with their two original ends. This uses $O(h)$ integers of size $O(1+\ell)$ using canonical local indices. At most $200h$ further identifications or assignments to old names suffice: each costs one unit of vertex surplus. This uses $O(h)$ indices of size $O(1+\ell+z)$ and recovers $D$ up to fresh names. No information at all about the red triangles has to be recovered. Since there are $(\ell-h)/2$ new names, the last assertion follows. $\square$

## 4. Uniform concentration conditional on an old set

Here and below $a$ will be taken sufficiently small after absolute constants have been chosen. Put
$$
                  K=\lfloor n^{7a}\rfloor,\qquad B=\lfloor n^{4a}\rfloor .
$$
With probability at least $1-\exp(-b n^{6a})$ every irredundant $s\le j$ record present has at most $K$ faces, for some absolute $b>0$. Indeed by the long-record bound in [T, §2][T] or [A noncomputable rate function, §4][R], at a fixed circuit, face count $k$ and repeat parameter $s$, the sum of charges, at $p$ per distinct face, is bounded by
$$
 C n^{-1/2}(k+1)^{-5/2}e^{-\sigma k}
       \sum_{g\ge d\ge0}\binom{Ck}{d}(s+2)^{C g} n^{-g}
 \le C' n^{-1/2}(k+1)^{-5/2} e^{-\sigma k+C' k n^{-3/4}} .
$$
Here $g$ runs over half-integers, $d$ over integers, and we choose $a$ so $(j+2)^C\le n^{1/4}$. For $s=0$ one can just use the ordinary disc estimate. The tilt $e^{-\sigma k}$ uses the number of distinct requirements. The bound after summing follows from $\sigma\ge n^{-a}$. Call the resulting event of no large record good. The $r$ test is included since $s\le r$.

For $z=|Z|\le n^a$, the probability of $Z\subseteq X$ is at least $(x/16)^z$ for large $n$ in both models, by the falling factorial in the uniform case. Thus even after conditioning the bad probability is at most $\exp(-b n^{6a}/2)$. On the good event a change of $f$ forces a response of size at most $K$ at $Q=Z$. Charge $p$ for each new face: this is still an upper bound conditional on the old presences in both models. Equations (4) and (8) give at most
$$
 \sum_{\ell=1}^K e^{-\sigma\ell}
               \sum_{h=1}^{\ell} \big(x[C(1+\ell+z)]^C\big)^h
        \le C' x(1+z+\sigma^{-1})^{C'}                              \tag{10}
$$
for the sum of conditional charges. Indeed take $a$ small so the inner ratio is at most $1/2$. The remaining exponential sum against a fixed polynomial gives the stated bound. This proves (1), decreasing $a$ again as needed. In particular the old complex can have arbitrarily many competing fillings or large second Betti number. There is no factor for a choice of an old filling.

## 5. Ordered differences and Gevrey control

For any finite ambient set at a state $Q$ use the response identity [A, (4)][A]:
$$
 f(X)-f(Q)=(f(X)-f(Q))
              \left(1-\prod_R(1-I_R(X))\right),\qquad X\supseteq Q,
$$
where $I_R$ is containment. We make a small change to its expansion to ensure we never pay for different records or responses hidden by the old list.

Scan the product, skipping or selecting each factor's indicator. Inside the product, after any selection, let $Z$ be the union of $Q$ and all selections in this block. The term already carries $I_Z$. In the remaining product replace every $R$ by $R\setminus Z$, delete duplicate factors and order the resulting sets lexicographically. This is exact: on $I_Z=1$ the replacements do not change any indicator, and $1-I$ is idempotent. An empty difference makes the remaining product zero. The choice of nothing cancels the initial $1$ outside the product. At a completed nonempty selection use
$$
                f(X)-f(Q)=(f(Z)-f(Q))+(f(X)-f(Z))
$$
on $I_Z=1$, and recurse on the last term with a new block. Start at the empty set.

At any nonzero path, the next selected difference is literally the next layer of new faces. Given the previous history and the next layer, its position in the current scan is unique since duplicates have been dropped. Earlier factors must have been skipped. If a block is to end, all remaining factors must be skipped. Fix all order and circuit choices deterministically. Then the ordered layers and the block breaks specify a path, including a prefix stopped at a selection. This upper bound on paths also holds if some responses are omitted at the start of each block. Every selected difference has positive cost $h$ by (4).

At an endpoint $U$ with $k$ faces and level $q$ the number of selections is at most $q$, and the increments sum to $q$. By multiplying (8) we have the key estimate
$$
   \sum_{\substack{[U]:\,|U|=k\\q(U)=q}}
             \frac{|b(U)|}{|\operatorname{Aut}U|}
         \le c_*^{-k}[C(k+1)]^{Cq}\qquad(1\le q\le k).              \tag{11}
$$
Indeed choose the number of layers, their sizes, increments and block breaks, at cost at most $[C(k+1)]^{Cq}$. Count the unlabelled ordered layers successively relative to the names already used, taking canonical representatives of each history up to fresh names. This overcounts possible paths and requires no invariant tie rule. For an explicit labelled check, on $[n]$ there are at most
$$
               n^{(k-q)/2} c_*^{-k}[C(k+1)]^{Cq}                  \tag{12}
$$
paths, by the last part of Lemma 4. The same bound holds for stopped prefixes. For the full recursion the grouped coefficients are $b(U)$ by subset inversion. Their absolute sum on labelled sets of this size and level is at least $(n)_{(k-q)/2}$ times the left side of (11), in fact equal. Divide (12) by this falling factorial and let $n$ tend to infinity with $j,k,q$ fixed to get (11). Nonempty endpoints of nonpositive level are impossible. This argument does not give an extra old-choice cost at each layer; such costs could have produced a quadratic rather than linear exponent in $q$.

### An exponentially small size tail

Now restart the recursion on $[n]$ using the actual deterministic $f$, but omit responses of **size** exceeding $K$. Stop a branch when a selection first brings the total size beyond $B$, leaving its remaining product intact with modulus at most one. Let $D_n$ be the polynomial from the completed terms, not counting stopped terms. The response identity with the omissions is valid on the good event at all states contained in the sample, by existence of the generators. Thus on that event $|f(X)-D_n(X)|$ is at most the sum of the presence indicators of first-crossing prefixes. By (12) the expectation of that sum is at most
$$
 \sum_{B< k\le B+K}e^{-\sigma k}
           \sum_{q=1}^k \big(x[C(k+1)]^C\big)^q
                    \le \exp(-b' n^{3a})                          \tag{13}
$$
for some absolute $b'>0$, taking $a$ small. On the bad event use the deterministic bound $1+|D_n(X)|\le\exp(O(B\log n))$, again by (12) for completed paths. This is absorbed by the probability bound of §4.

On every set with at most $B$ faces the polynomial $D_n$ agrees with $f$ identically: no response needed there has been omitted and no crossing contributes. Since its degree is at most $B$, subset inversion shows that its coefficients are exactly $b(U)$ on these sizes and zero above. We have proved that the finite inversion restricted to $k\le B$ gives the probability up to $O(\exp(-b' n^{3a}))$, decreasing $b'$ if necessary.

### Expansion to growing order

The product $R_{v,k}$ has modulus at most $2$ on $|x|\le1/[100(k+1)]$ for $v\le3k$, $c\ge1/8$, $0\le\tau\le1$. For the first product sum the perturbations of the factors, at most $9k^2 |x|^2/2$; for the second sum the numerator and denominator perturbations, at most $100(k+1)^2|x|^5$. Thus
$$
                  |[x^i]R_{v,k}(x)|\le2[100(k+1)]^i .
$$
Together with (11) this proves absolute convergence in (3) and the coefficient bound. We use repeatedly
$$
       \sum_{k\ge1}e^{-\sigma k}[C(k+1)]^{C l}
                         \le (C'l/\sigma)^{C'l}\quad(l\ge1),         \tag{14}
$$
by maximizing against half the exponential and summing the other half.

For $k\le B$ and $q\le L$ expand through total order $L$. The geometric Taylor remainder, after the factor $x^q$, is at most $4x^{L+1}[100(k+1)]^{L+1-q}$. Sum using (11) and (14). For $k\le B$ and $q>L$ use the actual charge, at most $p^k$ for each named set, and sum the ratio $x[C(k+1)]^C$ starting at $q=L+1$. This too fits the right side of (2) by (14). Finally, in the coefficients through $L$ the part $k>B$ contributes at most $\exp(-b'' n^{3a})$ for a constant $b''>0$. Indeed $L\le n^a$ and $L\log(C(k+1))=o(\sigma k)$ uniformly there. These exponential errors and (13) are smaller than $x^{L+1}$, proving (2). All polynomial exponents used before choosing $a$ were absolute. Take $a$ still smaller so that $2a C<1/5$ for the final constant in (2), proving also the stated stretched exponential accuracy. $\square$

## 6. One scalar reveals the table

For the rest of the paper take $c=1/4$, $n=4^m$ with $m$ as in Theorem 2, and $\tau=0$. Choose the fixed integer $D$ sufficiently large in terms of $a,C$ from Theorem 1. Thus $2k\le n^a$ and, for sufficiently large $k$, the error of (2) at $L=2k$ is at most $2^{-t-3}$. Indeed
$$
        2^{-t}=2^{-8}(x/8)^k
$$
and in the ratio of the remainder bound to this expression the factor $x^{k+1}$ beats $8^k[C'(2k+1)]^{C(2k+1)}$ since $x\le(k+2)^{-D}$. Summing the first $2k$ coefficients given at precision $2^{-t}$ introduces at most $2^{-t}\sum_{l\ge1}x^l\le2^{-t}$ additional error. Thus either input gives a rational $z$ at error at most $2^{1-t}$ from the desired probability.

For each $Z$ of size at most $k$ choose one embedding on $[n]$, and set $H_Z=\{Z\subseteq X\}$. Compute its rational probability $\rho_Z$, equal to $p^{|Z|}$ or $(Np)_{|Z|}/(N)_{|Z|}$. For large $k$,
$$
 \rho_Z\ge (x/8)^k,\qquad
  \begin{cases}
    \Pr(f_j(X)=1,\ H_Z)\ge 7\rho_Z/8,& f_j(Z)=1,\\
    \Pr(f_j(X)=1,\ H_Z)\le   \rho_Z/8,& f_j(Z)=0 .
  \end{cases}                                                       \tag{15}
$$
The first inequality uses $p=x/4$ and $k=o(Np)$, the second pair uses (1). The precision error is at most $\rho_Z/128$.

The predicate $f_j=1$ is computably enumerable: use the finite $r$ test, then search for the $s$ witness. Dovetail this procedure on all possible outcomes, adding positive masses without duplication, separately inside and outside $H_Z$. Answer yes when the inside sum exceeds $\rho_Z/2$. Answer no when the outside sum exceeds $z+2^{1-t}-\rho_Z/2$. By (15) the appropriate strict test eventually succeeds and the other can never do so. In particular this works for every valid approximation. Running the finite family of procedures gives the entire table. This is the directional decoding of [A fixed reuse budget, §5][K] with the old set now unrestricted apart from size.

## 7. A short description for a whole block of real numbers

The geometric coefficient tail in §5 would let us compute the indicated rational block from truth tables up to size $O(k\log k)$. To remove this logarithm and still give arbitrary precision, compress the **questions**, not the geometric sizes of their supports. We use the following two results from [The information in a reuse budget][H].

* For all $k$ sufficiently large and $J\le j\le k$, the plain program complexity of $F_{k,j}$ given $k,j$ is between two positive constant multiples of $k\log(j+2)$.
* In this same range $F_{k,j}$ decides halting of all binary programs of length at most $b k\log(j+2)$ for an absolute $b>0$. This is the dictionary and unique missing triangle construction of [H, §§3–5][H], with constants converted to natural logarithms.

**Lemma 5.** For any $l\ge1$ and $j\ge0$, there is an effective list of computably enumerable yes/no questions, each specified by at most
$$
                       C_1 l\log(\min(j,l)+2)                       \tag{16}
$$
bits, sufficient to compute $a_1,\ldots,a_l$ to **arbitrary** precision from $l,j$. More precisely, one uses the truth values of a finite syntactic family, each question having a uniform positive search with the displayed description length. For the whole block a single advice string of length at most a constant times (16) suffices.

**Proof.** In (3) the support types to consider satisfy
$$
              1\le q(U)\le l,\qquad q(V)<q(U)
                                   \quad(V\subsetneq U)
$$
by [A, Lemma 3][A]. The tail can be computed effectively, for example by [A, (9)–(10)][A], whose explicit majorant is independent of $j$. Thus we need only compute $f_j(V)$ for arbitrary subsets of such $U$. For each proposed discrepant circuit, perform the exact finite $r$ test first on $V$. For the remaining circuits a successful $s$ test would have an irredundant heavy generator $W\subseteq V$. For its capped normalized image the branch graph has total incident degree
$$
                P\le54d\le 27(5+l)
$$
since $d+w=(5+q(W))/2$. Its pieces after cutting are planar. There is at least one branch edge, since otherwise propagation from the cap gives one use of every face.

Enumerate all candidate nonbare supports $W$ on this circuit inside $V$ with the cap omitted. Normalize with the cap restored. Check the stated degree and surface conditions, including connected face adjacency, edges of degree at least two and the presence of branching. These are finite tests; we do not attempt to recognize irredundancy. All pieces have boundary. In piece $i$ let $p_i$ be its total rim length, $h_i$ the number of rims, and $k_i$ its number of triangles, including the cap for piece $0$. So $\sum p_i=P$ and $p_i\le3k_i$.

Choose one puncture per piece, in the cap for the marked piece $0$. The relevant condition is that the marked meridian be a product of conjugates of the other meridians or inverses, with the sum of $k_i$ over types used more than once at most $j$. Here is the argument from [R, §2][R]. A filling lifts on restoring the cap and normalizing links. Puncturing an unmarked piece at a triangle of least multiplicity and the source at all preimages gives the condition by the relation of the punctured sphere. Conversely a meridian expression gives a filling with individual multiplicities bounded by the number of occurrences of that piece, and by one on the marked piece. Indeed in the polygon models cut along dual spanning trees each meridian is the polygon boundary, a product of the triangle words once each. Isolate the cap and apply the graph convention of [R, §2][R]. Projecting to the original names retains these bounds since the faces correspond bijectively. Thus this sufficient test on the enumerated candidates does not create false positives. Puncture positions in the same piece are immaterial by a homeomorphism relative to the boundary.

For the **length of these questions** use a different retract graph for the very same punctured space. In each planar piece join its $h_i$ rims by $h_i-1$ interior arcs, with ends at rim visits, cutting it into a disc. Use for instance arcs from one chosen boundary point to the other rims with disjoint interiors. In a standard planar model one can do this effectively using the cyclic rim words and a choice of orientation. The once-punctured disc retracts onto its boundary fixing the boundary; thus the retract graph is the branch graph together with these arcs, after the prescribed identifications. An arc may become a loop. The meridian of the piece reads a word of length at most
$$
                      p_i+2(h_i-1)\le 3p_i\le9k_i .
$$
Contract a spanning tree of the graph. Total word length is $O(l)$, **independently of the number of actual faces**.

Guess the set of unmarked meridians allowed to repeat, requiring the sum of their $k_i$ to be at most $j$. Quotient the free graph group by these words. The resulting presentation is a free product $H*F$ where the letters in the imposed relations generate the presented factor $H$, and unused letters are free. The total length of the imposed relations is $O(\min(j,l))$. Choose which of the remaining unmarked meridians to use once, and their signs. We have reduced to asking whether the marked word and the chosen words can be separately conjugated to give product one in the quotient. This is exact by lifting from the quotient: the extra factors on lifting are the allowed repeated meridians, with arbitrary signs and conjugators.

Apply the free-letter argument of [H, Lemma 3][H]. It uses only the total lengths and numbers of words, not the length-three bound individually. In a sphere with holes mapping to the presentation complex wedged with the free circles, the free occurrences pair along transverse arcs. Cut the corresponding strips to leave genus-zero pieces with boundary words only on the letters of $H$; conversely these maps glue along matched strips. One can try all combinatorial choices by finite searches. The resulting individual questions concern products of conjugates in $H$ with $O(l)$ words of total length $O(l)$. The number of words includes empty ones, since each cut adds at most one boundary component, and initially there were only $O(l)$ pieces. After renumbering, the alphabet has size $O(\min(j,l)+1)$. The entire presentation and question therefore have the length (16), with separators. Each positive answer is enumerable by guessing conjugators and a proof of the equality.

All choices of weights, allowed repeated sets, matchings and candidate supports have been made **outside** this last question. One does not need to put the large $k_i$ in the advice. Use every syntactic question of length up to the bound with the same coding convention. The number of positive answers fits (16) plus a constant in bits, and dovetailing their searches until this count is reached gives all the truth values. This proves the claim. $\square$

An interpreter with a self-delimiting question of length (16) has length at most $C_2 l\log(\min(j,l)+2)$, including the description of the positive search. Take $l=2k$. With $D'$ sufficiently large the halting information in $F_{D'k,j}$ answers every question of Lemma 5. This proves the last assertion of Theorem 2 for the coefficients. To approximate the probability use two extra bits on the coefficients and the remainder estimate of §6. Conversely, from $F_{k,j}$ itself we can take any $l\le b' k$ with $b'>0$ sufficiently small in the interpreter bound. Consequently one scalar approximation in Theorem 2 gives a Cauchy name for the first $\lfloor b' k\rfloor$ coefficients. $\square$

## 8. Information and necessity

Use the fixed plain machine of [H], with $k,j$ supplied. For a program producing a Cauchy name we supply also the coefficient index in the block and the desired binary precision. Such a program must answer at every valid index and precision. Theorem 2 and the lower bound on the complexity of $F_{k,j}$ give the lower description bounds of Theorem 3: a program for any eligible answer plus the fixed decoder produces the whole table. For the upper bounds use a description of $F_{D'k,j}$ of length $O(k\log(j+2))$ and the reverse procedure of Theorem 2. If desired, compute with a few spare bits and round deterministically to dyadics.

Here are the stronger necessity claims. Every prefix of length $l\le2k$ has a program giving its Cauchy answers of length at most
$$
                C_3 l\log(j+2)+O(\log(k+2))                        \tag{17}
$$
by Lemma 5, including the length parameter. A decoder guaranteed correct from that prefix, for every valid name, would work with this short program. For $l\le\delta k$ and $\delta>0$ sufficiently small this contradicts the lower description bound for $F_{k,j}$ when $k$ is large. The overhead of a fixed decoder is independent of $k,j$.

For a scalar of precision $t'\le\delta k\log_2(k+2)$ take
$$
                l=\max(1,\lceil 4(t'+3)/m\rceil).
$$
We may take $\delta$ small so that $l\le2k$. In choosing $D$ in §6 ensure also
$$
         \big(C(l+1)/\sigma\big)^{C(l+1)}
                          \le 2^{m(l+1)/2}\qquad(1\le l\le2k)
$$
at $c=1/4$. Thus the error in (2) is at most $2^{-m(l+1)/2}\le2^{-t'-2}$. Using the program from (17) for this shorter prefix to evaluate its polynomial produces a valid scalar approximation at $t'$ bits. The cost, including $t'$, is at most
$$
           C_4(1+t'/m)\log(j+2)+O(\log(k+2)).
$$
Again a sufficiently small absolute $\delta$ puts this below the necessary cost of the table, even with a fixed decoder. An infinite set of pairs in the stated range has unbounded $k$, proving Theorem 3. $\square$

The scalar's required precision and its shortest description need not have the same order. For instance at a sufficiently large fixed budget the former has order $k\log k$, while the latter has order $k$. All these bounds concern information and promise reductions, not the time required to recognize that a positive enumeration has progressed far enough.

## References

* [A] [The coefficients know halting][A], §§2–4.
* [B] [The powers beside the rate][B], Lemma 3.
* [D] [Filling discs with a sparse set of branch edges][D], §2.
* [H] [The information in a reuse budget][H], §§2–5.
* [I] [Logarithmic islands and exponential tails][I], Lemma 3.
* [K] [A fixed reuse budget and a sharp precision test][K], §5.
* [R] [A noncomputable rate function][R], §§2 and 4.
* [T] [A third Brownian family and all the mean coefficients][T], §§2–3.

[A]: the-coefficients-know-halting.md
[B]: the-powers-beside-the-rate.md
[D]: branch-edges.md
[H]: the-information-in-a-reuse-budget.md
[I]: logarithmic-islands.md
[K]: a-fixed-reuse-budget.md
[R]: a-noncomputable-rate-function.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
