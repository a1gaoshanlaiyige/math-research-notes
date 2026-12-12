# The first vertex collisions in a random triangular filling

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 允许一张三角剖分盘上离得很远的顶点重名，但不许两条边重名。这比要求嵌入多填了多少个三角圈？精细窗口的下侧，答案的量级是 $n^{7/4}$。最小盘有约 $\sqrt n$ 个内部顶点，重名对数服从随盘大小变化的泊松律，再排除零次碰撞。这里有两个不同的指数：一个是名字碰撞的生日效应，另一个来自小块替换。同一个面积，可能画出很多张盘；证明的重点是怎样对边界圈只计一次。沿随机过程回看这些圈第一次被填上的时间，也有一个显式分布。

## 1. Three marks

Assign independent uniform times in $[0,1]$ to the triples on $[n]$. In $Y_2(n,p)$ take the complete graph and all triangular faces with time at most $p$. Use the coordinate
$$
 \Gamma=256/27,\qquad \rho=1/\Gamma,\qquad
 c_*=\sqrt\rho,\qquad B=(295/729)c_*,\qquad L=\log n,\qquad
 p=p(x)=c_*n^{-1/2}\exp(x/(2\sqrt n)).
$$
For a three-cycle $T$, a disc is a simplicial triangulation of a closed disc with triangular boundary named by $T$ in prescribed order, each vertex having a name in $[n]$ and each face mapping onto a present triangle. Size $k$ counts internal vertices of the source. Allow the one-face disc. Say it is **edge-injective** if different edges have different unordered pairs of names, and **embedded** if all vertices have distinct names.

Let $\mathcal N_x$ be the set of unordered three-cycles admitting an edge-injective disc at $p(x)$ but **no embedded disc of any size** at that time. For each of these choose a minimum edge-injective disc, ordering first by size, then by the sum of fixed rationally independent costs of its internal names, then arbitrarily. Put
$$
 y=k/\sqrt n,\qquad r=\#\{\text{unordered pairs of vertices with equal names}\},
 \qquad Z_T=\sqrt n\,\log(\Gamma n\,p_T^2),
$$
where $p_T$ is the first time the circuit admits any edge-injective disc. Thus $Z_T$ need not be the time of the chosen minimum. Put
$$
               C=\frac{c_*}{6}\cdot\frac89\sqrt{\frac2{3\pi}}.
$$

**Theorem 1.** At any fixed real $x$, for every interval $I$ with compact closure in $(0,\infty)$ and every subset $D$ of the positive integers,
$$
 \frac1{n^{7/4}}\#\{T\in\mathcal N_x:y\in I,\ r\in D\}
 \longrightarrow
 C\int_I y^{-5/2}e^{(x-B)y}
         \sum_{j\in D}e^{-y^2/2}\frac{(y^2/2)^j}{j!}\,dy .         \tag{1}
$$
Convergence is in $L^1$. At fixed $x<B$ one may use any interval in $(0,\infty)$ and also impose $Z_T\le z$ for any $z\le x$: the formula then holds with $x$ on the right replaced by $z$. In particular
$$
       \frac{|\mathcal N_x|}{n^{7/4}}
         \longrightarrow
       F(B-x),\qquad
       F(a)=C\int_0^\infty y^{-5/2} e^{-ay}(1-e^{-y^2/2})\,dy .
                                                                    \tag{2}
$$
Equivalently, in the limiting law at $x<B$, given the scaled minimum size $y$, the collision count is Poisson of mean $y^2/2$ conditioned to be positive, and independently the backwards time $x-Z_T$ is exponential of rate $y$. Apart from $o_{L^1}(n^{7/4})$ exceptions on the ranges of (1), all repetitions are doubletons and no outer name occurs inside.

The scale in (2) counts circuits, not discs. In particular the contribution of cells that can be improved locally cannot be ignored, even when $k$ is only a constant times $\sqrt n$. There is no assertion of tightness in that scale at $x=B$ or of a threshold for unrestricted null homotopy.

Here are two checks, with $\Gamma_{\rm E}$ denoting the Euler gamma function:
$$
 \begin{split}
 F(a)&\sim\frac{\sqrt2}{72\sqrt a}\quad(a\to\infty),\\
 F(0)&=\frac{2^{1/4}}3 C\Gamma_{\rm E}(1/4),\\
 \lim_{a\downarrow0}C\int_0^\infty y^{-5/2}e^{-ay-y^2/2}
                \frac{(y^2/2)^j}{j!}\,dy
      &=2^{-7/4}C\,\frac{\Gamma_{\rm E}(j-3/4)}{j!}\quad(j\ge1).
 \end{split}                                                       \tag{3}
$$
The first follows by scaling $ay$ and using $1-e^{-y^2/2}\sim y^2/2$; its constant agrees with the pinched-disc singularity in [A, (3)][A]. The other two follow by substituting $y^2/2$ and integrating once by parts in the total mass. Thus in this **iterated** limit the individual collision masses decay like $j^{-7/4}$.

For the proof we use the local tests and two-colour count of [S, §§3–6][S] and the minimum tail bound of [E, Lemma 4][E]. Here we must use all typical shapes, not just those having no very large triangular cell. We will sum the second size *inside* a completion count, treat competition by embedded discs of arbitrary size separately, and redo the pair bound with **both caps left white** for the global second moment.

## 2. The test and its mass

Fix $0<a<b<\infty$ and work for now at sizes $a\sqrt n\le k\le b\sqrt n$. Constants may depend on $a,b,x$. Cap each source disc to a sphere; call a side of a three-cycle away from the cap a **proper cell**, excluding the cap circuit itself. Cell size counts interior vertices. By [Luria–Peled, Theorem 2.1](https://arxiv.org/pdf/1806.03351#page=3), the numbers of shapes at an ordered boundary, before naming the interior, and the associated weights are
$$
 t_i=\frac{6(4i+1)!}{i!(3i+3)!},\qquad
 \tau_i=t_i\rho^i\sim\frac89\sqrt{\frac{2}{3\pi}}\,i^{-5/2},\qquad
 \sum_{i\ge0}\tau_i=32/27.
$$
Use the raw mass at a given boundary
$$
                M_k=t_k n^k p^{2k+1}=p\tau_k e^{xk/\sqrt n}.
$$
The sum of these masses over our compact range is $O(n^{-5/4})$. By a uniform shape-name sample we mean a uniform shape and independent uniform interior names, prior to requiring injectivity of the edges. All valid samples have $2k+1$ different required faces, none equal to the cap. Indeed a repeated face would use the very same edges. Conversely, the set of required faces and the prescribed cap recover the entire diagram: restore the cap, and split each named link into its cycles, which are precisely the occurrence links by the edge condition. There is no automorphism fixing the ordered cap except the identity.

Put $J=\lceil L^4\rceil$. In a test sample require the following:
* edge injectivity, no repeated outer name, no name occurring more than twice, and at most $J$ repeated names;
* maximum degree at most $L^2$ and at most $k/L^2$ proper cells of size greater than $J$.

The failure probability is $o(1)$, uniformly here. We recall the bounds from [S, §3][S]. The degree tail follows from [Angel–Schramm, Lemma 4.1](https://arxiv.org/pdf/math/0207153#page=19) with the root-degree weighting as there. The mean count of size-$j$ cells is
$$
                  (2(k-j)+1)t_{k-j}t_j/t_k,\qquad 0\le j<k,          \tag{4}
$$
by contraction. Summed over $J<j\le k/2$ it gives $O(kJ^{-3/2})$, and over $k/2<j<k$ it gives $O(\sum_{i\ge1}i^{-3/2})$. Thus even the latter cells can be kept. Outer collisions and triple coincidences cost $O(k/n+k^3/n^2)$, and the mean number of equal pairs is bounded. Under the degree condition, loops and repeated edges cost $O(kL^2/n+k^2/n^2)$ by separating incident and disjoint edge pairs. Further, the number of equal pairs has asymptotically Poisson law of mean $k^2/(2n)$, uniformly in total variation here. For example on excluding triples the probability of $j$ equal interior pairs is
$$
                \frac{(k)_{2j}}{2^j j!}\frac{(n)_{k-j}}{n^k};
$$
use fixed $j$ and the bounded first moment for the tail. We write $(n)_u$ for a falling factorial.

For every cell of size $1\le i\le J$, list as alternatives all strictly cheaper embedded discs on the same boundary with internal names outside the entire sample, comparing first size and then cost. The bare triangle is allowed. A positive cell cannot have its bare triangle already present among the required faces: edge injectivity would force that very face on the original circuit, impossible on either side of a positive proper cell. A positive-size replacement uses a fresh name on each new face. Consequently every listed test uses only unexposed faces. A minimum must reject all such replacements, since replacing the interior of a triangular cell with fresh positions is simplicial and preserves edge injectivity.

**Lemma 2.** We may restrict the test samples further, losing another $o(1)$ fraction of the uniform sample space, so that on every remaining sample the sum $C_D$ of alternative probabilities is $Bk/\sqrt n+o(1)$. The conditional probability, given occurrence, of avoiding them all is
$$
                         \exp(-Bk/\sqrt n+o(1)).                    \tag{5}
$$
Errors are uniform also in the prescribed cap.

**Proof.** Use [S, Lemma 3][S] with the following observation for fixed costs. If $U_A$ is the probability that an independent list of $i$ uniform names has smaller total cost than the $i$ interior names of cell $A$, its mean is $1/2+O(J/n)$ by exchangeability: a tie requires the first new name to occur in the old list. Conditional on shape, disjoint interiors give independence. The score
$$
        \sum_{i=1}^{J}\sum_{|A|=i}
                     \left(\sum_{l<i}\tau_l+\tau_i U_A\right)
$$
has mean $k((32/27)^2-1)+O(kJ^{-3/2}+J+kJ/n)$ and variance $kL^{O(1)}$. Indeed (4) gives the mean; for disjoint interiors the two-cell count is $(2(k-i-i')+1)2(k-i-i')t_{k-i-i'}t_i t_{i'}/t_k$, with error from the product of means $O(k(J+1)\tau_i\tau_{i'})$ by Stirling. Nested and equal pairs number $O(kJ)$ by the planar triangle bound within each cell. This uses the unrestricted sample throughout. Excluding repeats or hits on old names for the new list changes its comparison probability by $O(J(k+J)/n)$ in absolute value, and the tilt on each new size is $1+O_x(J/\sqrt n)$. The number of cells is $O(k)$. Multiplying the score by $p$ therefore gives the assertion on $C_D$ after Chebyshev's inequality.

For (5), Harris gives the lower bound $\exp(-C_D/(1-p))$. For the upper bound the last part of [S, Lemma 3][S] applies unchanged. For clarity, on $O(\sqrt n)$ distinct boundaries with new internal names fresh off one common set containing the boundaries, the sum of joint probabilities of distinct alternatives sharing faces is $n^{-1/2+o(1)}$. For equal boundaries the loss over two independent discs is accounted for by a nonnegative half-integer deficit (shared internal vertices minus half the shared faces), for unequal boundaries by one at least $1/2$. The shape and weight bound per boundary pair at deficit $w$ is $L^{O(1+w)}n^{-1-w}$ by the polygon overlap count used there. The exclusion of extra alternatives can only lower this sum. All cell boundaries here are distinct by edge injectivity. Janson's inequality now gives the upper bound. $\square$

Call a sample **successful** if it passes these deterministic restrictions, occurs and has no present alternative. Its birth mark is the $x$-coordinate of the latest of its $2k+1$ required faces. For any fixed $z\le x$ the additional factor to require birth at or before $z$ is exactly
$$
                    (p(z)/p(x))^{2k+1}
                       =\exp((z-x)(k+1/2)/\sqrt n),                \tag{6}
$$
since the tests use only other faces. Thus for any positive collision marks in $D$ and $y\in I\subseteq[a,b]$, the expectation of the successful count over all circuits divided by $n^{7/4}$ tends to the right side of (1), with $x$ replaced by $z$ if (6) is imposed. This is a Riemann sum with $\binom n3$ choices of the circuit. The expected number of present edge-injective diagrams failing the deterministic restrictions is $o(n^{7/4})$ on the whole compact range.

## 3. At most one success per circuit, to first order

**Lemma 3.** The expected number of ordered pairs of distinct successful diagrams at the same circuit, with both sizes in the compact range, is $o(n^{7/4})$ over all circuits.

**Proof.** A pair with no common required faces costs at most the square of the raw sum at each boundary, which is negligible. Suppose they share $s>0$ required faces. We detail the cost for the other pairs; it is important here to have no residual power of $L$ in the zero-defect term.

On each abstract sphere colour the common faces and the cap red; all others are white. If all faces on either side were red, the red chain on the other sphere would have zero binary boundary. Indeed the boundary as named edges is zero and edge labels are injective there. This would force the entire other sphere red too, giving identical diagrams by link recovery. The white part is thus nonempty on each sphere.

Let $H_i$ be the interface graph on sphere $i$ with no isolated vertices. The two simple even graphs have the same set of edge names by the binary boundary calculation, but may be different before naming. Write $b'$ for their common edge count, $h_i$ for their respective numbers of components. Order the pair so that $h=h_1\le h_2$. Split white vertex fans, retaining every adjacency across a white-white edge. The white pieces are genus-zero surfaces with $r_i$ boundary circles in total and $g_i$ connected components. Put $\ell_i=r_i-g_i$. Let $v_i$ count red vertices in the abstract sphere, including all interface vertices, and $o_i=k_i+3-v_i$ count white interior vertices. Define
$$
 u=r_2-h,\qquad q=b'-3r_2,\qquad \ell=\ell_2,\qquad R=u+q+\ell.
$$
These integers are nonnegative: each interface component supplies a boundary walk and each walk uses at least three different edges. Euler's identity for the white pieces gives
$$
 \begin{aligned}
 2(v_i-3-s/2)&=-1+b'-2r_i+4\ell_i,\\
 2(v_2-3-s/2)&=-1+h+u+q+4\ell,\qquad b'=3h+3u+q .               \tag{7}
 \end{aligned}
$$
Indeed twice the white Euler characteristic is $2o_i+b'-(2k_i+1-s)$.

Mark a triangle component of $H_1$ if it uses a repeated name of diagram one, or if it is the boundary of a proper cell of size at most $J$ with a repeated name of that diagram in its interior. Call their number $t$. Let $h_0$ count the other triangle components. All nontriangle components have total length $O(R)$ since the excess above three per component is $3u+q$.

Fix diagram one and condition on the presence of its faces only. We claim that, at given parameters $h,h_0,t,u,q,\ell$, the sum of conditional occurrence probabilities over all possible second diagrams and **all their sizes in the compact range** is at most
$$
            C_1^{1+R+t}L^{C_1(R+t)}n^{-(R+t)/2}
                       \frac{C_1^{h_0}}{h_0!}.                      \tag{8}
$$
Constants here and below may increase. To verify this, repeat the counting of [S, (9)–(10)][S] and [E, §5][E] without requiring one colour to be small.

* The first graph is specified at cost
$$
              C_1^{b'}L^{O(R+t)}\frac{k_1^{h-t}}{h_0!}.
$$
Unmarked triangles form a subset of $O(k_1)$ triangles. There are only $L^{O(1)}$ possibilities for each marked one by degree and nesting (a repeated position is in at most $J$ small interiors). For each other component take an Euler tour, with $O(k_1)$ initial vertices and at most $L^2$ choices per step. The ordered lengths cost at most $2^{b'}$. The graph determines the red faces since the cap is red and we can propagate colours across the dual graph.
* Pair the interface half-edges at each name to specify the second white walks. The cost is $C_1^{b'}L^{O(R)}$: names off the nontriangular components have at most four incidences, those meeting nontriangular components have $O(R)$ total incidences by the multiplicity bound, and the maximum is $2L^2$. There is no additional red reassembly cost since the full named list suffices for recovery.
* Group walks into pieces with $\ell$ mergers at cost at most $r_2^{2\ell}$. For a piece with $z'$ interior vertices, total perimeter $b''$ and $j'$ rims, cap each rim by a private cone. The result is simple since we split fans in a simple sphere without duplicating edges. Use an ordered cone face as root and record each additional rim by a directed side at its cone. Boundary traversals can be fixed canonically by their distinct edge labels. The shape cost is thus bounded by
$$
           C_1^{b''} k_2^{j'-1}\Gamma^{z'}(z'+1)^{-5/2};
$$
this is the triangular disc count after rooting, with all additional vertices paid by $C_1^{b''}$. Together the mergers and markings cost at most $(C_1\sqrt n)^{3\ell}$. Give the $o_2$ positions independent arbitrary names, filtering for validity only after using this bound.
* For any size vector of pieces, $o_2$ is the sum of their interior counts; $s$ was already fixed, and (7) determines $v_2$. There is only one possible $k_2$. Put $m_2=v_2-3-s/2$. Taking out the exponential factors, names and occurrence probability gives
$$
     \Gamma^{o_2}n^{o_2}p^{2k_2+1-s}
             =(\Gamma n)^{-1/2-m_2}
                  \exp\{x(2k_2+1-s)/(2\sqrt n)\}.
$$
The tilt is bounded. Sum each $(z'+1)^{-5/2}$ independently, a constant per piece. This is why there is **no** factor for an interval of second sizes.

Now use $k_1\le b\sqrt n$ and (7): the net power of $n$ is
$$
                 (h-t+3\ell)/2-1/2-m_2=-(R+t)/2.
$$
Since $h-h_0-t\le3u+q$, all other costs give exactly (8). In particular at $R=t=0$ there is no logarithmic overhead. The remaining discrete parameter choices at given $R,t,h_0$ cost only a polynomial in $1+R$. After summation, $R+t>0$ gives $o(1)$. When $R=t=0$, $h>L^2$ also gives $o(1)$ by the factorial.

It remains to use simultaneous success when $R=t=0,\ 1\le h=h_0\le L^2$. Both graphs consist of separate triangles: their names on the first side are all unique, and even degrees on the second force the same pairings. The first side also has $\ell_1=0$. Indeed every all-red link on the first sphere is a complete cycle on the second, with no room for any further red or white side in that link. Mixed vertices on the first have unique names there. Thus $v_1\le v_2$, and (7) gives the assertion. Each triangle now bounds a white disc piece on both spheres. The piece is a proper cell: the cap is red, and a disc occupying the entire side away from the cap at the cap circuit would leave $s=0$. The white interiors on each side are disjoint.

Separate these triangles into three lists.

1. First size $>J$: there are at most $k_1/L^2$ choices instead of $O(k_1)$ per such triangle.
2. First size $\le J$, second size $>J$: the second interior sum now saves $O(J^{-3/2})$.
3. Both sizes $\le J$: unless a name in the second interior repeats there or hits the first diagram, or some free position of the second diagram hits that first interior, the cheaper of the two discs would be a listed alternative for the other. Indeed those first interior names are unique throughout the first diagram, so are absent from the common red list. Both sizes cannot be zero, and disjoint nonempty interiors of equal size cannot tie.

If $z'$ triangles are in list 3, at least $\lceil z'/2\rceil$ free positions must witness these exceptions, since a position can serve once by its location and once by its value. In the unrestricted assignment, expose free positions in order, assigning any repeat within the same cell to the later position. As in [E, (9)][E], the sum of deterministic conditional probability bounds for a position to serve is at most
$$
             z'J\frac{k_1+3+J}{n}+o_2\frac{z'J}{n}
                         \le n^{-1/2+o(1)} .
$$
Taking products along subsets bounds the fraction of assignments by $n^{-z'/6}$ for $z'>0$. We may make the three lists before the individual completion sums and filter by actual size and assignments as we sum. Each list has its own factorial denominator. The total in place of the unsuppressed factorial sum is therefore at most
$$
          C_1\left(\exp\{C_1(L^{-2}+J^{-3/2}+n^{-1/6})\}-1\right)=o(1).
$$
The subtraction uses $h\ge1$. Multiply by the raw first mass, sum over boundaries and allow both orientations. This proves Lemma 3. $\square$

## 4. Excluding all embedded competitors

**Lemma 4.** The expected number of successful diagrams of positive collision count in the compact range whose boundary also has an embedded filling, of any size, is $o(n^{7/4})$.

**Proof.** With no shared required faces, the second raw sum per boundary is at most
$$
        C_2 n^{-1/2}\sum_{k\ge0}(k+1)^{-5/2}e^{xk/\sqrt n-k(k-1)/(2n)}
                      =O_x(n^{-1/2})
$$
by the no-collision factor on internal names. For a competitor of size $k_2>\sqrt n L^2$ its unconditional probability of existing is smaller than every negative power, by the same tail bound. To count the first successes on those boundaries use at most one per circuit plus the number of pairs from Lemma 3. This avoids any conditioning on an exceptionally large competitor.

Suppose there are shared faces and $k_2\le\sqrt n L^2$. Keep the first diagram first; no shape or avoidance conditions are imposed on the embedded one. Use the red cap convention of §3. The two diagrams cannot coincide. The named second graph is now the quotient of the first by identifying repeated names. Thus $h_2\le h_1$. Put
$$
              h=h_2,\quad u=r_2-h,\quad q=b'-3r_2,\quad
              \ell=\ell_2,\quad R=u+q+\ell.
$$
Equation (7) holds with this $h$ in the second identity, and $3(h_1-h)\le 3u+q$.

Mark **every** component on the first side containing any repeated name and also mark the triangles with a repeated name in a small interior as before. With $a'$ marked components put
$$
                    t=a'-(h_1-h)\ge0.
$$
Indeed, only marked components can merge. Equivalently $t$ counts their images as components of the named graph. Each marked nontriangle tour can start at a repeated position, costing $L^{O(1)}$ rather than $O(k_1)$ for its start. Thus the exponent of $k_1$ in the interface count is $h_1-a'=h-t$. There are at most $3u+q$ nontriangular components, and $a'\le t+3u+q$. Unmarked triangles, of number $h_0$, still have their factorial saving. For the second piece markings, $(C_2\sqrt n L^2)^{3\ell}$ costs only an extra $L^{6\ell}$. The $o_2$ free names must be distinct, supplying at least the saving $\exp(-o_2(o_2-1)/(2n))$. Since $2k_2+1-s=2o_2+1+2m_2$, this absorbs the tilt involving $o_2$ at bounded cost; the rest costs $C_2^{1+b'+\ell}$ by (7). Accordingly (8) holds in this orientation too, after increasing constants.

Only $R=t=0$ needs attention. No components have merged and no marked component occurs, because $h_1=h$ then. All first interface names are unique. The same link argument as in §3 gives $v_1\le v_2$ and paired white triangular discs. But the red list has distinct vertex names on the embedded side: each all-red cycle occupies an entire link and the mixed vertices are distinct. Thus all red vertices on the first side have distinct names as well. A first collision requires a white interior occurrence. This cannot lie in a disc of size at most $J$ by the marking rule. At least one triangle is therefore among the $k_1/L^2$ large-cell choices. The factorial sum, designating one such choice, costs $O(L^{-2})$. This proves the lemma. $\square$

## 5. The global second moment

**Lemma 5.** The successful counts in §2, with or without the birth restriction (6), divided by $n^{7/4}$ converge in $L^2$ to their stated limits.

**Proof.** The diagonal and same-circuit pairs are negligible at the squared scale by §2 and Lemma 3. First take pairs with no shared required faces. Apart from raw mass smaller than every inverse power of $n$, their common names number at most $J+6$. Indeed, for a fixed first diagram the second unrestricted naming has mean $O(1)$ interior hits on first names and a binomial tail. Keep in each alternative list just the cell boundaries with no name on the other diagram; require new internal names outside **both** diagrams. At most $O((J+6)L^4)$ boundaries are lost by the degree and multiplicity bounds, each of cost $O(p)$. The further freshness condition loses $O(pk_1 J(k_2+3)/n)$ on the first list, and the corresponding amount on the second. All losses are $o(1)$. These new lists involve only faces outside both occurrences. Applying the last part of Lemma 2 on the union, all boundaries being distinct, bounds the joint avoidance from above by
$$
                          \exp(-B(k_1+k_2)/\sqrt n+o(1)).
$$
The required faces are disjoint, so the two birth restrictions, if used, cost exactly the product in (6). This part of the second moment is at most $(1+o(1))$ times the square of the mean, plus a negligible error.

It remains to handle $s>0$ shared required faces at different circuits. In this case colour **only these faces** red. Both caps are white. Neither avoidance nor birth tests are needed for this estimate. Again take $h=h_1\le h_2$, with $u,q,\ell,R$ defined as in §3. Do not mark any triangles; $h_0$ now counts all triangular components on the first side. The colour propagation starts with the first cap white. Both interfaces are nonempty, and there is a change to the Euler count:
$$
                   2(v_2-s/2)=4+b'-2r_2+4\ell
                                   =4+h+u+q+4\ell.                 \tag{9}
$$
Indeed the white face count is $2k_2+2-s$. At fixed $k_2$ enumerate the first interface and the second white pieces as before. All $o_2=k_2+3-v_2$ white interior names are free; mark the new ordered cap on a white face at cost $O(k_2)$, rather than prescribing its names.

Normalize the conditional occurrence sum by $n^3 M_{k_2}$, comparable to the global raw sum at that size. The exponential growth and name powers give
$$
 \frac{\Gamma^{o_2} n^{o_2} p^{2k_2+1-s}}
      {\Gamma^{k_2} n^{k_2+3} p^{2k_2+1}}
        =n^{-(v_2-s/2)}\Gamma^{3-(v_2-s/2)}e^{-xs/(2\sqrt n)} .
$$
The last two factors are bounded here. As in §3 sum the individual polynomial weights independently, even though the second size is now fixed. We pay $O(k_2^{5/2})$ for the missing polynomial in the denominator, in addition to the $O(k_2)$ cap mark. The remaining numerator is bounded by
$$
               C_3^{b'+\ell} L^{O(R)} k_1^h k_2^{3\ell}/h_0! .
$$
Thus by (9) the normalized bound at these parameters is at most
$$
             C_3^{1+R+h_0}L^{O(R)} n^{-1/4-R/2}/h_0!,
$$
using $k_2^{7/2}=O(n^{7/4})$ against $n^{-2}$. Summing the factorial and geometric factors costs $O(n^{-1/4})$. Summing both raw size weights over the compact interval, with the two orientations allowed, gives $o(n^{7/2})$. Together these estimates prove Lemma 5. $\square$

## 6. From successes to minima

For all fixed $x$ and $0<a_0\le1$, the expected number of circuits with a nonembedded edge-injective disc of size below $a_0\sqrt n$ is at most
$$
 C_x n^3 p \sum_{1\le k<a_0\sqrt n}
 (k+1)^{-5/2}\frac{(k+3)^2}{n}
                         \le C'_x\sqrt{a_0}\,n^{7/4},               \tag{10}
$$
by the union bound on pairs of equal names. This estimate includes coincidences with outer vertices.

To prove (1), take a compact range $[a_0,b]$ containing the interval of interest, with $a_0$ arbitrarily small. A minimum in this range is successful unless it fails a deterministic test-sample restriction, at total expected cost $o(n^{7/4})$. A successful disc with $r>0$ is not embedded. Its circuit has no embedded competitor apart from the negligible count of Lemma 4. If it is not the chosen minimum, either a smaller nonembedded disc exists below $a_0\sqrt n$, or the chosen minimum in the range gives a second success or a deterministic failure. In charging exceptional boundaries to exceptional diagrams we may always take one success per boundary and charge the rest to the pairs of Lemma 3. Thus the normalized $L^1$ discrepancy between the two counts is at most $O_x(\sqrt{a_0})+o(1)$. Let $a_0$ decrease to zero in Lemma 5, without the birth test. This proves the compact-range assertion, including the exception statement on repeated names.

For $x<B$, choose $\xi>0$ with $x<B-\xi$. By [E, Lemma 4][E], the expected number of **minima** above $b\sqrt n$ for $b\ge1$, over all circuits, is bounded by
$$
         C_x n^3 p\sum_{k>b\sqrt n}(k+1)^{-5/2}
                        e^{-(B-\xi-x)k/\sqrt n}+o(1)
                     \le C'_x n^{7/4}e^{-c_x b}+o(1).
$$
Together with (10) this gives tightness in the stated normalization for $\mathcal N_x$. We have proved (2) and its size and collision refinements. Exactly the same comparison on a compact interval applies when marking the **birth of the chosen minimum at $x$** by (6). The errors in matching diagrams are bounded by the unmarked errors. Thus with that birth restricted to be at most $z$, we get the claimed formula for any interval, with $x$ on the right replaced by $z$.

It remains to pass to the first time of **any** edge-injective filling at the circuit. There is a simple squeeze which does not require controlling every later exchange. Let $\mathcal M_x(z)$ be the circuits in $\mathcal N_x$ for which the minimum chosen at $x$ was present at $z$. Then
$$
       \mathcal M_x(z)
          \ \subseteq\ \{T\in\mathcal N_x:Z_T\le z\}
          \ \subseteq\ \mathcal N_z .
$$
The last inclusion uses absence of embedded discs at the later time. The two outside counts divided by $n^{7/4}$ converge in $L^1$ to the same $F(B-z)$, by the marked-minimum result and by (2) at $z$. Hence replacing the minimum birth by $Z_T$ costs $o(n^{7/4})$ in expectation, even after filtering on the later size and collision marks. This finishes the proof of Theorem 1. $\square$

[A]: pinched-discs-in-closed-form.md
[E]: edge-injective-disc-threshold.md
[S]: separated-filling-windows.md
