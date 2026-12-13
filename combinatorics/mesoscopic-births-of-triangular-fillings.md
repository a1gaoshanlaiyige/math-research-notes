# Mesoscopic births of triangular fillings
## The complete size histogram and the displacement of the Tutte curve

*Research manuscript · 13 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 一个三角圈目前能用的最小填盘有几个内点？我们同时数出每个整数档的圈数，并让随机过程从空复形一直跑到临界窗的下沿。估计误差时，先给每档各挑最坏的时刻，再把所有档的误差相加。这样既能读出大盘的出生时间，也能把总数的前三项分开。总数的第二项有一个简单来源：把小三角区换成更便宜的填盘时，别忘了整个盘自己也能被换掉。算上它，由这些局部竞争产生的修正恰好等于临界点位移；再下一项是 Tutte 级数在端点的 $3/2$ 次奇性。所用的是边单射盘，允许顶点重名，不把结果当作普通单连通性的必要条件。

## 1. The law of the histogram

Give every triple on $[n]$ an independent uniform birth time in $[0,1]$. Keep all edges and the triangles born by $p=c/\sqrt n$. For every unordered three-cycle $T$ take a fixed boundary order. Use simplicial triangulations of a disc with that boundary; its internal positions take names in $[n]$. Edges must have distinct ends and **different edges must have different unordered pairs of names**, but the names on different vertices need not be different. A filling requires all the resulting faces to be present. Write $K_T(c)$ for the least number of internal positions, infinite if no filling exists, and
$$
         N_k(c)=\#\{T:K_T(c)=k\},\qquad N(c)=\sum_{k\ge0}N_k(c).
$$
In particular $N_0$ counts the faces themselves. Set
$$
 \begin{gathered}
 \Gamma=256/27,\quad \rho=\Gamma^{-1},\quad c_*=\sqrt\rho,\quad
 t_k=\frac{6(4k+1)!}{k!(3k+3)!},\quad b_k=t_k\rho^k,\quad
 A(z)=\sum_{k\ge0} t_k z^k,\\
 D(c)=c A(c^2)/6,\quad m(c)=A(c^2)^2-1,\quad f(c)=c m(c)
                    \qquad(0\le c\le c_*),\\
 B=f(c_*)=(295/729)c_*,\qquad c(x)=c_*\exp(x/(2\sqrt n)),\qquad
 c_+=c(B-n^{-\eta}).
 \end{gathered}
$$
Here $\eta>0$ will be a sufficiently small absolute constant. The numbers $t_k$ are the shape counts with ordered boundary [Luria–Peled, Theorem 2.1][LP], dividing by $k!$; a pointwise boundary stabilizer is trivial by propagation over triangles. From [M, (3)][M],
$$
 b_k=C_T k^{-5/2}(1+O(1/k)),\qquad C_T=\frac89\sqrt{\frac2{3\pi}},
 \qquad\sum b_k=\frac{32}{27},\qquad \sum (2k+1)b_k=\frac{64}{27}.
                                                                    \tag{1}
$$

For $0\le r\le c_*$ define
$$
 \begin{split}
 g_j(r)&=\sum_{i=0}^{j-1} t_i r^{2i}+\tfrac12 t_j r^{2j}\quad(j\ge1),\\
 \pi_k(r)&=\sum_{j=1}^k (2(k-j)+1)
                    \frac{b_{k-j}b_j}{b_k}\,g_j(r).
 \end{split}                                                       \tag{2}
$$
The empty sum at $k=0$ is zero. Use $\bar c=\min(c,c_*)$ and put
$$
 F_k(c)=\binom n3\frac{c}{\sqrt n}\,t_k c^{2k}
                       \exp\!\left(-\frac{c\,\pi_k(\bar c)}{\sqrt n}\right),
 \qquad c_{\rm eff}=c\exp\!\left(-\frac{f(\bar c)}{2\sqrt n}\right).
$$

**Theorem 1.** There is an absolute $\eta>0$ such that with $I=[0,c_+]$ and $D_n=n^{7/4-3\eta/2}$,
$$
 \begin{split}
 \mathbb E\sum_{k\ge0}\sup_{c\in I}|N_k(c)-F_k(c)| &= o(D_n),\\
 \mathbb E\sup_{c\in I}\left|N(c)-n^{5/2}D(c_{\rm eff})\right| &= o(D_n).
 \end{split}                                                        \tag{3}
$$
In particular, with $n^{-\eta}\le h\le C$ for any fixed $C$,
$$
 N(c(B-h))=
 \frac{\sqrt3}{27}\big(n^{5/2}-h n^2\big)
        +\frac{\sqrt2}{27} h^{3/2}n^{7/4} + o_{L^1}(D_n),            \tag{4}
$$
where the error is uniform with the supremum inside the expectation.

For the following birth statement use $x=2\sqrt n\log(c/c_*)$ and $x_+=B-n^{-\eta}$. Write $\xi_T$ for the time in this coordinate of the first finite value, $k_T=K_T(c_+)$ and $C_0=c_* C_T/6=\sqrt2/(36\sqrt\pi)$.

**Theorem 2.** Apart from an expected $o(D_n)$ exceptional circuits, any circuit taking a finite value $\ge n^{1/2-4\eta}$ at some time in $I$ goes directly from infinity to a single finite value and keeps it throughout the remainder of $I$. If $\sqrt n\le R\le n^{1/2+\eta}$ and $\lambda=n^{-\eta}R/\sqrt n$, then
$$
 \frac{\#\{T: u\le k_T/R\le v,\ k_T<\infty,\
           R(x_+-\xi_T)/\sqrt n\ge z\}}
      {n^{5/2}R^{-3/2}}
       = C_0\int_u^v y^{-5/2}e^{-(\lambda+z)y}\,dy+o_{L^1}(1).       \tag{5}
$$
The supremum can again be taken inside the expectation over **all** these $R$, all $v\ge u\ge u_0$ for any fixed $u_0>0$ including $v=\infty$, and all $z\ge0$. Thus at size $y$ the rescaled age has exponential tail with rate $y$.

There is a simultaneous extension in the sense of [Z, Theorem 1][Z]. Allow any intermediate rule containing the above fillings and contained in the union of two allowances: at most $n^{1/200}$ edges incident with at least three distinct faces in the capped image, or at most $n^\delta$ face types used more than once, with $\delta$ as there. Price in source faces or in distinct face images, converting a price $l$ to $(l-1)/2$ and admitting half-integer bins. The complete price paths differ from the ones above for at most an expected $O(n^{3/2})$ circuits. This preserves (4), (5), and the second line of (3), and the first line with the **supremum outside the sum** (and zero prediction on noninteger bins). For any such measurable time-varying rule use the infimum of the times of availability. The bounds hold pathwise on all nonexceptional circuits. We make no assertion for unrestricted topological fillings.

### Outline and estimates used

Write $L=\log n$. We use [M, §§1–3, 5–6][M] and [Z, §§3–4][Z]. We recall the counting details where the order of the errors matters. Choose $a>0$ sufficiently small for those proofs; take
$$
  \eta=a/100,\qquad J=\lceil n^a\rceil,\qquad
  Y=\lceil n^{1/2-4\eta}\rceil,\qquad H=\lfloor n^{1/2+2\eta}\rfloor.
$$
In particular take $a<10^{-5}$, decreasing it so all fixed polynomial losses indicated by $n^{O(a)d}$ below are bounded by $n^{d/100}$; the coefficients are independent of $a$. Both cited estimates permit these choices, using a common smaller $a$. In the following a negligible error is smaller than every inverse power of $n$. Put $p_+=c_+/\sqrt n$. All ties after size are settled by sums of fixed rationally independent real costs of internal names, then by a fixed deterministic order. We call the selected minimum the winner. As in [M, §1][M], the face list recovers an edge-injective diagram: attach its cap, then split each name according to the disjoint cycles in its link. For a nontrivial disc the cap cannot be an ordinary face, since its edges are unique. The one-face case is separate.

At $k<Y$ the raw occurrence count is useful but its first correction is essential. We subtract **pairs** with a cheaper local alternative, including alternatives to the whole disc. The resulting two monotone processes have small fluctuations, by counting intersections with a fixed union, not just a fixed disc. Above $Y$ the raw count can be very large. We use instead the local exponential cost of a minimum, and show that almost every survivor of those local tests is the actual winner. Importantly, this argument needs no balancing restriction on large cells: the terminal tilt after testing is nonpositive. We finish by summing the two estimates; the convolution in (2) is what allows a scalar displacement over the entire interval.

## 2. Intersecting a disc or a substitution pair

Call an embedded disc **clean** if its capped degree is at most $L^2$. By [Angel–Schramm, Lemma 4.1][AS] the fraction of shapes of a given size through $H$ failing this degree test is negligible. Indeed we have uniform rooted simple spheres, with root an ordered face, and can change roots and take a union bound over flags as in [M, §5][M]. For every fixed bound on degree used below in multiples of $L^2$, we include the bare triangle.

A proper cell is the subdisc on a three-cycle other than the outer circuit, on the side away from the cap. We also count the **whole disc** as a cell. In an embedded disc the number is $O(k+1)$ by planar degeneracy, and the boundary triples are distinct. Replacing any positive cell by an embedded disc with fresh internal names, off all old names, gives an embedded disc; a bare triangle is allowed. A positive cell's bare triangle is not already a required face, since otherwise it would be its other side on the sphere, forcing that side to be the cap. Every replacement thus uses only new faces.

We give the following bounds at $p_+$, conditioning just on presence of a prescribed list. The resulting weights for completions are powers of $p_+$ on their new faces only. Take $1\le l\le Y$, $l'=l+1$.

**Lemma 3.**

1. Let $Q$ be a clean disc of size at most $l$, possibly together with a fresh clean alternative of size at most $l$ on one cell. Over **all** outer circuits, the sum of conditional weights of edge-injective discs of size at most $l$ sharing a required face with $Q$ is $O(l')$.
2. For a single clean disc of size at most $l$ and its own outer circuit, consider distinct edge-injective competitors of size at most $l$ sharing a required face. Except for those obtained by one fresh replacement on a proper cell, the sum of their conditional weights is $O(L^{C_1}(l')^2/n)$ for an absolute $C_1$. Including such replacements it is $O(L^{C_1}l'/\sqrt n)$.
3. For a single clean disc of size at most $l$ and a prescribed different outer circuit having **at most two vertices among all names of this disc**, restrict competitors meeting it in a face to clean discs of size at most $l$. The conditional sum is $O(L^{C_1}/\sqrt n)$.

**Proof.** For part 1 give $Q$ only its required faces, not the outer cap. There are $O(l')$ triangles, $O(l')$ three-cycles and maximum degree $O(L^2)$ in this union. In fact the two systems meet only on the seam vertices, so every three-cycle is in one of them. The space of binary two-cycles has dimension at most one: on the installed alternative its internal edge adjacencies force its coefficient to be constant, and after specifying the coefficient on the alternative the disc has no absolute cycle. Equivalently the difference of two solutions with identical restriction to the alternative is supported in the original disc. For part 2 add the cap to the first disc and regard it as shared. The binary cycle dimension is still at most one. If the first disc is bare, part 2 is empty. For part 3 use the first disc without a cap as in part 1.

Consider a second disc of positive size $k_2$, and on its capped sphere colour the $s>0$ shared required faces red. Colour its cap red in part 2 and white otherwise. The complement is nonempty also in part 2: otherwise the red cycle would fill the first sphere and give exactly the same diagram, by recovery. A bare second disc costs $O(l')$ in total in part 1 and is impossible in parts 2 and 3.

The interface is a nonempty simple even graph in the second sphere and gives a simple even graph in names, since edges do not repeat. Write $h\ge1$ for the number of connected components in names and $b$ for its size in edges. Split the white fans into genus-zero surfaces as in [M, §5.1][M], with $r$ boundary walks in all and $r-\ell$ pieces. Every interface edge belongs to one boundary walk; these use at least three sides each. Thus $u=r-h$, $q=b-3r$, $\ell$ are nonnegative; put $d=u+q+\ell$. Write $o$ for the total number of white interior positions, not counting rim visits. From Euler's formula the number of white faces including a possible white cap is
$$
                     2o+b-2r+4\ell .
$$

Here are details of the enumeration, with no balancing requirement. The named interface has at most
$$
                 C^b L^{O(d)} (l')^h
$$
choices: each triangle component costs $O(l')$, and components of length $m\ge4$ can be followed by an Euler tour with $O(l')$ starts and $O(L^2)$ choices per step; their total length is at most $4(b-3h)$. The interface determines the red list up to at most two choices by the cycle bound on $Q$. This is the only fact about the old faces needed at this point. Pairing half-edges for the second walks costs $C^b L^{O(d)}$ by the same degree bound. Grouping the walks into pieces costs at most $r^{2\ell}$. A white piece with $b'$ sides, $j$ rims and $z$ internal positions has count at most
$$
                C^{b'}(l')^{j-1}\Gamma^z (1+z)^{-5/2}.                \tag{6}
$$
Indeed cap the separated rims by private cones, root at a specified cone flag, and mark the other cones by directed incident sides. There are $O(l')$ choices per additional cone, and (1) applies to the resulting rooted sphere with $z+b'+j$ vertices. The original positions on different rims have been split by visits, no side was repeated and all walk lengths are at least three. There is no further factor for the red gluing, since a valid named face list with a specified cap recovers the whole disc. For each vector of $z$'s the number of required white faces determines $k_2$; there is no additional sum in $k_2$.

The $o$ free labels and the required new faces, together with $\Gamma^o$, give at most a constant times
$$
         n^{-(h+u+q+4\ell)/2}
                 \begin{cases}
                  1&\text{red cap},\\
                  \sqrt n&\text{white cap},
                 \end{cases}
$$
using $2k_2+1-s=2o+b-2r+4\ell-\mathbf1_{\rm white\ cap}$ and $k_2\le Y$. In the white case we have not yet marked its position. With the factors $(l')^{3\ell}$ for groupings and marks, the bound before white cap marking and before summing the polynomial weights in (6) is at most
$$
               (C l'/\sqrt n)^h (C L^{C_2}/\sqrt n)^d
                 \begin{cases}
                  1&\text{red cap},\\
                  \sqrt n&\text{white cap}.
                 \end{cases}                                        \tag{7}
$$
We used $(l')^3=O(n^{3/2})$; polynomial choices of parameters can be absorbed in the constants to the indicated powers. In part 1 the cap costs only $O(b+o)$ choices including orientations. The sum over the piece sizes of their product weights times $1+b+o$ is $C^b$, since $\sum_z (1+z)^{-3/2}<\infty$. Geometric summation gives $O(l')$.

For part 3, if $t\le2$ outer names occur on red triangles, prescribing the others costs $n^{-(3-t)}$. If $t\le1$ this suffices. If $t=2$, one such name already forces the white cap to touch one of the split rim vertices bearing that name: its only occurrence in the second disc is mixed. It costs $O(b L^2)$ choices since the second disc is clean. Summation proves the claim. In particular there was no need to consider $t=3$.

For part 2 all terms except $d=0,h=1$ already satisfy the better estimate. In the remaining case the interface is one triangle. On both sides the white region is its entire cell away from the common red cap, by uniqueness of binary filling away from the cap. The first boundary is a proper cell since $s>0$. The second white interior can be named off the first disc, with distinct names, except for a fraction $O((l')^2/n)$ of the unrestricted assignments in (6). In the fresh case the second disc is the substitution on that cell by recovery. The nonfresh loss times $O(l'/\sqrt n)$ is within the claimed error. This proves Lemma 3. $\square$

## 3. Counting small sizes at every time

Below $Y$ impose on a first candidate $D$ of size $k$ that it is clean and embedded. At each positive cell, including the whole disc, list all fresh clean alternatives cheaper by size or by size and then sum of internal costs. The number of internal positions lost or replaced is just the cell size, so each alternative gives a strictly earlier candidate for the circuit. Define two monotone counts over all circuits:
$$
 \begin{array}{ll}
 X_k(c)&\text{present first candidates},\\
 Q_k(c)&\text{present pairs of first candidate and listed alternative}.
 \end{array}
$$
The ordering does not require the substituted diagram itself to be clean. For $k=0$ use $Q_0=0$.

**Lemma 4.** For an absolute $C_3$ and $k<Y$,
$$
 \mathbb E\sup_{c\in I}|N_k(c)-X_k(c)+Q_k(c)|
            \le C L^{C_3}n^{5/2} b_k (k+1)^2/n .                       \tag{8}
$$

**Proof.** Nonclean or nonembedded first diagrams can contribute at most their raw count by $p_+$. The raw count per circuit is
$$
              p_+ b_k e^{(B-n^{-\eta})k/\sqrt n}=O(n^{-1/2} b_k).
$$
The unrestricted sample has uniform shape and independent internal names; each valid sample uses $2k+1$ different faces. The omitted fraction is $O((k+1)^2/n)$ by the degree estimate and a union bound for repeated names, including boundary hits.

For a first candidate as above, conditional on its required faces at $p_+$, consider any earlier competitor by then. If it uses disjoint required faces, it is a whole-disc alternative unless it has a repeated or nonfresh name or fails the degree test. Indeed a fresh equal-size competitor cannot tie on cost, and for $k=0$ there are no earlier diagrams. The omitted conditional sum is $O(n^{-1/2}(k+1)^2/n)$ by the same estimates summed over sizes via (1). For a competitor with a common face apply Lemma 3(2). In its substitution case a nonclean alternative costs a negligible amount: there are $O(k+1)$ boundary choices and the fresh alternatives cost the raw degree tail there. A fresh alternative on a proper cell of size zero cannot be cheaper. Thus, outside the stated errors, **every** earlier competitor has already been counted with its actual occurrence faces, namely the listed alternative together with the retained part of $D$.

Finally one must pay for subtracting more than one alternative. For $r$ present alternatives the excess $(r-1)_+$ is bounded by $\binom r2$. Conditional on the first candidate, disjoint pairs cost $O((k+1)^2/n)$ since the sum of single alternative probabilities is $O((k+1)/\sqrt n)$. For a given first alternative, condition further on its occurrence. Competitors on its own boundary meeting it in a face cost $O(L^{C_1}(k+1)/\sqrt n)$ by Lemma 3(2); on each other boundary the cost is $O(L^{C_1}/\sqrt n)$ by part 3. In fact the alternative has all internal names fresh off $D$, and two different cell triples overlap in at most two places. Conditioning on $D$ adds no forced face for the alternative lists. Multiplication by the single sum gives the required error. All errors here were counted at $p_+$, so they control the supremum, including a competitor becoming available before the candidate does. $\square$

We next compute the deterministic prediction. Uniformly on $I$,
$$
 \left|\mathbb E(X_k-Q_k)(c)-F_k(c)\right|
                \le C n^{5/2}b_k (k+1)^2/n .                        \tag{9}
$$
For $X_k$ just use the raw law above at $c$ and the discarded fraction. A uniform shape has expected number
$$
                   (2(k-j)+1)t_{k-j}t_j/t_k
$$
of cells of size $j\ge1$, by collapsing a marked cell to one face, including the whole-disc case $j=k$. For the test on such a cell the raw sum before any freshness or degree restrictions is $p g_j(c)$ averaged over names, with a tie error $O(p j/n)$ when $g_j$ is evaluated by its finite polynomial. Indeed after taking the two independent samples the equal-size costs are identically distributed, with tie probability at most $j/n$ by conditioning on the first sample and the first name of the second. The restrictions on the two samples cost an absolute $O((k+1)^2/n)$ fraction of their raw weights. Evaluating $g_j$ at $\bar c$ instead of $c$ costs $O(n^{-1/2})$ uniformly before multiplying by $p$: use $\sum(i+1)b_i<\infty$ and $c_+^{2i}\le C\rho^i$ through $Y$. Thus the first correction at size $k$ is the raw count multiplied by $p\pi_k(\bar c)$. Since $\pi_k(\bar c)=O(k+1)$, exponentiating instead of subtracting is within (9).

Here is the fluctuation estimate we need. For a monotone count $V(c)$ of a finite list of supports in the independent face process, with possible multiplicities, let $\Delta_V$ be the sum over ordered pairs sharing at least one face, **including the diagonal**, of the probability that both occur by $p_+$. All supports used here are nonempty and of size $O(n)$, with total expectation $O(n^4)$. Then
$$
                  \mathbb E\sup_I|V-\mathbb EV|
                              \le C L\sqrt{\Delta_V}+O(n^{-3}).       \tag{10}
$$
To see this take dyadic subdivisions of $I$ down to mesh ratio $\le n^{-10}$. For any level the sum of the variances of all increments is at most $\Delta_V$: disjoint supports are independent, and a pair can be counted as entering the same interval for at most one of that level's intervals. The expected maximum absolute centred increment is therefore at most $\sqrt{\Delta_V}$. Add across levels, using the binary representation of each grid point. Monotonicity interpolates at the cost of the maximum expected fine increment, $O(n^{-5})$ by the degree bound on the occurrence monomials.

For $k<Y$ we have
$$
 \Delta_{X_k}\le C n^{5/2} b_k(k+1),\qquad
 \Delta_{Q_k}\le C n^2 b_k(k+1)^3 .                                   \tag{11}
$$
The first is Lemma 3(1) applied at a present disc. For the second condition on a present pair. Call the union of its faces $Q$. Any second pair meeting this union has a candidate disc $D'$ and a fresh alternative $A'$ on one of its cells. If $D'$ meets $Q$, the conditional sum over these discs is $O(k+1)$ by Lemma 3(1). For each, alternatives meeting $Q$ cost $O(k+1)$ by that same lemma over all boundaries; the cell is specified by the boundary and hence is not paid for a second time. Alternatives avoiding $Q$ cost $O((k+1)/\sqrt n)$ by the raw sum at $O(k+1)$ boundaries. These costs are unchanged on additionally forcing $D'$, since the alternative uses none of its faces.

If instead only $A'$ meets $Q$, switch: take the substituted disc as first and the removed cell as reverse alternative. This encoding is injective, since the boundary of the reverse disc locates the cell, even when the substitution was of the entire disc. The substituted disc is embedded with size at most $k$, and the reverse alternative is fresh off it. Neither the order nor the degree restriction on the switched pair is needed for the upper bounds just given: Lemma 3(1) only uses those restrictions on the **fixed** $Q$. The very same charge applies. Since $\mathbb E Q_k(c_+)=O(n^2 b_k(k+1))$, this proves (11). It includes multiplicities even when the same union is reached by several descriptions.

By (8)–(11),
$$
 \mathbb E\sum_{k<Y}\sup_I |N_k-F_k|
    \le C L^{C_4}\big(n^{3/2}Y^{1/2}+n^{5/4}Y^{1/4}+nY^{5/4}\big)
    =o(D_n).                                                        \tag{12}
$$
The first power here is $n^{7/4-2\eta}$ before logarithms; this is the reason for the small gap in the exponent of $Y$.

## 4. Large diagrams: local survival and the actual winner

For $Y\le k\le H$ put
$$
                       w_k=p_+ b_k\exp(-n^{-\eta}k/\sqrt n).
$$
The notation $w_k$ denotes a weight, not the fine time parameter. We will need approximations with a relative power saving, not merely convergence on each fixed compact rescaling.

A sample at a fixed circuit and size consists of a uniform shape and independent uniform internal names. A **test** at a positive proper cell of size $j\le J$ uses any fresh cheaper embedded disc, including a bare triangle, with no degree restriction. Define its cell score as in [M, Lemma 2][M],
$$
 H_J=\sum_{\rm such\ cells}\left(\sum_{i<j} b_i + b_j U_j\right),
$$
where $U_j$ depends on the cell and is the probability that $j$ independent uniform names give smaller total cost. Call a first sample **good** if:

* it is edge-injective, no name occurs more than twice and at most $\lceil n^{6\eta}\rceil$ names occur twice;
* the capped degree is at most $L^2$, and at most $k n^{-a/2}$ proper cells have size $>J$;
* $|H_J-m(c_*)k|\le k n^{-a}$.

In particular no condition is imposed on the largest proper cell or the side of a four-cycle. Their omission is important. The fraction of good samples is $1-O(n^{-a/2})$. Indeed the expected number of cells larger than $J$ is $O(kJ^{-3/2}+1)$ by the formula before (9), splitting at $k/2$. Degree failure is negligible, and edge or triple-name failures on the remaining shapes cost
$O(kL^2/n+k^2/n^2+k^3/n^2)$ by counting loops, adjacent and disjoint pairs of edges, and triples of positions. For repetitions the sequential conditional hit probabilities are at most $(k+3)/n$, with total mean bound $O(n^{4\eta})$, giving negligible cost beyond the stated cutoff. Score failure costs at most $\exp(-k n^{-6a})$ by [M, Lemma 2(i)][M].

Write $U(D)$ for avoiding the tests above at $p_+$, and $A_D$ for occurrence. On every valid sample passing the score estimate,
$$
              \Pr(U(D)\mid A_D)
                   =\exp\{-Bk/\sqrt n+O(n^{-a/2})\}.                 \tag{13}
$$
This is [M, Lemma 2(ii)–(iii)][M]; only $k\le H$ is required in its proof, not a condition on a tail sum of sizes. In particular the fresh-name cost per replacement is $O(J(H+J)/n)$ before the cost filter and the score tolerance contributes $O(n^{2\eta-a})$ in the exponent. We may forbid $O(H)$ additional names at the same precision. The same bound holds for test times $c(-n^{6\eta})/\sqrt n$: relative changes of the individual probabilities are $O(J n^{6\eta}/\sqrt n)$ and the total price is $O(n^{2\eta})$. The dependence sum only decreases. All tested faces are outside the required support.

**Lemma 5.** Uniformly in the circuit and $Y\le k\le H$:

* The probability its terminal winner at $p_+$ has size $k$ and is good is $w_k(1+O(n^{-a/4}))$.
* The expected number of different diagrams of size $k$ ever winning in $I$ is at most $w_k(1+O(n^{-a/4}))$.

For a fixed good $D_1$ of such a size $k_1$, conditional on its occurrence, the sum over all other circuits of the probabilities that $D_1$ and a good diagram there of any size in $[Y,H]$ are terminal winners sharing a required face is at most
$$
                              e^{-Bk_1/\sqrt n} n^{1+O(a)}.           \tag{14}
$$

**Proof of the upper bound over time.** For winnings by $c(-n^{6\eta})$ count all raw occurrences then: their ratio to $w_k$ is at most $C\exp(-c' n^{2\eta})$ since $k\ge Y$. Thereafter charge presence by $p_+$ and rejection of the earlier tests at $c(-n^{6\eta})/\sqrt n$. The exceptional fraction failing the score test absorbs $\exp(O(n^{2\eta}))$, the maximal ratio of raw to tested weight. Equation (13) proves the upper bound. For $k>H$ the expected total number of diagrams ever winning on all circuits is negligible, by [Z, Lemmas 3–4][Z] and their proofs: each candidate is charged by its occurrence with the indicated necessary rejections, and the remaining factor above $H$ in (11) there is at most $C\exp(-c' n^\eta)$. The total number of size parameters is polynomial since edges are distinct.

**Terminal comparison.** Fix good $D_1$ and first consider earlier competitors for its own circuit in the total order. The event that one with disjoint required faces occurs is increasing and, after forcing $A_{D_1}$, has probability $O(p_+)$: it is independent of $A_{D_1}$ and its unconditional probability is bounded by that of any filling, $O(p_+)$ by [Z, §4][Z] or [M, §3][M]. By Harris it costs at most this fraction of (13). For the remaining competitors we claim
$$
 \Pr\big(U(D_1),\ \text{some earlier competitor sharing a face}
                  \mid A_{D_1}\big)
                       \le O(n^{-a/3}) e^{-Bk_1/\sqrt n}.             \tag{15}
$$
Take the earliest such neighbour $D_2$, with no goodness restriction on it. Every fresh cheaper substitution inside the white (unshared) part must fail: it preserves a shared required face and remains earlier. For (14) instead use an actual terminal winner $D_2$ on a different circuit; again the substitutions must fail. The two claims will be verified together.

### 4.1. The oriented count at nonpositive residual tilt

We detail the application of [M, §§5–6][M], since here we allow even giant proper cells, and in (14) no outer names on the second side are specified.

As in §2 put the $s>0$ common required faces in red on both spheres; include both caps in red for (15) and in white for (14). In (14) neither cap can be a required face of the other diagram since both winners are nontrivial. In (15) all-red on either side is impossible by parity, as in §2, also excluding a bare neighbour. Use $b,h,r,q,u,\ell,d,o$ from §2 for the second diagram. The named interface is the same on both sides by the binary boundary of the shared list. On the first side write $h_1$ for the number of components before identifying equal names. Mark an interface component if it has a repeated name, and also mark a triangular component if its proper cell away from the cap has size $\le J$ and a repeated name inside. Here a name is repeated if it occurs twice anywhere on the first sphere. If the triangle is the cap circuit, its side away from the cap is the whole disc of size $>J$. For $a'$ marked components set $t=a'-(h_1-h)$, and let $h_0$ count unmarked triangle components. Only marked components can merge; as in [M, §5.1][M],
$$
          t\ge0,\qquad 0\le h-h_0-t\le 3u+q,\qquad b\le3h_0+O(d+t).
$$

Before white cap marking and before the product of the polynomial weights in (6), the conditional sum at fixed parameters is at most
$$
  n^{-(d+t)/2+O(a)(d+t)}
       \frac{(C n^{2\eta})^{h_0}}{h_0!}
       \exp\{(B-n^{-\eta})(2k_2+1-s)/(2\sqrt n)\}
       \begin{cases}1 &(15),\\ \sqrt n &(14).\end{cases}            \tag{16}
$$
The exponential is retained inside the sum over white sizes. Indeed, choose the first interface by components as in [M, §5.2][M], paying $C^b n^{O(a)(d+t)}H^{h-t}/h_0!$. Marked components have starts among only $n^{O(a)}$ choices by degree, nesting and the repetition count. The cap colour determines all colours on the first sphere. Second-side pairing uses the degree bound at names with at most two occurrences and grouping costs at most $H^{2\ell}$. The first diagram is fixed here. Formula (6) with $H$ in place of $l'$ and the same label and white-face computation as in (7) give (16). The number of parameters at fixed $h_0,d,t$ costs at most a polynomial in $1+d+t$. For (14) pay a further $O(H)$ to mark a white cap in the second diagram and **no** name-prescription factor: the new circuit is simply read off from that cap. We never require that its names occur only there.

Sum the polynomial weights freely for a preliminary estimate. Even after dividing by $\exp(-Bk_1/\sqrt n)$ and allowing polynomial prefactors, the tilt costs at most $n^{O(1)}\exp(O(n^{2\eta}))$. The factorial and geometric tails therefore discard
$$
                  d+t>n^{4\eta}\quad\text{or}\quad h_0>n^{4\eta}
$$
at negligible cost. In particular $b=O(n^{4\eta})$.

Use precisely the exceptional filters of [M, §6.1][M] on the **unrestricted** white-piece enumeration: capped degrees at most $n^a$; score on every piece with interior size $z\ge n^{1/8}$ at least
$m(c_*)z-O(zn^{-a}+J(b'+j+3))$ with the notation of (6); at most $\lceil n^{7\eta}\rceil$ free hits on first names or repetitions among the free labels. Their exceptional fractions are negligible even against the tilt and the reciprocal of (13). Indeed the degree saving is $\exp(-\Omega(n^a))$ apart from polynomial factors; independent temporary names give the score test and overwriting prescribed positions costs $O(J)$ each. The free hits have mean bound $O(n^{4\eta})$, giving a tail $\exp(-\Omega(n^{7\eta}L))$. These estimates pay the full marking bounds of (6), not a conditional probability on specially marked spheres.

Test both lists as follows. On the first use all tests with fresh names also off the second diagram. A forced bare test makes joint survival impossible. On the second take only white-piece cells disjoint in their closures from rims, cones and the second cap, omitting small pieces as above, and omit boundaries using first names. Use fresh interiors off both diagrams. The latter tests are genuine proper-cell substitutions preserving all red faces; the two lists have distinct boundary triples and use unexposed faces. The price loss outside the score tolerances is
$$
        O\big(p_+(b n^{1/8}+(b+1)(J+n^{2a})+n^{7\eta+2a})\big)
                       +O(n^{-1/3})=o(1)
$$
by [M, §6.2][M]. Thus their required avoidances together cost at most
$$
                  \exp\{-B(k_1+o)/\sqrt n+o(1)\},
$$
where the plain $o$ is the number of white interior positions on side two. This replaces the tilt in (16), in units $\exp(-Bk_1/\sqrt n)$, by at most $\exp(-n^{-\eta}o/\sqrt n+o(1))=O(1)$. The bound is uniform on all retained completions. **Every** $z$ in (6) may consequently be summed freely; we need not designate an exceptional largest piece.

### 4.2. The paired discs and the small factor

We recall why the remaining factorial sum is bounded rather than exponential in $H/\sqrt n$. Except for $O(d+t)$ triangles in (15), or $O(1+d+t)$ in (14), the $h_0$ triangles bound paired white discs away from the cap. Indeed each forces one separate three-edge walk on the second side by evenness and its three unique names. As in [M, §6.3][M], the analogous hole excess $\ell_1$ on side one is $O(d+t)$. To see this, all-red link cycles on side one remain separate cycles on side two, while mixed positions with unique names need further positions. Only $O(d+t)$ mixed positions have repeated names. Thus $v_1\le v_2+O(d+t)$ for the counts of positions on red triangles, and the Euler formulas [M, (12)][M] give the claim since both numbers of walks are between $h$ and $b/3$. Pieces with several rims contain at most $2\ell_i$ rims in total on side $i$, and a white cap spoils at most one further disc on each side. The paired white discs are full cells by parity; they are proper since there is a red required face.

For each such pair one of three savings applies in the product enumeration:

1. First size $>J$: at most $H n^{-a/2}$ first choices instead of $O(H)$.
2. First size $\le J$ but second size $>J$: the corresponding polynomial weight sum costs $O(J^{-3/2})$.
3. Both sizes $\le J$: for $z_0$ such pairs take a fraction at most $n^{-z_0/6}$ of the free assignments.

For the third saving the first interiors have unique names off the shared faces. Unless the second interior repeats a name internally, hits first names, or a free assignment anywhere on the second side hits the corresponding first interior, one filling would supply a strictly cheaper test for the other. Positive equal sizes with disjoint interiors cannot tie, and both sizes cannot be zero since that face would have been shared. This uses the **full** first avoidance and the minimality on the second side, not just the sublists used for the survival price. The test on side two may use names of side one: those names need only be fresh off side two. The stated fraction follows by exposing free names in order. A position witnesses at most two exceptions (location and value); the sum of deterministic conditional bounds for relevant hits, using the later position for an internal repeat, is at most
$$
                    z_0 J(H+3+J)/n + H z_0 J/n
                            \le n^{-1/2+O(a)} .
$$
Take products over at least $\lceil z_0/2\rceil$ positions. These are savings on all assignments, beside the uniform survival bound on valid assignments.

As in [M, (20)][M], split into unordered lists before filtering. The three ordinary lists now sum to at most
$$
     \exp\{C n^{2\eta}(n^{-a/2}+J^{-3/2}+n^{-1/6})\}
                         =1+O(n^{-a/3}).
$$
The exceptional list costs at most $n^{O(a)(d+t)}$ in (15) or $n^{O(a)(1+d+t)}$ in (14), absorbing constants per piece and polynomial parameter choices. For $d=t=0$ in (15) it is empty and $h_0=h\ge1$, so the constant term **must be removed**. Every other term of (15) has the geometric saving of (16). This proves (15). In (14) even the constant term is harmless after the cap charge $O(H\sqrt n)$, proving that bound as well.

Subtracting the competitor bounds from (13) and using the good fraction proves the first assertion of Lemma 5. $\square$

## 5. A single birth for the large winners

For $Y\le k\le H$ write $Z_k(c)$ for the number of **good terminal winners** of size $k$ whose entire list has appeared by $c$. This is monotone in $c$. If such a diagram is already available it must be the winner at that moment. It follows from Lemma 5, subtracting the terminal lower bound from the all-time upper bound, that
$$
 \begin{split}
 W_k&=\binom n3 w_k,\qquad W=\sum_{Y\le k\le H}W_k=O(n^{7/4+6\eta}),\\
 \mathbb E\left(\sum_{k=Y}^H\sup_I|N_k-Z_k|
                     +\sum_{k>H}\sup_I N_k\right)
                        &\le O(n^{-a/4}W)+\text{negligible}=o(D_n).
 \end{split}                                                        \tag{17}
$$
Indeed one may count **all** diagrams ever winning other than the good terminal winners. This same bound applies to the number of circuits at which a large size was ever attained but there was some other finite winner: once the good terminal diagram has appeared it remains the winner, and no smaller size can precede it. This proves the path assertion in Theorem 2.

To estimate fluctuations use the following disjoint-pair bound. Given any two distinct prescribed outer circuits and the same $k$ in this range, the probability of two good terminal winners of this size on disjoint required face lists is at most
$$
                         w_k^2(1+O(n^{-a/2})).                        \tag{18}
$$
To see this, sum first over independent raw shape-name samples, then impose the disjointness and goodness filters. Unless the second sample has at most $\lceil n^{7\eta}\rceil$ internal hits on the names of the first, its unrestricted fraction is $\exp(-\Omega(n^{7\eta}L))$ by the conditional hit bound. This pays even the full tilt. For the rest condition on both occurrences. Use both test lists fresh off both diagrams, omitting on side two boundaries using any name of the first. This removes at most $O((3+n^{7\eta})JL^2)$ cells by nesting along incident edges and the good degree bound. If any retained bare test is forced the pair cannot win. Otherwise the two lists have distinct boundary triples; all retained tests use unexposed faces. The joint price is $2Bk/\sqrt n+O(n^{-a/2})$ by [M, Lemma 2][M]. This proves (18). No independence of the two winner events has been assumed.

Conditional on the entire terminal complex, the times of its present faces are independent uniforms up to $p_+$. Put $r_k(c)=(c/c_+)^{2k+1}$. Then
$$
 \begin{split}
 \mathbb E Z_k(c)&=W_k r_k(c)(1+O(n^{-a/4})),\\
 \operatorname{Var} Z_k(c)&\le
       C\big(n^{-a/4} W_k^2 + n^{1+1/100}W_k\big).                  \tag{19}
 \end{split}
$$
Indeed use $r_k(c)^2$ for disjoint pairs in (18), and simply ignore the time restriction for the overlapping pairs in (14), summing there over good first candidates with their occurrence probabilities. The diagonal is absorbed. Uniformity down to $c=0$ is automatic.

For each $k$ separately take a uniform grid in $r_k$ of $\lceil n^{9\eta}\rceil$ intervals. Bound the expected maximum of centred errors on it by the square root of the sum of variances, then interpolate by monotonicity of $Z_k$ and the linear prediction on this grid. Summing (19) gives
$$
 \begin{split}
 \mathbb E\sum_{k=Y}^H\sup_I|Z_k(c)-W_k r_k(c)|
 &\le C\left((n^{-9\eta}+n^{9\eta/2-a/8})W
             + (n^{9\eta+1+1/100}H W)^{1/2}\right)\\
 &=o(D_n).
 \end{split}                                                       \tag{20}
$$
Notice that even the first-stage power $a/4$ in Lemma 5 suffices with this grid. We have kept separate grids for different integers $k$; no common optimiser of all errors is needed.

Since
$$
    W_k r_k(c)=\binom n3\,p\, t_k c^{2k} e^{-Bk/\sqrt n},
$$
we can now prove (5) directly. Use (17)–(20) at $x=x_+-z\sqrt n/R$, summing over the indicated band. An error of $o(D_n)$ works for all bands, since $n^{5/2}R^{-3/2}\ge D_n$. The distinction between $Z_k$ and the actual birthday constraint on the terminal size is absorbed by the very same exceptional circuits as in (17). In units $n^{5/2}R^{-3/2}$ the main term is a Riemann sum, with mesh $1/R$, for
$$
                    C_0 y^{-5/2}e^{-(\lambda+z)y}.
$$
In fact $r_k(c)=e^{-z(k+1/2)/R}$; the $1/2$ shift gives uniformly vanishing error by $z e^{-u_0 z}=O_{u_0}(1)$. The sums are uniform by monotonicity in $y$ and the bounded value at $u_0$. The part $k>H$ of the deterministic sum is negligible, since $n^{-\eta}H/\sqrt n\sim n^\eta$, and $k<Y$ is outside the band. This proves Theorem 2.

## 6. The effective parameter

For the remaining deterministic comparisons we record a cancellation. Uniformly for $0\le r\le c_*$ write
$$
 \Delta_k(r)=\pi_k(r)-(k+\tfrac12)m(r).
$$
Then
$$
 \begin{split}
 |\Delta_k(r)|&\le C(1+k(c_*-r)),\\
 \sum_{k\ge0}t_k r^{2k}\Delta_k(r)&=0,\qquad
 \pi_k(c_*)=m(c_*)k+O(1).
 \end{split}                                                       \tag{21}
$$
Indeed in (2) for $j\le k/2$ the ratio $b_{k-j}/b_k$ is $1+O(j/k)$ by (1); for $j>k/2$ use $b_j/b_k=O(1)$ and $\sum_i (2i+1)b_i<\infty$. Thus $\pi_k(r)=2k\sum_{j\ge1} b_j g_j(r)+O(1)$ uniformly. At the endpoint the sum multiplied by two is $A(\rho)^2-1$: pair the two sizes, taking half weight on ties and excluding $(0,0)$. Also $g_j$ and $m$ are uniformly Lipschitz by (1), proving the bounds. For the cancellation use the exact sum
$$
 \sum_k t_k r^{2k}\pi_k(r)
    =\left(\sum_i(2i+1)t_i r^{2i}\right)
                    \left(\sum_{j\ge1} t_j r^{2j}g_j(r)\right)
    =\left(\sum_i(2i+1)t_i r^{2i}\right)m(r)/2.
$$
The term $j=k$ in (2), i.e. replacement of the whole first disc, is needed in this identity.

By (21), for $k\ge Y$,
$$
 \sup_I\left|F_k(c)-\binom n3 p\,t_k c^{2k}e^{-Bk/\sqrt n}\right|
       \le C n^2 b_k(1+k/\sqrt n) e^{-n^{-\eta}k/\sqrt n}.                         \tag{22}
$$
For $c\ge c_*$ use $-O(1)\le c\pi_k(c_*)- B k\le O(1+k/\sqrt n)$, with the one-sided bound allowing the same exponential on the right even for very large $k$. For $c<c_*$ one uses instead $(c/c_*)^{2k}\le e^{-2k(c_*-c)/c_*}$ and $|c\pi_k(c)-B k|\le C(1+k(c_*-c))$, absorbing the polynomial factor in this exponential. In either case the sum of the bounds through $H$ is at most $C n^{2+2\eta}Y^{-3/2}=o(D_n)$, and above $H$ is negligible. Thus (12), (17) and (20) give the first line of (3).

For clarity we perform the summation over all sizes at once. The effective parameter satisfies $c_{\rm eff}\le\bar c$, since $x\le B-n^{-\eta}$ when $c\ge c_*$. For $c>0$ we have $|\log(c_{\rm eff}/\bar c)|=O(n^{-1/2})$, and exactly
$$
  F_k(c)=\binom n3 \frac{c_{\rm eff}}{\sqrt n}\,
              t_k c_{\rm eff}^{\,2k}\exp\{-p\Delta_k(\bar c)\}.
$$
The linear term in $\Delta_k$ sums to $O(n^{-1})$ inside the series: apply the cancellation at $\bar c$ and use
$$
    \sum_k k t_k\bar c^{2k}|\Delta_k(\bar c)|\le C.
$$
This follows from (21), bounding $(1+k(c_*-\bar c))(\bar c/c_*)^{2k}$ by a constant. Likewise the quadratic remainder is $O(n^{-1})$, since
$$
 \sum_k t_k\bar c^{2k}|\Delta_k(\bar c)|^2 e^{p|\Delta_k(\bar c)|}\le C .
$$
Consequently $\sum_k F_k(c)= n^{5/2} D(c_{\rm eff})+O(n^{3/2})$ uniformly, including zero. This proves the second line of (3).

Finally let $h\in[n^{-\eta},C]$ and $c=c(B-h)$. Then
$$
             \log(c_{\rm eff}/c_*)=-h/(2\sqrt n)+O(n^{-1}),
$$
using the Lipschitz estimate for $f$. The derivative of $D$ is bounded on $[0,c_*]$ by (1). For $u\downarrow0$ we have
$$
 \sum b_k e^{-u(k+1/2)}=\frac{32}{27}(1-u)
                 + C_T\frac{4\sqrt\pi}{3}u^{3/2}+O(u^2).
$$
Indeed after subtracting the constant and linear terms the $O(k^{-7/2})$ weight error contributes $O(u^2)$. For $k^{-5/2}$ use $e^{-uk}-1+uk$ and replace the sum by an integral, with error $O(u^2)$: the integrand $t^{-5/2}(e^{-ut}-1+ut)$ is positive decreasing by the integral remainder formula and its integral up to 1 is $O(u^2)$. Two integrations by parts give $4\sqrt\pi/3$ at $u=1$; the half-step exponential only changes the linear term at this accuracy. Substitution of $u=h/\sqrt n$ proves (4). The indicated joint extensions follow from [Z, Theorem 1][Z] since changing the price on one circuit changes the histogram by at most two in sum norm. $\square$

## References

* [M] [The last triangle to obtain an edge-injective disc of bounded size][M], §§1–3 and 5–6.
* [Z] [Freezing the sparse filling corrections][Z], §§1–4.
* O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Lemma 4.1.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.

[M]: edge-injective-extreme-window.md
[Z]: freezing-the-sparse-filling-corrections.md
[AS]: https://arxiv.org/pdf/math/0207153#page=19
[LP]: https://arxiv.org/pdf/1806.03351#page=3
