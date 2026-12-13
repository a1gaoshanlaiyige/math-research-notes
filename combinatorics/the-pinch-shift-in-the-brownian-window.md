# The pinch shift in the Brownian window
## Face-injective discs, bounded branching and sparse reuse

*Research manuscript · 13 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 如果不准三角面重用，但允许两条边有相同的像，能多填多少个三角圈？第一项来自把球面上两点捏在一起，大小约为常数乘 $n^{3/2}$。本文再往下算一阶。接近临界点时，捏合项要减去一个平方根修正，恰好与原来圈数的随机波动同阶。这一修正不是新的噪声：把它扣除后，两个过程共享同一组布朗运动。证明不能只数有界大小的捏合；要数到内部点数约为 $\sqrt n$，这时盘上还会出现别的同名点。

## 1. Result

Work on the complete graph on $[n]$, giving the triples independent uniform birth times on $[0,1]$. At parameter $c$ the present triangles are those born by time $p=c/\sqrt n$. Count unordered three-cycles $T$, with the vertices of each put in a fixed order. A filling is a simplicial triangulation of a disc with this ordered triangular boundary. Its internal vertices (positions) carry names in $[n]$, possibly repeated. Every triangle must have three different names and give a present face. Include the bare triangle.

Write $2k+1$ for the number of triangles in the disc ($k$ internal positions), $K$ for the number of different image faces, $s$ for the number of faces used more than once, and $u$ for the number of edges incident with at least three distinct triangles in the image with $T$ added as a cap. Use the following allowances on fillings, as in [N][N] and [Z][Z]:

* $\mathcal E$: all edges have different images;
* $\mathcal F$: all faces have different images;
* $\mathcal B$: $u\le n^{1/200}$;
* $\mathcal S_j,\mathcal R_j$: respectively $s\le j$ and $2k+1-K\le j$.

A **pinched filling** is obtained by capping a positive-size disc and naming its vertices so that exactly one unordered pair of names occurs on two different edges, these two edges having a common endpoint in the sphere. All other edge images occur once. Remove the cap. As proved in §2 all faces of the sphere have different images. Write $\mathcal C$ for the union of $\mathcal E$ and the pinched fillings.

Let $N_l^+(c)$ count circuits admitting a filling in a chosen family $\mathcal D$ with **price** at most $2l+1$, either $K$ or $2k+1$. Write $N_l(c)$ for the corresponding count in $\mathcal E$ (the prices coincide). In particular $l=\infty$ tests availability with no price constraint. For the uniform approximation allow any real $l\ge0$ as well. Put
$$
 \Gamma=256/27,\qquad \rho=\Gamma^{-1},\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\qquad c(x)=c_*\exp(x/(2\sqrt n)),
 \qquad c_+=c(B-n^{-\eta}).
$$
For $0\le v\le c_*$ use $v^2=t(1-t)^3$ with $0\le t\le1/4$ and let
$$
 \begin{split}
 A_1(v)&=\frac{v\,t^4(5-26t+48t^2-36t^3+9t^4-t^5)}
                     {2(1-t)^9(1-2t)^2}=\sum_{k\ge1}\alpha_k v^{2k+1},\\
 A_{1,l}(v)&=\sum_{1\le k\le l}\alpha_k v^{2k+1},\qquad
 v_n(c)=c\exp(-B/(2\sqrt n)).
 \end{split}                                                       \tag{1}
$$
These are the one-edge-loss coefficients of [A, Theorem 1][A]. The shift in the argument brings even $c_+>c_*$ **inside** the disc of convergence.

**Theorem 1.** For sufficiently small absolute $\delta,\eta>0$, simultaneously over
$$
             \mathcal C\subseteq\mathcal D\subseteq
                           \mathcal B\cup\mathcal S_{\lfloor n^\delta\rfloor}
$$
and the two prices, one has
$$
 \mathbb E\sup_{\mathcal D,\ {\rm price},\ 0\le c\le c_+,\ 0\le l\le\infty}
 \left|N_l^+(c)-N_l(c)-n^{3/2} A_{1,l}(v_n(c))\right|
                          =o(n^{5/4-\eta}).                         \tag{2}
$$
This includes $\mathcal F,\mathcal B,\mathcal S_j,\mathcal R_j$ for the indicated reuse budgets. No deterministic inclusion of $\mathcal F$ in $\mathcal B$ is needed. The same estimate holds for the process in uniform order, with $\lfloor\binom n3 c/\sqrt n\rfloor$ triangles.

**Corollary 2.** Let $n^{-\eta}\le h\le C$, $c=c(B-h)$, $l=\lfloor y\sqrt n\rfloor$ with $y\ge\epsilon>0$, also allowing $y=\infty$. Uniformly, with a joint supremum in $L^1$ as in (2),
$$
 \begin{split}
 N_l^+(c)-N_l(c)
  ={}& \frac{1990}{19683}c_* n^{3/2}\\
     &-\frac{3427\sqrt2}{486\cdot36}\, n^{5/4}
      \left(\sqrt h+\frac1{2\sqrt\pi}\int_y^\infty
                           u^{-3/2}e^{-hu}\,du\right)
        +o_{L^1}(n^{5/4-\eta}).
 \end{split}                                                       \tag{3}
$$
In particular, even with no price constraint the correction to the first term is of fluctuation size at fixed $h>0$.

For clarity we state the resulting joint functional limit. Use the shape counts and multipliers of [CLT, §1][CLT]:
$$
 t_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad b_k=t_k\rho^k,\qquad
 d_k(v)=t_kv^{2k+1}/6,\qquad H_l(v)=\sum_{0\le i\le l}(2i+1)t_i v^{2i}.
$$
For fixed choices of families and prices (which may depend on $n$), put $c=r c_+$, $0\le r\le1$, $l\in\{0,1,\ldots,\infty\}$. The processes
$$
       n^{-5/4}\big(N_l^+(c)-\mathbb E N_l(c)-n^{3/2}A_{1,l}(v_n(c))\big)
                                                                    \tag{4}
$$
converge jointly, together with the centred edge-injective process, **all to the same process**
$$
                   \sum_{j\le l} H_{l-j}(c_*r)\,W_j(d_j(c_*r))         \tag{5}
$$
for independent standard Brownian motions $W_j$. Take the Skorokhod space with values in the convergent sequences in the supremum norm. In uniform order delete the $j=0$ term; $\mathbb E N_l(c)$ in (4) may still be the exact independent-clock mean. In either process one can instead centre $N_l^+$ by its own mean. The comparison here is in supremum $L^1$, not an assertion about second moments of the differences. It does not allow replacing the edge-injective mean by an expansion whose error is larger than $n^{5/4}$.

This is a theorem on restricted fillings. No claim about the necessity of such fillings for arbitrary null-homotopies at these times is made.

### Parameters and inputs

We work first with independent times. As in [CLT, (4)][CLT], [G, §4][G] and [Z, §§3–4][Z], take $a>0$ sufficiently small, $a<10^{-7}$, and put
$$
 \begin{gathered}
 \eta=a/100,\quad L=\log n,\quad J=\lceil n^a\rceil,\qquad
 Y=\lceil n^{1/2-4\eta}\rceil,\quad U=\lfloor n^{1/2+2\eta}\rfloor,\\
 p_+=c_+/\sqrt n,\qquad p_-=c(-n^{6\eta})/\sqrt n.
 \end{gathered}                                                     \tag{6}
$$
We use the common small-parameter ranges there, including $\eta<\delta/10$ with $\delta$ as in [Z]. Fixed $O(a)$ losses per unit in geometric sums are less than $1/100$ by decreasing $a$; their implied constants are absolute. Negligible means smaller than any inverse power of $n$. For passage to uniform order prove the independent-time estimate on a longer interval with a slightly larger $\eta$, e.g. twice the final one.

## 2. Why a single edge matters

The four facts below specify which occurrences to count and how to control their competitors.

**Reduction.** Apart from an expected $O(n)$ circuits, every price minimum in Theorem 1 agrees with the corresponding $\mathcal C$ minimum at **all** times through $p_+$, and if finite it is attained with $k\le U$. Indeed, when $T$ is present the assertion is automatic. Otherwise choose minimum-$K$ winners as in [Z, §4][Z]. Outside a negligible event a winner for the maximum $s$ allowance itself satisfies the branch allowance, by the argument following (12) there. Thus the branch minimum achieves the union minimum. For its capped image split each vertex according to the connected components of its link. The normalized edge and face sets still map bijectively to the respective image sets in names. With $v$ the new vertex count put $d=(K+5)/2-v$. In the absence of any branching the winner is edge-injective, by [N, §2][N]. Otherwise $d\ge1$, and [Z, (9)–(11)][Z] exclude $d\ge3/2$ on all but an expected $O(n)$ circuits; they also exclude $K>2U+1$ with negligible error. For $d=1$ the normalized support is a pinch by [N, Lemma 2][N]: split either endpoint of its unique degree-four edge and get a sphere realizing all faces once. Projection gives precisely a pinched filling here, with $2k+1=K$. No smaller source price is possible since it dominates $K$. These statements are simultaneous because they concern the two extremal families, not a union bound over intermediate choices.

**Recovery.** For a pinched filling write its doubled pair in the capped sphere as the two edges $uw,vw$, where $u,v$ have the same name. The vertices $u,v$ are nonadjacent and have exactly one common neighbour. Two different triangles cannot have the same three names: at least two of their three edges would have to be identical as edges in the sphere. The normalized image is exactly the quotient at $u,v$, since after this identification all edges have distinct images and all links are connected. More explicitly, occurrences of any given name in this quotient have disjoint neighbour-name sets; otherwise two quotient edges would coincide in names. Each occurrence has a connected link, including the two figure-eight links at the exceptional edge.

The required list alone determines the circuit by binary boundary. Restoring its cap, then splitting the links, recovers the named normalized image. On the sphere all faces are connected across the edges other than $uw,vw$: any proper component would have binary boundary on that two-edge forest, hence zero, impossible. Thus on the capped image the only binary two-cycles are zero and the full set. Splitting either endpoint of the exceptional edge gives the only two sphere lifts, by [A, §2][A]. In the edge-injective case there is just one lift, with the same binary property. Therefore on a fixed circuit no two different required lists in $\mathcal C$ are comparable by containment: the difference would be an absolute cycle missing the cap. A positive-size filling never uses the cap as a required face. These assertions also deal with comparisons with a bare triangle.

**Price and counting measure.** Fix rationally independent costs of names. Compare the $\mathcal C$ lists first by $k$, then by the least total internal cost among their lifts, and break remaining ties deterministically. Always use the lower cost lift of a pinch. The two cost sums differ by the difference of costs of the two endpoint names, so this lift is specified uniquely. In $\mathcal E$ use the restriction of this order.

At size $k$ take a uniform sphere with ordered cap, equivalently a uniform positive-size disc as counted by [LP, Theorem 2.1][LP] with internal labels forgotten. Mark an unordered nonadjacent pair with exactly one common neighbour. Use the uniform measure on all such **marked** shapes; thus a shape with $N_1$ admissible pairs has weight proportional to $N_1$. If there are none, ignore this size. By [A, §§2,6][A],
$$
             \alpha_k=t_k\mathbb E N_1/12,\qquad
 \alpha_k\rho^k=C_A k^{-3/2}(1+O(1/k)),\quad
 C_A=\frac1{12}\frac89\sqrt{\frac2{3\pi}}\,\frac{3427}{486}.            \tag{7}
$$
Here $\mathbb E N_1$ is on the **unmarked** sphere. The factors are six orders on the cap and two choices of split endpoint.

Name the $k+2$ normalized vertices independently uniformly, testing that different normalized edges give different unordered pairs of distinct names. For the cost of each occurrence use $p^{2k+1}$. The total unrestricted multiplier over all circuits is
$$
                         n^{3/2}\alpha_k c^{2k+1}.                    \tag{8}
$$
To count valid occurrences multiply by the fraction passing the tests. Indeed first count ordered cap assignments in all marked lifts, then divide by twelve. The action on named valid assignments is free: fixing every name fixes each edge of the normalized image and hence each vertex, then the lift preserving its split endpoint is unique. Equivalently there are two actual splits and six orders over a fixed named image even when the abstract image has symmetries. If filtering according to a property of the selected lift it is enough for an upper bound on an exceptional fraction to use twice its fraction on a uniform marked lift. For the sublist with no extra name coincidences replace $n^{k+2}$ by $(n)_{k+2}$.

**Substitutions.** In a chosen sphere lift, a three-cycle other than the cap bounds a cell on the side away from the cap. Its size is its number of internal positions. Replace a positive such cell by any embedded disc using fresh internal names off the entire lift, possibly the bare triangle. This is legal: a surviving edge outside the rim cannot coincide with any new internal edge, and the old doubled pair either remains a doubled pair with a shared endpoint or ceases to be doubled. A bare substitution in a positive cell is unexposed: any triangle with that triple of names would have to use at least two of the actual rim edges, and hence the actual rim. On the sphere the other side cannot be a single face except on the cap circuit. The same argument shows distinct three-cycles in the lift have distinct boundary triples in names. If the replacement is cheaper by size, or by internal cost at equal size, the resulting list is earlier in the order: allowing a new choice of lift can only improve its cost further.

## 3. The tilted first list

A terminal winner is the first present list in price order at $p_+$ on its circuit. Work with $\mathcal C$ unless $\mathcal E$ is specified. Call a terminal pinched winner **protected** if there is no terminal edge-injective filling of its circuit at any size. Once present, it is the winner and contributes the indicator of $l\ge k$ to the excess count for every remaining time. We will also use the weaker protection obtained by excluding only edge-injective fillings through size $U$. By [CLT, Lemma 4][CLT] the two versions differ on at most an expected $O(n^{-37})$ circuits, which will allow us to use this weaker condition before counting any second list.

For a first pinch with $Y\le k\le U$ use the selected lift in §2. At each positive cell $A$ of size $j\le J$ test all strictly cheaper embedded replacements with fresh interior names. Strict means by size or, if equal, by cost before any further split. The score is
$$
                 H_J=\sum_A\left(\sum_{i<j} b_i+b_j U_A\right),
$$
where $U_A$ is the probability that $j$ independent uniform names have smaller total cost than the cell interior. Call the sample good if valid and:

1. The selected sphere has maximum degree $\le L^2$, and $\le k n^{-a/2}$ cells larger than $J$.
2. Among normalized vertices there are no triple names and at most $\lceil n^{6\eta}\rceil$ names used twice.
3. $|H_J-(B/c_*)k|\le 2kn^{-a}$.

In the unrestricted marked experiment the good fraction is $1-O(n^{-a/3})$. To see this note that bias by $N_1$ costs at most a polynomial on any event, and at most $O(L^2)$ in likelihood ratio on degree-bounded shapes: count length-two paths and use (7). The degree tail is negligible by [Angel–Schramm, Lemma 4.1][AS] as used in [G, §2][G]. The expected number of large cells before biasing is $O(kJ^{-3/2}+1)$ by collapsing a marked cell to a face, or [CLT, (5)][CLT] with the cell-size weight removed. Markov gives the asserted exceptional fraction with room. On these shapes the normalized maximum degree is $\le2L^2$; loops, equal images on adjacent or disjoint edges and triple occurrences together cost
$$
              O(kL^2/n+k^2/n^2+k^3/n^2).
$$
The conditional expected number of sequential name hits is bounded in total by $O(U^2/n)=O(n^{4\eta})$ deterministically, giving a negligible upper tail at $n^{6\eta}$. For the score use independent temporary names on the entire sphere, overwriting one name to impose equality at the marked pair. A changed name alters the score by $O(J)$ by nesting at an internal position, so [M, Lemma 2(i)][M] gives a score failure fraction $\le\exp(-\Omega(k n^{-6a}))$ even with the marking and selection costs. This last error, unlike a mere inverse power, pays the full exponential tilt in (8).

On every valid sample satisfying the score bound, the conditional probability of rejecting all these alternatives at $p_+$ given the required faces present is
$$
                  \exp\{-Bk/\sqrt n+O(n^{-a/2})\}.                  \tag{9}
$$
The estimate holds also testing at $p_-$ and forbidding up to $O(U)$ additional names in test interiors. This is the proof of [G, (13)][G] or [M, Lemma 2(ii)–(iii)][M], since §2 guarantees fresh tests and different boundary triples. To recall the errors, with $O(U)$ cell boundaries the loss per fresh experiment is $O(J(U+J)/n)$; varying the clock as indicated costs relative $O(Jn^{6\eta-1/2})$. The summed price is $O(n^{2\eta})$ and the score tolerance costs $O(n^{2\eta-a})$ in the exponent. Use Harris for the lower bound and [Zhao, Setup 8.1.1 and Theorem 8.1.2][J] with exponent $-\mu+\Delta/2$ for the upper bound. Here the trials ask for all faces of a test in independent unexposed coordinates, $\mu$ sums their probabilities, and $\Delta$ sums the joint probabilities over **ordered**, distinct intersecting tests. The bound $\Delta=O(n^{-1/3})$ from [M, Lemma 2(iii)][M] is for arbitrary selected tests of the prescribed sizes on different boundaries, with all test interiors fresh off the common boundary-name set. It does not require our original sphere to be edge-injective.

Set
$$
  W_k=n^{3/2}\alpha_k c_+^{2k+1} e^{-Bk/\sqrt n},
       \qquad W=\sum_{Y\le k\le U} W_k=O(n^{5/4+2\eta}).              \tag{10}
$$
By (8)–(9) the expected number of pinched lists at size $k$ ever winning in this time range is at most $W_k(1+O(n^{-a/4}))$. Indeed if winning by $p_-$ use raw presence then, with factor $\exp(-\Omega(n^{2\eta}))$ against $W_k$, and otherwise use presence by $p_+$ and avoidance at $p_-$. The score failure is negligible even against $\exp(O(n^{2\eta}))$. For a good first list the screen at $p_+$ also gives a matching lower bound **before** excluding competitors. We prove the needed converse next.

## 4. The interface with a doubled edge

Fix a first pinched list $D_1$ through size $U$. Use a good sample for $k_1\ge Y$ and a sample with distinct normalized names and selected degree $\le L^2$ otherwise. Take another $\mathcal C$ list $D_2$ through size $U$, with $s'>0$ common required faces. Both lists are nonbare in the counts below. Colour the common faces red and the other required faces white. We use two conventions:

* In comparing distinct lists on the same circuit colour both caps red.
* In estimating fluctuations over circuits colour the caps white, even if the circuits coincide or a cap is forced by the other list.

Write $\iota=0,1$ respectively. The binary boundary $H$ of the red faces in names is the same on both sides. It is a nonempty simple even graph, by the binary cycle property in §2. With red caps both sides really have white faces, by noncontainment. Write $m=|E(H)|$ and let $h\ge1$ be its number of nonempty components.

### 4.1. Parity and enumeration

On the individual sphere lifts the mixed edges between red and white have counts
$$
                       m_i=m+2\epsilon_i,\qquad\epsilon_i=0,1 .
$$
Indeed each edge image occurs once, except possibly one occurring twice. Cancellation is possible only when both preimages are mixed. A cancelled pair touches $H$: the two edges alone cannot form an even component in positions. Its name-pair is an edge of a red face. On side two, if such a pair must be specified, there are at most $O(mL^2)$ choices by the first named graph's degree bound. Distinguish the two copies when pairing ends.

On each side split the white fans at mixed positions into separate visits, as in [CLT, §2][CLT], working in the actual sphere before naming. Let $r_i$ be the number of rim walks, $r_i-\ell_i$ the number of white pieces and $o_i$ the total number of interior positions of those pieces. The number of white faces including a white cap is $2o_i+m_i-2r_i+4\ell_i$. Every rim has length at least three since the mixed edges in the sphere are distinct edges of a simple graph. Put
$$
       D=m_2-2r_2-h+\ell_2
           \ \ge\ (m_2-3h)/3+\ell_2\ \ge\ 0.                        \tag{11}
$$
It is an integer, positive if $\epsilon_2=1$. In particular $m_2\le 3h+3D$. Nontriangular components of $H$ have total length $O(D)$.

Given $H$, the red list is determined inside the first capped image up to at most two choices, by §2. For the second side choose the pairing of ends to give the white walks, group walks into pieces, and fill their interiors. No further gluing choices are charged: these data and the second cap give the named list, hence the normalized image and selected lift. As in [CLT, (6)][CLT] the number of shapes of a piece with $j$ rims, $m'$ sides and $z$ interior positions is at most
$$
                      C^{m'}U^{j-1}\Gamma^z(1+z)^{-5/2}.              \tag{12}
$$
One caps rims by private cones, roots at a flag of one and marks the others. Splitting the fans in a simple sphere separates the repeated visits; the new rims have distinct vertices in the split pieces. The bound is for this unrestricted enumeration, before imposing names. Grouping costs $\le r_2^{2\ell_2}$. A white cap can be marked at $O(m_2+o_2)$ cost with no further prescription of names.

Let $w=2k_2+1-s'$ be the number of required new faces. Allow $n^{o_2}$ assignments to all free positions, removing invalid assignments only as needed. The factors from names, $\Gamma^{o_2}$ and $p_+^w$ give at most
$$
 C^{m_2}\ n^{(\iota-h-D-3\ell_2)/2}
       \exp\{(B-n^{-\eta})w/(2\sqrt n)\},\quad
 w=2o_2+m_2-2r_2+4\ell_2-\iota .                                    \tag{13}
$$
This follows by substitution. It includes no discount for the possible second pinch. Its doubled edge may be realized by the free labels themselves; we count valid assignments as a subset and never have to guess two remote positions separately. Costs from $\ell_2$ in (12) and grouping are $\le(CU)^{3\ell_2}$, absorbed in (13) except for $C^{3\ell_2}n^{6\eta\ell_2}$. All polynomial weights $(1+z)^{-5/2}$ are summable independently; the linear white-cap marking is summable at exponential cost in $m_2$ by the finite first moment.

For $k_1<Y$ we may start each of the $h$ connected components in $O(k_1)$ ways and follow an Euler tour with $O(L^2)$ choices a step. Pairing ends at names costs $L^{O(m_2)}$ since the degree on $H$ is bounded by the old named degree. This gives, before the exponential in (13), and summing the polynomial weights, at fixed $h,D$,
$$
              n^{\iota/2}
              (C k_1 L^{C_0}/\sqrt n)^h
              (C L^{C_0} n^{-1/2+6\eta})^D.                          \tag{14}
$$
Here and below absolute constants cover ordering lengths, choosing starts and the extra pair in case of cancellation, with $m_2=O(h+D)$. Parameter choices at given $h,D$ are polynomial in $h+D$.

For $k_1\ge Y$, mark a triangle component of $H$ if its boundary has a name repeated on the first lift or either endpoint name of the exceptional edge. Every triangle avoiding those names lifts to an actual three-cycle: the two incident interface edges at each name use its unique position. Also mark such a triangle if its cell away from the cap has size at most $J$ and contains a repeated name or exceptional endpoint inside. For the cap circuit the cell is the whole original disc. Write $t$ for the number of marks and $h_0$ for the number of unmarked triangle components. Then
$$
              0\le h-h_0-t\le 3D .
$$
Each mark has only $n^{O(a)}$ starts: there are $O(n^{6\eta})$ affected positions of degree $O(L^2)$, and any one is inside at most $J$ positive small cells. For the other triangles there are $O(k_1)$ choices, by degeneracy in the planar lift. Nontriangles have $O(k_1)$ starts and $O(L^2)$ choices per step. Pairing second walks costs $C^{m_2} L^{O(D+t)}$: at an isolated triangle of $H$ pairings are forced except possibly by the extra pair, and that pair occurs only when $D>0$. Its $O(mL^2)$ choice can be absorbed in the same bound. Thus the counterpart of (14), before the white cap marking, is
$$
          n^{\iota/2} n^{-(D+t)/2+O(a)(D+t)}
                   \frac{(C n^{2\eta})^{h_0}}{h_0!}.                 \tag{15}
$$
Indeed the unmarked triangles are an unordered sublist; $k_1\le U$ for the other ordinary starts and $m_2\le3h+3D$. At fixed $h_0,D,t$, the word lengths and numerical parameters give at most exponential cost in $h_0+D+t$ since $s'$ is determined by the first red list, and $w$ by the white sizes. We can pay $O(U)$ separately for a white cap.

### 4.2. Cancelling the tilt

For (14) with both sizes $<Y$ the tilt is bounded. In same-circuit comparisons with a short first list allow the second to be a terminal edge-injective winner of size through $U$. In (15) require first-list test rejection at $p_+$; take as second list either a terminal $\mathcal C$ winner, a terminal $\mathcal E$ winner, or a minimum among present $\mathcal E$ lists through size $U$. In all these comparisons we can drop the exponential in (13), at constant cost and negligible total remainder, and in (15) take out also the first rejection factor $e^{-Bk_1/\sqrt n}$.

Here are details of the application of [G, §4.1][G] and [CLT, §3.1][CLT]. In (14) discard $\max(h,D)>n^{4\eta}$ by geometric decay; in (15) discard $\max(h_0,D+t)$ above the same threshold by factorial or geometric tails. These pay $\exp(O(n^{2\eta}))$ for all raw tilts, including the reciprocal of the first rejection factor where needed. Henceforth $m_2=O(n^{4\eta})$.

In (12) give the capped pieces independent temporary names. Keep degrees $\le n^a$, and on pieces with $z\ge n^{1/8}$ require score at least
$$
            (B/c_*)z-O(zn^{-a}+J(m'+j+3)).
$$
Use the score from the rooted sphere, paying $O(J)$ per changed position on overwriting rim and cone data. Keep at most $\lceil n^{7\eta}\rceil$ sequential hits of free names on first names or on previous free names. As in [CLT, §3.1][CLT] the three discarded fractions, in the **unrestricted** shape count and free assignments, are bounded up to polynomial factors by
$$
        e^{-\Omega(n^a)},\qquad e^{-\Omega(n^{1/8-6a})},\qquad
                         e^{-\Omega(n^{7\eta}L)}.
$$
They pay the tilts and all $\exp(O(n^{4\eta} L))$ marking and grouping costs in this range. These bounds are applied before requiring a particular gluing, validity or a second pinch. In particular a conditional uniform distribution given any of those requirements is not assumed.

If testing the first side use its tests with fresh names also off the second; if a bare test is forced the pair is impossible. On the second use only cells of the large pieces whose closures miss cones, rims and the white cap if any, omitting boundaries using first names. They are actual cells in the chosen lift; their substitutions preserve the shared faces and are cheaper in the relevant class, by §2. Use fresh interiors off both lists. All selected tests use unexposed faces and different boundary triples. The loss in summed price beyond the score tolerances is at most
$$
 O\left( p_+\left(m_2 n^{1/8}+(m_2+1)(J+n^{2a})+
                          n^{7\eta+2a}\right)\right)+O(n^{-1/3})=o(1).
$$
This counts small pieces, overwritten or omitted positions (at most $J$ small cells containing one internally and $O(n^{2a})$ through one boundary position of degree $\le n^a$), and free hits. Apply [M, Lemma 2][M] just as in (9): avoidance costs at most
$$
       \exp\big\{-B(\mathbf1_{\rm first\ tested} k_1+o_2)/\sqrt n+o(1)\big\}.
$$
Since $w=2o_2+O(m_2+1)$, this proves the assertion. In particular all polynomial weights in (12) may still be summed freely.

### 4.3. Paired cells

The factorial in (15) does not yet suffice: its exponential sum could grow faster than every power. We show that, except for $O(D+t+\iota)$ unmarked triangles, we have paired white discs away from the caps, just as for edge-injective diagrams in [G, §4.2][G]. In particular there is **no exception** when $D=t=\iota=0$.

Let $v_i$ count positions incident with red faces on side $i$. Then
$$
               2v_i=s'+5-\iota+m_i-2r_i+4\ell_i .                   \tag{16}
$$
Indeed $v_i=k_i+3-o_i$. Except for the components meeting any cancelled pair, a triangle component supplies an entire mixed three-cycle in each lift: a name with just two interface incidences must have both at the same position by evenness. It gives a separate three-edge rim walk since it is isolated in mixed edges. There are $O(D+t+1)$ mixed positions not accounted for this way on side one. Also $r_i=h+O(D+1)$: without a cancelled pair every named component needs a walk and $3r_i\le m_i$; a cancelled pair can connect at most two components.

We claim $v_1\le v_2+O(D+t+1)$. Outside the endpoints of the two possible doubled edges every full red link cycle on side one remains a separate position in the second lift. Its edges in the link still occur as indicated by the red list, with both incidences already present at every link vertex. It cannot merge into a bigger position. For the exceptional endpoint names the total number of lost positions is bounded, by the first multiplicity bound. The unmarked mixed triangle positions away from these names need further positions, distinct among themselves, since their names are distinct and each has only a partial red link with end incidences. This proves the claim. Equation (16) and (11) now give $\ell_1=O(D+t+1)$, $\ell_2\le D$.

Here is the refinement at $D=t=0$. All components are unmarked triangles and $\epsilon_2=0$. Also $\epsilon_1=0$: a cancelled pair touches $H$ and would force a marked triangle. Thus $m_1=m_2=3h$, $r_1=r_2=h$, $\ell_2=0$. Both exceptional endpoint names of the first lift avoid $H$. At its two special edges all four incident faces are red or all four are white: in the absence of mixed incidences at these names the links at the common position and at the two split positions are monochromatic, and the edges connect them.

* If all four faces are red, the second list has that same exceptional edge. The complete red figure-eight links at the two names in the normalized image survive: the ordinary edges there have both incidences red, and the exceptional one has all four. The same split endpoint is selected on both sides by cost. Thus the full red positions there also persist, including any disjoint full cycles at the same names.
* Otherwise all full red links on the first side are ordinary cycles on distinct neighbour names. If there is a second doubled pair, it cannot have three or four red incidences since the common list has at most two per edge. Nor can it cut apart two red incidences: putting one at each preimage would require $\epsilon_2=1$. Thus the full cycles still persist. In detail, at a link vertex corresponding to an edge used twice by red, those two incidences belong to one and the same edge preimage. They are consecutive in the lifted fan and exhaust the possible continuation there.

Every mixed position of the first lift is now at a unique name and needs a red-incident position in addition to the full cycles. We get $v_1\le v_2$ exactly, so $\ell_1=0$.

Finally the number of rims of pieces with more than one rim is at most $2\ell_i$ on each side. A white cap spoils at most one further disc on each side. The remaining paired discs are entire cells: in the lift a triangulated disc bounded by that three-cycle and missing the cap must fill the side away from it, or take binary boundaries in the sphere. They are proper since $s'>0$. The cell interiors on each side are disjoint. This proves the paired-cell assertion.

### 4.4. The three savings

For a pair on two different circuits require both lists to be terminal winners. For the same-circuit competitor bound require full rejection of first-list tests and terminal minimality on side two, in $\mathcal C$ or in $\mathcal E$ as specified in §4.2. The following estimates use that minimality, not only the sublists tested to pay the exponential in (13).

Split the unmarked triangles into unordered sublists before imposing filters.

* A paired first cell of size $>J$ has at most $U n^{-a/2}$ choices on the good first sphere.
* With first size $\le J$ and second size $>J$ the sum of the polynomial weights from (12) gives a saving $O(J^{-3/2})$.
* For $z_0$ pairs with both cells of sizes $\le J$, the fraction of free assignments needed is at most $n^{-z_0/6}$.

For the last assertion each first cell has unique interior names missing from red and a boundary on unique names. Without some naming exception one side gives the other a cheaper fresh substitution: the two interiors would be embedded and mutually fresh off the respective other sphere. Equal positive sizes with disjoint names cannot tie by rational independence; two bare faces could not be white. This contradicts first-list test avoidance or second-list minimality, even if the substitution changes the preferred split endpoint. Thus each such pair requires an internal repetition in the second cell, a hit there on a first name, or a free assignment **anywhere** on the second sphere hitting the corresponding first interior. The red and rim data cannot supply that last hit since they use red names only. Charge a repetition on the later assignment. By disjointness one assignment witnesses at most two exceptions, one by value and one by location. The sum of the deterministic conditional bounds in sequential exposure is
$$
              O((z_0 J(U+J+3)+U z_0J)/n)\le n^{-1/2+O(a)}
$$
since $z_0=O(n^{4\eta})$. Products over at least $\lceil z_0/2\rceil$ different assignments prove the bound. These fractions are used on all free assignments beside the uniform survival bound on the retained ones.

Consequently the three lists sum to at most
$$
       \exp\{C n^{2\eta}(n^{-a/2}+J^{-3/2}+n^{-1/6})\}
                        =1+O(n^{-a/3}).
$$
The remaining exceptional triangles in §4.3 cost $n^{O(a)(D+t+\iota)}$ after their individual $n^{-1/2}$ factors, as there are $O(D+t+\iota)$ of them. When $D=t=\iota=0$ the constant term of the exponential **must be removed** since $h\ge1$. All $D+t\ge1$ give geometric savings in (15).

We summarize the bounds, conditional on the first occurrence by $p_+$, with each additional required face charged at $p_+$:

* With short first list, the probability of another short $\mathcal C$ list on the same circuit sharing a required face, or of such a meeting with a minimum $\mathcal E$ list through $U$ there, is $O(k_1L^{C_0}/\sqrt n)$. For all circuits together the conditional expected number of meeting short lists, including the first itself, is $O(k_1 L^{C_0})$. These are (14) with $\iota=0,1$ and §4.2, enlarging $C_0$ if needed. Bare second lists in the second assertion add at most $2k_1+1$.
* With good large first list, the probability of full first rejection together with a **different** terminal $\mathcal C$ winner, or a minimum edge-injective list through $U$, on that circuit sharing a required face, is at most
$$
                             O(n^{-a/3})e^{-Bk_1/\sqrt n}.           \tag{17}
$$
  With both large lists terminal winners, summed over other circuits, the conditional expected number of such meetings together with first winning is at most
$$
                             n^{1+1/100} e^{-Bk_1/\sqrt n}.           \tag{18}
$$
  Here (18) uses the $O(U\sqrt n)$ charge for white caps. Lower-order constants and the negligible remainders are absorbed.

The disjoint case in comparing on one circuit costs a fraction $O(p_+)$, even of the rejection probability in (9): after forcing the first required list, the event of some available disjoint candidate there is increasing in the remaining variables, and its unconditional probability is at most that of a $\mathcal B$ filling, $O(p_+)$ by [Z, §4][Z] (for the disc case use [CLT, §3][CLT]). Rejections are decreasing, so apply Harris. This use does not condition on which competitor is minimal.

## 5. Counting once, uniformly

### 5.1. The short contribution

For $k<Y$ let $X_k(c)$ count all pinched lists with distinct normalized names and selected degree $\le L^2$ present by $c$. This is a count with multiplicities across lists for the same circuit. Lists missed even by terminal time because of the degree cutoff cost a negligible expectation by the marked degree estimate. Lists with extra coincidences present by $p_+$ cost in expectation
$$
               O\left(n^{1/2}\sum_{1\le k<Y} k^{1/2}\right)
                         =O(n^{1/2}Y^{3/2})                         \tag{19}
$$
using the unrestricted $O(k^2/n)$ collision fraction in (8), with bounded raw tilt. Moreover
$$
 \sum_{k<Y}\sup_{0\le c\le c_+}
 \left|\mathbb E X_k(c)-n^{3/2}\alpha_k v_n(c)^{2k+1}\right|
                   =O(n^{1/2}Y^{3/2}+nY^{1/2}).
                                                                    \tag{20}
$$
Indeed in addition to (19) we need only $1-\exp(-B(k+1/2)/\sqrt n)=O(k/\sqrt n)$.

Any such terminal occurrence which is not a weakly protected terminal winner has an earlier minimum $\mathcal C$ list, necessarily short, or an edge-injective list through $U$ on its circuit. Choose the actual terminal minimum in the relevant family. The competitors and the disjoint bound of §4 give expected total exceptions
$$
              O\left(n^{3/2}\sum_{1\le k<Y}
                           k^{-3/2}(kL^{C_0}/\sqrt n)\right)
                          =O(nY^{1/2}L^{C_0}).                      \tag{21}
$$
No union over deleted faces is needed. Weak protection can now be replaced by full protection at the circuit cost in §3, since at most one weakly protected winner occurs per circuit.

For the fluctuations let $\Delta_k$ sum the two-occurrence probabilities by $p_+$ for ordered pairs of size $k$ short lists counted in $X_k$ sharing a required face, including the diagonal. The white-cap bound in (14) gives
$$
                       \Delta_k=O(n^{3/2} k^{-1/2}L^{C_0}).
$$
Use the dyadic maximal estimate [G, (10)][G]: the expected supremum of the centred count is at most $C L\sqrt{\Delta_k}+O(n^{-3})$. Indeed disjoint supports have independent entry times and the sum of variances of increments over any one grid level is bounded by $\Delta_k$; a mesh $n^{-10}$ and monotonicity suffice for interpolation. Thus
$$
             \mathbb E\sum_{k<Y}\sup_{c}|X_k(c)-\mathbb E X_k(c)|
                     =O(n^{3/4}Y^{3/4}L^{C_0+1}).                   \tag{22}
$$
All errors (19)–(22) are $o(n^{5/4-\eta})$ by (6).

### 5.2. The large contribution

Let $Z_l(c)$ count good weakly protected terminal pinched winners with size $Y\le k\le\min(l,U)$ whose required list is present by $c$. Use
$$
 R_k(c)=(c/c_+)^{2k+1},\qquad
 Q_l(c)=\sum_{Y\le k\le\min(l,U)} W_k R_k(c).
$$
By (8)–(9), the disjoint estimate and (17), the expected number of these terminal winners at size $k$ is
$$
                           W_k(1+O(n^{-a/4})).                       \tag{23}
$$
Indeed a passing sample not giving such a winner has an earlier terminal $\mathcal C$ winner or a minimum edge-injective list through $U$ on the same circuit, to which §4 applies. Subtract (23) from the bound after (10). The expected number of **all** pinched lists in this range which ever win but are not counted at terminal time is $O(n^{-a/4} W)$.

Conditional on the terminal complex, times of its present faces are independent uniforms up to $p_+$. Hence
$$
 \left|\mathbb E Z_l(c)-Q_l(c)\right|\le C n^{-a/4}W,\qquad
 \operatorname{Var} Z_l(c)\le C\big(n^{-a/4}W^2+n^{1+1/100}W\big).
                                                                    \tag{24}
$$
For the second assertion the diagonal is immediate, and for intersecting lists ignore the time restriction and apply (18) with (8), summing first occurrences. For disjoint required lists of any two sizes $k,k'$ the ordered contribution is bounded by
$$
            R_k(c)R_{k'}(c) W_k W_{k'} (1+O(n^{-a/2})).
$$
As in [G, (18)][G], count two independent raw samples before filtering. The unrestricted fraction with more than $\lceil n^{7\eta}\rceil$ second normalized names on first names is $\exp(-\Omega(n^{7\eta}L))$, sufficient against both tilts. Otherwise take the two first-list screens fresh off both, omitting second boundaries using first names. This loses at most $O((1+n^{7\eta})JL^2)$ cells by the degree, multiplicity and nesting bounds. Forced bare tests are impossible for winners. The retained boundary triples are all different, so [M, Lemma 2][M] gives the stated bound by the price calculation (9). This proves (24), without assuming disjoint winners are independent.

Use a common rectangular grid in time and price with $O(n^{6\eta})$ cutpoints on **each** axis. Split by quantiles of $Q_\infty(c)$ for time and $Q_l(c_+)$ for price, including endpoints. By (7) and (10), $W\asymp n^{5/4+2\eta}$ (use $Y\le k\le2Y$ for the lower bound) and $\max W_k=O(n^{3/4+6\eta})$, so each grid step costs at most $O(n^{-6\eta}W)$ in the corresponding full marginal. The same bound applies in every rectangle. Sum variances over grid points and interpolate by monotonicity in both variables. We obtain
$$
 \begin{split}
 \mathbb E\sup_{l,c}|Z_l(c)-Q_l(c)|
 &\le C\left[(n^{-6\eta}+n^{6\eta-a/8})W+
                       n^{6\eta}\sqrt{n^{1+1/100} W}\right]\\
 &=o(n^{5/4-\eta}).
 \end{split}                                                       \tag{25}
$$
This is why we work with cumulative budgets rather than summing the separate deviations at each integer in the large range.

### 5.3. Squeezing the excess

Up to the common exceptional circuits in §2 use $\mathcal C$ only. When the excess indicator for $T$ is one at $(l,c)$, the current $\mathcal C$ winner is pinched, of size $\le\min(l,U)$. Conversely every protected terminal winner contributes once from its entry time on, at every budget admitting it. For the short lists the uniform discrepancy from $\sum_{k<Y,\ k\le l}X_k(c)$ is therefore paid by (19), (21) and the degree and weak-protection exceptions. For the large lists the discrepancy from $Z_l(c)$ is paid by the exceptions after (23) and again by §3. These payments count lists or circuits **ever** in error; there is no number of time or budget steps to multiply by. If an exceptional circuit is charged for failure of the price reduction, one can first use only the protected or actual winning indicators there, bounded by one, charging list multiplicities solely through (21) and (23).

Now $W_k R_k(c)=n^{3/2}\alpha_k c^{2k+1}\exp(-Bk/\sqrt n)$, differing from the target summand by a relative $O(n^{-1/2})$. The remaining target tail for $k>U$ is negligible by the exponential $\exp(-n^{-\eta} k/\sqrt n)$ in (1). The reduction, (19)–(25) prove (2) for independent times.

## 6. The square root and the two clocks

At $c=c(B-h)$ one has $v_n(c)=c_*\exp(-h/(2\sqrt n))$. Let $\theta=h/\sqrt n$. By (7),
$$
 A_1(c_*)-A_1(v_n(c))=2\sqrt\pi\, c_* C_A\sqrt\theta+O(\theta).
$$
Indeed replacing $(k+1/2)\theta$ by $k\theta$ in the exponent costs $O(\theta)$; the coefficient remainder costs the same by summability of $k^{-3/2}$. Compare the decreasing summand $k^{-3/2}(1-e^{-\theta k})$ to its integral starting at zero; the error is $O(\theta)$ and integration by parts gives $2\sqrt{\pi\theta}$. The tail beyond $\lfloor y\sqrt n\rfloor$ at $v_n(c)$ is
$$
              n^{-1/4} c_* C_A\int_y^\infty u^{-3/2}e^{-hu}\,du
                              +O_{C,\epsilon}(n^{-3/4})
$$
by the decreasing-sum comparison and the remainder in (7). Now use [A, (3)][A] at $c_*$ and $2\sqrt\pi c_* C_A=(3427/486)\sqrt2/36$. This proves (3) from (2).

For uniform order couple by the same face times and take $\hat c$ to be $\sqrt n$ times the order statistic of rank $\lfloor\binom n3 c/\sqrt n\rfloor$ (zero at rank zero). As in [CLT, §8][CLT], all $\hat c$ are in the longer interval except with negligible probability, and
$$
                  \mathbb E\sup_c|\hat c-c|=O(n^{-5/4}).
$$
Use (2) in that interval with the larger parameter $\eta'=2\eta$. Uniformly in $l$, the derivative of $A_{1,l}(v_n(c))$ on that interval is $O(n^{1/4+\eta'/2})$ by (7) and the remaining exponential cutoff. Thus replacing the random argument by the deterministic one in (2) costs $O(n^{1/2+\eta'/2})$ in supremum expectation after multiplying by $n^{3/2}$. Exceptional events cost negligibly by deterministic polynomial bounds, evaluating the series only on its indicated interval. This proves (2) for the rank process and hence (3) for it.

Finally (2) divided by $n^{5/4}$ gives a common vanishing error uniformly in the two parameters. Apply [CLT, Theorems 1 and 2][CLT] and use the same bound after taking expectations to deduce (4)–(5). The family of the additional fillings changes the deterministic term but needs no independent noise at this scale. $\square$

## References

* [A] [Counting pinched discs in closed form][A], §§1–2,6.
* [CLT] [A Brownian clock for triangular fillings][CLT], §§1–3,5,8.
* [G] [Mesoscopic births of triangular fillings][G], §§2–5.
* [M] [The last triangle to obtain an edge-injective disc of bounded size][M], §2 and §§5–6.
* [N] [Which triangular circuits need a repeated face?][N], §§1–2.
* [Z] [Freezing the sparse filling corrections][Z], §§3–4.
* O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Lemma 4.1.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.
* Y. Zhao, [Probabilistic methods in combinatorics, Chapter 8][J], Setup 8.1.1 and Theorem 8.1.2.

[A]: pinched-discs-in-closed-form.md
[CLT]: brownian-clock-for-triangular-fillings.md
[G]: mesoscopic-births-of-triangular-fillings.md
[M]: edge-injective-extreme-window.md
[N]: first-repeated-face-law.md
[Z]: freezing-the-sparse-filling-corrections.md
[AS]: https://arxiv.org/pdf/math/0207153#page=19
[LP]: https://arxiv.org/pdf/1806.03351#page=3
[J]: https://yufeizhao.com/pm/8.pdf#page=2
