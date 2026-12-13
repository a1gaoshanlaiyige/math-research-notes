# A Brownian clock for triangular fillings
## Joint fluctuations in time and over all size budgets

*Research manuscript · 13 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 从空复形开始逐个加入三角面。一个三角圈不一定要等自己的面出现才填得上，它也可能先用别的面拼成圆盘。我们数所有能填上的圈，盘的每条边必须有不同的像，但顶点允许重名。在精确期望上下，圈数的波动量级是 $n^{5/4}$。极限是一个变速的布朗运动再乘以确定的放大因子。每种盘大小贡献一只独立的钟；若按面数而不是按时间运行，恰好去掉第一只。这里的波动比先前直方图估计的误差小得多，不能直接拿那里的三项渐近式代替精确期望。证明的关键是控制删一个面会同时影响多少个圈，包括那些曾经最便宜、后来又被换掉的大盘。

## 1. Two clocks and a budget

Give each triple on $[n]$ an independent uniform birth time in $[0,1]$. Keep every edge and, at parameter $c$, the faces born by $p=c/\sqrt n$. For an unordered three-cycle $T$, order its boundary once and for all. A disc is a simplicial triangulation with this boundary. Its internal positions are named in $[n]$, allowing repetitions, subject to the following condition on **all** edges: each has different ends and no two give the same unordered pair of names. Its size is the number of internal positions; a disc of size $k$ requires $2k+1$ distinct faces. Include the bare triangle. Write
$$
 N_l(c)=\#\{T:\text{some such disc of size at most }l
                       \text{ has all its required faces present}\}.
$$
Use $l\in\overline{\mathbb N}_0=\{0,1,\ldots,\infty\}$; $N_\infty$ counts only circuits with a filling. We do not assert a necessary condition for unrestricted topological fillings.

Put
$$
 \begin{gathered}
 \Gamma=256/27,\quad \rho=\Gamma^{-1},\quad c_*=\sqrt\rho,\qquad
 B=(295/729)c_*,\quad c(x)=c_*\exp(x/(2\sqrt n)),\\
 c_+=c(B-n^{-\eta}),\quad c_r=r c_+,\quad 0\le r\le1,\qquad
 t_j=\frac{6(4j+1)!}{j!(3j+3)!},\qquad b_j=t_j\rho^j .
 \end{gathered}
$$
The $t_j$ count shapes on an ordered outer triangle, dividing [Luria–Peled, Theorem 2.1][LP] by $j!$. Root stabilizers are trivial by propagation across faces. For $0\le y\le c_*$ use
$$
 d_j(y)=t_j y^{2j+1}/6,\qquad D(y)=\sum_{j\ge0}d_j(y),\qquad
 H_l(y)=\sum_{0\le i\le l}(2i+1)t_i y^{2i},\qquad H=H_\infty.
$$
As in [G, (1)][G],
$$
 b_j\asymp(1+j)^{-5/2},\qquad D(c_*)=\sqrt3/27,\qquad
 H=6D',\qquad H(c_*)=64/27.                                    \tag{1}
$$
Let $W_0,W_1,\ldots$ be independent standard Brownian motions. Set
$$
 V_l(y)=\sum_{j\le l}H_{l-j}(y)\,W_j(d_j(y)),
               \qquad \infty-j=\infty.                          \tag{2}
$$
The series converges in mean square in the supremum norm and almost surely uniformly: the sum of the $L^2$ norms of the individual suprema is bounded by $C\sum\sqrt{b_j}<\infty$. Its paths are continuous also at infinite budget by truncation and (1), giving the continuous extension in the one-point compactification of the budgets.

**Theorem 1.** For a sufficiently small absolute $\eta>0$,
$$
       \big(n^{-5/4}(N_l(c_r)-\mathbb E N_l(c_r))\big)_{r,l}
                  \ \Longrightarrow\ (V_l(c_*r))_{r,l}.           \tag{3}
$$
Convergence is functional, in the Skorokhod space on $[0,1]$ with values in the space of convergent real sequences with the sup norm. In particular one has asymptotic uniform equicontinuity in probability, and the squared joint suprema are uniformly integrable. At infinite budget the limit in law is
$$
                        H(y)W(D(y)),\qquad y=c_*r ,
$$
for one standard Brownian motion $W$. Thus the endpoint variance is asymptotic to $(64/27)^2(\sqrt3/27)n^{5/2}$.

**Theorem 2.** In the process adding one uniformly chosen unused face at each step, take $\lfloor\binom n3 c_r/\sqrt n\rfloor$ steps. For the resulting counts $N_l^{\rm ord}(c_r)$, (3) holds with the $j=0$ term omitted in (2). One may centre by their own means or by $\mathbb E N_l(c_r)$. In particular the clock for the total has changed from $D(y)$ to $D(y)-y/6$, with unchanged multiplier $H(y)$.

In (3) the centring is the **exact** mean. For comparison, [G, Theorem 1][G] gives a deterministic approximation through the displacement and the fractional-power term on the larger scales $n^2,n^{7/4}$ near the endpoint. The accuracy needed in (3) is not a consequence of that estimate.

### Strategy

Through size $b=\lfloor n^{1/2000}\rfloor$ count all embedded diagrams with multiplicity. **After centring** this suffices by a squared deletion estimate. A marked cell pays for the overlap of larger winners even across different times. In the short polynomial an orthogonal expansion keeps precisely the kernels supported on whole discs. Each has a clock; its extensions give the multiplier in (2).

We use the same disc conventions as [M][M], [Z][Z] and [G][G]. Throughout, $L=\log n$. Take the common small parameter $a$ of [G, §§1,4][G] and [Z, §§3–4][Z], decreasing it when needed, with
$$
 0<a<10^{-7},\quad \eta=a/100,\quad J=\lceil n^a\rceil,\qquad
 Y=\lceil n^{1/2-4\eta}\rceil,\quad U=\lfloor n^{1/2+2\eta}\rfloor,\qquad
 p_+=c_+/\sqrt n,\quad p_-=c(-n^{6\eta})/\sqrt n.                  \tag{4}
$$
The constants in $O(a)$ exponents below are absolute, independent of $a$; we take $a$ small enough that each such exponent per unit in a geometric estimate is less than $1/100$. A negligible estimate decays faster than every inverse power of $n$. For §8 we use (3) on a longer interval by reducing the theorem’s $\eta$ by a factor of two after proving (3).

## 2. The interface count

Use only required faces, not the cap, when defining intersection. For a nonbare disc adjoin a cap at the outer circuit. Its edges are unique and an ordinary face with the cap's three names would be the whole disc. The cap and the required list recover the named sphere: split the link at each name into its disjoint cycles. Each edge has distinct endpoints and occurs at just its two incident faces on the sphere, so these cycles are precisely the separate positions. The same observations recover the boundary edges as the binary boundary of the list. A disc has no nonzero absolute binary two-cycle, since the face coefficients are constant across each internal edge and zero at the boundary.

A **cell** on a disc is a triangle circuit with its entire disc on the side away from the cap, including ordinary faces (size zero) and the whole disc on the cap circuit. Cells here are in the domain, not arbitrary circuits in the image. For uniform shape of size $k$,
$$
 \mathbb E\sum_{\text{cells }C}(2j(C)+1)
  =\sum_{j=0}^k(2j+1)(2(k-j)+1)b_{k-j}b_j/b_k=O(k+1).              \tag{5}
$$
Collapse the marked cell to a face; the boundary order for insertion can be fixed deterministically. The estimate follows by splitting the convolution at $k/2$ and using (1).

Fix an old triangular complex $Q$ and force its required faces present. For a nonbare second disc meeting $Q$ in $s\ge1$ required faces colour the shared faces red and all remaining required faces white. Colour its cap **white** as well, even if that triple belongs to $Q$. We will also use a same-circuit version: if $Q$ is one nonbare disc, add its cap to $Q$ and colour the second cap red, assuming a distinct competitor on that circuit. In this case all-red is impossible: a second list contained in the first one has binary difference an absolute two-cycle. The bare cases can be counted directly.

Let the interface in names have $h\ge1$ connected components and $m$ edges. It is simple even, as the binary boundary of the red list with the stated cap convention. As in [G, Lemma 3][G] split the white fans into planar surfaces. If $r'$ is their total number of boundary walks and $r'-\ell$ the number of white pieces, write
$$
             u=r'-h,\qquad q=m-3r',\qquad d=u+q+\ell .
$$
All are nonnegative. Each rim uses at least three different edges and the total number of white faces including a white cap is $2o+m-2r'+4\ell$, with $o$ the total number of white interior positions, excluding rim visits. The number of red lists for the fixed interface is at most $2^{\beta_2(Q)}$, where homology is binary and $Q$ includes the old cap only in the red-cap convention. There is no further gluing cost for a valid named list with a specified cap, by link recovery.

If the second size is bounded by $A$ and a piece has $j$ rims, $m'$ sides and $z$ interior positions, its shape count is bounded by
$$
               C^{m'}(A+1)^{j-1}\Gamma^z(1+z)^{-5/2}.               \tag{6}
$$
This is [G, (6)][G]: cap the separated rims with private cones, rooting on one cone and marking the others at incident flags. The grouping of the walks costs at most $(r')^{2\ell}$. Use independent free labels on all $o$ positions and discard failures of validity only as needed. After forcing $Q$, charge each new required face at $p_+$. With $w=2k_2+1-s$ the number of such faces, the product of the label charge, $\Gamma^o$ and the new-face probabilities is at most
$$
 C^m\, n^{-(h+u+q+4\ell)/2}
       \exp\{(B-n^{-\eta})w/(2\sqrt n)\}
       \begin{cases}\sqrt n&\text{white cap},\\1&\text{red cap}.\end{cases} \tag{7}
$$
Indeed $w=2o+m-2r'+4\ell-\mathbf1_{\rm white\ cap}$. The white cap marking, allowing all second circuits, costs $O(m+o)$; its sum against the remaining product of $(1+z)^{-5/2}$ is $C^m$, by the finite first moment. In particular even a free outer circuit needs **no** extra power of the size cutoff here. The sizes of all white pieces determine the second size once $s$ is known.

### 2.1. Arbitrary short unions

For a triple $e$, let $S_e$ count all edge-injective discs of sizes at most $b$ using $e$ as a required face, present by $p_+$. In this paper $e$ denotes a triple, not an edge of a diagram.

**Lemma 3.** One has
$$
                       \sum_e\mathbb E S_e^3\le C n^{5/2} b^{55}.      \tag{8}
$$
For a fixed first short disc, the sum of conditional weights of all meeting short discs with white cap and $h+d\ge2$ is $O(b^{50}/\sqrt n)$. Including all meetings it is $O(b^{25})$.

**Proof.** Let $Q$ have at most $6b+3$ faces, without caps. For the second disc let $t$ count white interior positions hitting names of $Q$. The conditional sum with prescribed $h,d,t$ is at most
$$
 2^{\beta_2(Q)}\sqrt n\,
                \left(\frac{(Cb)^{25}}{\sqrt n}\right)^{h+d+t}.    \tag{9}
$$
Indeed choose the interface edges among the old edges, then pair ends for the walks, at costs at most $(Cb)^m$ each where $m\le3(h+d)$. Groupings and (6) cost $(Cb)^{3\ell}$ beyond the exponential and summable factors. Marking the cap can even cost $Cb$. Prescribing $t$ hits costs at most $(Cb^2/n)^t$. The exponential tilt is bounded and the remaining polynomial choices of parameters are absorbed by the constants to these powers. A bare second disc simply has $O(b)$ possibilities and can be given the indices $h=1,d=t=0$. This proves the pair bounds.

On adjoining the second list the increase of $\beta_2$ is $O(h+d+t)$. Indeed, on private faces of the second disc any absolute binary cycle has constant coefficients across edges not in $Q$. Starting with the connected face adjacency of that disc, remove the shared part: every surviving component, before further cuts, meets one of at most $m$ red-white edges. Cutting further at old edges between private faces costs at most $3(m+t)$ edges, by planarity on the positions in question: both endpoints are mixed positions or white interior hits. Positions on the outer rim incident to red and white, including the white cap, are counted among the mixed ones. The old cycle space is the kernel of restriction to the private list. The claim also holds if that list is empty.

For an ordered triple of discs sharing $e$, start with the first, with $O(b)$ choices for $e$ and expected total number $O(n^{5/2})$ by (1). Apply (9) twice, dropping the restriction to meet at $e$ each time but requiring a meeting. The extra factor from the cycle dimension on the second application is absorbed by increasing $C$ on the first. Geometric summation proves (8). $\square$

## 3. Screening winners, including changing winners

A winner at a circuit is the available minimum by size, breaking ties by the sum of fixed rationally independent costs of the internal names and then deterministically. A process with one face deleted gives that face time $+\infty$. We use these processes simultaneously, as well as the original one.

On a nonbare disc of size $k$ take each positive proper cell of size $j\le J$. Test all cheaper embedded discs on this triangle using fresh internal names off the original disc, including its bare triangle. These really are substitutions in our class. The three edges of the cell boundary have distinct names which do not occur elsewhere as edges; an ordinary face on the same names would have to be incident on the other side of all three edges, impossible since this is not the cap circuit. Use the score
$$
 H^{\rm loc}_J=\sum_{\text{these cells}}\left(\sum_{i<j} b_i+b_j P_j\right)
$$
where $P_j$ is the probability that $j$ independent uniform names have smaller total cost than the cell interior. Here and below “cheaper” in a test uses strict improvement on size or on cost at equal size.

We record the following estimates from [M, Lemma 2 and §3][M], [G, §4][G] and [Z, §§3–4][Z].

* At any fixed circuit the probability of an available filling by $p_+$ is $O(p_+)$. Over all circuits the probability of a winner ever having size above $U$ is negligible. In (11) of [Z][Z] the net tilt is $\le C\exp(-c'k/n^{1/2+\eta})$, giving the latter estimate by summation since edges are distinct. For $k\le U$ the expected count per circuit of diagrams ever winning at size $k$ is $O(p_+ b_k)$.
* For $Y\le k\le U$ the event of winning by $p_-$ is negligible even in total, by the raw factor $\exp(-n^{6\eta}k/\sqrt n)$. For later winning require presence by $p_+$ and rejection at $p_-$. In the unrestricted shape and independent-name experiment at size $k$, the score fails
$$
                |H^{\rm loc}_J-(B/c_*)k|\le k n^{-a}                 \tag{10}
$$
on a fraction at most $\exp(-k n^{-6a})$. On valid samples passing (10) the conditional upper bound for the required rejections is $\exp(-Bk/\sqrt n+o(1))$, even forbidding $O(U)$ additional names in test interiors. This is [G, (13)][G] with its earlier-time variant; it does not require a bound on the number of large cells. In particular we may restrict the count of such possible winners by any shape-name event: multiply $C p_+ b_k$ by its **unrestricted** fraction and add a negligible error. For $k<Y$ this last rule follows from raw occurrence alone.

**Lemma 4.** There is an event $\mathcal A$ of probability $1-O(n^{-40})$ on which, throughout all the stated processes and times through $p_+$:

1. Winners have size at most $U$, capped maximum degree at most $L^2$, multiplicities of names at most $100$, and at most $\lceil n^{6\eta}\rceil$ repeated names. Winners of size at least $Y$ satisfy (10) and win only after $p_-$.
2. At each circuit of each process the number of changes of winner, including first availability, is at most $n^{10\eta}$.

**Proof.** A one-deletion process through this time has the original law conditioned on absence of the deleted face at $p_+$, costing a factor at most two. Take a union bound over these processes after making each estimate. The degree test uses the uniform exponential tail for simple sphere triangulations [Angel–Schramm, Lemma 4.1][AS] as explained in [G, §2][G]. For repetitions count sequential hits among at most $U+3$ positions, with sum of conditional upper bounds $O(n^{4\eta})$. This gives negligible cost for exceeding the cutoff on repeated names. A multiplicity above 100 has probability at most $n((U+3)/n)^{101}$ up to an absolute constant, also with prescribed distinct boundary names. Even multiplying by $O(n^3)$ processes and $O(n^{5/2})$ total possible winners in expectation under the preceding estimates gives $O(n^{-40})$.

For the changes go **backwards** in the clock $-\log p$. Given the current present set and the history so far in this direction, the surviving faces have independent exponential residual lifetimes of rate one. The winner cannot change until one of its required faces disappears. Its change rate is therefore at most $2k+1$ at current size $k$, and zero if unavailable. On $[p_-,p_+]$ the logarithmic length is $O(n^{6\eta-1/2})$, the bound on the rate is $2U+1$ and their product is $O(n^{8\eta})$.

Before $p_-$ divide $-\log(\Gamma n p^2)$ into dyadic intervals $[v,2v]$ starting at $n^{6\eta-1/2}$ and stopping on crossing $100L$. With failure probability $O(n^{-60})$ even over all intervals and circuits of one process, all available sizes on such an interval are at most $200L/v$: at its largest $p$ sum the raw weights $p b_k e^{-vk}$. Earlier still there is no face except with probability $O(n^{-47})$, by expectation at $-\log(\Gamma n p^2)=100L$. Each interval has logarithmic length $\le v$ and rate-time product $O(L)$. For these estimates one stops counting as soon as the relevant size bound fails, without conditioning the exponential lifetimes on future bounds. The stopped counts are dominated by Poisson counts with the displayed rate-time bounds, by the exponential waiting-time law. There are $O(L)$ intervals; the Poisson tails and the union bounds prove the claim. $\square$

### 3.1. Joint rejections on an unshared part

We state explicitly how we use [G, §4.1][G]. This also handles a first short forced list with no rejection condition. Consider (6)–(7) with $A=U$, a first disc of size at most $U$ as in Lemma 4, and $h,d\le n^{4\eta}$. There are two uses:

* With both sizes at least $Y$, both caps white, require both winners sometime after $p_-$, not necessarily together.
* With a first embedded disc of size at most $b$ merely present, use the same circuit and red caps. Require the second disc to win by terminal time **at** $p_+$ in a process deleting a face of the first list not in the second.

In the first case condition on the two required lists being present by $p_+$ and in the second on the same event in the original process. For the latter, only the second list is tested for minimality. On the unrestricted completion count the exponential in (7) may be dropped, paying a constant, with the **additional** factor $\exp(-Bk_1/\sqrt n)$ if the first disc is tested. This statement is after charging the necessary avoidances; it holds up to a negligible total remainder after enumeration (including the raw tilts). The constraints on the occurrence times **within** the required lists can still be charged separately.

Here are details of this usage. As in [M, §6.1][M], use (6) with temporary independent labels before imposing rim data. Outside exceptional fractions, every capped white piece has degree at most $n^a$, and at interior size $z\ge n^{1/8}$ has score at least
$$
              (B/c_*)z-O(zn^{-a}+J(m'+j+3)).
$$
The cost for overwritten positions follows by nesting of the counted small cells. At most $\lceil n^{7\eta}\rceil$ free labels hit first names or repeat earlier free labels. The degree tail, score tail and hit tail respectively cost $\exp(-\Omega(n^a)),\exp(-\Omega(n^{1/8-6a}))$ and $\exp(-\Omega(n^{7\eta} L))$ apart from polynomial factors. These pay the raw tilts $\exp(O(n^{2\eta}))$ and the costs $\exp(O(n^{4\eta}L))$ for this range of parameters. They multiply the unrestricted counts of marked spheres, not a conditional distribution on valid completions. The uniform bounds on markings and the fact that the error estimates are available before imposing them are important here.

On the first disc, if tested, take the tests with interiors off both lists. Omit forced bare tests. A bare test of the first list which is required by the second must be in its white part; its three names are old. It therefore touches a rim position or one of the free hits. There are at most $O((m+n^{7\eta})n^a)$ such faces by the piece degree bound. This omission costs $o(1)$ in the exponent; we do **not** assume that these required faces have arrived by the earlier time. On the second side take only cells on the large white pieces whose closures miss rims, cones and the second cap, omitting boundaries containing first names and using interiors off both lists. Its bare tests cannot hit the first list, even the deleted face in the second use. These are actual cheaper replacements, preserving the shared faces. All the selected tests now use unexposed faces, and the boundary triples of different cells on the combined lists are different. Test at $p_-$ even in the terminal use.

The calculation of [M, §6.2][M] and [G, §4.1][G] thus gives the joint upper bound
$$
        \exp\{-B(\mathbf1_{\rm first\ tested} k_1+o)/\sqrt n+o(1)\}, \tag{11}
$$
with $o$ the number of free white positions, not a little-oh in the numerator. Indeed the boundary and discarded-piece losses, in addition to the forced bare tests, are bounded by
$$
 O\big(p_+(m n^{1/8}+(m+1)(J+n^{2a})+n^{7\eta+2a})\big)+o(1)=o(1).
$$
Changing times changes expected test sums by $O(n^{2\eta}J n^{6\eta-1/2})$; we use the ordered off-diagonal dependence bound of those sections, with the Janson exponent $-\mu+\Delta/2$ [Zhao, Setup 8.1.1 and Theorem 8.1.2][J]. The incidence estimates there still hold: degree in first names is at most $100L^2$ and free hits on first names are omitted in the second test boundaries. Formula (11) cancels the tilt since $w=2o+O(m+1)$; if there are no large pieces the omitted $o$ costs $o(1)$ in the exponent. Independence of these tests from required-face times proves the assertion about separate time charges.

## 4. An influence bound for the short lists

For each $e$ define the following terminal counts:

* $B_e$ counts embedded discs of size through $b$ using $e$, present by $p_+$, for which **another** edge-injective filling of the same circuit, of any size, is present by $p_+$.
* $V_e'$ counts nonembedded edge-injective discs of size through $b$ using $e$, present by $p_+$.

Here $V_e'$ is unrelated to (2).

**Lemma 5.** One has
$$
   \sum_e\mathbb E\big[\mathbf1_{\mathcal A}(B_e^2+(V_e')^2)\big]
                  =O(n^{5/2-1/6}).                                  \tag{12}
$$

**Proof.** We first establish
$$
 \sum_e\mathbb E[\mathbf1_{\mathcal A} B_e]\le C n^2 b^{25},\qquad
 \sum_e\mathbb E V_e'\le C n^{3/2} b^3 .
$$
The second estimate uses the fraction $O((k+3)^2/n)$ of repeated-name samples and at most $2b+1$ choices of $e$. For the first, condition on an embedded $D_1$ being present. Disjoint competitors have conditional probability $O(p_+)$ by §3 since the event uses only outside faces. Any different filling must omit some face of $D_1$, as follows by taking the binary difference in the larger list and using absence of absolute cycles. Delete such a face. A terminal winner on the same circuit now exists and on $\mathcal A$ has size at most $U$. If disjoint, this case has already been paid for. A bare first or second candidate with a shared required face cannot give two different fillings on this circuit, by parity.

For the shared case take red caps. The interface in names and its pairing cost at most $(Cb)^{2m}$ since the old list is short, and the old capped cycle dimension is one. By (6)–(7) the charge for a second list with given $h,d$, before the tilt and summing the polynomial weights, is at most
$$
                   (Cb)^{12(h+d)} n^{-(h+d)/2+6\eta d}.              \tag{13}
$$
Here $U^{3\ell}$ from grouping and marking is included. For $h$ or $d$ above $n^{4\eta}$ the geometric decay beats even the raw tilt. Otherwise use §3.1, second case; in this case the first disc need not pass (10) or even a degree bound, as only its $O(b)$ names are excluded. The deletion of one first face causes no change to the unexposed tests. Thus summing (13), with $h\ge1$, costs $O(b^{12}/\sqrt n)$. The choices of the deleted face and $e$ cost $O(b^2)$, and the raw expected first count is $O(n^{5/2})$. This proves the first moments. Finally both counts are bounded by $S_e$. For either count $A_e$, use
$$
 \sum_e\mathbb E[\mathbf1_{\mathcal A} A_e^2]
 \le \left(\sum_e\mathbb E[\mathbf1_{\mathcal A} A_e]\right)^{1/2}
        \left(\sum_e\mathbb E S_e^3\right)^{1/2}.
$$
Equation (8) gives (12). $\square$

## 5. Charging common faces, not just meetings

Let $L_e$ count the distinct diagrams of size $>b$ that use $e$ and win at some time through $p_+$ in the original process. Counting distinct diagrams suffices even if a circuit changes its winner many times.

**Lemma 6.** For some fixed $C_1$,
$$
     \sum_e\mathbb E[\mathbf1_{\mathcal A} L_e^2]
       \le C n^{5/2}\left(L^{C_1} b^{-1/2}+ n^{0.16}Y^{-1/2}\right).
                                                                        \tag{14}
$$

**Proof.** Split at $Y$ by the sum-of-squares bound. For either interval we count ordered pairs with a shared required face, **including the diagonal**, weighting each by $s$, the number of common required faces. The two winning times may be different. On both spheres colour the caps white, even on the same circuit. By the binary boundary the interface in names is the same on both sides.

### 5.1. Geometry of the interface

Put $r_2=r'$, $\ell_2=\ell$ as in §2; use the same notation with subscript 1 on the first disc. Every triangular component in names lifts on each side to a triangular component in positions: only two interface edges meet at each of its names and degrees in positions must be even. Nontriangle components have total length at most $4(m-3h)=O(d)$. The number of starts for each triangle is $O(k_1)$ by planar degeneracy on the first sphere, even if names repeat. A nontriangle of length $j'$ can be followed in names by an Euler tour with $O(k_1)$ starts and at most $100 L^2$ possibilities at each step. Pairings of half-edges for the second walks cost $C^m L^{O(d)}$. For the first side the edge names already specify the edges and hence the red region. We may order nontriangle components and compose lengths at exponential cost in $m$, and choose the triangles as an **unordered** sublist.

We need $\ell_1=O(d)$ even if the first disc has repeated names. Write $v_i$ for the number of positions incident with red on each side. Then
$$
                       2(v_i-s/2)=4+m-2r_i+4\ell_i                 \tag{15}
$$
by Euler's formula as in (7). Each all-red link of the first disc is a whole cycle and remains separate on the second side, since edges have unique names and the cycle already uses both incidences at every link vertex. Each mixed position on a triangular component requires a further position, different for all of these positions because their names are distinct **among mixed positions**. This argument allows their names to occur also on all-red links. All remaining mixed positions on the first side number $O(d)$. Thus $v_1\le v_2+O(d)$; use $h\le r_i\le m/3$ in (15).

Consequently all but $O(1+d)$ triangles bound paired white discs away from the two caps: every triangle supplies a whole boundary walk, pieces with more than one rim use at most $2\ell_i$ rims, and at most one further white disc on each side contains a cap. The discs away from the caps are full cells of the original spheres, by uniqueness of binary filling avoiding the cap. The boundaries in each list are disjoint in positions and the interiors of these cells are disjoint. The whole disc cannot occur among them since $s>0$.

For $d=0$ all components are triangles and **both** $\ell_i=0$. Distinguish the triangle bounding the white disc of the first cap. On its opposite side is a cell of first size $j$, possibly the whole disc. All the red faces lie there, so
$$
                              s\le 2j+1 .                           \tag{16}
$$
The charge for the choice of this triangle **and** the weight $s$, averaged over first shapes, is $O(k_1)$ by (5). We call this the anchored choice. The cap on the second side need not use that same triangle.

### 5.2. The middle range

For $b<k_1,k_2<Y$ simply charge raw occurrences by $p_+$. Fix the first disc satisfying the degree and multiplicity bounds. Before charging $s$, (6)–(7) and §5.1 give at most
$$
             \sqrt n\left(Ck_1/\sqrt n\right)^h
                       \left(C L^{C_2}/\sqrt n\right)^d              \tag{17}
$$
after summing white sizes, including the cap mark, since $Y^{3\ell}\le C^\ell n^{3\ell/2}$ and the tilt is bounded. If $d\ge1$, multiply by $2k_1+1$ and sum the geometric series, using $k_1\le Y$, for $O(k_1 L^{C_2})$. If $d=0$, use the anchored choice **instead** of one $O(k_1)$ factor in the numerator, and sum the other geometric series. Bounds for the rest of the choices are uniform in the anchor. The averaged weighted bound is again $O(k_1 L^{C_2})$. Here and throughout, the average uses the unrestricted first experiment, with invalid objects contributing zero. Multiplying by $O(n^{5/2}b_{k_1})$ and summing proves the first term of (14).

### 5.3. Large winners at different times

Now take $Y\le k_i\le U$ and restrict to $\mathcal A$. For the first diagram charge its presence by $p_+$, keeping (10) and Lemma 4's degree and name bounds. If $h_0$ counts the triangle components in names, the preliminary analogue of (17), before the weight $s$ and apart from a factor $\exp(O(n^{2\eta}))$ for tilts, is
$$
          \sqrt n\ n^{-d/2+O(a)d}\,
                         \frac{(C n^{2\eta})^{h_0}}{h_0!}.             \tag{18}
$$
Indeed a nontriangle component start costs $O(U)$, offset by one $n^{-1/2}$ from (7); their number is $O(d)$. The remaining factors for $\ell$ include $U^{3\ell}$. A factorial or geometric tail discards $h>n^{4\eta}$ or $d>n^{4\eta}$ at negligible cost, including raw tilts and polynomial prefactors since $h-h_0=O(d)$. For the rest apply §3.1, first case. Work henceforth in units of the tested first count $O(n^{5/2} b_{k_1})$, using its unrestricted shape and name measure. Now (18) has **no** extra tilt; in the polynomial factors of (6) the cap can be charged on its actual component. The cap component is never among the paired discs used below, so the first moment needed to mark it does not weaken a tail saving for a paired disc.

We explain how to sum (18) without paying an exponential in $n^{2\eta}$. Partition the triangle choices before imposing filters. Allow $O(1+d)$ exceptional ones covering all unpaired triangles, costing at most $n^{O(a)(1+d)}$ in total with their $n^{-1/2}$ factors included. In the case $d=0$ one of them is the anchor, which we treat separately below. For paired triangles use these lists:

* If a name on the first boundary repeats on the first disc, or the first cell has size at most $J$ and a repeated first name inside, the number of starts is only $n^{O(a)}$. Indeed there are $O(n^{6\eta})$ positions with repeated names by Lemma 4 and its multiplicity bound. Each is on at most $O(L^4)$ triangles and inside at most $J$ positive cells of sizes through $J$ by nesting. These choices cost $n^{-1/2+O(a)}$ each.
* Set aside all remaining first cells of size $>J$ in a list of length $M$, treated below. For a remaining first cell of size $\le J$ paired with a second one of size $>J$, (6) gives a saving $O(J^{-3/2})$ by summing its weights.
* For pairs with both sizes at most $J$, a list of length $z_0$ gives a saving at least $n^{z_0/8}$ in the denominator.

For the last assertion the first interiors have unique names off the red list. Count as a naming exception an internal repetition in the second cell, a hit there on a first name, or a hit anywhere in the free second assignments on the corresponding first interior. For any specified $z'$ of the pairs the fraction with exceptions on all those pairs is at most $n^{-z'/6}$. Indeed in the sequential free assignments one position can witness at most two exceptions, by location and by value. The sum of conditional bounds for the indicated hits is at most
$$
 C\big(z' J(U+3+J)+U z'J\big)/n \le n^{-1/2+O(a)} .
$$
For an internal repetition use the later position. Summing products at $\lceil z'/2\rceil$ or more positions gives the stated bound. Without a naming exception one of the two discs is a strictly cheaper test for the other, since the two positive interiors, if of the same size, have different costs, and both cannot be bare. The substitution uses a fresh interior and retains the shared required faces. If all the faces of this pair had arrived by $p_-$, one winner would be impossible. This uses minimality itself, not merely the sublists used in (11). Conditional on presence by $p_+$, the probability of some late face in a specified pair is at most
$$
                (4J+2)(1-p_-/p_+)=n^{-1/2+O(a)} .
$$
The paired white regions have disjoint required faces, also across sides, and the external tests of (11) use none of them. Hence these late charges multiply. Sum over the subset with naming exceptions, obtaining at most $n^{-z_0/8}$ as claimed.

The three reduced lists (marked, large on side two only, small on both sides) have bounded total factor by their factorial series:
$$
 \exp\left\{C\big(n^{-1/2+O(a)}+
               n^{2\eta}(J^{-3/2}+n^{-1/8})\big)\right\}=O(1).
$$
Here each list uses unordered first triangles, with the side-two restrictions imposed in the completion sum. Designating the exceptions or distinguishing a component to carry a cap costs at most a constant to the power $m$ besides the indicated charges, as does summing the other polynomial weights. All such constants are included in the individual list factors. In particular we have not imposed a conditional law of the first cells given the completions.

For the list of length $M$ with first size $>J$, put $M_0=\lceil6/a\rceil$. At $M\le M_0$ allow $(C n^{2\eta})^M$, totalling at most $n^{0.121}$ for large $n$. At $M>M_0$ we may even use the crude weight $s\le2k_1+1$. For an unrestricted first shape the expected number of ordered lists of $M$ disjoint such cells is bounded by
$$
                  C^M(k_1+1)^{5/2}(k_1 J^{-3/2})^M.                \tag{19}
$$
Indeed collapse them simultaneously, mark the $M$ faces in the residual shape, use $b_{k_1-\sum j_i}/b_{k_1}\le C(k_1+1)^{5/2}$ and sum the $b_{j_i}$ freely over $j_i>J$. The remaining choices have uniform upper bounds independent of these cells. Thus after the $n^{-1/2}$ per component, the large-$M$ tail contributes at most
$$
         C\sqrt n\,k_1(k_1+1)^{5/2} n^{O(a)}
                 \sum_{M>M_0}(C n^{2\eta}J^{-3/2})^M=o(1),
$$
including all defects by their geometric factors in (18). This is why no deterministic upper restriction on the number of large cells is needed.

In the small-$M$ sum, at $d\ge1$ pay $O(k_1)$ for $s$ directly: the defect sum absorbs the initial $\sqrt n$ up to $n^{O(a)}$. At $d=0$ use (16) and (5), with one $n^{-1/2}$ cancelling that $\sqrt n$. All other first-side bounds in this case are uniform for the anchored choice. Taking $a$ sufficiently small gives an averaged charge at most $C k_1 n^{0.16}$ in either case. Summation with $n^{5/2} b_{k_1}$ proves (14). $\square$

## 6. Deletion on the two-parameter grid

For the original process let $X_l(c)$ count **all** present embedded discs of size at most $\min(b,l)$, with their multiplicities as diagrams. Set $R=N-X$ as a two-parameter function. If $F$ is such a function, write $F^{(-e)}$ for the version with $e$ deleted and $\partial_e F=F-F^{(-e)}$. All functions here are zero on the lower boundaries $c=0$ and $l=-1$, almost surely. Define $\|F\|_\Box$ to be the total variation of its mixed rectangular increments, i.e. the sum of the absolute masses on its finite grid of jumps. It dominates the sum of the absolute increments over any disjoint rectangles. For a single occurrence indicator with price and birth time this norm is at most one. A circuit with at most $w$ changes of its chosen winner contributes at most $2w$ to the norm of $N$: at each change at most one threshold in $l$ is added and one removed.

We claim
$$
              \sum_e\mathbb E \|\partial_e R\|_\Box^2
                       =O(n^{5/2-1/10000}).                        \tag{20}
$$
Work on $\mathcal A$, at one circuit. If an embedded short diagram containing $e$ has appeared by $p_+$ and it is the only filling there, its entire contribution to $\partial_e N$ cancels the one to $\partial_e X$. Otherwise, if there are short embedded occurrences through $e$, they all count in $B_e$ and pay both for themselves and for that circuit in the two winner processes. If there is no such occurrence but $\partial_e N$ is nonzero, some winner in the original process must have used $e$: deleting a face cannot remove a winner that did not use it. Such a winner is counted in $V_e'$ or $L_e$. Therefore
$$
                 \|\partial_e R\|_\Box
                  \le C n^{10\eta} (B_e+V_e'+L_e).
$$
Equations (12), (14), $b^{-1/2}=O(n^{-1/4000})$ and (4) give (20) on this event. Outside it use $\|\partial_e N\|_\Box=O(n^5)$ since there are $O(n^2)$ possible finite prices by edge injectivity, and the price at each circuit never increases. For $\partial_e X$ use $S_e$ and Hölder's inequality with (8); the sum of squared-error contributions is at most
$$
           \left(\sum_e\mathbb E S_e^3\right)^{2/3}
                     \left(\binom n3\Pr(\mathcal A^c)\right)^{1/3}.
$$
This proves (20).

Write $F^\circ=F-\mathbb E F$. On any fixed grid partition into rectangles $Q'$,
$$
      \sum_{Q'}\mathbb E|\Delta_{Q'}R^\circ|^2
                \le \sum_e\mathbb E\|\partial_e R\|_\Box^2 .
$$
Indeed variance is bounded by the sum of conditional variances when varying one independent coordinate (tensorization, or expand in orthogonal subsets). For each coordinate compare to its deleted value, which is independent of that coordinate and hence a permissible upper bound on the minimum mean-square error given the others. Finally sum over disjoint rectangles.

Divide time $r$ dyadically through mesh $\le n^{-10}$ and divide the integer price range through unit mesh (pad by constant values to a power of two). At each pair of levels (20) bounds the squared $L^2$ norm of the maximum absolute centred rectangular increment. Each prefix rectangle is the union of at most one such rectangle per pair of levels. Thus on the terminal grid
$$
       \left\|\sup_{r,l}|R_l^\circ(c_r)|\right\|_2
                  \le C L^2 n^{5/4-1/20000}=o(n^{5/4}).             \tag{21}
$$
This holds off grid too: for either $N$ or $X$ individually use monotonicity in time at fixed $l$ and pay its maximum **expected** fine increment together with the fine increment of $X^\circ$ when comparing them. For $N$ the expected increment is $O(n^6 n^{-10})$ by the number of circuits and the chance any face arrives. For $X$ it is $O(n^{5/2} b n^{-10})$ by the occurrence monomials. The remaining centred modulus of $X$ is $o(n^{5/4})$ in $L^2$ by §7, which is proved independently of this interpolation.

## 7. The orthogonal disc kernels

For a triple $e$ use the martingale
$$
        M_e(c)=\frac{\mathbf1_{\{U_e\le p\}}-p}{1-p},
              \qquad p=c/\sqrt n ,
$$
with $U_e$ its birth time. Indeed after birth the value stays one, and conditional on nonbirth the remaining time is uniform on the residual interval. Products over distinct triples are martingales in the natural filtration; different support sets give orthogonal products, even at different times. The variance of $M_e(c)$ is $p/(1-p)$.

Let $\mathscr D_j$ be the set of all embedded diagrams of size $j$ on all circuits, identified with their required lists, and put
$$
                Y_j(c)=n^{-5/4}
                  \sum_{D\in\mathscr D_j}\prod_{e\in D}M_e(c).
$$
For $j\le b$, orthogonality and Doob's inequality give
$$
 \left\|\sup_{c\le c_+}|Y_j(c)|\right\|_2
      \le 2n^{-5/4}
              \left(\binom n3 (n-3)_j t_j
                           (p_+/(1-p_+))^{2j+1}\right)^{1/2}
      \le C\sqrt{b_j},                                             \tag{22}
$$
where $(x)_j$ is the falling factorial.

### 7.1. Precisely the triangular subdiscs survive

Expand every occurrence in $X_l$ by writing the face indicator as $p+(1-p)M_e$. Discard the constant term by centring. Call a nonempty subset of required faces a core if it is itself an embedded triangular disc. In an embedded disc any such subset is a whole cell: its three boundary edges are in the original triangulation, and the binary filling of this boundary is unique in the disc. This includes a single face. Every fixed core in $\mathscr D_j$ has
$$
                  (2i+1)t_i (n-3-j)_i
$$
extensions to a size-$i+j$ diagram, counting all exterior circuits. To see this, collapse to one marked face. Count size-$i$ exterior discs on the remaining $n-j$ names with a marked face, and divide by the number $\binom{n-j}3$ of possible name triples on that face. By symmetry these counts are identical; the prescribed core glues uniquely. This includes $i=0$. The total core part of $n^{-5/4}X_l^\circ$ is therefore
$$
        \sum_{0\le j\le \min(b,l)}
          (1-p)^{2j+1}Y_j(c)
       \sum_{i=0}^{\min(b,l)-j}(2i+1)t_i (n-3-j)_i p^{2i}.           \tag{23}
$$

We check the omitted supports in the **uniform** norm. At fixed diagram size $k\le b$ and subset size $t\ge1$, the omitted term is a martingale sum times the scalar $n^{-5/4}p^{2k+1-t}(1-p)^t$. Use the supremum bound $n^{-5/4}p_+^{2k+1-t}$ for the scalar. By Doob and orthogonality its squared supremum norm in $L^2$ is bounded by
$$
 Cn^{-5/2}\sum_{D,D'\in\mathscr D_k}
       \sum_{\substack{S\subseteq D\cap D',\ |S|=t\\ S\ \mathrm{not\ a\ core}}}
                                      p_+^{\,4k+2-t}.                \tag{24}
$$
Here $(1-p_+)^{-t}=O(1)$. For $s=|D\cap D'|\ge1$ the proper subsets together cost a factor at most $(1+p_+)^s-1=O(b/\sqrt n)$ against the union weight $p_+^{4k+2-s}$. If the whole intersection is not a core, necessarily $h+d\ge2$ in the white-cap count of §2. Indeed a single triangular interface with no defect bounds exactly the entire red disc away from the cap by binary uniqueness. A bare diagram gives no exception. Lemma 3 now bounds (24), summed over all $k,t$, by $O(b^{50}/\sqrt n)$, using the expected $O(n^{5/2})$ first occurrences. Cauchy over the $O(b^2)$ pairs of indices proves that all noncore terms combined have joint supremum $o(1)$ in $L^2$.

With $c=c_r$ and $y=c_*r$ we can replace the coefficients of $Y_j$ in (23) by $H_{l-j}(y)$ when $j\le l$, among the terms $j\le b$. Indeed the falling factorial, $c_r^{2i}$ and the prefactor produce relative errors $O(b^2/n+b/\sqrt n)$ on the retained coefficients, uniformly even at $r=0$ (where zero terms stay zero). For each fixed $j$ the missing tail is bounded uniformly by $\sum_{i>b-j}(2i+1)b_i$. Use (22) and $\sum\sqrt{b_j}<\infty$ for the tail in $j$. Thus
$$
 \left\|\sup_{r,l}\left|n^{-5/4}X_l^\circ(c_r)
       -\sum_{j\le\min(l,b)}H_{l-j}(c_*r)\,Y_j(c_r)\right|\right\|_2=o(1).
                                                                        \tag{25}
$$

### 7.2. Finite kernels and tightness

For each fixed finite set of indices the martingales $Y_j(c_r)$ converge jointly to the independent Brownian motions with times $d_j(c_*r)$. Here are details. Covariances follow from (22) before taking the supremum: identical supports have the variance at the earlier time and all others are orthogonal. A joint cumulant of order $h'\ge3$ of finitely many sampled variables only uses tuples connected by shared required faces, by independence. For each such tuple its unnormalised summand is at most $C p_+^{f}$ in absolute value with $f$ the size of its union. In each product of moments defining the cumulant, each face used at all costs at least one factor $p_+$, since the variables are bounded and their absolute first moments are $O(p_+)$.

There are boundedly many identification patterns at these fixed sizes and order. For a connected tuple, the union on $v$ names has $v-f/2\le5/2$. The first diagram has equality. Add the rest in connected order: the nonempty set of shared faces in the next embedded disc is planar with, say, $V$ vertices, $E'$ edges and $F$ faces. At least three edges occur only once there by the nonzero binary boundary, so $3F\le2E'-3\le6V-15$. Hence $V-F/2\ge5/2$, and extra shared vertices can only help. Thus the summed joint cumulant is $O(n^{5/2-5h'/4})$. This proves the finite-dimensional assertion by moments.

In particular fourth cumulants of increments are $O(n^{-5/2})$ uniformly over times. For each fixed $j$ the variance is uniformly Lipschitz in $r$ by its exact expression in (22). Partition time into $m'$ equal intervals. On each interval the fourth moment of the endpoint increment is $O((m')^{-2}+n^{-5/2})$, and Doob gives the same bound for the fourth moment of the supremum of the increment from its left endpoint. Thus the maximal within-interval oscillation goes to zero in $L^2$ on taking $n\to\infty$ and then $m'\to\infty$. The squared suprema for each fixed $j$ are uniformly integrable by the same fourth-moment argument.

For the multiplier functions, $H_l$ form an equicontinuous family by uniform convergence in (1). Every finite truncation in $j$ in (25) therefore has the corresponding joint functional limit in (2), with the same $L^2$ time modulus and equicontinuity at infinite budget. Bound the tails uniformly by (22). This proves the limit, squared-supremum uniform integrability and vanishing $L^2$ modulus for the short centred process, since an $L^2$-vanishing sup error has uniformly integrable squares. Complete the interpolation in (21) and apply (25) to obtain Theorem 1. At $l=\infty$ the independent clocks in (2) simply add. $\square$

## 8. The process in a uniform order

We prove Theorem 2 without asymptotically expanding either mean to the fluctuation scale. Use Theorem 1 on a slightly longer interval as explained after (4). Write $M_n=\binom n3$, $\lambda_n=M_n/\sqrt n$, $F_l(c)=\mathbb E N_l(c)$, and $\bar c=\min(c,c_*)$.

First,
$$
             \sup_{l,c}\left|n^{-5/2}F_l'(c)-H_l(\bar c)/6\right|
                            \longrightarrow0                         \tag{26}
$$
on the longer interval. Indeed differentiation of the product law gives
$$
                   c(1-p)F_l'(c)=\operatorname{Cov}(N_l(c),N_0(c)),
$$
because $N_0$ counts the faces. By Theorem 1 the covariance divided by $n^{5/2}$ is $H_l(\bar c)\bar c/6+o(1)$ uniformly, using (2), squared-supremum uniform integrability and compactness of both parameters (or take any converging subsequence of parameters). This suffices away from zero. Near zero apply the same product differentiation in pivotal form: for an increasing Boolean event its derivative in $c$ is the expected number of **present** pivotal faces divided by $c$. For availability by budget $l$, if the bare face is present, at most that face is pivotal. Its contribution is at least $p$ times the probability of no positive-size alternative, by independence of those alternatives from the bare face. For $0<c\le c_*/2$ their probability is $O(pc^2)$ by summing raw weights. In their presence without a bare face, the number of pivotal faces is bounded by the sum of the sizes in faces of present positive-size alternatives, of expectation $O(pc^2)$ by (1). Summing gives $n^{-5/2}F_l'(c)=\lambda_n/n^{5/2}+O(c^2)$ uniformly there, and continuity gives the endpoint at zero. This proves (26).

Couple the uniform order by using the ranks of the birth times. Set $\hat c$ to $\sqrt n$ times the $\lfloor\lambda_n c\rfloor$-th order statistic, zero for rank zero. With probability $1-\exp(-n^{\Omega(1)})$, every $\hat c$ in the required range is in the longer interval, by the binomial lower-tail bound at its upper endpoint: the length margin is at least a constant times $n^{-1/2-\eta}$ and the face-count standard deviation is $O(n^{5/4})$. Discard the complement in all following $L^2$ estimates by the polynomial deterministic bounds on counts and times. Almost surely there are no ties. Put $Z_l(c)=n^{-5/4}(N_l(c)-F_l(c))$. The identity $N_0(\hat c)=\lfloor\lambda_n c\rfloor$ gives
$$
 n^{5/4}(\hat c-c)
       =-\frac{n^{5/2}}{\lambda_n}\,Z_0(\hat c)+O(n^{5/4}/\lambda_n)
       =-6 Z_0(c)+o_{L^2}(1) .                                       \tag{27}
$$
These estimates are uniform with suprema inside norms. The first equality bounds the displacement in probability by $O_{\mathbb P}(n^{-5/4})$ uniformly. Then the $L^2$ modulus and squared-supremum uniform integrability give the second equality; likewise $Z_l(\hat c)=Z_l(c)+o_{L^2}(1)$ jointly. Using (26), (27) and equicontinuity of the $H_l$ we obtain
$$
 n^{-5/4}\big(N_l^{\rm ord}(c)-F_l(c)\big)
                =Z_l(c)-H_l(\bar c) Z_0(c)+o_{L^2}(1).
$$
For the random-interval integration of (26), the multiplier error tends uniformly to zero in probability and is bounded; the squared normalized displacement is uniformly integrable by (27). Taking expectations justifies either choice of centring. In the limit the subtracted process is precisely the $j=0$ term. $\square$

[G]: mesoscopic-births-of-triangular-fillings.md
[M]: edge-injective-extreme-window.md
[Z]: freezing-the-sparse-filling-corrections.md
[AS]: https://arxiv.org/pdf/math/0207153#page=19
[LP]: https://arxiv.org/pdf/1806.03351#page=3
[J]: https://yufeizhao.com/pm/8.pdf#page=2
