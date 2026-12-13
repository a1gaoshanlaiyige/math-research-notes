# The growing budget clock
## Independence through every phase, and a single birth in the first one

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在随机三角复形中，两种重用预算的区别可能极其罕见，连这个概率的幂指数都没有统一的计算算法。但即使给定整份局部反例名单、每个顶点的名字和每张面的时间戳，三个尺度上的布朗涨落仍渐近不受影响。这里的「给定」是按条件律平均，不能指定一个极端罕见的坏名单。在第一段相位里还可以看到具体的时间机制：主反例很大，最后一张面来得很晚，长出的整棵树反而只需有界数目的新面。于是树上所有反例几乎总在同一刻出现。我们算出这个共同钟的极限，含临界长环带产生的一个混合分量。

## 1. Statements

Take all edges on $[n]$, and give the $N=\binom n3$ unordered triples independent uniform birth times on $[0,1]$. At parameter $c'$ include the faces born by $c'/\sqrt n$. In the uniform-order version, include the first $\lfloor Nc'/\sqrt n\rfloor$ faces of a uniform permutation instead. Use the following range:
$$
 \begin{gathered}
 c_*=\sqrt{27/256},\quad 0<c_0\le c_n\le\bar c_n=c_*(1-n^{-a}),\qquad
 0\le c'\le c_n,\\
 j=j_n\in\mathbb Z,\quad j\to\infty,\quad
 \xi_n=\log(c_*/c_n),\qquad
 \lambda_n=j\xi_n,\qquad x_n=\lambda_n/\log n\le L .
 \end{gathered}                                                      \tag{1}
$$
Here $L>0$ is an arbitrary fixed constant and $a>0$ will be sufficiently small, depending on $L$. Put $J=\lfloor n^{3a}\rfloor$; thus $j<J$ eventually.

On an unordered triangular circuit $T$ a filling is a simplicial triangulation of a disc with that three-edge boundary, its vertices named in $[n]$, each face taken nondegenerately to a present triple. A single face is allowed. For multiplicities $a_e$ on the triples put
$$
 K=\#\{e:a_e>0\},\qquad A=\sum_e a_e,\qquad
 s=\#\{e:a_e\ge2\},\qquad r=A-K .
$$
Use either $K$ or $A$ as price, with any integer upper cut, including infinity. Let $D_i$ be the set of circuits fillable within price with $s\le i$, but **not** within price with $r\le i$. A statement with no time or price arguments uses $c'=c_n$ and unlimited price. Write
$$
                         \mathcal E_n=\{D_j\ne\varnothing\}
$$
with this terminal convention.

A **record** at $T$ is the set $X$ of required triples of a filling irredundant in the coordinatewise order on multiplicities, zeros included. This means there is no filling decreasing some count without increasing any. Use one item per $(T,X)$, even if several vectors are possible. Call the record **positive at $j$** if some such irredundant realization has $s\le j$ and there is no filling at $T$ using only $X$ with $r\le j$. Let $\mathcal L_n$ be the list of all positive records present at $c_n$, including vertex names and **all** face timestamps (ranks in uniform order). This list uses local tests on the specified sets only; we make no effectiveness assertion about them. It does not test for outside help.

Let $Y_n$ denote the ordinary background vector of [T, Theorem 1][T] and [P, Theorem 1][P] through the possibly **later** parameter $\bar c_n$. This includes the counts of circuits with edge-injective fillings at scale $n^{5/4}$, the increase when only face reuse is forbidden at $n^{3/4}$, and the increase over face-injective counts allowing sparse reuse at $\sqrt n$, indexed by time, prices and the indicated budgets through $J$ and branch allowance. Use their original unconditional deterministic centring and scaling, and time variable $c'/\bar c_n$. Write $Y_\infty$ for their joint limit, with the bare-face Brownian motion omitted in uniform order as in those results.

**Theorem 1 (all phases).** In (1), in either clock, for some $\eta>0$,
$$
 \begin{split}
  \Pr(\{\mathcal L_n\ne\varnothing\}\setminus\mathcal E_n)
       &\le O(n^{-\eta})\Pr(\mathcal E_n),\\
  \mathbb E|D_j|&=(1+O(n^{-\eta}))\,\mathbb E|\mathcal L_n|.
 \end{split}                                                        \tag{2}
$$
The reverse set difference in the first line is empty. Except with the same relative error probability, the list gives $D_j$ at **every** time and price: take its available records, apply the price test within each record with $s\le j$, and take their set of circuits. Thus the terminal event can equally be replaced to this accuracy by the occurrence of a discrepancy somewhere in these tests.

Given $\mathcal E_n$, the list and $Y_n$ asymptotically decouple. More precisely, for all measurable tests $g_n$ bounded in absolute value by one on the list and all Skorokhod-Borel measurable tests $f_n$ bounded by one and $1$-Lipschitz in supremum distance on the background,
$$
 \mathbb E[g_n(\mathcal L_n)f_n(Y_n)\mid\mathcal E_n]
 -
 \mathbb E[g_n(\mathcal L_n)\mid\mathcal E_n]\,\mathbb E f_n(Y_n)
                         \longrightarrow 0                         \tag{3}
$$
uniformly. In particular $Y_n$ still converges to $Y_\infty$. This independence allows arbitrary varying tests of the entire list, not only fixed observables of its limiting shapes. It is not uniform over individual lists of arbitrarily small probability.

For fixed $c_n=c<c_*$ this includes all bounded portions of the noncomputable rate function of [A, Theorems 1–2][A], including every fixed transition. No identification of the optimizing schemes is needed in (2)–(3). A separate question is the actual law of the local data. For that we give the following range.

### The first phase

Write $\beta$ for the intercept called $b$ in [A, §§2–3][A], and $\theta$ for the scheme efficiency there. Define
$$
          x_*=\min_{\theta>3}\frac{\beta-1/2}{1/3-1/\theta}.
                                                                    \tag{4}
$$
The minimum is over realized schemes of [A]. It exists, and $3/2<x_*\le63/8$: the intercepts above $1/2$ are at least one, at bounded intercept there are only finitely many schemes with finite efficiencies, and the doubling construction with three loops gives $\beta=2,\theta=7$. This is the first change of slope, not a claim to evaluate its location exactly.

We recall the constants of [N, §§1–3][N] and [C, §§1–4][C]. Restore the missing triangle (the cap) to the required list and cut along edges of degree at least three. For the three forms in [F, Theorem 1][F], the first piece contains the cap. With $a_0,b,d$ the sizes of the open first, middle and last pieces ($b=0$ in I), the data are

| Form | rim words | least uses | $\nu$ |
| --- | --- | --- | --- |
| I | $x^3,x$ | $1,3$ | $2$ |
| II | $x^2,x^{-1}y^2,y$ | $1,2,4$ | $3$ |
| III | $xy^{-2},xy,x$ | $1,2,3$ | $2$ |

Use the full attaching conditions of [F, §1][F]. The last piece is a triangular disc. Thus $K=a_0+b+d,\ s=b+d,\ r=b+\nu d$. A primitive is such an open model $C$ with $\mu(C)=-1/2$ and $\mu(U)>-1/2$ for every proper nonempty face subset, where $\mu(U)=v(U)-|U|/2$ counts only incident vertices. The list alone recovers the cap. For $0<c\le c_*$ set
$$
 \begin{split}
  \Lambda_j(c)&=\sum_{[C]:\,b+d\le j<b+\nu d}
                       c^{|C|}/|\operatorname{Aut}C|,\\
  c^2&=v/(1+v)^4,\quad 0<v\le1/3,\qquad
  H(c)=(1+v)^3,\quad E(c)=1-1/H(c).
 \end{split}                                                         \tag{5}
$$
The sum is over isomorphism classes of primitives. The notation $H(c)$ here means $H(c^2)$ in [C]. Equations (10)–(13) of [C] give explicit estimates for $\Lambda_j$, also near criticality.

**Theorem 2 (one birth).** If $L<x_*$ in (1), then for some $\eta>0$,
$$
 \begin{split}
  \Pr(\mathcal E_n)&=n^{-1/2}\Lambda_j(c_n)(1+O(n^{-\eta})),\\
  \mathbb E|D_j|&=n^{-1/2}H(c_n)\Lambda_j(c_n)(1+O(n^{-\eta})).
 \end{split}                                                         \tag{6}
$$
In particular the probability is of order
$n^{-1/2} j^{-3/2}e^{-\lambda_n/3}/(1+\lambda_n)$.
Given $\mathcal E_n$, the following description holds with probability tending to one.

* There is a single primitive $C$ in the list. Its shape has law within $o(1)$ in total variation of the normalized weights in (5); conditionally on shape its names are uniform up to symmetry.
* Every discrepancy at **any** budget $0\le i\le J$ has the same repeated triples and the same least counts on them. Simultaneously for every time, price and cut, $D_i=D_j$ for $s\le i<r$ and $D_i=\varnothing$ otherwise, with $s,r$ from $C$. The terminal set consists of a tree of circuits. Its price offsets from $|C|$ for price $K$, or from $|C|+r$ for price $A$, are described in §5.
* With probability tending to one **all nodes are born simultaneously**, in the literal finite process. For the common birth parameter divided by $c_n$, denoted by $\tau_n$, the law of $|C|(1-\tau_n)$ tends to the mean-one exponential. This variable and the unlabelled tree with price offsets are asymptotically independent of each other and of the primitive shape. The terminal size has law within $o(1)$ in total variation of
$$
             \Pr(Z=l)=e^{-l E(c_n)}
                   \frac{(l E(c_n))^{l-1}}{l!},\qquad l\ge1 .        \tag{7}
$$
Its conditional mean differs from $H(c_n)$ by $o(1)$. Independence for the exponential variable here means against bounded Lipschitz tests of that variable; the discrete assertions allow total variation. These conclusions combine with (3).

The equality of births is special to growing budgets: a small fixed root can acquire a child later. Section 6 converts the common birth clock to the deterministic scale $j$ and gives the circuit-biased law. Nothing in these statements compares to unrestricted nullhomotopy.

## 2. Conditioning on a complete list

Here is the probabilistic tool. It requires no balance, monotonicity, or topology.

**Lemma 3.** Suppose $W$ is a finite indexed list of items, each either absent or displaying a mark in a standard Borel space. Item $\alpha$, including its presence, is determined by the input on a prescribed set $S_\alpha$ of at most $m$ coordinates. Let $B$ be a positive-probability event determined by $W$. There is a coupling of the input conditional on $B$ with an ordinary input **independent of the conditional list**, with expected number of different coordinates bounded by
$$
   \frac{m\,\mathbb E |W|}{\Pr(B)}
       \begin{cases}
          2 &\text{for independent coordinates},\\
          4(1+H_N)&\text{for positions of labels in a uniform permutation},
       \end{cases}                                                   \tag{8}
$$
where $|W|$ counts present items, $H_N=\sum_{i=1}^N1/i$, and in the second case coordinates are indexed by the $N$ labels, not by the positions. The independent inputs may have arbitrary standard Borel laws.

**Proof.** Start with a draw of the list under $B$. Expose the input sequentially given the list. At step $i$ let $P$ be the revealed prefix of the conditional input, and write $K_i(P,W)$ for the conditional law of its next entry $X_i$. Given the list, the extra conditioning on $B$ is redundant. Maximally couple this draw to a symbol with the ordinary next-entry law $K_i^0(P)$, using fresh randomness. Such kernels can be chosen measurably by taking the common part of the two laws with respect to their sum and then drawing the remainders. For instance the densities can be obtained as limits of ratios on refining finite generating partitions.

In the original unconditioned experiment the mean mismatch probability satisfies
$$
 \begin{split}
 \mathbb E\,d_{\rm TV}(K_i(P,W),K_i^0(P))
 &=\mathbb E\,d_{\rm TV}\big(\mathcal L(W\mid P,X_i),
                                 \mathcal L(W\mid P)\big)\\
 &\le \Pr(W\ne W^{(i)}), 
 \end{split}                                                        \tag{9}
$$
where here $\mathcal L(\cdot)$ denotes distribution. The two expectations on the first line compute the same conditional distance between a joint law and the product of its marginals, averaged in $P$. For the inequality it suffices that, given $P,X_i$, the perturbed list $W^{(i)}$ has the ordinary list law given $P$. Conditioning the expectation on the left on $B$ increases the bound by at most $1/\Pr(B)$.

For independent entries replace $X_i$ by an independent draw with the same future left in place. An item differing must use $i$ and be present on at least one side; each side sums to at most $m\mathbb E|W|$. Also the auxiliary symbols produced in sequence form an ordinary input independent of the list, since their conditional kernels are the fixed coordinate laws even given the whole past and list.

For a uniform permutation expose **positions** in order, with $X_i$ the label at position $i$. Perturb by transposing positions $i$ and $I$ with $I$ uniform on $i,\ldots,N$, independently. Conditional on $P,X_i$, the location of $X_i$ becomes uniform in the remaining positions and the other symbols remain uniformly ordered, giving (9). A different item uses one of the two transposed labels. The permutation before the swap and the one after are each uniform independently of $I$. For any fixed permutation and indicated present item the sum over $i$ of the probabilities of touching one of its labels is at most $m(1+H_N)$: each location can be the first position once and receives total probability at most $H_N$ as second position.

Finally the auxiliary symbol is uniform among the labels remaining on the conditional side, not necessarily on the baseline side. Maintain a bijection from conditional remaining labels to baseline remaining labels, initially the identity. Output the image of the auxiliary symbol under this bijection. If the conditional and auxiliary symbols differ, precompose with their transposition before deleting the matched entry in the two orders. The output is uniform at each step on its own remaining set even given the list and past. Extending the bijection to include the already matched entries, the final map differs from identity at no more than twice the number of mismatches. This gives (8). $\square$

## 3. Raw charges and all phases

We spell out the estimates used with (8). Fix a large $B_0>10+L$. Set
$$
                  m=\lceil n^{2a}\rceil,\qquad
                  D(X)=5/2-\mu(X).
$$
Retain records with $K\le m$, $D(X)\le D_0$ for a sufficiently large fixed $D_0$; make $a$ sufficiently small afterwards. We use the full family $\mathcal A$ of [N, §1][N], i.e. $s\le J$ or the branch bound of [T], namely at most $\lfloor n^{1/200}\rfloor$ edges in at least three different faces after restoring the cap. Descent to an irredundant vector preserves these tests. A nonbare irredundant filling cannot use its cap. Descending from an edge-injective filling also preserves edge injectivity: no face repeats, and each repeated image of an edge in a filling would require the corresponding excess of incident face sides above the ordinary two, or above one on the rim. This is impossible on the reduced list. Thus all the tests for $Y_n$ are covered.

For a nonbare record restore the cap and split the link components at vertices. Write $w$ for the increase in vertex count and $Y$ for this normalized complex. Thus
$\beta=-\mu(Y)-1/2$ and $\mu(X)=-\beta-w$.
Use $\beta_2(Q)$ for the binary second Betti number of an old face set $Q$. In the following estimates $m^C$ denotes a fixed polynomial bound whose exponent can change; all exponents needed are fixed **before** reducing $a$.

1. Through $\bar c_n$ the total expected number of discarded records in $\mathcal A$ is $O(n^{-B_0})$. At the actual terminal $c_n$ the total expected number of records at fixed retained size and level is at most
$$
                      m^C n^{\mu(X)}\exp(-\xi_n K).                 \tag{10}
$$
The first bound is the long-record and high-deficit estimate of [T, §2][T] as used for the union in [N, §4][N]. The second is [T, (9)][T], retaining the exact tilt as in [A, (6)][A]. Both charge once per **distinct** face and count records, not multiplicity vectors. The bare case is immediate.
2. Given the presence of any $Q$ with $|Q|=O(m)$, sum charges for an additional retained record. The bounds from [T, (11)–(13)][T] are
$$
 \begin{array}{ll}
 \text{free circuit, at least one shared required face:}
                                 &2^{\beta_2(Q)}m^C,\\
 \text{specified circuit on old names, at least one new face:}
                                 &2^{\beta_2(Q)}m^C n^{-1/2}.
 \end{array}                                                       \tag{11}
$$
In the first line a restriction that the union level increases by at most $-1/2$ gives the extra $n^{-1/2}$ too. The bounds allow inclusion of $2^{C_2(\beta_2(Q\cup X)-\beta_2(Q))}$ in the charge for any fixed $C_2\ge0$. For the free-circuit estimate the cap counts as fresh even when all requirements are old; for a fixed circuit adjoin the cap to the old set for the encoding. A new bare face costs at most $c_*/\sqrt n$. Uniform order permits the same charges: conditional on all specified old requirements, the probability of any further $l$ prescribed new ones is at most $(c'/\sqrt n)^l$ at the same time. These estimates are conditional on presence, not on the exact list of successes.
3. A retained record has $\beta_2(X)=O_{D_0}(1)$: cycle coefficients propagate across ordinary edges, with a bounded number of pieces by [T, §2][T]. The result also follows by adding the cap, normalizing (which does not change the face-edge incidence matrix), and applying the piece bound there.

For clarity about parameters, we use $3a$ for the finite-budget exponent of [T]. In its proof of (18) there is a convenient choice of exponent at most $a$ to absorb a union bound. Here the bound at a single threshold, $n^{1/4}m^C$ in $L^2$, is multiplied by at most $O(\sqrt{J+1})=O(m)$ by summing squares, so exactly the same conclusion holds after increasing $C$. The other smallness requirements are met by reducing $a$; in particular the long-record bound needs only $(J+2)^C\le n^{1/4}$. We have $3m\le J$ for large $n$.

### From local witnesses to actual exceptions

Let $W$ be the sublist of $\mathcal L_n$ using retained records. Put $w_n=\mathbb E|W|$. A positive record must use a face at least three times: otherwise $s=r$ on its witnessing filling. By [F, Theorem 1][F] we have $\beta\ge1/2$ (applied after normalization as in [A, §2][A]). Thus
$$
  n^{-1/2}j^{-5/2} e^{-\lambda_n/3}\ll w_n\le n^{-1/2}m^C .          \tag{12}
$$
For the lower bound take just the primitives in (5). By [C, Theorem 2][C], uniformly,
$$
           \Lambda_j(c_n)\asymp
          j^{-3/2}e^{-\lambda_n/3}/(1+\lambda_n).                 \tag{13}
$$
This also follows for the weaker lower bound in (12) by fixing a form II decoration of positive mass in [C, (2)][C] and taking the least odd last size strictly above $(j-b)/3$, using the triangular disc count. All these primitives are positive by [F]. In converting (5) to expected numbers, sizes above $m$ cost less than every inverse power by [N, (8)][N] and $(1-n^{-a})^m$. Injective namings on $v$ vertices cost $(n)_v=n^v(1+O(m^2/n))$, and in uniform order filling $K$ specified slots costs
$$
          (M)_K/(N)_K=(c_n/\sqrt n)^K(1+O_{c_0}(m^2/n^{5/2})),
          \qquad M=\lfloor Nc_n/\sqrt n\rfloor .                   \tag{14}
$$
This proves (12); in particular $\lambda_n=O(j)$ and $j=O(n^a\log n)$.

For the second moment use the product upper bound on disjoint requirements (negative dependence suffices), and the free case of (11) on overlapping ones. Hence
$$
       \mathbb E|W|^2\le w_n^2+m^C w_n,\qquad
       \Pr(W\ne\varnothing)\gg m^{-C}w_n .                         \tag{15}
$$
This is at least $n^{-(3+L)}$ for small enough $a$. A different record on that circuit using any fresh face costs a further $n^{-1/2}m^C$ by (11). The expected number of such ordered pairs from $W$ to retained records in $\mathcal A$ is bounded by $w_n n^{-1/2}m^C$. In particular this controls two different items of $W$ on the same circuit: if one set is contained in the other, start at the smaller one; a factor two suffices.

Any discrepancy descends to an item of the full list. In fact take an irredundant witness within the specified price at that time. If an $r\le j$ filling were available on its support, it would have weakly smaller $K$ and strictly smaller $r$, so also smaller $A=K+r$. Conversely a false positive in reading the tests from the list needs a competitor using a new face, since descent from an $r\le j$ filling stays within budget. This proves (2) and the simultaneous reading assertion by (15) and (11). To see explicitly the expectation bound, each extra retained item on a multiply counted circuit can be charged to a pair. A single retained item wrongly counted because of a discarded competitor costs at most $n^3$ times the probability of a discard when summed over such circuits, after separating the multiple counts. Discarded items themselves cost $O(n^{-B_0})$ in expectation. All errors relative to (15) are bounded by a negative power of $n$.

### The cost of changing a few entries

For an unordered triple $q$, let $L_q$ count all retained records in $\mathcal A$ requiring $q$ present through $\bar c_n$. For any fixed positive integer $h$,
$$
                  \mathbb E L_q^h\le m^{C_h}.                       \tag{16}
$$
To prove this, start at $Q=\{q\}$ and repeatedly apply the first line of (11) to the ordered tuple of records, counting repeats as well. Given $Q$, the sum for $l$ remaining steps is at most $2^{l\beta_2(Q)}m^{C'_l}$ by induction: apply (11) with $C_2=l-1$ to absorb the increment in the exponent of two. The list never exceeds $hm+1$ faces. This proves (16), even conditioning on presence of $q$ alone.

Take $h>16(10+L)$ and then $a$ sufficiently small. Thus the maximum of the $L_q$ is at most $n^{1/8}$ with failure probability $o(n^{-(3+L)})$, by a union bound. This and absence of discards hold with high probability also given $W\ne\varnothing$. Apply Lemma 3 with $B=\{W\ne\varnothing\}$ and all the marks kept. By (15) the expected number of changed coordinates is $O(m^{C}\log n)$, so it too is at most $n^{1/8}$ with high probability. Both sides of the coupling satisfy the maximum and discard bounds with high probability. Every affected circuit test needs at least one record present at the larger horizon in one of the two samples using a changed coordinate. This applies simultaneously over both prices, both reuse tests, the branch restriction, all the cuts and the whole time interval. Thus in this coupling the ordinary and conditional backgrounds differ in supremum norm by at most
$$
                       O(n^{1/8+1/8}/\sqrt n)
$$
with high probability. There is no change of the deterministic centring. The ordinary background is independent of the entire conditional $W$. We obtain (3) first for $W$ given $W\ne\varnothing$, and then as stated by (2), (15) and replacement of the list off the discard event. Ordinary convergence gives conditional convergence, since the coupling also controls Skorokhod distance. This proves Theorem 1. $\square$

The proof gives more: conditional on a nonempty retained list, the supremum of conditional-to-ordinary expectation differences over these background tests admits a **measurable majorant with mean tending to zero**, namely the conditional coupling expectation of $\min(2,\|Y_n-Y_n^{\rm base}\|_\infty)$. This avoids any measurability assumption on the supremum over tests. One can transfer this assertion to $\mathcal L_n$ under $\mathcal E_n$ as well: total variation error on a joint law bounds the marginal error and, up to a factor two, the integrated conditional error, by inserting the law with the first marginal and the second conditional kernel. This is why even high-dimensional marks can be retained.

## 4. Removing every competing phase in the first range

Suppose $L<x_*$. A positive retained record which is not an injectively named model has $\beta+w\ge1$, by the normalized classification [A, §2][A]. For its realized scheme the puncture bound [A, (2)–(5)][A] gives
$$
                      j<\min_{\text{on }X}r\le\theta K .
$$
Indeed a cheaper product of conjugates of the other meridians would give a cheaper filling on this list, not necessarily on all of it. The right side is the efficiency bound on the total unmarked size. For $\theta\le3$ the exponent $\beta+w+x_n/\theta$ exceeds $1/2+x_n/3$ by at least $1/2$. For $\theta>3$ it exceeds it by at least $(1-L/x_*)/2$, by (4). Therefore (10) bounds the expected number of such items by
$$
    m^C n^{-1/2-x_n/3-\epsilon},\qquad
                 \epsilon=(1-L/x_*)/2>0 .                          \tag{17}
$$
In the excluded case $\beta=1/2,\ w=0$, all items are exactly the models with $j$ in their interval, by [N, §2][N]. Call this profile restriction **selection**. By (13) we can make (17) smaller by a power of $n$ than
$$
                         q_n=n^{-1/2}\Lambda_j(c_n)
$$
by reducing $a$. Unlike a purely additive error estimate, (17) still works when $q_n$ is far below $n^{-1}$.

The expected numbers of selected primitives and of all selected models are respectively $q_n$ and $H(c_n)q_n$, up to relative power errors, by (14) and [N, (3),(8)][N]. Each model contains a unique primitive with the same repeated part [N, Lemma 4][N]. Given a retained selected primitive, a distinct retained primitive of **any** profile sharing a required face increases the union level by at most $-1/2$: their nonempty intersection is proper in both and has level at least zero. Use (11) with the extra saving. With disjoint requirements the sum is $O(n^{-1/2})$ by [N, (3)][N]. This bounds the expected number of such pairs by $q_n n^{-1/2}m^C$. The second factorial bound here and the first moment show that the probability of at least one selected primitive is $q_n(1+O(n^{-\eta}))$. Existence of a selected model is equivalent to that event. Equations (2), (17) and the expectation calculation now give (6).

We will use the following equivalent conditioning, with $o(1)$ total variation error for the **whole sample**. Choose a named selected primitive of size at most $m$ proportionally to its occurrence probability and condition just on its presence. Indeed the density of this mixture is the count of selected primitives up to the size cutoff divided by its mean. The factorial estimate just given permits replacing the count by its positive indicator at a relative power cost in $L^1$, and the event may be changed to $\mathcal E_n$ at that cost as well. The chosen primitive can be included as a mark since it is unique except on an event of vanishing conditional probability. Its shape law follows from (14) and (5), with names uniform by symmetry.

We check the stronger assertion about the **other** budgets. In the last conditioning, there is with high probability no other primitive of any profile by the pair estimate. There is also no non-model retained record in $\mathcal A$ with a third use in an irredundant realization. Such a record $U$ has $\mu(U)\le-1$; if it meets the primitive $C$ in faces, then
$$
  \mu(C\cup U)-\mu(C)\le\mu(U)-\mu(U\cap C)\le-1/2
$$
by [N, (7)][N]. So (11) applies, and for no common face use (10) at $\mu\le-1$. Discards were already controlled. Finally, summing the fixed-circuit bound in (11) over **all selected models** costs at most $q_n n^{-1/2}m^C$. A different record on the same circuit must use a new face, by necessity of the listed counts on a model. Thus, with conditional probability tending to one, every third-use record is a model extending the chosen primitive, and none of its circuits has a competing record in $\mathcal A$.

A discrepancy at any $i$ needs a third-use record. Every model extension has the same least repeated counts, by [N, Lemma 4][N], and all pass the branch bound. Also $r\le3m\le J$. This proves the interval assertion, with the same least count vector on each exceptional circuit at all its admissible times and cuts. In particular every such model belongs to $\mathcal L_n$, and the entire tree below can be recovered from the list. The conclusion concerns repeated triples common across the different circuits, not their differing singly used faces.

## 5. The growing root and its finite tree

Here are the details verifying that the bounded-root tree argument remains uniform. Give a triangular boundary a fixed order. Insert a triangulated triangle with $i\ge1$ interior vertices, withholding one of its $2i+1$ faces as the terminal triangle. The remaining $2i$ faces are a shell. A shell is elementary if no intervening triangle separates the terminal face from the original rim, strictly between the two. Use the ordered elementary shapes of [N, §5][N], without interior names. At a node whose missing triple is ordered, for instance by increasing name, the reference tree has an independent Poisson number of children of each elementary shape of size $i$, of mean $c_n^{2i}$ per shape. Different nodes reproduce independently. A node at total path size $l$ (sum of interior sizes on the path) has the two price offsets
$$
                   K=|C|+2l,\qquad A=|C|+r+2l .                    \tag{18}
$$

We use the occurrence-biased conditioning of §4. Given an arbitrary root of size $K_0\le m$, each actual extension is a path of elementary shells with fresh names along the path, by the replacement and nesting argument of [N, Lemma 4 and §5][N]. At any fixed total path-size cutoff the finite shape-count calculations are uniform in that root. To see this, identify identical prefixes in a fixed ordered pattern of paths. Fresh placements across branches have
$(n-v(C)-O(1))_i$ choices per shell, with no further symmetry factors since the ordered starting triangle fixes a triangulated disc by propagation. For bounded total pattern size, probabilities for the fresh requirements after the forced $K_0$ are their product weights times $1+o(1)$ uniformly, by (14) or independence. These give exactly the Poisson tree factorial factors.

The possible losses of freshness across branches involve only boundedly many positions: **no** shell along any path can introduce a name from $C$. The three names on the root rim are fixed, not choices among $v(C)$ vertices. In particular no requirement of any path lies in $C$. For an elementary shell the number of off-rim vertices in any nonempty proper selection of its requirements exceeds half the selection size by at least $1/2$ [N, (14)][N], and equals half for the full shell. Thus the first partly old shell costs a half power of $n$, a first repeated name without a repeated requirement costs a full power, and later steps have no positive exponent. A wholly old shell cannot be the first failure: its path would select faces at relative level zero from the separated tree so far. By the same selection inequality, using the disjoint fresh vertex sets, it must select whole shells. The binary boundary of each shell consists of the two end circuits. The node boundaries in the separated tree are independent: the latest new terminal brings two fresh edges, which also force any sum that is a triangle to be that terminal alone. Thus the selected shells form the unique path to an existing node. They restore the same disc and have the same elementary decomposition, contradicting a new child. This uses no topological information about the growing part other than the one specified hole.

These estimates for ordered patterns give convergence in total variation at fixed path-size cutoff for the discrete tree with shapes. One detailed justification is to use counts of rooted subtrees of every fixed finite shape (ordered choices of distinct children). Products expand by identifying shared prefixes into finitely many ordered pattern counts. Alternatively, truncate the total population at a large fixed value using its first moment; the counts then determine the tree, including branching. To justify passage without a bounded-population hypothesis, the total population at fixed path-size cutoff has convergent moments from the path calculations, with a moment-determinate limit since a finite-depth Poisson tree has all exponential moments. Any subsequential tree limit has that population law, and all fixed subtree counts are uniformly integrable by higher population moments. For any such count times the indicator of a given population size its expectation is determined too: the finite measure on population sizes weighted by the count has exponential moments, and its moments are mixed moments already computed. At equal population size a whole-tree embedding distinguishes the indicated shape. This proves the claim, including uniformity by taking subsequences $c_n\to c$.

For the tail, the number of ordered triangulated triangles with $i$ unnamed interior positions is $t_i=6(4i+1)!/(i!(3i+3)!)$ [N, §3][N]. The expected number of actual extensions of path size $i$ conditional on the root is at most $(2i+1)t_i c_*^{2i}$, a summable majorant, by counting the single inserted disc with a distinguished face. The same bound holds for the reference tree. Thus the cutoff can be removed, uniformly in the growing root. The generating series of the elementary shapes, there being $e_i$ at size $i$, satisfies
$$
       \sum_{i\ge1}e_i c^{2i}=1-\frac1{\sum_{i\ge0}(2i+1)t_i c^{2i}}
                             =E(c)\le37/64 .
$$
It follows that the total population has reference law (7) by Poisson branching, and conditional mean convergence also follows from (6).

In independent time conditional on root presence its $K_0$ timestamps divided by the terminal time are independent uniforms, independent of off-root tests. In uniform order the root ranks are a uniform ordered sample of $K_0$ distinct positions among the first $M$. The list of available **other** faces there is independent of these positions, as follows by uniformly filling the complementary slots. The root maximum normalized by $M$ may be coupled to the maximum of $K_0$ independent uniforms up to rounding with failure probability $O(m^2/M)$, by assigning independent uniform positions and rejecting ties. Using $Nc_n/\sqrt n$ instead of $M$ costs at most $1/M$. The terminal extension tree uses only availability. Since $K_0>j/3\to\infty$ and $m/M\to0$, the asserted exponential law and independence follow for the root birth.

To see literal simultaneity, first restrict to bounded path sizes. Each feasible path of total size $i$ has probability $2i/(K_0+2i)$ of having a timestamp later than the root maximum, conditional on the presence of its requirements and the root. This is just uniform ordering, in either clock. Multiply by the first-moment majorant and sum, then remove the cutoff. The probability of any such later path tends to zero uniformly. This proves Theorem 2. $\square$

## 6. Deterministic time scale and observation from a circuit

We give explicit consequences when $L<x_*$. Write
$$
 \kappa=\frac4{3\sqrt\pi},\quad A_2^*=\frac{257656129}{387420489},
 \quad A_3^*=\frac{6683168}{129140163},\quad
 M_*=\frac{224039680}{387420489\sqrt\pi},\qquad
 I_\nu(z)=\tfrac12\int_{1/\nu}^1 x^{-5/2}e^{-zx}\,dx .
$$
These constants come from [C, (9)–(11)][C].

**Corollary 4.** Given $\mathcal E_n$, let $G$ be a mean-one exponential independent of the variables in the following description.

* If $\lambda_n\to z<\infty$, put $Q(z)=\kappa A_2^*I_2(z)+\kappa A_3^*I_3(z)+M_*e^{-z}$. The probability in (6) is asymptotic to $n^{-1/2}j^{-3/2}Q(z)$. In particular $Q(0)=0.6856293358\ldots$. The conditional limit of $(|C|/j,s/j,r/j,j(1-\tau_n))$ is
$$
    (X,X,\nu X,G/X)\quad\text{or}\quad (1,1,1,G),                  \tag{19}
$$
with the two alternatives $\nu=2,3$ in the first expression and the last alternative weighted respectively by the three summands of $Q(z)$. For each $\nu$, $X$ has density proportional to $x^{-5/2}e^{-zx}$ on $(1/\nu,1)$. In the last alternative the interval is still nonempty: the large piece is a middle annulus, not the last disc.
* If $\lambda_n\to\infty$, the limit is $(1/3,1/3,1,3G)$, with form II having probability tending to one. For $c_n\to c_*$ in this case, $\xi_n(d-j/3)$ tends to a further independent mean-one exponential. For $c_n\to c<c_*$ there is instead a six-periodic discrete law described below.

**Proof.** The shape results at $c_n\to c_*$ follow from [C, Theorems 2–3][C], applied to (5). In particular the first size $a_0$ is tight, and the large-annulus alternative has tight last size even though its limiting last-size law is size biased. Now apply Theorem 2; the exponential factor is independent by the uniform maximum calculation. The point component at $X=1$ must not be discarded when rescaling the clock.

For $c_n\to c<c_*$ put $\xi=\log(c_*/c)$. Use $A_{3,b}(c)$ of [C, (9)][C], the decoration mass of form II (first and middle pieces with attaching data), with first weight $c^{a_0}$ and middle weight $c_*^b$. Let $\epsilon(l)$ be the least odd integer strictly greater than $l/3$, minus $l/3$. The conditional law on $b$ differs by $o(1)$ in total variation from weights proportional to
$$
                    A_{3,b}(c)e^{-\xi(2b/3+\epsilon(j-b))}.
$$
Independently in the limit,
$$
             d=(j-b)/3+\epsilon(j-b)+2h,\quad
         \Pr(h=l)=(1-e^{-2\xi})e^{-2\xi l},\quad l=0,1,\ldots .     \tag{20}
$$
Indeed take a fixed decoration and fixed $h$, use the odd last-size asymptotic $D_d\sim\kappa d^{-5/2}$ of [C, (14)][C], and divide by the total mass in [C, (11),(13)][C]. On each fixed residue class modulo six the probabilities so obtained sum to one, proving total variation convergence on the discrete data, including tightness of the decoration size. This proves the second assertion, also when $c_n$ does not converge by passing to subsequences for the common limit. $\square$

### A fixed circuit versus existence somewhere

Suppose a specified circuit is required to lie in the terminal $D_j$. Its probability is $\mathbb E|D_j|/\binom n3$. For relabelling-invariant observations with that circuit distinguished, this amounts **exactly** to weighting the terminal occurrence law by $|D_j|$ and, given the sample, pointing at a uniformly chosen terminal circuit. This follows by summing over the choices of circuit. By (6)–(7) and convergence of means the weights are uniformly integrable (take subsequences in $c_n$). Hence the conditional limiting tree is the size-biased tree with a uniform node, while the root shape and clock laws above do not change. Independence of the ordinary background persists by (3), first truncating the size weight, and then removing the truncation by uniform integrability. Indeed on the good event the terminal circuits and the pointing average can be read from the list.

In particular the price offset $2i$ at the distinguished circuit has asymptotic probabilities, in total variation,
$$
                        \frac{(2i+1)t_i c_n^{2i}}{H(c_n)},
                          \qquad i\ge0,                            \tag{21}
$$
since the numerator is the expected number of nodes at total path size $i$. The two prices have the same offset from their respective root prices. The chance of pointing to the root is thus $1/H(c_n)+o(1)$, tending to $27/64$ in the critical limit, even though all the observed nodes are born at the same time with high probability.

## References

* [A] [A noncomputable rate function][A], §§2–4.
* [C] [Counting the first negative level][C], Theorems 1–3.
* [F] [When a third use is forced][F], Theorem 1.
* [N] [The first negative level law][N], §§1–5.
* [P] [Independent noise of pinched fillings][P], Theorem 1.
* [T] [A third Brownian family and all the mean coefficients][T], Theorem 1 and §§2–5.

[A]: a-noncomputable-rate-function.md
[C]: counting-the-first-negative-level.md
[F]: when-a-third-use-is-forced.md
[N]: the-first-negative-level-law.md
[P]: independent-noise-of-pinched-fillings.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
