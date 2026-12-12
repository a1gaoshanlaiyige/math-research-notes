# Sweeping the edge-injective filling window
## The worst delay over a continuum of times and its location

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在某一固定时刻，所有三角圈同时填好的风险线是 $3\log n$。如果在一整段时间里反复追问同一件事，风险线还要抬高多少？以临界点右侧的距离为时间坐标，在两个固定正数间需要再加 $2\log\log n$；从 $n$ 的一个小负幂扫到常数时则是 $3\log\log n$。最坏时刻出现在哪里也有精确分布。这里允许填盘的顶点重名，但不允许两条边重名。所得延迟不是任意连续填充的下界。

## 1. Results and coordinate conventions

Assign independent uniform birth times in $[0,1]$ to all triangles on $[n]$, keeping the complete graph throughout. Use the notation of [M, Theorem 1][M]:
$$
 L=\log n,\quad \rho=27/256,\quad c_*=\sqrt\rho,\quad
 B=(295/729)c_*,\quad w>0,\quad
 p(w)=c_* n^{-1/2}\exp\big((B+w)/(2\sqrt n)\big).
$$
At this face density let $K_T(w)$ be the minimum number of interior vertices of a filling of a specified three-cycle $T$, or infinity if none exists. The source must be a simplicially triangulated disc. All its edges must map to distinct nonloop edges, and each face to a triangle already present. Vertices may coincide in the image; we count positions, not names. We fix one ordering of each outside circuit, so that $T$ ranges over $\binom n3$ triples. A present face has cost zero. Set
$$
 \theta=27/64,\qquad \kappa=37/64,\qquad
 b_k=\rho^k\frac{6(4k+1)!}{k!(3k+3)!},\qquad
 \Psi_w(K)=\theta p(w)\sum_{k=0}^K b_k e^{wk/\sqrt n}.
 \tag{1}
$$
Use $\Psi_w(\infty)=\infty$. This coordinate incorporates the local replacement cost and a deterministic count of rooted shapes. The factorial formula before multiplication by $\rho^k$ is [Tutte's count as given by Luria–Peled, Theorem 2.1][LP] divided by $k!$.

For a sufficiently small absolute $\eta>0$ consider any deterministic interval
$$
 n^{-\eta}\le w_-\le w\le w_+\le C,\qquad L^2\log(w_+/w_-)\longrightarrow\infty ,
$$
where $C$ is fixed. Define
$$
 z_n(v)=\tfrac54 L+\tfrac32\log(1/v),\quad
 r(w)=3L\int_{w_-}^{w}z_n(v)\,\frac{dv}{v},\qquad R=r(w_+).
 \tag{2}
$$
In particular $R\to\infty$ and $R=O_C(L^3)$. For each $T$ put
$$
 Y_T=\sup_{w_-\le w\le w_+}\Psi_w(K_T(w))-3L-\log R .
$$
Record the location $U_T=r(w)/R$ at any measurable choice within $1/n$ of this supremum, using an infinite value if appropriate. This convention avoids a left-limit ambiguity at triangle births.

**Theorem 1.** On $[0,1]\times\mathbb R$, with convergence tested above every fixed height, we have
$$
 \sum_T\delta_{(U_T,Y_T)}
       \quad\Longrightarrow\quad
 {\rm PPP}\!\left(\frac{e^{-\kappa}}6\,du\,e^{-y}dy\right).
 \tag{3}
$$
The probability of any infinite height tends to zero. In particular the largest of the $Y_T$ has limiting distribution function
$$
                  \exp\{-e^{-\kappa-y}/6\},
$$
and its location converges to an independent uniform variable in the clock (2).

For $w_-,w_+$ fixed positive and distinct, $R\sim(15/4)L^2\log(w_+/w_-)$. For $w_-=n^{-\eta}$ and $w_+$ fixed positive,
$$
                    R\sim \big(15\eta/4+9\eta^2/4\big)L^3 .
$$
In contrast, [M] at just one $w$ gives the same maximum law with **no** $\log R$ shift. The clock counts time on the scale over which the most delayed circuits persist. We do not assume that consecutive inspections of a circuit are independent.

The main input below is a relative probability estimate uniform in the spacing of a fixed number of inspections. We give it also with arbitrary deadlines by labelled root; this formulation allows one to inspect a part of a filling rather than merely its outside size. The overlap analysis is based on [M, §§4–8][M], not on independence of unlabelled shapes.

## 2. Mixed deadlines

Fix a bounded number of distinct circuits, not necessarily vertex-disjoint, and a bounded set $W_0$ of names containing their vertices. At a circuit use a nonempty finite list of probes $(w_i,K_i)$ with
$$
 n^{-\eta}\le w_i\le C,\qquad
                  c\le\Psi_{w_i}(K_i)\le C_1 L                       \tag{4}
$$
for fixed $c>0,C_1<\infty$. A probe asks for a diagram of size at most $K_i$ present at $p_i=p(w_i)$. All list lengths are bounded independently of $n$. Put $K=\max K_i$, $K_-=\min K_i$, taking extrema across the entire system. Write $p_-,p_+$ for the smallest and largest deadlines among the probes. By [M, (2)–(4)][M] we have
$$
 \sqrt n\le K_-\le K\le n^{1/2+2\eta},\qquad
 w_i K_i/\sqrt n=z_n(w_i)+O_{c,C,C_1}(\log L).
 \tag{5}
$$
The integral estimate there uses only that the lower bound in (4) is positive, not that it equals one. We take $\eta$ no larger than the one in [M], with the same auxiliary exponents there.

A proper cell is the subdisc cut off away from the outside by a three-cycle other than the outside circuit. Contract maximal positive-size such cells to faces. The remaining disc, with its vertex names and boundary, is the **labelled root**. The contracted fillings of its faces, including size zero, are its decorations. These definitions and their invariance under replacing a positive proper cell by a cheaper filling are from [D, §3][D]. Throughout this section $\mathcal P$ consists of positive-size edge-injective diagrams with all proper cells of size at most $K^{4/5}$ and with interior names off $W_0$. Use the same cutoff for every probe.

For each labelled root $G$ we may separately choose any sublist of the probes at its circuit, including the empty sublist. For a disc $D$ in this group of size $k\le K$, its deadline $p_D$ is the largest $p_i$ on the sublist with $K_i\ge k$. If none applies omit the disc. In particular the deadline cannot decrease on reducing size in the group. Define
$$
 W_G=\sum_{D\in\mathcal P:\ {\rm root}(D)=G}
                  p_D^{2k+1}e^{-Bk/\sqrt n},\qquad
 W=\sum_G W_G .                                                        \tag{6}
$$
All sums involving deadlines omit ineligible terms.

An embedded primitive frame of size $i$ is a disc of that size with a triangle removed, with distinct names, and no three-cycle separating the removed triangle from the exterior triangle after capping. The two triangles themselves do not count as separating. A frame requires its remaining $2i$ faces. Let $r_i$ denote the number of primitive frame shapes at a fixed ordered circuit and $\kappa_j=\sum_{i=1}^j r_i\rho^i$. Then $\kappa_j\uparrow\kappa$ by [D, (7)][D].

**Proposition 2.** Use any sublists as above. On any subset of $h$ of the prescribed circuits additionally forbid all embedded primitive frames of sizes $1,\ldots,j$ with interior names off $W_0$, by deadlines anywhere in $[p_-,p_+]$, for fixed $j$. The probability that no eligible disc in $\mathcal P$ occurs by its deadline and no such frame occurs is
$$
                        \exp(-W-h\kappa_j+o(1)).                       \tag{7}
$$
Errors in the exponent are uniform for the data just specified. We have $W=O(L)$ and $\max_G W_G=O(L/n)$. When all sublists are full, set
$$
 P_T=\theta\sum_{k\ge0} b_k
             \max_{i\text{ at }T:\ K_i\ge k}
                        \{p_i e^{w_i k/\sqrt n}\},                    \tag{8}
$$
taking an empty maximum to be zero. Then $W=\sum_T P_T+o(1)$.

**Corollary 3.** If all the $P_T$ tend to infinity, the probability of **no** filling at any of the probes, without the restrictions of $\mathcal P$, is
$$
                     \exp\left\{-\sum_T(P_T+\kappa)+o(1)\right\}.       \tag{9}
$$
Uniformity in (9) requires a uniform lower bound tending to infinity on $\min_T P_T$.


## 3. Screening the union of the probes

We prove (7). To avoid confusion, $R$ in (2) plays no role in this section. All the single- and double-disc estimates quoted here use the fixed exponents $a,\eta=a/100$ and $J=\lceil n^a\rceil$ of [M, §2][M]; shrinking them together is harmless.

### 3.1. First occurrences and the lower bound

At size $k$ the unrestricted count of shape-name samples is $a_k n^k$ for $a_k=b_k\rho^{-k}$. Its weight after the discount in (6) at probe $i$ is
$$
                a_k n^k p_i^{2k+1}e^{-Bk/\sqrt n}
                           =p_i b_k e^{w_i k/\sqrt n}.
$$
Consequently $W=O(L)$ even summing over all probes separately. To bound the largest possible $W_G$, first give all groups the full lists. A root of positive size uses some interior name off $W_0$, and relabelling fixing $W_0$ gives at least $n-|W_0|$ roots with the same weight. The ordered exterior has trivial pointwise shape stabilizer, by propagation through the triangles. This also bounds the supremum over sublists for each group. In fact
$$
            \max_G\sup W_G=O(L/n),\qquad \sum_G\sup W_G=O(L).
 \tag{10}
$$

Only sizes $k\ge K_-/2$ contribute nonnegligible discounted weight, by [M, (4)][M] applied separately at every probe. In this range the proportion of valid samples in $\mathcal P$ is $\theta+O(n^{-b_0})$ for some $b_0>0$. The same holds on imposing the good first-disc conditions of [M, §5][M], with $K$ the common maximum budget. Indeed $K^{4/5}=o(K_-)$; the balanced shape proportion at $k$ is $\theta+O(k^{-1/2})$, and the expected number of proper cells of sizes between $K^{4/5}$ and $k/2$ is $O(kK^{-6/5})$. The four-cycle tails there only improve on increasing the cutoffs to $10K^{4/5}$ and $K^{1/10}$; the bounds on repeated names use $K^2/n\le n^{4\eta}$. This proves the full-list statement after (8). For arbitrary sublists the whole discarded mass is still $o(1)$ by domination, whether or not a chosen sublist distinguishes atypical roots.

For each group bound the probability of seeing at least one eligible disc by charging its first success in the [M, §2][M] order: size first, then total internal cost for rationally independent costs on the names, then deterministic tie breaking. The success event for a disc here includes its own deadline. A positive proper cell of size at most $J$ may be replaced by any cheaper embedded disc using fresh interior names off both the diagram and $W_0$. This includes the bare triangle. The replacement is earlier in the same group, has at least the old deadline, and stays in $\mathcal P$. Every such test at the **common** time $p_-$ must fail for a first success.

By [M, Lemma 2][M] at $p_-$, outside samples with exceptional replacement score this costs a conditional factor
$$
                   \exp\{-Bk/\sqrt n+O(n^{-a/2})\}.                   \tag{11}
$$
Conditional on occurrence by the disc's own deadline the other triangle times are still independent uniforms. The score estimates from [M] apply with $K$ as upper cutoff here: their proof uses only $K\le n^{1/2+2\eta}$ and bounded $B+w$, not the value of $\Psi$ at the upper cutoff. For $k\ge n^{1/8}$ the exceptional raw fraction at most $\exp(-k n^{-6a})$ absorbs even the total raw factor $\exp(O_C(n^{2\eta}))$; below that size the whole raw sum is $O(p_+)$. Thus group probabilities sum to at most $W+o(1)$ and each is $O(L/n)$ up to the errors for small sizes. In particular the maximum times the sum tends to zero. The extra individual frame probabilities sum to $h\kappa_j+o(1)$, each $O_j(1/n)$. All the avoidances are positively correlated by Harris in the uniform birth variables. Their product gives the lower bound in (7).

### 3.2. The earlier-neighbour bound with several clocks

For the upper bound order the individual diagrams as above after the fixed-size frames, and write $A_D$ for occurrence by the stated deadline. Neighbours share a required triangle. The product bound [M, (9)][M] reads
$$
 \Pr(\text{avoid all})\le
 \exp\left(-\sum_D\Pr(A_D)\Pr(\text{avoid earlier neighbours}\mid A_D)\right).
 \tag{12}
$$
Indeed given $A_D$ we still have product measure, with the required triangle times truncated to their intervals; earlier nonneighbours jointly have their unconditional law. This proves (12) by Harris and the conditional probability product rule.

Take a good first diagram $D_1$ as in §3.1. Any test on $D_1$ there completed by $p_+$ gives an earlier occurrence if it keeps the deadline; in particular all tests completed by $p_{D_1}$ do so. For a **lower** bound on avoidance in (12) use $U_1$, failure of all the fresh tests by $p_+$. This has the price (11), now by [M, Lemma 2][M] at $p_+$. We claim
$$
 \Pr(U_1,\ \text{some earlier diagram neighbour}\mid A_{D_1})
                                 \le n^{-b_1}e^{-Bk_1/\sqrt n}
 \tag{13}
$$
for an absolute $b_1>0$. It suffices here to bound the left side with test failures only by $p_-$.

Choose $D_2$ earliest among the occurring earlier diagram neighbours. Thus $k_2\le k_1$ regardless of either deadline. Every cheaper test confined to a nonshared white piece of $D_2$ and fresh off $D_2,W_0$ must fail by $p_-$: all shared triangles persist, the diagram stays in its own group and the deadline does not decrease. We specify the changes to [M, §§5.1–7][M] in detail because simply inserting the larger of the two densities in the entire overlap calculation would lose the discount.

Colour shared faces red, including both caps as red for the same circuit, both white otherwise. Use the interface notation of [M], writing $R'$ for its defect $R$, $t'$ for its marking defect $t$, $h_0$ for unmarked triangular components, $b$ for interface length, and $o_2$ for the total internal white positions on side two. Conditional on $A_{D_1}$ the probability of $A_{D_2}$ is **at most**
$$
                         p_i^{2k_2+1-s}
$$
where $s$ is the number of shared required faces and $p_i=p_{D_2}$. We suppressed the conditional probabilities for the shared faces, which are at most one. In particular $k_2\le K_i$. Sum separately over the bounded number of choices for $i$, enlarging each count after this restriction. All shape and naming bounds [M, (12)–(16)][M] are unchanged with $K$ the common maximum. In the crude bound (15) there one may use $p_+$; the factors $K/\sqrt n\le n^{2\eta}$ and $\exp(O_C(n^{2\eta}))$ suffice. Retain $R'+t',h_0\le n^{4\eta}$ and the shape and naming conditions of [M, §6.1][M], with superpolynomial relative error. In particular $b=O(n^{4\eta})$.

In [M, §6.2][M] the first tests use internal names fresh also off $D_2$. **Discard** first bare tests whose triangle is required by $D_2$, rather than supposing these triangles already present by the earlier time. They must be white faces there: they are not required by $D_1$. Each touches a mixed position, a free position that hit a first name, or one of the at most three fixed cap names. Thus at most
$$
                          O((b+n^{7\eta}+3)n^a)
$$
are lost by the degree restriction on the split, coned pieces and the bound on free hits. No two first cells use the same boundary triple. The loss in price is $o(1)$. For the second tests make exactly the exclusions of [M, §6.2][M], keeping scored cells away from the cones, rims and possible cap, and with boundary off the first names and $W_0$. All retained tests on both sides now use only unexposed triangles. Conditional on both occurrences the joint required avoidance still costs at most
$$
                   \exp\{-B(k_1+o_2)/\sqrt n+o(1)\}
$$
by the two-list estimate at $p_-$. Hence after division by $e^{-Bk_1/\sqrt n}$ the tilt is bounded by $e^{w_i o_2/\sqrt n+o(1)}$, as $2k_2+1-s=2o_2+O(1+b+R')$. In place of [M, (19)][M] use
$$
 \sum_{o=0}^{K_i}(o+1)^{-5/2} e^{w_i o/\sqrt n}=O_{C_1}(\sqrt n L).
 \tag{14}
$$
Indeed $o_2\le k_2$ for the same circuit, and on different circuits one may harmlessly allow up to $K_i+3$ in (14), since there are at most three extra cap positions. The bound follows from (1), (4), increasing by at most a bounded factor for these extra terms.

One further change concerns the third list of paired triangular components in [M, §6.3][M]. Suppose $z'$ pairs of white discs have both sizes at most $J$ and are unmarked there. When the interior names are clean as in that argument, one side supplies a cheaper replacement for the other. It is forbidden if all its faces are present by $p_-$. A pair in which some white face on either side is **later** than $p_-$ has conditional probability at most
$$
                (4J+2)(1-p_-/p_+)=O_C(J/\sqrt n).
$$
These bounds multiply for designated pairs: the white discs use disjoint sets of required triangles, even between sides. The delay events are independent of the retained tests on unexposed triangles. If at least half the pairs are delayed this gives a factor at most $2^{z'} O_C(J/\sqrt n)^{z'/2}$. Otherwise at least half the pairs must witness naming exceptions. At least $\lceil z'/4\rceil$ free positions must account for them, since each position accounts for at most two. As in [M, §6.3][M], the sum of deterministic conditional bounds in sequential exposure of names is at most
$$
           z'J(K+3+J)/n+o_2z'J/n\le n^{-1/2+O(a)} .
$$
This gives a fractional counting saving at most $(n^{-1/2+O(a)})^{\lceil z'/4\rceil}$ for those assignments, usable with the uniform test avoidance bound. Together these two possibilities allow $n^{-z'/10}$ in place of $n^{-z'/6}$ for $z'>0$.

Thus [M, (20)][M] retains its $1+O(n^{-a/3})$ bound, with no extra constant in the term for the empty list. The small-defect deductions of [M, §7][M] are unchanged. In particular for $R'=t'=0$ on one circuit only the nonempty list terms are used. In the single-quadrilateral or single-merger case the small-side argument still compares $o_2$ to $o_1$ using $k_2\le k_1$, not an assumed ordering of the deadlines. If the small sides instead sum mod two to red, the cap-side saving $K^{-9/10}$ still pays (14), since $K\ge\sqrt n$. These are the only uses of a close comparison of the two sizes in those deductions. This proves (13).

The bounded frames cost $o(1)$ in joint sums for distinct overlapping frames as in [M, §7][M], using $p_+$ for both. Conditional on $A_{D_1}$ an earlier neighbouring frame has probability in total at most $n^{-1/2+o(1)}$ by that same section: again use $p_+$ on unshared faces. An entirely contained frame is excluded by $k_1\ge K_-/2\gg K^{4/5}$ and link recovery. Harris permits multiplying this cost by $\Pr(U_1\mid A_{D_1})$. In (12), (11) and (13) now give a lower bound $W+h\kappa_j-o(1)$ on the hazard sum, proving Proposition 2. $\square$

**Randomized sublists.** If the choice of the sublist is independent for each labelled root and independent of the triangles, the same formula (7) holds after averaging, with $W$ replaced by $\sum_G\mathbb E W_G$. In fact by (10) the sum of the squared upper bounds on the $W_G$ is $O(L^2/n)$, so independence and Taylor expansion give the assertion with an additive $o(1)$ in the exponent.

## 4. Removing the cutoff on proper cells

To prove Corollary 3, first use at each $T$ the class $\mathcal C$ of [M, §4][M] with the full probe deadlines. The interior names need no longer avoid $W_0$ and the decoration sizes $j'$ need only satisfy
$$
                         k-j'\ge N_0=\lceil n^{1/10}\rceil .
$$
As there, a group minimum must reject every test at $p_-$ staying in this class. For $k>3N_0$ only $O(N_0+J)$ positive cells need be excluded from testing: if some decoration would violate the inequality on reducing a different one by at most $J$, that large decoration is unique and has complement of size $O(N_0+J)$. The lost price is $O(p_+(N_0+J))$. At sizes $k\ge K_-/2$ the proportion of allowed shapes is at most $\theta+O(N_0^{-1/2})$. Thus group probabilities sum at most to $P_T+o(1)$ by the same comparison with (11), with smaller sizes handled as in §3.1. The largest group probability is $O(L/n)$ by relabelling off $T$ (a positive edge-injective root needs a name other than the exterior three). All diagrams of size through $2N_0$ have total raw cost $O(p_+)$. Any further eligible diagram outside $\mathcal C$ exhibits a primitive frame of size $i<N_0$, now possibly with repeated vertex names, but still with distinct required faces. At $p_+$ the total cost of these individual frame events is at most
$$
                 \sum_{1\le i<N_0}r_i\rho^i e^{(B+w_+)i/\sqrt n}
                      \le\kappa+o(1)
$$
when $w_+$ denotes here the largest $w_i$, and the largest cost tends to zero. Harris gives the lower bound in (9).

For the upper bound use first (7) with the full lists at all circuits, forbidding the fixed embedded frames through size $j$ by $p_-$. If instead such a frame occurs at $T$, its hole is a new circuit containing at least one fresh name. Add its names to $W_0$. On the event in question no member of the newly restricted class $\mathcal P$ can meet the full probes at the old circuits, nor the probes of $T$ with budgets decreased by $j$ at the new circuit: the latter would glue into the frame. The new circuit brings another price $P_T+o(1)$ in (8), since each decrement is bounded and the last $j$ summands cost $O_{j,C_1,C}(L/\sqrt n)$. Use (7) without frames at these circuits and Harris to bound the joint probability of avoidance and occurrence of the indicated frame by the product. The summed frame cost is bounded. Thus the upper bound, writing $m$ for the number of circuits, is
$$
 e^{-\sum_TP_T-m\kappa_j+o(1)}
              +O_{j,m}(e^{-\sum_TP_T-\min_T P_T+o(1)}).
$$
Let $n$ tend to infinity, then $j$ to infinity. This proves (9). $\square$

## 5. Persistence in the clock

Write $w(r)$ for the inverse in (2). For $y$ bounded define
$$
 V(y)=3L+\log R+y,\qquad
 k(r,y)=\max\{k:\Psi_{w(r)}(k)\le V(y)\}.
$$
This budget exists for large $n$, is nonincreasing in $r$, and has price $V(y)+O_C(L/\sqrt n)$ by the step estimate following [M, (3)][M]. The event
$$
           A_T(r,y)=\{K_T(w(r))>k(r,y)\}
$$
is precisely the strict exceedance of the specified height. We will compute intersections by (9). The following estimates concern prices on **one** circuit. They hold uniformly in the indicated parameters for each bounded height range.

**Lemma 4.** For $0\le r_1\le r_2\le R$, $h=r_2-r_1$, the price (8) for the two probes at common height $y$ is at least
$$
                         V(y)+c_2\min(h,L)-o(1)                       \tag{15}
$$
for some $c_2>0$. If $h$ is bounded, the price is $V(y)+h+o(1)$, also on inserting any bounded number of probes in between at the same height. At possibly distinct heights the lower estimate applies with the **smaller** of the two heights.

**Proof.** Write $w_i=w(r_i)$, $k_i=k(r_i,y)$. Since $k_1\ge k_2$ and $w_1\le w_2$ the exact price is
$$
 \Psi_{w_1}(k_1)+\Psi_{w_2}(k_2)-\Psi_{w_1}(k_2).
 \tag{16}
$$
At $w_2$ the mass through $k_2/2$ is $o(1)$; on larger indices the summand ratio, earlier over later, is at most $\exp(-(1-w_1/w_2)w_2 k_2/(2\sqrt n))$. By (2), (5), the exponent in absolute value is at least a constant times $\min(h/L,L)$, since $z_n\asymp L$. This proves (15) and monotonicity in the cutoff proves the assertion for distinct heights.

For bounded $h$ consider either fixed $k_i$ throughout the interval. We have
$$
       \frac{d}{dr}\Psi_{w(r)}(k_i)=1+o(1).                           \tag{17}
$$
Indeed the logarithmic derivative with respect to $\log w$ is $w/(2\sqrt n)$ plus the weighted mean of $wk/\sqrt n$ in (1). At the endpoint $r_i$ that mean is $(1+o(1))z_n(w_i)$: the initial fraction $k\le(1-\varepsilon)k_i$ has negligible mass for each fixed $\varepsilon>0$, by the same integral estimate as in (5). Across bounded $h$ each weight changes by a factor $1+O(1/L)$, and $w$ by a factor $1+O(L^{-2})$. Division by $3L z_n(w)$ gives (17) since the price is $(3+o(1))L$. Now (16) gives the stated asymptotic and all intermediate probes add at most the difference up to $\Psi_{w_2}(k_1)=V(y)+h+o(1)$. $\square$

## 6. Counting starts on a grid

Partition $[0,1]$ into a fixed number of consecutive intervals of positive lengths, half-open except at the right endpoint of the last. Multiply by $R$ to obtain intervals in clock units. In each take the grid starting at its left endpoint with step $\delta>0$ fixed, using the points belonging to that interval. For each $T$ and each interval $I$ write $Z_{T,I}$ for the maximum height on its grid, with centering $3L+\log R$. We first show that the point processes of these heights, one per interval, converge jointly to independent Poisson processes with respective intensity measures
$$
         |I|\frac{e^{-\kappa}}6
                   \frac{1-e^{-\delta}}{\delta} e^{-y}dy,             \tag{18}
$$
where $|I|$ is the length before multiplication by $R$.

A start at threshold $y$ is $A_T(r,y)$ at a grid point with no exceedance at the previous point of the interval; at the first point impose no previous test. For any fixed $m$ assignments of intervals and bounded thresholds $y_i$, count ordered tuples of starts using **distinct circuits**. For any such choice of circuits and grid points the joint probability is
$$
              (1+o(1))\prod_{i=1}^m e^{-V(y_i)-\kappa}
                                          (1-e^{-\delta})^{e_i},
 \tag{19}
$$
where $e_i=0$ at the first point and $1$ otherwise. Indeed expand the previous-point exclusions by inclusion-exclusion. For each circuit use (16) and (17), and combine the resulting prices by (9). Uniformity also covers intersecting circuits. Since $\delta$ is fixed the cancellation causes no loss. Summing (19), using $(\binom n3)_m$ ordered circuit choices, gives the product of the tails of (18).

We give the multiplicity bounds needed to pass to maxima. In a product of start counts, allow repetitions of a circuit, with the proviso that within any one interval for the same circuit all its starts must have the same threshold and be at distinct indices. Suppose a circuit has at least two such slots in the product (in one or several intervals). Order grid points by their order in the concatenated lists. If the span of the assigned indices for that circuit is $d$, the clock span is at least $(d-b)\delta$, where $b$ is the number of intervals. For this circuit use only the two endpoint exceedances and (15), with threshold the smaller one. Its factor in the joint probability bound from (9) is at most
$$
         O\left(n^{-3}R^{-1}\exp\{-c_3\min(d\delta,L)\}\right),
 \tag{20}
$$
with constants allowed to depend on fixed $\delta,b,m$ and the heights. A single slot has the same bound with $d=0$. For given span the number of choices of positions is $O(R(1+d)^m)$ per circuit. Thus each circuit, including choice of its names, costs $O(1)$ in total. Spans greater than $D$ have contribution tending to zero on taking $n\to\infty$ then $D\to\infty$: the cutoff tail in (20) has only polynomially many indices in $L$.

For bounded spans crossing a partition point, the first index has only $O_D(1)$ choices, giving $o(1)$ in total. For bounded spans in one interval consider two starts there. Consecutive starts are impossible. Otherwise the two exceedances are necessary but the grid predecessor of the second must not be an exceedance. By Lemma 4 inserting that intermediate point costs $o(1)$ in the exponent. Subtract the joint probability with this point included from the one without, retaining the required endpoint exceedances on each other circuit. These probabilities agree to relative $o(1)$ by (9), so the contribution is again negligible. This comparison is needed only after all spans have been bounded by $D$. We have proved that products involving a repeated circuit under the stated proviso contribute $o(1)$.

In particular for distinct circuits in (19) we may count a threshold exceedance of $Z_{T,I}$ once instead of once per start. The excess of the product of the numbers of starts over the product of their nonemptiness indicators is bounded by a sum in which one start count is replaced by its second falling factorial. This is just the repeated-slot estimate above. For rectangles $I\times(y,y']$ take differences of these distinct-circuit tail sums at $y,y'$, allowing $y'=\infty$ by omitting that term. In joint factorial moments for disjoint height bins on each interval, the only remaining repetitions can be across different intervals, and are negligible by the same bound at the lower thresholds. This proves (18) by factorial moments, including first moments of the upper tails.

## 7. Between grid points

Let $Z^*_{T,I}$ be the continuum supremum on an interval with the same centering. A strict exceedance at any time forces a grid exceedance at the preceding point with threshold lowered by $2\delta$, for large $n$. Indeed if the grid budget for $y-2\delta$ had sufficed at that point it would still suffice later, and its price would have risen by at most $\delta+o(1)$ by (17). This argument uses no regularity of the jumps of $K_T$. Thus
$$
      \{Z_{T,I}>y\}\subseteq\{Z^*_{T,I}>y\}
                           \subseteq\{Z_{T,I}>y-2\delta\}.
$$
For any fixed list of thresholds the expected discrepancy of the grid and continuum counts is $O(\delta)$ in the limit by the first moments of (18). Letting $\delta\downarrow0$ gives the independent Poisson limits on the intervals with the factor $(1-e^{-\delta})/\delta$ replaced by one.

At any fixed common lower threshold the probability that one circuit exceeds it on two partition intervals is $o(1)$ by the lowered-grid bound. Consequently replacing the interval maxima by just the global maximum per circuit and using the stated approximate location changes none of these counts with probability tending to one: apply the no-double-interval conclusion a unit below the lowest threshold. This works for every fixed finite partition. The upper tails are tight by the first-moment bound, which also rules out infinite heights with probability tending to one. Rectangle counts now give (3) above each fixed threshold. The assertion on the highest point follows from the almost sure uniqueness and product intensity of the limiting process. $\square$

## References

* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.
* [D] [The fine window for triangular discs][D].
* [M] [The last triangle to obtain an edge-injective disc of bounded size][M].

[LP]: https://arxiv.org/pdf/1806.03351#page=3
[D]: triangular-disc-poisson-window.md
[M]: edge-injective-extreme-window.md
