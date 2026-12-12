# Exact exponents for the transient of an MDS lift

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 分数正交表的每个局部整数方程都可解，却未必能真正细分，因为整数计数不能是负数。这里确定这个差距能持续到多大的倍率。给定最小公分母、强度、余维，甚至给定倍率在各有关素数处的赋值，最坏临界量级只有常数或 $\exp(\Theta(N^j))$，指数 $j$ 有简单的算术公式。对每个充分大的原阶 $N$，**一张**表就能同时实现所有非平凡档次的下界。构造的关键不是把一个小反例反复并排，而是在 $O(N)$ 个字母上安放长达 $N^j$ 的连锁方程，再把每条方程译成真码必须满足的计数约束。

## 1. Arithmetic strata

Fix $k\ge2$, $t\ge1$, $d=k+t$ and $D\ge1$. A fractional MDS code on $[N]^d$ is a nonnegative array $W=(w_P)$ with total one on every fibre obtained by fixing $k$ letters. Throughout, $D$ is its **least** common denominator. In a lift of factor $H$, each symbol splits into $H$ fine symbols, every fine $k$-tuple on any $k$ positions is covered by exactly one word, and precisely $H^k w_P$ words lie above $P$.

There are two elementary tests for $H$ [L, (1)]:

* **Volume:** $D\mid H^k$.
* **Signed links:** fixing any $u$ letters, $1\le u<k$, one can give the supported words through them integer values, possibly negative, of total $H^{k-u}$ on every $k$-tuple extending the fixed letters.

Call $H$ admissible if it passes both tests. The second test is necessary by fixing a fine letter above each of the $u$ letters and counting lifted words. For a fixed $W$ both tests together suffice for all large $H$ [L, Theorem 1]. The size of the initial exceptional range is the subject here.

For any $H$ passing volume put
$$
 J_0(H)=\max_{p^a\parallel D}\left\lfloor\frac{a-1}{v_p(H)}\right\rfloor,
 \qquad
 J(H)=
 \begin{cases}
 0,& t=1,\ J_0(H)=1,\\
 J_0(H),&\text{otherwise}.
 \end{cases}                                                        \tag{1}
$$
The maximum over the empty set is zero. Equivalently $J_0$ is the largest positive $j$ with $D\nmid H^j$, or zero if none. Thus $0\le J\le k-1$.

**Theorem.** There exist $c,C>0$ and $N_0$, depending only on $k,t,D$, with the following properties.

1. For every $N$ and every such $W$, an admissible factor has a lift whenever
$$
                          \log H\ge C N^{J(H)}.                       \tag{2}
$$
   The enumeration estimate [L, (3)] holds there with uniform constants and positive power saving.
2. For each $N\ge N_0$ a **single** $W_N$ of least denominator $D$ has every volume-compatible factor admissible. Yet there is no lift for **any** such factor with
$$
                  J(H)>0,\qquad \log H<c N^{J(H)}.                   \tag{3}
$$

For example, at $k=4$, $D=16$ and $t\ge2$, factors with $v_2(H)=1$ can have exceptions up to $\exp(\Theta(N^3))$, those with $v_2(H)=2,3$ up to $\exp(\Theta(N))$, while $16\mid H$ gives a uniform threshold. For $t=1$ the middle range instead has a uniform threshold. At $k=2$, $t\ge2$ and $D=4$ this recovers the exponential range of [T] by a different construction.

For the worst admissible exception without stratifying $H$, set
$$
 J_*=\max_{p^a\parallel D}\left\lfloor\frac{a-1}{\lceil a/k\rceil}\right\rfloor
$$
and again replace one by zero if $t=1$. If $J_*>0$ the largest possible exception over arrays of order $N$ is $\exp(\Theta_{k,t,D}(N^{J_*}))$. Indeed one may choose the valuations $v_p(H)=\lceil a/k\rceil$ simultaneously; these choices contain a positive-density arithmetic progression. If $J_*=0$ all exceptions are uniformly bounded. No claim about the first feasible factor is needed.

## 2. The upper bound

In the lower-margin construction of [L, §2], at each rank $u=0,\ldots,k-1$ one prescribes fine counts on $u$ positions close to $H^{k-u}w_P$ for every supported coarse word $P$. If $k-u>J_0(H)$ use this constant exactly. Subsequent levels obey the estimate from [T, §2]: if the maximum error at level $u-1$ is $E_{u-1}$ then we can achieve
$$
 E_u\le (2^u-1) E_{u-1}/H
          +2^u D N^{k-u}D^{\binom{d-u}{k-u}N^{k-u}/2}.              \tag{4}
$$
In fact the signed link test provides some integral table with consistent line sums, the real correction from the flat table costs the first term, and the second bounds rounding in the real kernel using integral minors and products of consecutive differences. Here the link has at most $\binom{d-u}{k-u}N^{k-u}$ rows, of degree at most $D$ each. Thus the errors are bounded by $\exp(O_{k,t,D}(N^{J_0(H)}))$, starting with $E_0=0$. When $J=J_0$ this is at most $H^{1/4}$ under (2) for large enough $C$. The uniform repair and enumeration in [T, §2] apply.

In the exceptional case $t=1$, $J_0=1$ we have $D\mid H^2$. The last links are bipartite, and the balanced layer decomposition of [L, §2] gives error at most one after the constant levels. Apply [L, Theorems 2–3]. This proves part 1.

## 3. A bounded-incidence system

Fix a prime power $p^a\parallel D$ and an integer $j$ with
$$
 1\le j\le k-1,\qquad j+t\ge3,\qquad j\lceil a/k\rceil<a .           \tag{5}
$$
We will construct a component with denominator $p^a$, for use when $jv_p(H)<a$. Put
$$
       r=p^{\lceil a/k\rceil},\qquad \lambda=1+p^a/r,\qquad u=k-j.
$$
In particular $r\ge2$ and $p^a/r\ge2$. Consider a system of equations in nonnegative variables, all having right side one. We also consider solutions at degree $B$, meaning that all right sides are changed to $B$. Signed solutions need not be nonnegative.

For $n\ge1$ take the equations
$$
 \begin{aligned}
  \lambda x_i+y_i&=1,\qquad x_{i+1}+y_i+z=1 &&(0\le i<n),\\
  r z&=1 .
 \end{aligned}                                                       \tag{6}
$$
The positive reference solution is $z=1/r$, $x_i=p^{-a}$ for $0\le i\le n$ and $y_i=1-1/r-p^{-a}$. At degree $r$ a signed integer solution exists: set $z=1$, $x_0=0$ and solve successively. At any degree $B$,
$$
                   x_n-B/p^a=\lambda^n(x_0-B/p^a).
$$
When $p^a\nmid B$, an integral $x_0$ differs from $B/p^a$ by at least $p^{-a}$. Any nonnegative integral solution therefore requires
$$
                               B\ge p^{-a}\lambda^n,                 \tag{7}
$$
since $0\le x_n\le B$.

We shall use systems with equations $\sum_{v\in E} X_v=1$ on sets of distinct variables, and with each variable in one to three equations. First make a separate variable for every occurrence in (6), expanding coefficients as repetitions. Link successive occurrences of the same variable in an arbitrary list by two equations $X+Y=1$, $Y+X'=1$ with a private intermediate variable $Y$. This enforces equality and keeps all incidences bounded as requested. The same works with any even path, one such two-variable equation on each edge. Positive reference values in $(0,1)$ extend by complements, and any signed integral solution extends at its degree. In particular the positive values lie in $p^{-a}\mathbf Z$ and include $p^{-a}$. The number of variables and equations is $O_{d,D}(n)$, and equation sizes are bounded in terms of $D$. All subsequent path insertions preserve these assertions and (7).

## 4. Placing a long system in a short alphabet

Use $u$ distinguished positions, always carrying the same fixed letters, and $j+t$ satellite positions. We claim that for every sufficiently large $M$ we can take
$$
                            n=\lfloor c_0 M^j\rfloor                 \tag{8}
$$
with $c_0>0$ depending only on $d,D$, and, after inserting some even paths, assign each variable $v$ a word $P_v$ in $[M]^d$ and each equation $E$ a $k$-set $B_E$ of positions, so that:

* $B_E$ contains all distinguished positions, and the words of $v\in E$ agree on $B_E$;
* at any one variable all its incident equations have different $B_E$;
* on any specified $k$ letters the number of variables through them is bounded solely in terms of $d,D$.

The assignment of words need not be injective. It suffices for the last condition to bound coincidences on any $j$ satellite positions.

**One satellite letter in the projection ($j=1$).** Use three satellite roles as colours. Give the current equations colour one. For each incidence of a variable in an equation, replace that occurrence by a fresh terminal variable connected to the original variable by an even path of length two. Give the first edge equations at an original variable distinct colours. Give each last edge equation a colour different from one and from the first edge colour on that path. Now incident colours are distinct everywhere. In the satellite position of each colour put a separate common letter on the variables of each equation of that colour. Use private letters for the variables not assigned a letter there and in any extra positions. There are $O_{d,D}(n)$ symbols needed on each axis. Together with the distinguished positions, the chosen colour gives $B_E$. Small enough $c_0$ works.

**At least two satellite letters ($j\ge2$).** Use the first $j+1$ satellite axes. A direction $i$ means the projection onto these axes except $i$, together with all distinguished positions. Give all current equations direction one. As before, each incidence is replaced by an even path to a new terminal variable, which stands in the equation instead of the original variable.

For the original variables choose all $j+1$ entries independently and uniformly in $[M]$. At the terminal variables of an equation use common independent uniform entries in axes $2,\ldots,j+1$ and separate independent uniform entries in axis one. All choices are independent except for the indicated sharing. To connect each original variable to its terminal, replace the entries one at a time by the terminal entries. The first axes used at each original variable are all distinct, possible since $j+1\ge3$. Choose an ordering of the axes starting with the chosen one and ending with an axis different from one. If $j+1$ is odd, replace the first entry initially by a fresh independent uniform entry, then do the second replacement, then return to the first axis to set its final value, and continue in order. The length is now even and successive changed axes are distinct. Use each changed axis as the direction of that edge equation. These replacements specify the intermediate variables. Independent private uniform entries are used in every extra satellite position. The first two conditions follow even if a replacement happens to keep the same symbol.

Every word uses independent random sources in its different satellite positions. Each source occurs in only a bounded number of words, since equations, paths and incidences have bounded size. For each pair of variables with disjoint sets of sources, forbid agreement on any given $j$ satellite axes. Each such event has probability $M^{-j}$ and depends on $O_{d,D}(n)$ other events in the variable-dependency graph. The symmetric local lemma applies by taking $c_0$ small. Thus all variables in any one coincident projection share a source with a fixed member of that class, so their number is bounded. This proves the claim.

## 5. Encoding prescribed equations by local groups

For the final system choose the positive solution $w_v$ and a signed integer solution $h_v$ at degree $r$ as in §3. We first work at a preliminary alphabet size $M'\asymp_{d,D} M$. At each variable site $P_v$ put one **packet** for each incidence $(v,E)$ with $v\in E$. All packets are distinct even at coincident sites. The packet for $(v,E)$ consists of one token per variable $v'\in E$, carrying two numbers $(w_{v'},h_{v'})$. Thus the packet has totals $(1,r)$. Its token for $v$ is called its own token. Choose just one own token at each $v$ as the **central token** of $v$.

Let $m=\binom dk$, $b=m-1$. Choose a sufficiently large prime $q\ne p$ depending only on $d,D$. We first arrange to have $q^t$ packets through every preliminary $k$-tuple. The number already through any one $k$-tuple is bounded by §4. Colour the packets with $q^t$ colours, requiring that packets agreeing on any $k$ positions have different colours. The number of conflicts per packet is bounded, so greedy colouring suffices. For each colour the packet sites form a partial index-one array of strength $k$. Complete it on a common alphabet of order $M'=\lceil C_0 M\rceil$, using a large fixed $C_0$. Each added word supplies one new packet with a single token of values $(1,r)$.

Here and again in §7 we use [K, Definition 1.6 and Theorem 1.7]. To justify this first completion, remove from the complete $d$-partite $k$-graph the $k$-faces of the partial code. These faces are disjoint as edges across the words; the remainder is balanced because each deleted word through any fixed lower tuple removes one extension in each containing projection class. In the common-neighbour condition each request excludes at most $M$ letters per part because all prescribed words lie in the small alphabet. The densities are $1-O(M/M')$ or closer to one. Taking $C_0$ sufficiently large gives typicality at the fixed tolerances and rank of that theorem. A decomposition of the remainder into complete transversal $k$-graphs completes the colour. Different colours are completed independently. Their only purpose is to make the packet count exactly $q^t$.

For each preliminary $k$-tuple on a set $B$, group the tokens through it into $q^t$ groups with totals $(1,r)$, initially just the packets. We modify this grouping **separately at each projection**, without changing the tokens, their weights, or their sites.

For an equation $E$ assigned this tuple (so $B=B_E$), consider the packets $(v,E)$ for all $v\in E$. In each such packet exchange its own token with the central token of $v$ if they are not already the same. The exchange is between identical values at the same site. Now rearrange these $|E|$ packets as follows. Index $E$ cyclically. In group $i$ take from packet $(v,E)$ the token for the variable $i$ steps after $v$, for each $v\in E$. In particular group zero consists **exactly of the central tokens of the equation**. Every new group still has totals $(1,r)$ and every token under consideration appears once. At the given tuple, different equations being processed cannot meet a common variable by the second condition of §4. Thus even the initial exchanges are disjoint across these equations. All other groups retain their totals as well.

Finally label the resulting groups at each tuple bijectively by $\mathbf F_q^t$. This labelling is local, unrelated to the preliminary packet colouring. For a token $\theta$, write $c_B(\theta)$ for the label of its group at the projection of its site on $B$. At any $B$ omitting a distinguished position no regrouping was done at all.

## 6. Linear routing and the counting obstruction

We turn these groups into an actual fractional MDS code. The construction is a variant of [F, §4] in which colours route groups of tokens rather than individual tokens. We also require a rank condition to count inside a fixed link.

Choose $t$-by-$b$ matrices $A_{B,i}$ over $\mathbf F_q$ for every $k$-set $B$ and position $i$, zero for $i\notin B$, with these properties:

1. Deleting block row $B$ and retaining the block columns outside $B$ gives an invertible matrix of order $tb$.
2. Each $A_{B,i}$ for $i\in B$ has rank $t$.

To see existence, give every allowed entry an independent indeterminate. In the square matrix in condition 1, columns lying in $v$ distinct positions have at least
$$
              t\left(m-\binom{d-v}k\right)\ \ge\ vb
$$
neighbouring rows. Indeed the expression in parentheses is concave in integer $v$ from zero to $t$, with endpoint values zero and $m-1$. Hall's theorem gives a nonzero determinant polynomial: each matching gives a different monomial. We also have $b\ge t$, so we may multiply all these determinants by one nonzero $t$-minor polynomial for each requirement in condition 2. The product remains nonzero in every characteristic and its degree depends only on $d$. For $q$ sufficiently large it has a nonvanishing evaluation, by successive univariate interpolation. Take $q$ this large already in §5.

Append an auxiliary label $z_i\in\mathbf F_q^b$ to every preliminary letter. A token $\theta$ emits its two values at every word above its site satisfying
$$
                        \sum_{i\in B} A_{B,i}z_i=c_B(\theta)
                                     \qquad\text{for every }B .       \tag{9}
$$
Add the values in case of coincidences. The first values define a fractional code $W'$ on an alphabet of order $q^b M'$; the second define a signed integer array supported there with every $k$-margin $r$. Indeed given a full $k$-tuple on $B$, its preliminary letters and auxiliary labels select exactly one group by the equation for $B$. For each token in that group there is exactly one choice of all remaining auxiliary labels by condition 1. Conversely every contribution comes this way. The group totals are $(1,r)$.

A word emitted by a central token is emitted by no other token. At a projection belonging to any incident equation, only central tokens of that equation occur in the selected group. At a projection omitting a distinguished position, the group is one original packet, which contains at most one central token. Both kinds of projection exist: every variable has positive degree, $u\ge1$ and $t\ge1$. Each central token does emit words, by choosing labels at an incident projection and then using conditions 2 and 1. Thus $W'$ has least denominator $p^a$.

Now suppose there is a lift of $W'$ by a further factor $H$. At the $u$ distinguished positions fix the preliminary letters of §4, zero auxiliary labels and any one fine index at each. Let $m_v$ count the lifted words through these fixed data whose preliminary and auxiliary word is emitted by the central token of $v$.

For an equation $E$ take its assigned projection $B_E$ and the common preliminary tuple of its participants. Among the fine tuples extending the distinguished data on this projection, select those for which (9) at $B_E$ selects the group of central tokens for $E$. There are exactly
$$
                                B'=q^{bj-t}H^j                        \tag{10}
$$
such tuples. Indeed $j\ge1$, so one free auxiliary block already maps onto $\mathbf F_q^t$ by condition 2, and the $j$ new fine indices are arbitrary. Each tuple must be covered once. Its covering word is emitted at the preliminary and auxiliary levels by a unique central token of $E$, and conversely every word counted in the corresponding $m_v$ covers such a tuple. Consequently
$$
                             \sum_{v\in E}m_v=B'
                                   \qquad\text{for every }E.
$$
The variables here are common to all equations: they count whole central-token contributions, not a chosen representative at one projection. If $jv_p(H)<a$ then $p^a\nmid B'$ since $p\ne q$. Applying (7) gives
$$
                         j\log H\ \ge\ n\log\lambda
                                       -a\log p-(bj-t)\log q .       \tag{11}
$$
The same obstruction is valid if the component is inside a larger array and every $k$-tuple entirely in the component is already saturated by it. In that case, restrict an alleged lift to words above the component: all these fine tuples are still covered exactly once and every component count is preserved.

## 7. One array for all strata

Use one component from §§3–6 for each pair $(p^a,j)$ in (5). All constants are fixed once $d,D$ are fixed. Include one further, bounded-size component to ensure least denominator exactly $D$, even when (5) is empty. For this, take a field of order at least $\max(d,D)$ and evaluate all polynomials of degree less than $k$ at $d$ distinct field elements. The resulting ordinary strength-$k$ array has $D$ disjoint translates by shifting its last coordinate by $D$ different elements: agreement on the other $d-1\ge k$ positions forces the original polynomials equal. Use weight $1/D$ on each translate. This component admits a supported integral array of index one by retaining just one translate.

Allocate all components disjoint alphabets inside $[N]$, with a separate interval of the same size in each position for a component. Choose $M=\lfloor c_1 N\rfloor$ for each nonconstant component, where $c_1>0$ is sufficiently small, so the sum of all component orders is a sufficiently small fixed fraction of $N$. We can fill the remaining $k$-faces by ordinary words with weight one. Indeed delete from the complete partite $k$-graph **all** the $k$-faces internal to each component. This is balanced: through a fixed nonempty lower tuple internal to a component of order $s$, the number removed on each extending $k$-set is $s$ raised to the number of extra positions; for a mixed tuple it is zero, and for the empty tuple it is the sum of the $k$-th powers. Each common-neighbour request loses at most the sum of the component orders, so [K, Theorem 1.7] applies just as in §5. Every added word avoids all the deleted faces. This defines $W_N$.

All weights have denominator dividing $D$ and the bounded component attains $D$. Set
$$
                         R=\prod_{p^a\parallel D}p^{\lceil a/k\rceil}.
$$
There is a signed integral array of index $R$ on this support: scale each component's signed array to that index, using $r\mid R$ in §6, and give every added word the value $R$. If $D\mid H^k$, then $R\mid H$. Restrict the signed array at any $v$ prescribed letters, $1\le v<k$, and multiply by $H^{k-v}/R$. This proves all the signed link tests.

Finally if $J(H)>0$, choose $p^a$ achieving (1) and take $j=J(H)$. Then $j+t\ge3$ by the exception in (1), and $j\lceil a/k\rceil\le jv_p(H)<a$, so the corresponding component is present. Its parameter $n$ in (8) is at least a fixed positive multiple of $N^j$. Equation (11) rules out (3) with a uniform sufficiently small $c$, since the list of components is finite. This completes the proof.

## References and dependencies

* [L] [The divisibility spectrum of exact lifts of fractional MDS codes](lift-spectrum.md), especially §§1–4.
* [T] [Exponential transients in exact lifts of fractional MDS codes](lift-transient.md), §2.
* [F] [Fractional MDS embeddings and exact lifts of rational distributions](fractional-mds-lifts.md), §4.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900#page=4), Definition 1.6 and Theorem 1.7, pp. 4–5.
