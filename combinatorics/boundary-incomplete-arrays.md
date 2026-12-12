# The boundary order for incomplete orthogonal arrays

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 从指数一、强度 $k$、列数 $k+t$ 的正交表里挖去一个阶 $s$ 的完整子表，外表的最小可能阶是 $(t+1)s$。在这个边界上并非总能补全。固定 $k,t$ 且 $s$ 充分大时，恰好要让 $s$ 被 $t$ 的每个不超过 $k-1$ 的素因子整除。例如强度三、五列时，阶 $s$ 的完整子表能嵌在阶 $3s$ 的表里，当且仅当 $s$ 为偶数。关键障碍来自固定两个新字母后的一层整系数设计。充分性用 Keevash 的向量分解定理；关于任意**部分**旧表，不从这个结论推出临界阶可行。

## 1. A sharp divisibility test

Fix $d=k+t$ with $k\ge2$, $t\ge1$. In each of $d$ positions designate $s$ old letters out of $N>s$. An **incomplete array** here is a set of words whose projection on each $k$ positions covers each tuple exactly once except the all-old tuples, which it misses entirely. The alphabets and positions are labelled. If an index-one orthogonal array of strength $k$ on the old alphabets is given, adjoining it gives an ordinary such array of order $N$; conversely, removing it leaves precisely this problem.

The classical lower bound is $N\ge(t+1)s$; see [M]. To see it directly, fix old values in $k-2$ positions. In the remaining $t+2$ positions the section has $N^2-s^2$ words. Each contains at most one old letter, and counting the occurrences of old letters gives $(t+2)s(N-s)\le N^2-s^2$.

**Theorem 1.** At $N=(t+1)s$, a necessary condition is
$$
                     \prod_{\substack{p\mid t,\ p\ {\rm prime}\\p\le k-1}}p
                       \ \mid\ s.                                    \tag{1}
$$
For all sufficiently large $s$ depending only on $d,k$, it is sufficient. Thus for such $s$, (1) also characterizes when a **full** order-$s$ array of this strength and length can be embedded at the boundary order. The choice of the full array is immaterial. Full arrays themselves exist for every sufficiently large order by [K, Theorem 1.7] on the complete partite $k$-graph.

For $k=2$, there is no divisibility restriction. For $t=1$ there is a direct parity construction. The main case is $k\ge3$, $t\ge2$. The proof gives a robustness statement for the remaining, allowable types of words (Theorem 2). We use the decomposition theorem of Keevash [K, Theorem 3.1] rather than inferring integral existence from fractional feasibility.

## 2. The layer that disappears

For a set of old positions $T$ with $|T|=k-u\le k-1$, and fixed old values there, the number of words having **exactly** those old positions and values must be $s^u r_u$, where
$$
    r_u=\sum_{a=0}^u(-1)^a\binom{t+u}{a}(t+1)^{u-a}
                    -(-1)^u\binom{t+u-1}{u}.                       \tag{2}
$$
Indeed, for specified old letters on $T'$ of size at most $k$, the required count before insisting on exactness is $N^{k-|T'|}-s^{k-|T'|}$. Invert the upper-set sums, noting that no word has $k$ old letters. All word counts also follow at the fractional level: distribute $s^u r_u$ uniformly over the choices of the remaining new letters. For each $k$-tuple pattern, summing first with just the old values fixed and then excluding the other old letters by inclusion-exclusion gives the required total over the new choices; uniformity gives the required individual margins.

The numbers $r_u$ are multiples of $t$, by reducing (2) modulo $t$. For $b_u=r_u/t$ Pascal's identity gives
$$
   b_1=1,\quad b_2=0,\qquad
   b_{u+1}=t b_u+(-1)^u\binom{t+u-1}{u}.                             \tag{3}
$$
For $t\ge2$, every $b_u$ except $b_2$ is positive. Indeed for even $u\ge2$,
$$
 b_{u+2}=t^2b_u+
          \left(t-\frac{t+u}{u+1}\right)\binom{t+u-1}{u},
$$
and the odd steps follow from (3). Thus the only missing layer among $0,\ldots,k-1$ old letters is $k-2$. Each remaining type $T$ contains $s^k r_u$ words in total; the prescribed fractional weight of each individual word in that type is
$$
                            \frac{r_u}{t^{t+u}}s^{-t}.               \tag{4}
$$

For $t=1$, (3) gives $b_u=1$ for odd $u$ and $0$ for even $u$. The allowed types are exactly the patterns with a positive even number of new letters. Each $k$-tuple other than an all-old one extends to a unique pattern, by parity. In each such pattern insert any index-one strength-$k$ array of order $s$ and length $k+1$ (for example the group sum construction). The choices are independent; conversely each pattern in a solution gives such an array. We now suppose $t\ge2$.

**Necessity of (1).** Fix two new letters in distinct positions and $k-2-i$ old letters elsewhere, where $0\le i\le k-2$. There are $t+i$ positions left. Count choices of $i$ further old positions and their values. Each is covered once. A contributing word has at least $k-2$ old letters, hence exactly $k-1$, so it is counted $i+1$ times. Thus
$$
                        i+1\mid \binom{t+i}{i}s^i .                 \tag{5}
$$
Take $i=p-1$ for each prime in (1); the binomial is one modulo $p$ by its product formula. This proves the obstruction for every $s$.

## 3. A finite class test, including sparse restrictions

Here is a general form of the design input we need. In each of the $d$ positions partition the letters into a fixed finite number of classes, all disjoint as vertex sets, with sizes $n_a$ between $c s$ and $C s$ for fixed positive constants. A pattern $P$ selects one class in each position. Fix a nonempty family $\mathcal P$ of patterns. Write $\mathcal B$ for all $k$-sets of classes lying in some $P$. We must cover each tuple on each $B\in\mathcal B$ once, using words in these patterns. For a class set $E$ write $n_E=\prod_{a\in E}n_a$.

**Theorem 2.** Suppose there are real numbers $z_P\ge c' s^k$ with $c'>0$ fixed and
$$
                   \sum_{P\supseteq B}z_P=n_B\qquad(B\in\mathcal B).
$$
For sufficiently large $s$, the desired covering exists if and only if the following finite systems have integral solutions. For every set $L$ of at most $k$ classes in a pattern, use a separate set of unknowns $m_{P,L}$ for $P\supseteq L$:
$$
              \sum_{P\supseteq B} m_{P,L}=n_{B\setminus L}
                       \qquad(B\in\mathcal B,\ B\supseteq L).         \tag{6}
$$
Signs are allowed in (6).

Moreover, whenever these tests pass, one may prescribe a partial packing $D$ of pattern words and prohibit a disjoint list $Z$ of pattern words if at most $\beta s$ members of $D$ agree on any $k-1$ positions and at most $\beta s$ members of $Z$ agree on any $d-1$ positions, with values specified. Here $\beta>0$ is a sufficiently small constant depending on the fixed parameters. A partial packing has no repeated $k$-tuple.

**The integer lattice.** For necessity, fix one actual letter in each class of $L$, and count words by pattern through the fixed tuple. Conversely use an integral basis in the free module on each class: for a designated anchor $0_a$ use $e_{0_a}$ and $e_v-e_{0_a}$ for $v\ne0_a$. In a tensor product the latter vectors will be called differences. The sum-of-entries map kills differences and sends the anchor to one.

A word vector contributes its margins on the $k$-subsets of its pattern, and zero elsewhere; write $\partial$ for this operation extended linearly. In the all-one target on $B$, the coefficient with differences precisely on $L\subseteq B$, at fixed nonanchor values there, is $n_{B\setminus L}$. Put the corresponding tensor in pattern $P$ with those differences, anchors elsewhere and coefficient $m_{P,L}$. It contributes exactly this coefficient on the corresponding basis vector for every $L\subseteq B\subseteq P$. Summing over $P,L$ and the nonanchor values proves by (6) that the target lies in the integer span of all word vectors.

**A uniform inverse.** On the real span of the word vectors, $\partial$ has a right inverse $J$ satisfying
$$
                         \|Je\|_\infty\le C_1 s^{-t}\|e\|_\infty .    \tag{7}
$$
Indeed, do the same basis calculation with random independent uniform anchors. For each difference set $L$ and specified nonanchor values, the target coefficients on classes $B\supseteq L$ are sums of at most $O(s^{k-|L|})$ entries of $e$. They lie in the column space of the fixed zero-one matrix in (6), by the tensor calculation applied to a real preimage. Choose a fixed linear right inverse on that space. The resulting coefficients are $O(s^{k-|L|}\|e\|_\infty)$. In the output array on $P$, a particular word can receive a contribution only if all its letters outside $L$ are anchors. If $a$ of its letters on $L$ are also anchors, there are at most $O(s^a)$ possible difference indices contributing. The event for a specified set of $a$ additional anchors has probability $O(s^{|L|-d-a})$. Averaging gives (7).

**Sparse prescriptions.** Remove the faces used by $D$ to give the residual target $G$. Let $P_0$ retain only pattern words outside $Z$ all of whose faces survive. Start with weights $w(P)=z_P/n_P=\Theta(s^{-t})$ on words of each pattern before applying $P_0$. At any surviving $k$-face only $O(\beta s^t)$ extending words are excluded: for a prohibition, or a conflict at a different $k$-set, expose all but one missing letter involved in the test. The local bounds on $Z$ and $D$ apply. Thus $e=G-\partial P_0w$ has norm $O(\beta)$ and vanishes off $G$. For any such error in the real span, the new error $e-\partial P_0 Je$ is again in the span, vanishes off $G$, and has norm at most $O(\beta)\|e\|_\infty$ by (7). Iterating the correction gives exact margins on $G$ and changes the retained weights by at most $O(\beta)s^{-t}$. For small enough $\beta$ they remain between two positive fixed multiples of $s^{-t}$.

For the integer span, subtract $D$ from the target. In its integer representation replace each prohibited word by an alternating sum of permitted words of the same pattern. To do this choose an alternative letter in every position within the chosen class, different from the current letter. All nonempty switches can simultaneously avoid $Z$: the union bound over at most $2^d-1$ switches costs $O(\beta)$ by exposing one switched letter last. The coefficients $(-1)^{j+1}$ for $j$ switched positions work since any $k$-face omits a position. Individual terms in an integer span need not themselves have all faces in $G$.

## 4. The design theorem with unused positions

We spell out the application of [K, Theorem 3.1, p. 18]. Distinguishing class labels, not just original positions, is useful when certain layers have disappeared.

Use $q$ labels, one per class, with trivial group and rank $k$ edges, and $n=\sum_a n_a$. Let $\Phi$ contain all partial choices within the labelled classes, excluding any choice containing a word of $Z$ on its $d$ classes. This complex is closed under restriction. Its $k$-faces are unchanged as $k<d$. Use one copy of the trivial-group complex for each $P$ as in [K, Definition 2.21 and Examples (i), (iii)]. Its scalar system is one on the $k$-subsets of $P$ and zero on other $k$-sets. Thus a choice from *all* $q$ classes contributes the word on $P$ alone, with $q-d$ isolated positions. Each nonzero atom at a face is the single scalar one there, so the system is elementary. Extend $G$ by zero on unsupported class sets.

Each word on $P$ outside $Z$ has $\Theta(s^{q-d})$ dummy completions in $\Phi$: a different pattern uses a fresh class, so the fraction excluded is $O(\beta)$ by the same last-letter test. Therefore the integer span above is exactly what is needed. For regularity divide each corrected word weight by its number of dummy completions. The resulting weights on all eligible copies are between fixed positive multiples of $n^{k-q}$ and add to one at every surviving face. Zero atoms impose no demand.

For extension tests [K, Definitions 2.8–2.10, 2.25], the number of vertices is bounded in terms of the fixed parameters. Map the free vertices injectively to unused letters of their own classes. Before exclusions there are $\gg n^v$ choices for $v$ free vertices. Prohibitions newly created and tests for membership in $G$ at supported faces not wholly fixed each cost a fraction $O(\beta)$ by exposing one free letter last. For a given template $P$ the test $\gamma[G]_P$ checks $G$ only on $k$-subsets of $P$, since zero atoms elsewhere are automatic. A union bound proves the extension conditions. In particular no assumption is made that an arbitrary partial assignment of old/new statuses extends in the original $d$-part complex.

This verifies [K, Theorem 3.1] with a sufficiently small fixed density parameter $\omega$ and zero regularity error (hence any permitted positive tolerance). A decomposition gives the required packing of the remaining tuples. Different dummy choices cannot cause repeated use of a word, because every active face has capacity one. This completes Theorem 2.

## 5. Solving the boundary lattice

Return to the two classes per position, old of size $s$ and new of size $ts$. Use patterns with $0\le|T|\le k-1$, $|T|\ne k-2$ old positions. Every $k$-set on distinct positions with at least one new class belongs to some pattern: if it has $k-2$ old classes add one more old position, otherwise take the remaining positions new. The real condition in Theorem 2 holds with $z_P=s^k r_{k-|T|}$ by (2)–(4).

Fix $L$ as in (6). Write $I$ for its old positions and $J$ for its new positions, and put $v=k-|I|-|J|$. There are $t+v$ free positions. We identify a pattern through $L$ with the subset $W$ of these positions chosen old. Unknowns $m_W$ will stand for $m_{P,L}$.

If $|J|\le1$, use the uniform fractional solution and count through one specified tuple on $L$. This gives
$$
                  m_W=s^v r_{k-|I|-|W|}/t^{|J|},
$$
integral by (3). The count obeys (6) since the fractional margins do.

For $|J|\ge2$, equations (6) are equivalently the moments
$$
               \sum_{W\supseteq A} m_W=s^{|A|}N^{v-|A|}
                         \qquad(|A|\le v),                         \tag{8}
$$
where $A$ lies in the free positions. To obtain them, sum over old/new choices in $v-|A|$ other free positions. Conversely inclusion-exclusion on the positions required new recovers (6).

When $|J|\ge3$, all $W$ with $|W|\le v$ are available. Set any other unknowns to zero and solve (8) in decreasing order of size by subtraction. When $|J|=2$, the available sizes are $0,\ldots,v-1$ and $v+1$, with the first range empty if $v=0$. Hence the only issue is the top row of (8):
$$
             \sum_{\substack{W\supseteq A\\ |W|=v+1}}m_W=s^v
                             \qquad(|A|=v).                         \tag{9}
$$
This is a signed design with consecutive block and test sizes. We include a short integral argument.

The constant vector of ones on $(v+1)$-sets gives the constant right-hand side $t$. For $t\ge v+1$ we can also realize $(v+1)!$ on the right. Indeed, fix a $v$-set $A_0$ and enlarge it to a set of size $2v+1$. Give a $(v+1)$-set inside this larger set coefficient
$$
                       u_a=(-1)^{v-a}(v-a)!\,a!,
                    \qquad a=|W\cap A_0|,
$$
and give zero outside. At a $v$-set within the larger set meeting $A_0$ in $a$ positions, the sum is $(v-a)u_{a+1}+(a+1)u_a$, taking the first term as zero at $a=v$. It vanishes for $a<v$ and equals $(v+1)!$ for $A_0$ itself. Sum over $A_0$ and use Bézout to obtain the constant $\gcd(t,(v+1)!)$. For $t<v+1$ this constant is $t$ already.

Now $v\le k-2$. Every prime of this gcd divides $s$ by (1), and for $v\ge1$ its valuation in $(v+1)!$ is at most $v$, by the factorial valuation formula. Thus the gcd divides $s^v$; for $v=0$ it is one. This proves (9), and all lower moments can be solved by the same descending subtraction. Theorem 2 proves sufficiency in Theorem 1, with the stated robustness for allowable patterns.

The obstruction has an elementary consequence. Whenever (1) fails, every full old array, for all sufficiently large $s$ in that residue class, is a partial code which cannot be embedded at $(t+1)s$, even if one imposes no rule about the new words. Thus a universal integer embedding theorem at this exact order would be false in those parameters. The proof does not give an exact threshold for arbitrary partial input codes.

## References

* [M] F. Maurin, [On incomplete orthogonal arrays](https://doi.org/10.1016/0097-3165(85)90060-3), *J. Combin. Theory Ser. A* **40** (1985), 183–185. The lower bound in §1 is recalled above, not claimed here.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11), [Definition 2.21 and examples](https://arxiv.org/pdf/1802.05900#page=13), Definitions 2.22, 2.25, 2.37 and [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18).
