# Asymptotically sharp MDS embeddings with a prescribed old box

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 给定一个长度 $d$、最小距离至少 $t+1$ 的部分码，固定 $d,t$，设强度 $k=d-t\ge2$。旧字母表大小为 $s$。要保证每一份部分码都能嵌到真 MDS 码中，普适新阶的首项是 $(t+1)s$。下面给出的上界只多一个次线性幂次；界内的每一个整数阶都可用。新添字最多在 $k$ 个位置使用旧字母，还能同时容纳局部稀疏的指定与禁止条件。证明的深输入是 Keevash 的分解定理，本稿给出适配该定理的正权、整格和扰动构造。不声称在临界阶本身可以整数完备。

## 1. Integer completions

Write $d=k+t$ with $k\ge2$, $t\ge1$. A partial code on $d$ alphabets is a set of words projecting injectively on every $k$ coordinates. An MDS code of order $N$ has each alphabet of size $N$ and every such projection bijective. The corresponding minimum distance is $t+1$.

**Theorem 1.** For fixed $d,t$, there is $\gamma>0$ such that, for every sufficiently large integer $N$, the following holds. Choose old alphabets $X_i\subseteq[N]$ of sizes $s_i\ge1$. If

$$
              \max_{|B|=t+1}\ \sum_{i\in B}s_i\le N-N^{1-\gamma},       \tag{1}
$$

every partial code $C\subseteq\prod_i X_i$ embeds in an MDS code of order $N$. The embedding uses the given labels, and **every additional word has at most $k$ old letters**. In particular the trace in the old box is exactly $C$.

For equal old sides $s$, the least order guaranteeing all embeddings, even without the extra condition, is

$$
                       (t+1)s+O_{d,t}(s^{1-\gamma})                 \tag{2}
$$

as $s\to\infty$, and is at least $(t+1)s$ for all sufficiently large $s$. For partial Latin hypercubes ($t=1$), the leading factor is two. In the ordinary Latin square case there is already the classical exact factor two [B]. For arbitrary partial codes see Potapov [P] for general embedding and switching constructions. Existence with some constant factor also follows from the typical blowup theorem [K, Theorem 1.7] by taking a sufficiently large alphabet ratio. Here the sharp leading term and the specified trace use the more flexible [K, Theorem 7.3].

**Lower bound.** Fix $k-2$ positions at old values. On the other $t+2$ positions prescribe an old MDS code of strength two. This exists for all sufficiently large $s$ by [K, Theorem 1.7] applied to the complete $(t+2)$-partite graph with parts of size $s$ (balanced and typical with densities one). This gives a partial code in the original problem. In any completion the fixed section has every pair marginal one. The prescribed words saturate every pair of old letters, so each extra word there uses at most one old letter. Counting such letters gives $N^2-s^2\ge(t+2)s(N-s)$, forcing $N\ge(t+1)s$ for $N>s$. At $N=s$ prescribe instead the words $(0,j,\ldots,j)$, $1\le j<s$, and $(1,0,\ldots,0)$ in the section, using labels from 0. No third letter can complete the first pair $(0,0)$. This proves the lower assertion. For the upper side take every $N\ge(t+1)s+C_{d,t}s^{1-\gamma}$ with $C_{d,t}$ large enough in (1).

We prove a robust version. Define

$$
   \eta=1-\max_{|B|=t+1}\sum_{i\in B}s_i/N,\qquad
   \sigma=\min_i(1-s_i/N).
$$

Thus $\sigma\ge\eta$. Call a word *separated* when it uses at most $k$ old letters.

**Theorem 2.** There are constants $c_*>0$ and $\gamma>0$ depending only on $d,t$ with the following property. Under (1) and for $N$ sufficiently large, put $\beta=c_*\eta\sigma$. In addition to $C$, one may prescribe a set $C_1$ of separated words and prohibit a set $Z$ of words, provided that:

* $C\cup C_1$ is a partial code disjoint from $Z$;
* at most $\beta N$ words of $C_1$ agree on any given $k-1$ coordinates and values;
* at most $\beta N$ words of $Z$ agree on any given $d-1$ coordinates and values.

The resulting MDS code avoids $Z$, contains $C\cup C_1$ and is separated outside $C$. In particular for equal old sides the two local allowances may be taken proportional to $N-(t+1)s$.

If $\eta$ is bounded below by a positive constant, the number of completions in Theorem 1 has logarithm of order $N^k\log N$, uniformly in $C$. The proof in §6 also allows the prescribed and prohibited sets at half the stated allowances.

## 2. The input from designs

Use $d$ disjoint vertex parts of size $N$, one for each coordinate. A transversal tuple selects one letter from each indicated part. Write $H$ for the complete $k$-graph on the $d$ labels. A word contributes a copy of $H$ by taking its $k$-coordinate projections. Write $G$ for the set of all transversal $k$-tuples except those used by $C\cup C_1$.

Use the labelled complex $\Phi$ consisting of all part-respecting partial choices with at most $k$ old letters; remove also the full words in $Z$. This is closed under restriction. It is exactly adapted to the trivial group in [K, Definition 7.2]: each part prescribes its label uniquely. All transversal $k$-tuples remain as faces of the complex. In particular the removal of used $k$-tuples is a restriction on $G$, not a further change to $\Phi$.

We apply [K, Theorem 7.3, p. 54] with $q=d$, uniformity $k$, and total vertex count $n=dN$. Write $h,\delta>0$ for its fixed extension rank and exponent. We check the following sufficient conditions:

1. $G$ lies in the integer span of the copies of $H$ in full words of $\Phi$.
2. Each such word all of whose $k$-faces belong to $G$ has a weight between $\omega n^{-t}$ and $\omega^{-1}n^{-t}$, with sum **exactly** one at each edge of $G$. This gives the required regularity, with zero error, by [K, Definition 7.1].
3. The two extension conditions for $\Phi$ and $(\Phi,G)$ in [K, Definitions 2.8–2.10] hold with density $\omega$ and rank $h$.

Here $n^{-\delta}<\omega<\omega_0(d)$. The conclusion is an integral decomposition into allowed full words, not a rounding rule applied separately to individual weights.

Take, for example, $\gamma=\min(1,\delta)/(4dh)$ and $\omega=n^{-\delta/2}$. For extension tests there are at most $dh$ vertices, since the test complex is partite on $[d]\times[h]$. Keep the embedded vertices as given and map every new vertex to a new letter in its part, avoiding all previously used images. Before other tests this gives at least $(\sigma N/2)^v$ choices for $v$ new vertices. Each face containing a new vertex has at most $k$ old letters: its restriction to the fixed vertices was a face already. Any tested $k$-edge involving a new vertex avoids the projections of $C$. If it meets a projection of $C_1$, then with all images but one of its new vertices specified, at most $\beta N$ values of that vertex are bad. The same estimate applies to a full word in $Z$. There are a bounded number of tests depending only on $d,h$. Among uniform injections into the unused new letters, the union bound loses at most $O_{d,h}(\beta/\sigma)$ of the choices. Take $c_*$ sufficiently small. The surviving proportion relative to $n^v$ is at least $\frac12(\sigma/(2d))^{dh}>\omega$ for all large $N$. This proves condition 3. Fixed-only faces are already respected by the given embedding, and extra $G$ tests are imposed only on faces not entirely fixed.

## 3. A bounded signed inverse

Write an edge vector $e$ as a family of arrays $e_B$ on the $k$-sets $B\subseteq[d]$. Call it consistent when summing out the coordinates outside any $S\subseteq B$ gives the same $e_S$ independently of the choice of $B\supseteq S$. All edge vectors obtained by summing weighted words are consistent, as are the full all-one vector and $G$. For a weight array $w$, write $\partial w$ for its family of $k$-margins.

Fix an anchor $y$ with a new letter in every position. For a word $z$ let $S=\{i:z_i\ne y_i\}$. Give $z$ weight zero when $|S|>k$ and otherwise give it weight

$$
  (L_y e)(z)=\sum_{\substack{S\subseteq T\subseteq[d]\\ |T|\le k}}
             (-1)^{|T|-|S|}
             \sum_{u_i\ne y_i,\ i\in T\setminus S} e_T(z_S,u).         \tag{3}
$$

For every consistent $e$, $\partial L_y e=e$. Indeed (3) is upper-set inversion prescribing the margins at all tuples avoiding the anchors. A tuple involving anchored letters follows by repeatedly subtracting the other choices of that letter from the next smaller margin. The lift is integral for integral data. All its words are separated.

This proves condition 1 before removing $Z$. For any prohibited word in this signed expression, choose a second tuple of new letters, each different from the word's own letter, such that every hybrid obtained by changing a nonempty subset to the second tuple avoids $Z$. Such a tuple exists: with independent uniform choices the union bound costs at most $(2^d-1)2\beta/\sigma<1$ by exposing one changed position last. Each hybrid remains separated. The $H$-vector of the original word equals the sum of those of the hybrids with coefficients $(-1)^{j+1}$ for $j$ changed positions, since every $k$-projection omits a coordinate. Replace every prohibited word this way. This gives the integer span required in condition 1. For this span one need not restrict individual summands to edges in $G$.

For analytic use let $L$ be the average of $L_y$ over independent uniform new letters, with no prohibitions. Index the largest old fraction by 1 and put

$$
         \sigma(z)=
       \begin{cases} 1,& z_1\in X_1,\\ \sigma,& z_1\notin X_1.\end{cases}
$$

All other old fractions are at most $1/2$. If $\|e\|_\infty\le\rho$ on the $k$-edges, then $|e_T|\le \rho N^{k-|T|}$. For each $S$ in (3) the bound on a weight is at most $2^d\rho N^{k-|S|}$, and the probability of the required anchors off $S$ is at most $2^d N^{|S|-d}/\sigma(z)$. Consequently

$$
              |(Le)(z)|\le 8^d\rho N^{-t}/\sigma(z).                \tag{4}
$$

Moreover, if $e$ vanishes on all $k$-projections of $C$, the lift puts no weight on any word containing one of those projections. Such a projection uses $k$ old letters, none anchored, so only $|S|=k$ in (3) is possible and the coefficient is exactly the corresponding entry of $e$.

## 4. Positive weights before sparse changes

We give the details to record the lower bound when the slack tends to zero. This is a quantitative form of the separated fractional construction in [F, §2]. Write $U$ for the indicator of $C$, and $G_0$ for the edge vector before prescribing $C_1$. Set the weight to zero on nonseparated words. For a separated word whose old positions are exactly $S$ put $r=k-|S|$ and $B=[d]\setminus S$. For the old values $z_S$ prescribe total mass

$$
 \begin{split}
 R_S&=P_r(B)-(-1)^r\binom{t+r-1}{r}U_S(z_S),\\
 P_r(B)&=\sum_{j=0}^r(-1)^j e_j(s_i:i\in B)\,N^{r-j},
 \end{split}                                                         \tag{5}
$$

where $e_j$ now denotes an elementary symmetric function and $U_S$ a marginal. Distribute this mass uniformly over the new choices on $B$, giving weights $w_0(z)=R_S/\prod_{i\in B}(N-s_i)$. As in (3), invert the marginal increments $N^{k-|T|}-U_T$ for all tuples of old letters on $T$, $|T|\le k$. This gives (5), since summing $U_T$ over the additional old letters gives $U_S$. Inclusion-exclusion and uniformity on new letters yield $\partial w_0=G_0$.

For $r=0$ the numerator is one precisely when the old $k$-tuple is not used, otherwise zero. For $r\ge1$ we claim

$$
                       R_S\ge2^{1-r}\eta N^r.                          \tag{6}
$$

The recurrence, for $i\in B$, is
$$
 P_r(B)=(N-s_i)P_{r-1}(B\setminus\{i\})
                   +(-1)^r e_r(s_j:j\in B\setminus\{i\}).
$$

For $r=1$ use the slack directly. For even $r\ge2$ the elementary symmetric term covers the subtraction involving $U_S$: every product of $r$ additional old lengths bounds $U_S$ by the partial code condition. Choose $i\ne1$ to retain a factor at least $N/2$. For odd $r\ge3$ apply the recurrence twice with $i,j\ne1$ distinct. Besides the product of the two factors and $P_{r-2}$ one gets
$$
           (N-s_i-s_j)e_{r-1}(s_\ell:\ell\in B')-e_r(s_\ell:\ell\in B'),
                        \qquad B'=B\setminus\{i,j\}.
$$
This is nonnegative: each $(r-1)$-subset of $B'$ leaves $t-1$ lengths with sum at most $N-s_i-s_j$. This proves the inductive bound for $P_r$ and, with the indicated subtraction at even steps, (6). In particular all weights are nonnegative and $R_S\le N^r$ by the marginal equalities. Thus on all separated words allowed by $G_0$,

$$
     2^{-d}\eta\, N^{-t}/\sigma(z)
               \ \le\ w_0(z)\ \le\ 2^d N^{-t}/\sigma(z).             \tag{7}
$$

For the lower bound, when $z_1$ is new its denominator includes exactly the small factor $N-s_1$.

## 5. Removing sparse defects

Let $P$ be the operation of retaining only separated words outside $Z$ whose $k$-faces belong to $G$. On any surviving $k$-edge, at most

$$
                         (1+\tbinom dk)\beta N^t                     \tag{8}
$$

of its extensions to full words are excluded by $Z$ or a projection of $C_1$. For $Z$ expose all but one missing letter. For a projection on a different $k$-set expose all but one letter of that set not fixed on the surviving edge. The projection on its own set cannot be a conflict there.

Start at $Pw_0$, with error $e^{(0)}=G-\partial Pw_0$. This is consistent, vanishes off $G$, and by (7)–(8) has norm $O_d(\beta/\sigma)$. Correct successively by $PLe^{(i)}$, setting

$$
                   e^{(i+1)}=e^{(i)}-\partial PLe^{(i)}.
$$

Each error remains consistent and vanishes off $G$. On $G$, the loss in the signed right inverse comes only from (8), since (4) and its support observation already avoid the projections of $C$. Hence

$$
                  \|e^{(i+1)}\|_\infty
                      \le C_d(\beta/\sigma)\|e^{(i)}\|_\infty .
$$

Choose $c_*$ small enough that this ratio is at most $1/2$. The corrections converge absolutely, with sum bounded at each word by $O_d(\beta/\sigma)N^{-t}/\sigma(z)$. By $\beta/\sigma=c_*\eta$ a further fixed decrease of $c_*$ makes this at most half the lower bound in (7). The final weights have margins exactly $G$, lower bound $2^{-d-1}\eta N^{-t}$ and upper bound $2^{d+1}N^{-t}/\sigma$ on the required full words. Since $\sigma\ge\eta\ge N^{-\gamma}$, these satisfy condition 2 for the stated $\omega$ and all sufficiently large $N$.

The decomposition theorem now supplies an MDS completion upon restoring $C\cup C_1$. No repeated word or repeated projection is possible because the edge capacities being decomposed are zero or one. This proves Theorems 1 and 2.

## 6. How many completions?

Suppose $\eta\ge\eta_0>0$ and both extra bounds are at most $\beta N/2$. The all-new box has at least $\sigma\,2^{1-d}N^d$ words. Its words never conflict with $C$. The prohibited words and those meeting projections of $C_1$ rule out $O_d(\beta N^d)$ candidates since $|C_1|\le\beta N^k/2$. Decrease $c_*$ if necessary.

Choose successively $L=\lfloor cN^k\rfloor$ additional all-new words, maintaining the partial code condition and the local cap $\beta N$ on the augmented $C_1$, where $c>0$ is sufficiently small depending on $\eta_0,d,t$. After $j$ choices their used projections rule out $O_d(jN^t)$ words. Any newly saturated $(k-1)$-tuple has received at least $\beta N/3$ extra hits for large $N$, so these rule out $O_d(jN^t/\beta)$ more. At each step $\gg_{\eta_0,d,t}N^d$ options remain. Every list extends by Theorem 2. Any one completion accounts for at most $(N^k)^L$ ordered lists, proving the lower bound $\exp(\Omega_{\eta_0,d,t}(N^k\log N))$. The reverse order follows by choosing $N^k$ words out of $N^d$.

## References

* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), in particular [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11) and [Definitions 7.1–7.2, Theorem 7.3](https://arxiv.org/pdf/1802.05900#page=54).
* [P] V. N. Potapov, [Embedding in MDS codes and Latin cubes](https://arxiv.org/pdf/2109.14962), Theorems 1 and 3.
* [B] S. Ballif, [Conditions to Extend Partial Latin Rectangles](https://arxiv.org/pdf/1108.1913#page=1), Theorem 2.
* [F] [Fractional MDS embeddings and exact lifts of rational distributions](fractional-mds-lifts.md). The construction needed here is reproduced above.
