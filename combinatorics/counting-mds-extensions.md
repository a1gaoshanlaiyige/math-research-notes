# Entropy of MDS completions with prescribed entries

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 固定长度 $d$、强度 $k$，把任意部分码放在一个旧盒中。只要最大的 $d-k+1$ 条旧边之和比新阶 $N$ 少一个足够小的幂比例，补全数的对数就等于一个分数熵极值，减去每个待填字 $\binom dk-1$ 的固定修正，余项有幂次节省。允许规定旧盒恰好不增字，或限制新增字的旧坐标数；在后一种情形，熵有显式公式。另一个应用是满足整除条件的临界缺表。计算的是**有标号**补全数，不是同构类数，也不是相对误差趋零的计数。

## 1. Three versions of the counting problem

Let $d=k+t$ be fixed, $k\ge2$, $t\ge1$, and put $m=\binom dk$. A partial code projects injectively onto each $k$ positions. A full code of order $N$ on $[N]^d$ (an index-one orthogonal array, or MDS code) has every such projection bijective. Choose old alphabets $X_i$ of sizes $s_i\ge1$ and fix a partial code $C\subseteq\prod_i X_i$. We count the sets $W$ of additional words which complete $C$.

It is permissible to forbid arbitrary **old patterns** on more than $k$ positions: a pattern specifies the old values at those positions, and is forbidden in every word of $W$ extending it. There is no restriction on the number of such patterns. This includes:

* all completions, by taking no prohibitions;
* completions with exactly the given trace in the old box, by forbidding all old words;
* separated completions, by forbidding every pattern of $k+1$ old letters.

The basic set $\mathcal A$ of allowed words consists of those avoiding the forbidden patterns and not agreeing with any word of $C$ on $k$ positions. A face is a tuple on specified $k$ positions. Let $G$ be the faces not covered by $C$; every one of the $m$ projection classes has $M=N^k-|C|$ such faces. Write $w\ge0$ for fractional completions:
$$
                 \sum_{z\in\mathcal A:\ z\supset e} w_z=1
                                      \qquad(e\in G).                \tag{1}
$$
In this notation $z\supset e$ means that $z$ extends the face $e$.

A potential $f_z$ may depend on the positions and values of all old letters of $z$, not on the identities of its new letters. Define
$$
  \mathcal H_f=\max_{w\ \mathrm{satisfying}\ (1)}
          \sum_{z\in\mathcal A}w_z(f_z-\log w_z),\qquad
  Z_f=\sum_W\exp\left(\sum_{z\in W}f_z\right).
$$
Use natural logarithms and $0\log 0=0$.

**Theorem 1.** There are $\gamma,\xi>0$ depending only on $d,k$ such that for every sufficiently large $N$, if
$$
          \eta=1-\max_{|B|=t+1}\sum_{i\in B}s_i/N\ge N^{-\gamma},
                    \qquad |f_z|\le\gamma\log N,
$$
then uniformly in all the data,
$$
                  \log Z_f=\mathcal H_f-(m-1)M+O_{d,k}(N^{k-\xi}).
                                                                       \tag{2}
$$
The same estimate, with the **unchanged** right side, holds if in addition we require $D\subseteq W$, $W\cap Z=\varnothing$, where $D,Z$ are disjoint subsets of $\mathcal A$, $D$ is a partial code, and:

* at most $N^{3/4}$ words in $D$ agree on any specified $k-1$ letters;
* at most $N^{3/4}$ words in $Z$ agree on any specified $d-1$ letters.

In particular, for $f=0$ the log count is $tM\log N+O_{d,k}(N^k)$. Formula (2) identifies the order-$N^k$ term through a finite concave maximization.

**Theorem 2 (fixed classes).** Use the setting of [B, Theorem 2], with $N$ the scale called $s$ there. That is, fix a finite partition into classes in each position with all class sizes $\asymp N$, a finite list of allowed full class patterns, and cover every supported $k$-tuple once. Assume the integer tests (6) of [B] and a positive fractional solution assigning total weight $\gg N^k$ to each allowed class pattern. Formula (2) holds for this problem too: $G$ consists of all supported tuples, $\mathcal A$ of all words in the allowed patterns, $M$ is the size of any one projection class of $G$, and $f$ is constant within each pattern. The extra sparse restrictions are again permitted. Constants may depend on the fixed pattern system and the uniform size and weight bounds.

In particular Theorem 2 covers the exact boundary for the incomplete arrays in [B], a case not included in Theorem 1.

**Concentration.** In either result take the probability measure on the specified completions proportional to their contributions to $Z_f$. Let $w$ be the maximizer defining $\mathcal H_f$, prior to the sparse restrictions. For any fixed numbers $|g_z|\le1$, without any symmetry assumption on $g$, and $0\le x\le M$,
$$
 \Pr\left(\left|\sum_{z\in W}g_z-\sum_z w_z g_z\right|\ge x\right)
       \le 2\exp\left(-x^2/(2M)+O(N^{k-\xi})\right).                \tag{3}
$$
This is useful at macroscopic scales, not a central limit assertion.

The overall method has precedents. In the unrestricted Latin hypercube problem, Linial–Luria [LL] give the entropy upper bound, and Keevash [K, Theorem 1.8 and preceding discussion] uses random greedy partial decompositions and exact completion. The entropy correction in (2) is also the one in Kwan–Safavi–Wang [KSW, Theorem 1.7] for perfect matchings above a Dirac threshold. Our incidence hypergraph has $mM$ vertices and degree at most $O(N^t)$; it is not in that dense regime. The work here is to control the entropy optimizer for arbitrary old data and to preserve the precise hypotheses needed for a final decomposition after **weighted** greedy deletion.

## 2. Why no allowed word has negligible optimal weight

In both theorems $M\asymp N^k$. In Theorem 1 some old side is at most $N/2$, so injectivity gives $|C|\le N^k/2$. In Theorem 2 sum the pattern weights over all patterns, once for each projection class.

We first show that a strictly positive solution on $\mathcal A$ exists. For Theorem 2 distribute the given totals uniformly within each pattern. For Theorem 1 start with the positive separated solution of [S, §4]. For an allowed nonseparated word $z$, its vector of faces is a signed combination of separated words avoiding all faces of $C$. Indeed apply the all-new-anchor inverse of [S, §3, (3)] to that vector: on an all-old $k$-face used by $C$ the coefficient must be zero, since $k$ letters then already differ from the anchors. Thus one may give $z$ a small positive mass and subtract its signed lift on the separated words without changing (1). Do this with sufficiently small masses for the finite list of such words. All separated words used by this procedure are allowed.

Strict concavity now gives a unique maximizer $w$. It is positive everywhere on $\mathcal A$, by moving towards the strictly positive solution at any zero coordinate. Since $\sum w_z=M$ is fixed, the derivative condition says that $\log w_z-f_z$ is a sum of functions of the $k$-faces of $z$: it annihilates the kernel of the marginal map, so belongs to its row space. In particular
$$
               \sum_{z\in W}(\log w_z-f_z)=-\mathcal H_f           \tag{4}
$$
for every integral solution, whether or not subject to the extra sparse conditions.

We claim that in both theorems
$$
            N^{-t-a}\le w_z\le N^{-t+a},\qquad a=C_0\gamma,          \tag{5}
$$
for a fixed sufficiently large $C_0$ and all sufficiently large $N$. In Theorem 2 symmetry makes $w$ constant on each pattern. Each pattern has $\asymp N^d$ words, so the upper bound is immediate. Write $p_z=N^t w_z$, and take the given uniform-within-pattern feasible array $w^0$ of individual weights $\asymp N^{-t}$. The row-space property gives
$$
             \sum_z w_z^0(-\log p_z)=
               \sum_z w_z(-\log p_z)+\sum_z(w_z^0-w_z)(-f_z).
$$
The first term on the right is $O(N^k)$ by boundedness of $p\log p$ on bounded intervals. Every pattern has $w^0$-mass $\gg N^k$, and $-\log p_z$ is bounded below. Hence $-\log p_z\le O(1+\gamma\log N)$ on every pattern.

For Theorem 1 the optimizer is invariant under arbitrary independent permutations of the new letters within each position. Write $T(z)$ for its old positions. Averaging the face functions over these permutations, then expanding each by subset inversion on its old positions, gives
$$
        \log (N^t w_z)-f_z=
        \sum_{\substack{A\subseteq T(z)\\ |A|\le k}}\lambda_A(z_A). \tag{6}
$$
A missing all-old face function can first be extended arbitrarily by zero. The normalization constant is absorbed into $\lambda_\varnothing$.

Fix $A$ with $|A|\le k-1$ and any old values there. Add $C$ with unit weights to $w$ and normalize by $N^k$: every marginal through $k$ positions is uniform. Conditionally on the chosen old values, ask that another $k-1-|A|$ specified letters be new. The probability is at least $\eta^{k-1-|A|}$. Given their actual values each of the remaining $t+1$ coordinates is uniform separately, so the probability all are new is at least $\eta$ by the union bound. This event never uses $C$. Consequently the total mass for this **exact** old pattern lies between $\eta^{k-|A|}N^{k-|A|}$ and $N^{k-|A|}$. The number of its words is between $(\eta N)^{d-|A|}$ and $N^{d-|A|}$. They all have the same weight, giving $|\log(N^t w_z)|=O_d(\gamma\log N)$ for these words. By triangular inversion in (6) the same bound holds for all $\lambda_A$ with $|A|<k$.

For an unused all-old face $A$ of size $k$ its extensions with **exactly** those old letters have total weight at most one. This first gives $\lambda_A\le O_d(\gamma\log N)$. For any allowed word extending that face, (6) therefore gives $w_z\le N^{-t}\exp(\lambda_A+O_d(\gamma\log N))$, using only upper bounds for the other size-$k$ terms. Summing over at most $N^t$ extensions in (1) gives the reverse bound on $\lambda_A$. This proves (5) in full generality.

For the unweighted leading term in Theorem 1 note that every class of $M$ faces has at most $N^t$ extensions per face, so $\mathcal H_0\le tM\log N$. Use the separated feasible solution of [S, (7)] to bound from below. Index the largest old side first, and put $\sigma=1-s_1/N$. The individual weights are at most $2^d N^{-t}$ except when the first letter is new, when one needs an extra factor $1/\sigma$. The total weight with that letter new is $\sigma N^k$. Thus the entropy loss is $O(N^k)$ even for vanishing $\sigma$.

## 3. The upper estimate by random exposure

Let $|\theta|\le1$ and use the Gibbs law on the requested completions with potential $f+\theta g$, writing $Z_{f+\theta g}$ for its normalizing sum. If no completion exists the upper bound is trivial. Pick one class of faces, corresponding to fixed $k$ positions. The words covering these $M$ faces determine $W$. Reveal them in decreasing order of independent uniform times in $[0,1]$ attached to the faces, independently of $W$.

For each root face $e$ let $X_e$ be its word. A competitor $z\in\mathcal A$ through $e$ is available if none of its faces has been covered by the previous words. Let $A_e$ be the sum of $w_z e^{\theta g_z}$ over the available competitors, and $B_e$ the analogous sum over all competitors, so $e^{-1}\le B_e\le e^1$ (here $e^1$ denotes Euler's number). The conditional entropy of $X_e$, given the times and the history, is at most the conditional expectation of
$$
                   -\log w_{X_e}-\theta g_{X_e}+\log A_e.
$$
Indeed the comparison distribution assigns probabilities proportional to the positive weights in $A_e$. The chain rule, (4), and the entropy identity for the Gibbs law now give
$$
                       \log Z_{f+\theta g}\le\mathcal H_f+
                                         \sum_e\mathbb E\log A_e .    \tag{7}
$$

Fix $W$ and the time $u$ of $e$. Except for $O(N^{t-1})$ competitors, all $m$ faces of $z$ are covered in $W$ by distinct words, in which case the probability $z$ is available is $u^{m-1}$. For the exceptions fix two of the faces covered by one word, and let $U$ be the union of their positions. If $b$ of these positions are among the $k$ fixed ones, there are at most $N^{k-b}$ possible covering words in $W$ by injectivity. Each specifies $|U|-b$ additional letters. This leaves at most $N^{d-|U|}\le N^{t-1}$ competitors in total for the given pair. In the fixed-class formulation the alphabet sizes are at most a fixed multiple of $N$, changing only the constant. This count includes the actual matched word.

By Jensen and (5),
$$
 \mathbb E\log A_e\le\log B_e+
           \int_0^1\log(u^{m-1}+O(N^{-1+a}))\,du
       \le\log B_e-(m-1)+O(N^{-(1-a)/(m-1)}).
$$
For the last step scale $u$ by $N^{-(1-a)/(m-1)}$ in the difference of integrals; $\log(1+u^{1-m})$ is integrable on the positive half-line since $m\ge3$. At $\theta=0$, this proves the upper bound in (2). For general $\theta$,
$$
           \log B_e\le \theta\sum_{z\supset e}w_z g_z+\theta^2/2
$$
by integrating the second derivative, a variance of a variable in $[-1,1]$. Thus (7) and the lower estimate at $\theta=0$ imply (3) by taking $\theta=\pm x/M$ and applying Markov's inequality.

## 4. The starting weights and the finishing criterion

We give the common inputs to the greedy argument. Remove all the faces of $D$, obtaining $G'$. Let $M'=M-|D|\asymp N^k$ and let $\mathcal A'$ retain the words outside $Z$ with all faces in $G'$. We have $|D|=O(N^{k-1/4})$. From now on choose $a<1/100$, decreasing $\gamma$ as needed. There is a fractional solution $w'$ on $\mathcal A'$ with
$$
                     w'_z/w_z=1+O(N^{-1/8}).                         \tag{8}
$$
Here and below, if $D,Z$ are empty no correction is necessary.

For clarity we detail the two applications of the design theorem. In Theorem 1 take the labelled complex $\Phi$ of part-respecting partial assignments avoiding every forbidden old pattern and every word of $Z$. Use [K, Theorem 7.3] for the complete $k$-graph on the $d$ labels. For the integer span, all the words in the all-new-anchor lift of [S, §3] are separated. Replace each occurrence of a word prohibited by $Z$ by an alternating sum of hybrids with new letters as there: the last changed letter costs at most $O(N^{-1/4}/\eta)$ in the union bound. All hybrids remain separated. This gives the required integer span for $G'$, since the face vector of $D$ can be subtracted.

For Theorem 2 use [B, §§3–4] and [K, Theorem 3.1]. Each pattern has its own template, with unused classes as isolated positions; remove the assignments containing $Z$ from $\Phi$. There are $\Theta(N^{q-d})$ dummy choices per allowed word for $q$ class labels. The integer tests and the prohibited-word replacement give the integer span for $G'$. In **both** applications subtracting any allowed packing preserves the integer span.

To obtain (8), write $P$ for retention on $\mathcal A'$, $\partial$ for the face-margin operator, and $J$ for the signed right inverse from [S, (4)] or [B, (7)], respectively. On relevant errors its norm is $O(N^{-t+\gamma})$. In Theorem 1 the lift of an error vanishing off $G'$ uses only separated words avoiding the faces of $C$. In Theorem 2 the errors lie in the real span of the pattern vectors. On a surviving face only $O(N^{t-1/4})$ extending allowed words are removed, by exposing one missing letter last. Consequently the error $G'-\partial Pw$ has norm $O(N^{-1/4+a})$, and each update $e\mapsto e-\partial PJe$ contracts by $O(N^{-1/4+\gamma})$. Errors still vanish off $G'$. Adding the corrections $PJe$ changes individual weights by $O(N^{-t-1/4+a+\gamma})$, proving (8) by (5).

Here are the extension tests we will track. In each application $n=|V(\Phi)|\asymp N$; denote the fixed extension rank and exponent of the relevant theorem of [K] by $h,\delta$. In Theorem 1 let $q=d$. For each rooted template of rank $h$ in [K, Definitions 2.8–2.10], with its fixed vertices already embedded in $\Phi$, choose the $v$ free vertices injectively in their parts. In Theorem 1 use only new letters for the free vertices. Thus no forbidden old pattern is created and no newly tested face can have been used by $C$. In Theorem 2 use the specified classes for all free vertices, requiring survival only for tested faces active in the given template, as in [B, §4]. In both cases exclude collisions with the fixed images. Only restrictions involving a free vertex remain to be checked. Avoiding $Z$ and the newly tested faces used by $D$ together lose at most an $O(N^{-1/4+\gamma})$ fraction, by the same exposure argument. There remain at least
$$
                    c_1 (\eta_* N)^v
$$
assignments for each test, where $\eta_*=\eta$ in Theorem 1 and $\eta_*=1$ in Theorem 2. This also covers the plain complex tests with no extra faces. Here $v\le qh$, and the number $r$ of distinct faces required to survive per assignment is bounded by a fixed $r_0$; enlarge $r_0$ to include $m-1$. The number of rooted tests, including all choices of fixed images, is polynomial in $N$. Zero active requirements need no monitoring.

We record the quantitative choices to justify the power saving. Let $B_0$ be the fixed exponent in the regularity tolerance $c=\omega^{B_0}$ of [K] (one may use $h^{20}$). Choose a fixed $b>0$ with $b<\delta$, $b B_0<1/16$, and set $\omega=n^{-b}$. Next take $\alpha,\gamma>0$ sufficiently small so
$$
           a+(qh+1)\gamma+(2r_0+m+1)\alpha
                                   <\min(b/2,1/16).                  \tag{9}
$$
One further smallness requirement on $\alpha$ below depends only on fixed constants. The density of surviving faces when we stop will be $p\asymp N^{-\alpha}$.

## 5. Weighted greedy deletion with rooted tests

Start with $G'$. At step $i$ choose a word $z$ with all faces still live from $\mathcal A'$ with probability proportional to $w'_z$, then delete its $m$ faces. Write $Z_i^*$ for the sum of available weights before the choice, $p_i=1-i/M'$, and stop after
$$
             j=M'-R,\qquad R=\lceil M' N^{-\alpha}\rceil
$$
choices. If there is no choice the procedure fails.

Track the following variables $X_i$, each initially one:

1. For every face $e$ of $G'$ take the sum of $w'_z$ over words through $e$ whose **other** $m-1$ faces are live, even if $e$ itself has been deleted.
2. For each extension test take the proportion of the initially valid assignments for which all its $r$ tested active faces are live.

Each variable is a weighted average of indicators of survival of fixed sets of $r\le r_0$ distinct faces. For each given face the total initial coefficient of indicators testing that face is
$$
                                  O(N^{-1+a}).                        \tag{10}
$$
For the first family this follows because a pair of distinct faces lies in at most $O(N^{t-1})$ words and (5), (8) hold. For the second, fixing a tested face fixes at least one free letter; among the original injections this has proportion $O(1/(\eta_* N))$, and the initial exclusions lost less than half. There are only boundedly many ways to specify which tested face has this image.

For each variable set $Y_i=X_i/p_i^r$ and let $E_i$ be the maximum of $|Y_i-1|$ over the tracked family. Temporarily stop on first reaching $E_i\ge1/2$ and freeze the normalized variables thereafter. Before this stop,
$$
                      Z_i^*=M'p_i^m(1+O(E_i)),                      \tag{11}
$$
with relative error at most $E_i$, by summing family 1 over the live faces of one projection class. Thus failure cannot occur before the stop. A specified live face is hit with probability $(1+O(E_i))/(M'p_i)$, and a pair is hit together with probability $O(N^{-1+a}/(M'p_i^m))$. Inclusion-exclusion for a surviving indicator, followed by the expansion of $(p_i/p_{i+1})^r$, gives, conditionally on the history,
$$
 \big|\mathbb E_i(Y_{i+1}-Y_i)\big|
       \le \frac{C_2}{M'p_i}
              \left(E_i+N^{-1+a}p_i^{1-m}+\frac1{M'p_i}\right).
                                                                      \tag{12}
$$
In fact the loss probability of an individual indicator is $r/(M'p_i)$ up to the two error terms from the single-face discrepancy and the pair bound, which cancels the linear term of the expansion.

For convenience we include the concentration estimate. Until the stop, $0\le X_i-X_{i+1}\le O(N^{-1+a})$ by (10), with conditional mean $O(1/(M'p_i))$. Thus for each $Y$ the centered increments have absolute bound $O(N^{-1+a+\alpha r_0})$ and total conditional variance at most $O(N^{-1+a+2\alpha r_0}\log N)$, since their random parts are the centered increments of $X$ divided by $p_{i+1}^r$. These bounds remain true after stopping. By (9) both are at most $N^{-3/4}$ for large $N$. For a centered increment $V$, use $e^x\le1+x+x^2$ for $|x|\le1$ to get
$$
          \mathbb E_i e^{\lambda V}\le
                          \exp(\lambda^2\mathbb E_i V^2),
                   \qquad \lambda=\pm N^{1/2}/4 .
$$
Iterating with the compensating variance term gives probability at most $2\exp(-c_2N^{1/4})$ for the absolute centered sum at any fixed time to exceed $N^{-1/4}$. Take a union bound over all times and variables.

On the resulting good event, up to and including a possible stopping time, (12) gives
$$
 E_i\le N^{-1/4}+O(N^{-3/4}\log N)
                  +C_2\sum_{\ell<i} E_\ell/(M'p_\ell).
$$
Iterating this inequality multiplies the first two terms by at most
$\exp(C_2\sum_{\ell<j}1/(M'p_\ell))=O(N^{C_2\alpha})$. Take $C_2\alpha<1/16$, with $C_2$ chosen uniformly for the small exponents in (9). Thus with probability $1-o(1)$ there is no premature stop and
$$
                           E_i\le N^{-1/8}\qquad(0\le i\le j).        \tag{13}
$$

At the endpoint put $p=p_j$. Use $p^{1-m}w'_z$ for the remaining words, dividing further by the number of dummy completions in the fixed-class case. By (5), (8), (9) these weights are between $\omega n^{k-q}$ and $\omega^{-1}n^{k-q}$, and their sums on live faces differ from one by at most $N^{-1/8}<\omega^{B_0}$ by family 1. All rooted tests retain a proportion at least $\tfrac12 p^r$ of the initial choices by family 2. Their densities relative to $n^v$ are therefore $\gg\eta_*^{qh}p^{r_0}>\omega$. For an inactive face of a template the atom is zero, so deletion does not create any further restriction. The integer span was checked in §4. These are the hypotheses of [K, Theorem 7.3 or 3.1], respectively. Thus **every** list satisfying (13) has an exact completion.

## 6. Recovering the count

The probability of a fixed good ordered list $(z_0,\ldots,z_{j-1})$ is $\prod_{i<j}w'_{z_i}/Z_i^*$. Choose any exact completion $W$ containing it and $D$. By (4), (5), (8),
$$
 \sum_{i<j}\log w'_{z_i}
    =-\mathcal H_f+\sum_{z\in W} f_z
               +O\big((R+|D|)\log N+M'N^{-1/8}\big).
$$
Also $\sum_{i<j}\log p_i=\log(M'!/R!)-j\log M'=-M'+O(R\log N)$ by Stirling's formula. Using (11)–(13), the log probability is therefore
$$
      -\mathcal H_f+\sum_{z\in W}f_z-j\log M'+mM'
                      +O\big((R+|D|)\log N+M'N^{-1/8}\big).
$$
Assign each good list to one such completion. The lists have total probability at least $1/2$, while a given completion receives at most $M'!/R!$ ordered lists. Summing proves
$$
              \log Z_f\ge\mathcal H_f-(m-1)M
                      -O\big((R+|D|)\log N+M'N^{-1/8}\big).
$$
Combining with §3 proves (2) and (3), for instance with $\xi=\min(\alpha/2,1/10,(1-a)/(2(m-1)))$.

## 7. Evaluating the formula

For separated completions put $S=T(z)$, $r=k-|S|$, and let $U_S(x)$ count the words of $C$ with specified old values $x$ on $S$. Write
$$
 R_S(x)=\sum_{j=0}^r(-1)^j e_j(s_i:i\notin S)N^{r-j}
                -(-1)^r\binom{t+r-1}{r}U_S(x),
        \qquad L_S=\prod_{i\notin S}(N-s_i),
$$
where $e_j$ is elementary symmetric. By [S, §4] each separated solution has prescribed total mass $R_S(x)$ on words of exact old pattern $(S,x)$. This holds also for fractional solutions by the same marginal inversion. The entropy optimizer distributes that mass uniformly, hence
$$
               \mathcal H_0=\sum_{S,x:\ R_S(x)>0}
                         R_S(x)\log\frac{L_S}{R_S(x)} .
$$

For an incomplete array at the boundary $N=(t+1)s$ whose hole has order $s$, assume the divisibility test [B, (1)] and sufficiently large $s$. Here $M=N^k-s^k$. With $r_u$ as in [B, (2)], all positive type totals are forced by the margins and there are $\binom d{k-u}$ types at level $u$. Thus the logarithm of the number of incomplete arrays equals
$$
    \sum_{\substack{1\le u\le k\\r_u>0}}
        \binom d{k-u}s^k r_u \log\frac{t^{t+u}s^t}{r_u}
           -(m-1)(N^k-s^k)+O(N^{k-\xi}).
$$
For $t=1$ this also follows by independent parity blocks. Finally, for an empty prescription without any restrictions the uniform optimum gives $N^k(t\log N-(m-1))+O(N^{k-\xi})$ for the logarithm of the total number of MDS codes. The main term for $t=1$ is the familiar Latin hypercube count, not a novelty claim.

## References and dependencies

* [S] [Asymptotically sharp MDS embeddings with a prescribed old box](sharp-mds-embeddings.md), §§2–4.
* [B] [The boundary order for incomplete orthogonal arrays](boundary-incomplete-arrays.md), §§2–4.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Theorem 1.8](https://arxiv.org/pdf/1802.05900#page=5), [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11), [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18) and [Theorem 7.3](https://arxiv.org/pdf/1802.05900#page=54).
* [LL] N. Linial and Z. Luria, [An upper bound on the number of high-dimensional permutations](https://arxiv.org/pdf/1106.0649#page=4), Theorem 1.4.
* [KSW] M. Kwan, R. Safavi and Y. Wang, [Counting perfect matchings in Dirac hypergraphs](https://arxiv.org/pdf/2408.09589#page=3), Theorem 1.7.
