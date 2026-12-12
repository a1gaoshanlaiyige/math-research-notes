# Counting incomplete orthogonal arrays up to the first admissible order

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 单孔正交表从哪一阶开始存在，和每一阶有多少张表，是不同的问题。这里在全部可行阶上给出有标号总数对数的前两项，余项统一省下一个幂。最接近下界时，某些分型中的行数太少，不适合直接用稠密过程。强度为 $k$、列数为 $k+1$ 的情形尤其容易把稀疏性看错：少量特殊行仍可能在某些局部完全挤满。我们把二元拉丁方按树拼起来，冻结所有出现奇偶异常的行，并用每棵已知子树检查局部的可延拓性。

## 1. A formula on the full spectrum

Fix $d=k+t$ with $k\ge2$, $t\ge1$. As in [O], in each position choose $s$ old letters out of $N>s$. Count sets of words on the labelled alphabets whose projections on every $k$ positions cover every tuple once, except that the all-old tuples are omitted. Write $\mathcal N$ for the count. This is also the number of extensions of any one **fixed full** old array of the same strength and length, when one exists. We do not count permutations of the rows, nor divide by symbol or coordinate symmetries.

Let $m=\binom dk$, $M=N^k-s^k$, $L=N-s$. Say the order is admissible if $N>(t+1)s$, or $N=(t+1)s$ and every prime divisor $p<k$ of $t$ divides $s$. For all sufficiently large $s$, precisely these orders are possible by [O]. Set
$$
 R_u=\sum_{a=0}^u(-1)^a\binom{t+u}a s^a N^{u-a}
                 -(-1)^u\binom{t+u-1}u s^u
                         \qquad(1\le u\le k).
$$

**Theorem.** For some $\xi>0$ depending only on $d,k$, uniformly for all sufficiently large $s$ and admissible $N$,
$$
 \log\mathcal N=
   \sum_{u:\,R_u>0}\binom d{k-u}s^{k-u}R_u
                 \log\frac{L^{t+u}}{R_u}
       -(m-1)M+O_{d,k}(N^{k-\xi}).                                  \tag{1}
$$
Logarithms are natural. In particular the leading term is $tM\log N$ with an error $O(N^k)$; (1) gives the next term as well.

For a word $z$ with exactly $k-u$ old letters put $w_z=R_u/L^{t+u}$, and otherwise put $w_z=0$. For any fixed real numbers $|g_z|\le1$, a uniform incomplete array $X$ satisfies
$$
 \Pr\left(\left|\sum_{z\in X}g_z-\sum_z w_zg_z\right|\ge x\right)
   \le2\exp\left(-x^2/(2M)+O_{d,k}(N^{k-\xi})\right),
          \qquad 0\le x\le M .                                       \tag{2}
$$
This is a macroscopic concentration estimate, not a relative-error count or central limit theorem.

**What remains to prove.** A fixed tuple of old letters on $k-u$ positions occurs $N^u-s^u$ times. Inclusion-exclusion over the other positions shows that it occurs $R_u$ times with exactly those old positions. Indeed there can be at most $k-1$ old letters in a word. The same identity holds for fractional solutions. Thus $w$ is the maximum entropy solution, obtained by averaging over all new symbol permutations and keeping the fixed old letters. The sum in (1) is its entropy
$$
                        \mathcal H=-\sum_{w_z>0} w_z\log w_z.
$$
When $N=(t+1)s$, (1),(2) follow from [E, Theorem 2 and §7]. When $h=N-(t+1)s\ge N^{1-\gamma}$, they follow from [E, Theorem 1], taking a full old array of order $s$, which exists for all sufficiently large $s$ by [K, Theorem 1.7]. Here $\gamma>0$ is fixed and may be decreased, say to be less than $1/10$. The case to treat is
$$
                         1\le h<N^{1-\gamma}.                        \tag{3}
$$
In particular $N\asymp s$. A pattern is a choice of old or new class at each position. Call a pattern **principal** if its weight is positive at the formal substitution $N=(t+1)s$. By [B, §2], for $t\ge2$ these are the patterns with at most $k-1$ old letters other than those with $k-2$ old letters. For $t=1$ they are the patterns with a positive even number of new letters.

Under (3), $w_z\asymp N^{-t}$ on the principal patterns and $w_z=O((h/N)N^{-t})$ elsewhere. This follows from the polynomial for $R_u$ and $L\asymp N$. The number of nonprincipal words in any solution is $O(hN^{k-1})$. All positive weights have $|\log w_z|=O(\log N)$ by integrality of $R_u$. In particular every solution satisfies
$$
                           -\sum_{z\in X}\log w_z=\mathcal H,         \tag{4}
$$
by the forced totals. For the stated leading term at all orders, $w_z=O(N^{-t})$ also follows immediately from $R_u\le N^u$ and $L\ge N/2$; the entropy is between $M(t\log N-O(1))$ and $M\log(N^d/M)$.

## 2. Upper bound and a counting criterion

For the upper bound use the face exposure of [E, §3], with the comparison weights $w$ above. Restrict competitors to words of positive weight, which includes all words in every solution. Each face, meaning a specified tuple on $k$ positions not all old, sees total weight one. Equation (4) gives the first entropy term. The argument only needs an **upper** bound on individual weights: the $O(N^{t-1})$ exceptional competitors at a face contribute $O(N^{-1})$ in total. For $|\theta|\le1$ it gives
$$
 \log\sum_X \exp\left(\theta\sum_{z\in X}g_z\right)
   \le \mathcal H-(m-1)M+\theta\sum_z w_zg_z
                 +\theta^2M/2+O(N^{k-1/(m-1)}).                     \tag{5}
$$
For clarity, given the priority $u$ of a face in one projection class, the nonexceptional competitors are available with probability $u^{m-1}$ since their other faces have distinct covering words. The integrated error is bounded by $\int_0^1\log(1+O(N^{-1})u^{1-m})\,du=O(N^{-1/(m-1)})$. The quadratic term uses the variance bound one for a tilted law on $[-1,1]$. Taking $\theta=0$ proves the upper estimate, and $\theta=\pm x/M$ gives (2) once the lower estimate is proved.

We record the precise variant of [E, §§4–6] for the lower bound. Freeze a packing $F$ of at most $O(hN^{k-1})$ words of positive weight. Cover all remaining faces by principal words only. Suppose this is one labelled or typed problem as in [E], or a bounded number of such problems on disjoint face sets. Write $M'$ for the count in any one projection class of a problem (equal across classes), and assume $M'\asymp N^k$. Use the appropriate complexes for [K, Theorems 7.3 or 3.1], of fixed ranks and with total vertex scales $\asymp N$, and assume the following.

1. The target is in the integer span of the permitted word vectors in the complex. Dummy positions, when present, give $\Theta(N^{q-d})$ choices per permitted word for $q$ class labels.
2. Every rooted test begins with $\gg N^v$ valid assignments of its $v$ free vertices; every face required to survive involves a free vertex. The total number of tests is polynomial and the sizes are uniformly bounded.
3. Every eligible word has weight $w_z\asymp N^{-t}$, and these weights sum to $1+O(N^{-\gamma})$ at every remaining face.

Under these hypotheses the log count is at least $\mathcal H-(m-1)M-O(N^{k-\xi})$ for some fixed $\xi>0$.

Here are details of the tolerance for approximate weights. In each problem perform the weighted greedy process of [E, §5] with $w$ itself. Its family 1 of weighted face degrees starts at $1+O(N^{-\gamma})$ instead of one. The other family starts at one as before. The coefficient bound [E, (10)] is $O(N^{-1})$: for degrees use codegrees $O(N^{t-1})$ and the weight bound, and for rooted tests fixing a tested face fixes a free letter. The estimates [E, (11)–(12)] remain valid with the same derivation since they use the **current** relative errors. For the maximum normalized deviation $E_i$ through the stopping time, the new initial error gives
$$
 E_i\le O(N^{-\gamma})+N^{-1/4}+O(N^{-3/4}\log N)
              +C\sum_{\ell<i}\frac{E_\ell}{M'(1-\ell/M')}
$$
with high probability. Take the exponent $b>0$ for the density parameter $\omega=n^{-b}$ in [E, §4] smaller than the design exponent, with $b B_0<\gamma/4$ for the two fixed regularity exponents $B_0$. Take the stopping exponent $\alpha>0$ sufficiently small for [E, (9)] with the two slack exponents there set to zero, and $C\alpha<\gamma/4$. The stopped process at $R=\lceil M'N^{-\alpha}\rceil$ uncovered faces per class thus has maximum deviation at most $N^{-\gamma/2}$; the premature stopping threshold is never reached. The final face weights rescaled by $(R/M')^{1-m}$ and divided over dummies satisfy the regularity inequalities. The rooted counts are still at least a constant times $(R/M')^{r}N^v$ when $r$ active faces are tested, and the integer span is preserved by deletions. Hence the same exact completion step works.

Finally run the processes independently on the disjoint face systems. In calculating log probabilities, sum the terms $\log w_z$ over all processes together. By (4) their sum is $-\mathcal H+O((|F|+\sum R)\log N)$ after extending any good lists to a complete solution. All other terms of [E, §6] add over systems, including the ordering denominators $M'!/R!$ per system. As $\sum M'=M-|F|$, this proves the claimed lower bound, for example with $\xi$ decreased below $\min(\alpha,\gamma/2)$.

## 3. The thin layer for $t\ge2$

Use as $F$ the packing of all thin-pattern batches from [O, §§2–5]. By (1) of that paper,
$$
                    |F|=\binom d{k-2}s^{k-2}Lh .
$$
Its words have positive weight. By [O, §§2,6], on the remaining faces the principal patterns have the required integer span, and the typed complex gives the dummy and extension hypotheses of §2. At any remaining face the loss of extending principal words to conflicts with $F$ is $O(hN^{t-1})$, by [O, (ii)] and exposure of one letter. Nonprincipal competitors had total weight $O(h/N)$ there. Hence the retained principal weights sum to $1+O(h/N)$, as required. There is one face system with $M'=M-|F|$. This proves the lower bound in this case.

## 4. Latin trees when $t=1$

In this case the words in the vanishing layers of a particular solution might fill nearly all extensions of some lower tuples. We use a controlled solution and freeze **all** words meeting a local defect, even if their final pattern has even parity.

Take a Latin square of order $N=2s+h$ with a subsquare of order $s$ on the old symbols, as constructed in [O, §1]. Think of its equations as triples: any two entries determine the third. The possible counts of new symbols in a triple are $0,2,3$. Call three a defect. For any one fixed new symbol there are exactly $h$ defects through it. Indeed, among the $L$ choices of a second new symbol, exactly $s$ give an old third symbol, by the Latin property and the subsquare. This holds in every orientation of the equation.

Choose a tree with $d=k+1$ leaves and every internal vertex of degree three. Identify each leaf edge with a coordinate. Inscribe the Latin relation at each internal vertex, in any fixed order on its three incident edges, using the same alphabet on all edges with its old and new classes. The resulting leaf words form a full array: with all but one leaf specified, solve from the far branches towards the missing leaf. This determines the entire assignment uniquely. Starting with $k$ old symbols produces only old symbols, so deletion of the all-old subarray gives an incomplete array.

Freeze every word whose tree computation contains a defect. In a uniform full word, with the tree directed towards any one output leaf, the remaining leaf symbols are independent uniform letters. Two input branches at each internal vertex therefore carry independent uniform letters, by induction and the Latin property. The probability of a defect there is $Lh/N^2$, whence
$$
                         |F|\le(d-2)LhN^{k-2}.                       \tag{6}
$$
No frozen word is all old. In a defect-free word the number of new leaves is even by summing the vertex parities: inner edges are counted twice. Every unfrozen word outside the hole thus has a principal pattern.

**The complexes.** Treat each fixed nonempty even set $S$ of new positions as a separate problem, using the corresponding classes of sizes $s,L$. A branch is either component made by cutting an edge, directed towards that edge. Once all its leaf symbols are known, its value on the cut edge and all triples on its side are determined. Call a partial assignment clean if every branch whose leaves are all specified computes without defects. This is a complex $\Phi_S$ by restriction. At a single leaf the outgoing symbol is the leaf symbol itself.

Adding a specified position to a clean tuple excludes at most $O_d(h)$ choices of its letter within its class. Indeed in any newly completed branch all vertices off the path of propagation of this letter are in already completed subbranches. At every vertex on the path the other input is fixed. The propagated input is a permutation of the varied letter on the full alphabet, since all previous steps with one fixed input are permutations. Thus each such vertex excludes at most $h$ values by the defect count. There are boundedly many branches and vertices. The bound applies also when the last leaf is added: different orientations are just additional tests, and no agreement of their computed values is imposed on a prospective full word.

A $k$-face in this pattern is clean exactly when it is the projection of an unfrozen word of the initial tree array. To see this, orient towards its unique missing leaf. The complementary branch detects every defect in the computation. If none occurs the output letter has the required status by parity. Conversely, all branches in a defect-free solution are clean by uniqueness. The full defect-free solution also belongs to the complex. These facts give an integer representation of the surviving faces in $\Phi_S$. Each surviving face of the entire problem belongs to exactly one such $S$: completing the missing position to even parity determines it, and the face was not all old. Thus different systems do not compete for a face.

**Counts in the complexes.** All but $O(hN^{k-1})$ of the faces in any projection of the pattern are clean, by adding letters successively. Hence $M'\asymp N^k$ in each system, with equality of the projection counts also witnessed by the original unfrozen words. Each clean $k$-face extends to $s+O(h)$ full choices of $\Phi_S$. Every one of their faces is clean. In particular $w_z=s^{-1}(1+O(h/s))$ within this pattern, by the polynomial at $N=2s$ or the independent parity blocks of [B, §2]. The sums of the eligible weights are $1+O(h/s)$ as required.

For the rooted tests of [K, Theorem 7.3], every assignment respecting $\Phi_S$ already respects all its required $k$-faces. Add free vertices one at a time by injections in their classes. Each newly tested partial choice costs at most $O_d(h)$ forbidden letters by the clean-tuple bound, and the previously used images exclude a bounded number more. There are boundedly many tests at each step. This gives $\gg N^v$ choices for $v$ free vertices. All conditions of §2 now hold. The count does not require that any subsequently chosen word solve the initial Latin tree equations: the tree provides the frozen packing, the complexes and the integer witness, not a restriction to this one full array.

This proves the lower estimate in (1) throughout (3). Together with (5) and the two outer ranges it proves both assertions.

## References and dependencies

* [B] [The boundary order for incomplete orthogonal arrays](boundary-incomplete-arrays.md), §§2–4.
* [E] [Entropy of MDS completions with prescribed entries](counting-mds-extensions.md), especially §§3–7.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18) and [Theorem 7.3](https://arxiv.org/pdf/1802.05900#page=54).
* [O] [All orders for incomplete orthogonal arrays with one large hole](one-large-hole.md), §§1–6.
