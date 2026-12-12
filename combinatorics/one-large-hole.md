# All orders for incomplete orthogonal arrays with one large hole

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 在强度 $k$、列数 $k+t$ 的指数一正交表中，指定一个阶 $s$ 的完整子表。固定 $k,t$，让 $s$ 充分大。外表阶数的下界是 $(t+1)s$，恰好压在下界上还有一项整除条件；但只要多出**一个**字母，这项限制就彻底消失，以后每个整数阶都可以。例如强度三、五列时，$s$ 为奇数，外阶 $3s$ 不可能，$3s+1$ 就可以。困难在于少量必须添回的行不能按常密度处理。我们先把这些行单独分批，控制它们在一维投影上的分布，也控制两个新字母同时出现时的余数，再对剩余部分用稠密设计分解。结论针对完整子表，不能把任意部分码直接代入。

## 1. Spectrum and proof outline

Fix integers $k\ge2$, $t\ge1$, and put $d=k+t$. In each of the $d$ positions choose $s$ old letters among $N>s$ letters, the rest called new. Use disjoint alphabets, with labels fixed throughout. An **incomplete orthogonal array** in this paper is a set of words whose projection on every $k$ positions covers every tuple exactly once except the all-old tuples, which it misses entirely.

**Theorem.** For all sufficiently large $s$ depending only on $k,t$, such an array exists if and only if either

* $N>(t+1)s$, or
* $N=(t+1)s$ and every prime $p\mid t$ with $p<k$ divides $s$.

Consequently these are precisely the larger orders into which a given **full** index-one orthogonal array of strength $k$, length $d$ and order $s$ embeds. The embedding preserves the letters. One simply adds or removes the prescribed full array. Such full arrays exist for all sufficiently large orders by [K, Theorem 1.7].

For the classical lower bound [M], fix old letters in $k-2$ positions. The remaining $N^2-s^2$ words have at most one further old letter, and the number with one is $(t+2)s(N-s)$. Subtraction gives a particularly useful identity:

$$
       N^2-s^2-(t+2)s(N-s)=(N-s)\big(N-(t+1)s\big).                 \tag{1}
$$

The equality case, including its exact arithmetic restriction, is [B, Theorem 1]. When $t=1$, every $N\ge2s$ works, even without the largeness assumption. Start a Latin square with $s$ rows: put cyclic Latin rows of order $s$ on the old columns, and the first $s$ cyclic rows of order $N-s$ on the new columns, using the corresponding symbols. Extend one row at a time by a perfect matching of the regular bipartite graph of missing column-symbol pairs. The resulting binary quasigroup has the old letters as a subquasigroup. Iterating the operation gives a $k$-ary quasigroup with the same property; removing its old subarray gives the result.

Assume now $t\ge2$ and set
$$
                h=N-(t+1)s,\qquad L=N-s=ts+h.
$$
For any fixed $\epsilon>0$, the case $h\ge\epsilon s$ follows for large $s$ from [S, Theorem 1] applied to a full old array, since then $h\gg_\epsilon N$. Thus it remains to prove the assertion for
$$
                            1\le h\le\epsilon s,                     \tag{2}
$$
where we may choose $\epsilon>0$ sufficiently small as a function of $k,t$. All constants below can be taken uniformly in this range.

The old positions of a word form its **pattern** $T\subseteq[d]$. No word can have $k$ old letters. Among the remaining patterns call those with $|T|=k-2$ **thin**, and all others **thick**. Identity (1) prescribes exactly $Lh$ words through any fixed old tuple of a thin pattern, with all other letters new. Thus the proportion of this layer can go to zero. There are three steps:

1. Identify the integer constraints on the thin words which ensure the thick remainder belongs to the right lattice (§2).
2. Build the thin layer as several lower-strength decompositions. Their margins must meet some common congruences, but can be individually dense (§§3–5).
3. Use the thick patterns to complete the array (§6). The zero-density layer is no longer part of this last decomposition problem.

We use the decomposition theorems of Keevash [K], in the labelled and typed forms detailed in [S] and [B]. The probability estimates below are for preparing inputs to these theorems, not for rounding their output.

## 2. The lattice left by the thin layer

Label the old letters in each position by $\mathbf Z/s$, and the new letters by $\mathbf Z/L$. A packing means that no $k$-tuple is used more than once. We will construct a packing $W$ of thin words with the following properties.

**(i)** For every thin $T$, every fixed tuple on $T$, every position outside $T$ and every specified new letter there, there are exactly $h$ words of pattern $T$ through these data.

**(ii)** For every $k-1$ positions and every choice of their values, at most $\binom d{k-2}h$ words of $W$ use these values.

For the next conditions fix old letters on $I$ and two new letters on $J=\{j,l\}$ disjoint from $I$, $j<l$. For a thin $T$ containing $I$ and disjoint from $J$, write $w_T$ for the number of its words through all these letters, and $c=y_l-y_j\in\mathbf Z/L$ for the difference of the new letters.

**(iii)** If $|I|=k-3$, require
$$
                       \sum_T w_T\equiv(t+1)s\pmod2 .                \tag{3}
$$

**(iv)** If $v=k-2-|I|\ge2$, require
$$
                  w_T=s^{v-2}D(c),\qquad D(c)\equiv s^2\pmod t,       \tag{4}
$$
with the same integer function $D$ for all the indicated choices. Conditions on negative set sizes are ignored.

Let $G$ consist of the required $k$-tuples not already covered by $W$. Each $k$-tuple with at least one new letter is in a thick pattern, since for exactly $k-2$ old letters one can add an old position, and otherwise one may take all remaining positions new.

**Lemma.** If (i), (iii), (iv) hold, the indicator of $G$ is an integer combination of the $k$-projection vectors of thick words. The individual terms may use already covered faces.

*Proof.* Use the integral tensor basis of [B, §3] separately on the two classes at each position: an anchor unit vector and the difference of each other unit vector from the anchor. The coefficient with differences at a given set of positions and particular nonanchor letters there is precisely the margin with those letters fixed. A tensor having these differences and anchors elsewhere contributes this same coefficient to each projection retaining those positions within its pattern and zero to other projections.

Fix the positions with differences, say $I$ old and $J$ new, and their actual letters. Here $J$ can have any size. Put $v=k-|I|-|J|$. There are $t+v$ remaining positions. Use one integer unknown $m_A$ for each subset $A$ of those positions such that the pattern $I\cup A$ is thick. For every subset $R$ of the remaining positions with $|R|\le v$ solve
$$
 \sum_{A\supseteq R}m_A
 = s^{|R|}\big(N^{v-|R|}-{\bf1}_{J=\varnothing}s^{v-|R|}\big)
       - W(I,J;R),                                                 \tag{5}
$$
where the last term counts thin words through the fixed letters, old also on $R$. Indeed one obtains (5) by requiring old letters on $R$ and summing over the two statuses on any other $v-|R|$ free positions. Conversely inclusion-exclusion on positions required new gives all the original projection equations. Every summand coming from $W$ is counted once since $W$ is a packing.

* If $|J|\ge3$, all sizes $0,\ldots,v$ are available: set larger unknowns to zero and solve downwards by subtraction.
* If $J=\varnothing$, size $v$ has right side zero. The maximum available size is $v-1$, with value $s^{v-1}L$ on each such set. The missing size $v-2$ is automatic: its right side by (i) and (1) is
$$
                    s^{v-2}(N^2-s^2-Lh)=(t+2)s^{v-1}L .
$$
  This is the sum of the $t+2$ immediate larger values. Smaller sets follow by subtraction.
* If $|J|=1$, size $v$ is available with value $s^v$. The missing size $v-1$ has right side $s^{v-1}(N-h)=(t+1)s^v$ by (i), again the sum of the immediate larger values. As before omit any negative sizes and solve downwards.

If $|J|=2$, the available sizes are $0,\ldots,v-1$ and $v+1$. Only size $v$ needs consideration. For $v=0$ put the entire right side on one singleton. For $v=1$, the desired sums at the $t+1$ singletons are $s-w_{I\cup R}$; one has to assign signed integers to pairs with these vertex sums. The integer span of the pair vectors consists of all vectors of even total: differences of unit vectors and a vector of sum two are generated since there are at least three vertices. Thus (3) suffices. For $v\ge2$, the right side at size $v$ is $s^{v-2}(s^2-D(c))$ by (4). It is independent of $R$ and divisible by $t$. Give every $(v+1)$-set this number divided by $t$, since each $v$-set has exactly $t$ such extensions. This proves (5) in all cases, hence the lemma.

## 3. Thin batches and the two-new-letter tables

For $k=2$ there is just the all-new thin pattern. Use a strength-two index-one array of length $d+1$ and order $L$ from [K, Theorem 1.7]. Take the sections at $h$ distinct values in the last coordinate and drop that coordinate. Each section covers every letter of each part once; together they form a packing. This gives (i), (ii) and there are no other conditions. In this case proceed to §6.

Suppose $k\ge3$. For each thin pattern $T$ we will form $h$ batches numbered by $\ell$. Within one batch, each tuple on $k-1$ positions is to occur either once or not at all. We first prescribe exactly which ones occur. For
$$
       I\subseteq T,\qquad J\subseteq[d]\setminus T,\qquad
       |I|+|J|=k-1,\qquad b=|J|\ge1
$$
write $H_{T,\ell,I,J}(x_I,y_J)\in\{0,1\}$ for the required indicator. Its nominal density is
$$
                            \rho_b=(s/L)^{b-1}.                     \tag{6}
$$
All the tables with $b=1$ are identically one, which will give (i). If these batches can be realized as a joint packing, (ii) follows as well.

For $b=2$, let $c$ be as in §2 and, if $I$ is nonempty, put
$$
                     \sigma=\sum_{i\in I}x_i\pmod{s}.
$$
The indicator will depend only on $c$ and, when present, $\sigma$. Fix $I,J$ for the moment. The possible patterns are the $t+1$ choices $T=I\cup\{a\}$, $a\notin I\cup J$. We require that the sum over these choices and all batches at each cell have parity
$$
                              P=(t+1)s\bmod2 .
$$
This gives (3) because $I,J$ specify $k-1$ letters. Each row with $\sigma$ fixed (or the single row without $\sigma$) must have $s$ ones among the $L$ columns $c$, to agree with the $b=1$ tables.

**When $k=3$.** For each $J$ there are $m=(t+1)h$ rows, indexed by $(a,\ell)$, and no $\sigma$. Choose column totals of parity $P$ between zero and $m$, summing to $ms$. This is possible since $ms\equiv PL\bmod2$ and $1\le ms/L\le m-1$, so rounding to the two adjacent allowed values suffices. Fill each column with that many ones, cyclically around the rows, continuing from one column to the next. Every row has sum $s$. Apply an independent uniform permutation of the $L$ columns for each $J$. A single row is thus a uniform $s$-subset. The construction of the tables is complete in this case.

**When $k\ge4$.** We also need the column total over $\sigma$ in every bit table to be a number $d_\ell(c)$ independent of $I,J,T$, with
$$
 \sum_\ell d_\ell(c)=D(c),\qquad
 d_\ell(c)=s^2/L+O_t(1),\qquad
 \sum_c d_\ell(c)=s^2.                                             \tag{7}
$$
Choose $D(c)\equiv s^2\bmod t$ with sum $hs^2$ and entries within $t$ of $hs^2/L$. This is possible since $L=ts+h$. Then (4) will follow: to count words with $v\ge2$ old positions still free within $T$, specify all but one of those positions as well. This tests a $b=2$ table. Summing over these $v-1$ letters sweeps through each $\sigma$ exactly $s^{v-2}$ times. Now use (7) and sum over batches.

We arrange the following extra parity condition to keep the number of bits per table bounded independently of $h$. Partition the batches into pairs and, for odd $h$, one singleton placed first. Attribute parity $P$ to the first group and zero to the others. For each group $U$ of size $g=1$ or $2$ let $P_U$ be this parity. We require the totals $D_U(c)=\sum_{\ell\in U}d_\ell(c)$ to satisfy
$$
                             (t+1)D_U(c)\equiv sP_U\pmod2.            \tag{8}
$$

Start with the real matrix $gD(c)/h$ indexed by $U,c$. Its row sums are $gs^2$ and column sums $D(c)$. For $t$ odd, $P=0$ and (8) is automatic. Round to integers preserving both sets of sums. For $t$ even, first subtract $sP_U\bmod2$ in each cell and divide by two. The margins remain integral since $D(c)\equiv s^2\equiv sP\bmod2$ and $gs^2\equiv LsP_U\bmod2$ (the singleton is used exactly when $h$ is odd). Round, double and restore the residues. This gives $D_U(c)=gs^2/L+O_t(1)$. For each group round the matrix having $g$ identical rows $D_U(c)/g$ in the same manner, now without parity restrictions. This yields (7)–(8). Here and below the elementary rounding fact for a matrix with integral margins follows by adjusting entries alternately along an even cycle of fractional cells until another entry is integral: every nonempty fractional row or column contains at least two such cells. No entry leaves its original floor-ceiling interval.

For each $I,J,U$ independently, make an $s$ by $L$ table on $\sigma,c$. A cell is a vector of $m=(t+1)g$ bits indexed by $(a,\ell)$, $\ell\in U$, with total of parity $P_U$. Start with independent draws, each exchangeable over the bits with individual mean $s/L$ and all vectors of the permitted parity having probability bounded below by a positive constant. In fact $ms/L$ stays a fixed distance inside the interval of permitted total weights: $t\ge2$, $m\ge t+1$ and $\epsilon$ is small. A small fixed uniform component and a suitable mixture of the two extreme levels suffice.

Prescribe row totals $s$ for each bit and column totals $d_\ell(c)$ for each bit $(a,\ell)$. The margins agree by (7), and every line has the required parity: for columns this is (8), and for rows it is $(t+1)gs\equiv L P_U\bmod2$. The deviations from expectations are bounded. Apply [R, §§5–6] to these independent vector choices. With probability $1-O_A(s^{-A})$ for any fixed $A$, they can be repaired to the stated totals, preserving the parity in each cell and changing at most $O_A(\sqrt{s\log s})$ cells of each line. To recall why the only local condition is parity, the vectors $e_i-e_m$ for $i<m$ together with $e_{m-1}+e_m$ generate the even-sum lattice; each is a difference of allowed bit vectors at either parity since $m\ge3$. Summing the repaired vectors over the groups gives exactly the parity needed in (3).

## 4. Completing the higher margins

Continue with $k\ge4$. We prescribe the remaining $H$ tables so that the $(k-1)$-margins in each batch are consistent, meaning that they induce the same count at every common lower tuple.

For nonempty new-coordinate sets $J$ first put
$$
   D_{\ell,\{j\}}=s,\qquad D_{\ell,\{j,l\}}(y_j,y_l)=d_\ell(y_l-y_j)
                                \quad(j<l).
$$
Here $D_{\ell,J}$ is an auxiliary array on new letters alone, distinguished from the group totals $D_U$ in (8). For larger $|J|=b\le\min(k-2,t+2)$ choose integer arrays satisfying
$$
  D_{\ell,J}=s\rho_b+O_{k,t}(1),\qquad
  \sum_{y_j}D_{\ell,J}(y_J)=sD_{\ell,J\setminus\{j\}}(y_{J\setminus\{j\}})
                  \quad(j\in J).                                  \tag{9}
$$
This recursion already holds at $b=2$ by (7).

Here is an explicit justification of (9). The desired line sums agree on overlaps by the preceding step. Their deviation from those of the constant table $s\rho_b$ is $O(s)$ since $L\rho_b=s\rho_{b-1}$. There is a real correction of size $O(1)$: for each nonempty subset $A$ of axes take the common discrepancy summed over those axes, divide it by $L^{|A|}$, extend constantly on $A$, and add with sign $(-1)^{|A|+1}$. Each term is $O(1)$, and summing in any single direction cancels all but the required discrepancy. There is also an integer table with these line sums, without the bound: use the anchor-difference tensor basis of §2. Each proper difference set has a coefficient supplied by the lower margins, consistently, and the full difference coefficients may be set to zero. The difference between the real and integer solutions has zero line sums. Expand it in products of consecutive differences $e_i-e_{i+1}$ on each axis, with the $L$ indices ordered linearly. These products form a basis of the zero-line-sum space, and each cell is in at most $2^b$ products. Rounding their coefficients to integers and adding to the integer solution preserves all margins and stays within $2^b$ of the real solution. This proves (9).

For each $T,\ell,I,J$ with $b\ge3$, start with an independent Bernoulli table of mean $\rho_b$, on the variables
$$
          (\sigma,y_J)\quad\text{if } I\ne\varnothing,
                \qquad y_J\quad\text{if } I=\varnothing .
$$
Use independence also between different such tables and from the random choices in §3. On summing in $y_j$ require the line total $D_{\ell,J\setminus\{j\}}$. On summing in $\sigma$, if present, require $D_{\ell,J}$. These conditions agree on overlaps by (9). They are within $O_{k,t}(1)$ of the expected line sums by (6),(9), and both bit probabilities are bounded below. Apply [R, §5] to repair each table, with the same line cost and failure bounds as in §3.

To check consistency, consider two $(k-1)$-sets in the batch meeting in $k-2$ positions. If the common tuple is all old the induced total is $L$. Otherwise, with $J'$ its nonempty set of new positions, the total is $D_{\ell,J'}$. Indeed, summing over one old letter sweeps out $\sigma$, and summing over an added new letter uses the specified line sums, including those for $b=2$. With $k=3$ the same assertion uses only $D_{\ell,\{j\}}=s$ and the row sums. Any two $(k-1)$-sets containing a smaller set are connected by single replacements keeping that set, proving consistency at all lower ranks.

## 5. Realizing the thin batches without collisions

For one pair $T,\ell$ use the $d$ parts of that pattern, of sizes $s$ or $L$. Write $G_*$ for the $(k-1)$-graph given by the ones in the $H$ tables. We will decompose it into the projections of words. We must also prevent collisions with earlier batches at rank $k$, not just prevent repetitions within the current batch.

**Joint supply of extensions.** We use [K, Theorem 7.3] as in [S, §2], now at rank $k-1$. All test sizes in [K, Definitions 2.8–2.10] are bounded in terms of $k,t$. For the moment ignore earlier batches. Test any fixed part-respecting injection on the rooted vertices of one of these bounded configurations. Map the remaining vertices by uniform injections in their respective parts, avoiding the fixed images. We may be asked to find specified $(k-1)$-faces of $G_*$, each involving at least one free vertex. Before the repairs, the expected fraction of injections meeting all these tests has a positive lower bound. Indeed in one batch, different $(I,J)$ use independent random tables. Within one table repeated requests for the same cell are identical, and distinct cells are independent. In the $k=3$ permutation case the probability of including a bounded number $a$ of distinct columns of a row is $(s)_a/(L)_a$ with falling factorials, again bounded below.

We also need degrees. Fix an arbitrary tuple on one $(k-1)$-set with $b$ new positions, and test all **other** $(k-1)$-sets of the same word for membership in $G_*$. Before repairs the expected number of extensions is exactly
$$
 s^{b-1}L^{t+2-b}
      \prod_{(I',J')\ne(I,J)}\rho_{|J'|}
   =L^{t+1}\prod_{I',J'}\rho_{|J'|}=:D_*=\Theta(s^{t+1}),             \tag{10}
$$
independent of the initial tuple. This uses only one bit from each of the other tables. In particular the vector dependence in §3 is between **different** batches or patterns, not among distinct tables of a single batch.

All the normalized test counts, including the degrees divided by the unconstrained numbers of extensions, are within $o(1)$ of expectation simultaneously with high probability. For a fixed test, changing one independent cell vector or one scalar bit affects at most the fraction of injections querying that cell. This fraction is $O(1/s)$: expose one free letter of the relevant face last. Varying it runs without repetition in $\sigma$, the difference $c$, or an individual new coordinate, with at most a bounded number of values forbidden by injectivity. The sum of the fractions is $O(1)$ since there are boundedly many queries per injection. Hence the sum of squared bounded differences is $O(1/s)$. The bounded differences inequality gives failure probability $2\exp(-\Omega(s^{1/3}))$ for tolerance $s^{-1/3}$. For the permutations at $k=3$, expose their entries in order: interchanging two columns changes the fraction by $O(1/s)$, so the same estimate follows by the bounded-difference martingale inequality for the $O(s)$ revelations, coupling two choices by a swap. There are only polynomially many tests, roots and batches. The repairs also succeed simultaneously by taking $A$ sufficiently large in their failure bounds. They change the fraction in any test by $o(1)$, by the same last-letter argument and the bound on changes on **every** line. Fix such repaired tables.

**Sequential avoidance.** Process the pairs $T,\ell$ in any order. Within the current $d$ parts take the complex $\Phi$ of all part-respecting partial choices except those containing a $k$-tuple already used in an earlier batch. This removes the forbidden faces and all their supersets, but no $(k-1)$-face. Each earlier batch uses at most one word through a specified $(k-1)$-tuple. Thus each such tuple forbids at most $\binom d{k-2}h$ choices of an additional letter in any further position. In each rooted test for $\Phi$ or $(\Phi,G_*)$, any forbidden face that could newly appear contains a free vertex: a forbidden face entirely on fixed vertices would already contradict the prescribed embedding in $\Phi$. Exposing one free letter last and taking a union bound shows that the loss of extensions is at most $O(h/s)=O(\epsilon)$ as a fraction of all unrestricted injections. The same bound holds in (10). Consequently the extension densities remain bounded below, and all eligible words with all $(k-1)$-faces in $G_*$ may be given the weight $1/D_*$; the resulting sum at every face of $G_*$ is $1+O(\epsilon)+o(1)$.

**Integer span.** Consistency in §4 gives an integer representation of $G_*$ by unrestricted words. This is the single-pattern anchor-difference calculation of §2: the coefficient on a proper set of differences of size at most $k-1$ is its common specified margin, and all larger coefficients can be zero. We can replace any word in this representation by an integer combination of words of $\Phi$ with the same $(k-1)$-margins. Choose alternative anchors independently, one different letter at each position, uniformly within its part. Every hybrid retaining at most $k-1$ original positions uses at least one anchor on each $k$-set. With probability $1-O(\epsilon)>0$ all these hybrids avoid the earlier $k$-tuples by the same union bound. Expand the word tensor as a product of the anchor plus the difference from the anchor. Discard terms with at least $k$ differences, which have zero $(k-1)$-margins. The rest expand integrally into just those hybrids. As throughout, a signed representation in the complex need not be supported only on words all of whose faces belong to the target graph.

These are the hypotheses of [K, Theorem 7.3] with trivial group and complete $(k-1)$-graph on $d$ labels. The parts prescribe the labels uniquely. Choose a fixed sufficiently small density parameter $\omega>0$ first, below the extension bounds and allowing the constant multiples of $n^{-(t+1)}$ in (10), where $n$ is the total size of the parts, comparable to $s$. Then take $\epsilon$ so small and $s$ so large that the regularity error is below the fixed positive tolerance in that theorem. This choice is uniform over all stages. The decomposition obtained has the desired margins, and no two of its words agree even on $k-1$ positions. Induction completes all batches. Their union is a packing satisfying (i)–(iv).

## 6. Completing with thick words

We now have $W$ and the residual $G$ of §2, including when $k=2$. Use the $2d$ classes (old and new per coordinate) and exactly the thick patterns. Give a thick word with $u=k-|T|$ the weight from the equality case [B, (2)–(4)]:
$$
       \nu_T=\frac{r_u}{t^{t+u}}s^{-t},\qquad
       r_u=\sum_{a=0}^{u}(-1)^a\binom{t+u}{a}(t+1)^{u-a}
                       -(-1)^u\binom{t+u-1}{u}.                      \tag{11}
$$
By [B, §2] these coefficients are positive for $t\ge2$, $1\le u\le k$, $u\ne2$. At $L=ts$ they give sum one on every required $k$-tuple. At $L=ts+h$ each extension count of a given pattern changes by a factor $1+O(\epsilon)$, so the sums are still $1+O(\epsilon)$. Retain only words all of whose $k$-faces are in $G$. At any surviving face, losing an extending word requires a collision at a different $k$-set. Expose a letter outside the given face last. Property (ii) bounds the number of forbidden values by $O(h)$, hence the loss in the sums is still $O(\epsilon)$.

Apply [K, Theorem 3.1] in the form checked in [B, §4]. Explicitly, use the full class-respecting complex on $2d$ labels and one trivial-group template per thick pattern. Its scalar vector is one on the $k$-faces of the pattern and zero on the others. The unused positions are isolated. The unique nonzero atom at any supported face is one, and the integer span condition is exactly the lemma in §2. A word of a template has $\Theta(s^d)$ dummy completions on the unused classes, so divide (11) equally among them. These weights are between fixed positive multiples of $n^{k-2d}$ for $n=dN$. The rooted extension tests for each template require membership in $G$ only on its supported faces involving free vertices. As above, (ii) costs only $O(\epsilon)$ in relative density. Taking the density parameter fixed and small and then $\epsilon$ sufficiently small meets the regularity tolerance here as well as in §5. The decomposition covers $G$ exactly. Together with $W$ this proves the theorem.

The use of lower-strength decompositions in §5 matters even at $h=1$: it produces words thin enough not to spoil the final extension tests, but with correlated two-letter margins to correct the integer lattice. The argument concerns a single full hole. It does not settle the exact universal embedding order for arbitrary partial codes.

## References

* [B] [The boundary order for incomplete orthogonal arrays](boundary-incomplete-arrays.md), especially §§1–4.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11), [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18) and [Theorem 7.3](https://arxiv.org/pdf/1802.05900#page=54).
* [M] F. Maurin, [On incomplete orthogonal arrays](https://doi.org/10.1016/0097-3165(85)90060-3), *J. Combin. Theory Ser. A* **40** (1985), 183–185.
* [R] [Repairing dense coloured arrays one margin at a time](dense-margins-repair.md), especially §§5–6.
* [S] [Asymptotically sharp MDS embeddings with a prescribed old box](sharp-mds-embeddings.md), especially §§1–3.
