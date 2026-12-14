# The fair endpoint for counting sparse Walsh sums
## A conditional entropy estimate and a local block of the sampling matrix

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　给每个非零的输入盖一枚章，再把它上面的所有输入也盖上章。若一个 $`m`$ 项 Walsh 和只让 $`q`$ 比例的输入带章，能否用 $`O(mqb)`$ 位同时说清它用了哪些频率、哪些输入取零？此前的编码在略偏向零的分布下有效，直接用在均匀分布上会多付一个对数。
>
> 下面把采样矩阵的一小块留给局部移动。若在这块里另找一个带章点不难，就可以共用地址。真正难找的点，其绝大多数必需坐标都挤在同一份见证里。这样的见证又迫使频谱沿一组坐标铺开。两份相距远的见证得分别占用这笔频率预算，于是难找的点反而容易写了。

### 1. Statement

Let $`K`$ be any field of characteristic different from two. Use subsets and binary vectors interchangeably. For a Walsh sum on $`b`$ bits write

```math
F(x)=\sum_{\xi\in A}c_\xi(-1)^{\xi\cdot x},\qquad c_\xi\in K^\times,
 \qquad E=\{X:F(X)\ne0\}.
```

Its activation set is $`\mathcal I=\{X:Y\subseteq X\text{ for some }Y\in E\}`$. Write $`\mu`$ for fair product measure.

**Theorem 1.** Suppose $`b\ge2,\ 1\le m\le2^b,\ 1/m\le q\le1`$. Put $`U=mq`$. Among sums satisfying

```math
|A|\le m,\qquad \mu(\mathcal I)\le q,             \tag{1}
```

the number of pairs $`(A,E)`$, taking the **union over all such fields**, is at most

```math
2^{C U b}                              \tag{2}
```

with an absolute constant. The same estimate counts the joint sign patterns, zeros included, of the sum and its coefficients over the reals. Over a specified finite field the number of sums, including their values, is at most $`2^{C U b}|K|^U`$.

This concerns the upward closure, not just the number of nonzero values. The dependence can be sharp even with both $`m`$ and $`1/q`$ exponential in $`b`$. For $`k=\lfloor b/4\rfloor,\ q=2^{-k},\ m=s2^k,\ 1\le s\le2^{b/4}`$, multiply the indicator of containment of a fixed k-set by an arbitrary s-term sum on the other bits. Counting the choices of the latter spectrum gives $`2^{\Omega(U b)}`$ for large b.

The proof uses [W: Counting real Walsh sums without recording their amplitudes](counting-real-walsh-sums-without-recording-their-amplitudes.md), Lemma 2 and §§4–8. That note gives a bound with $`W`$ replacing U under the hypothesis $`\Pr_p(\mathcal I)\le W p^d`$, where $`d=\lfloor\log m\rfloor`$ and $`0<p<1/2`$ is fixed. It does **not** suffice to take a limit there. We will give the precise replacement for the address step of that proof. Throughout, logs are binary and all constants are absolute. We are counting, with no efficiency condition.

A witness is a minimal member S of $`\mathcal I`$. Every witness satisfies

```math
\log(1/q)\le |S|\le d .                           \tag{3}
```

The left inequality uses its upward cylinder. For the right one, restricting F to S with the other bits set to zero leaves a nonzero multiple of a point mass, so every frequency on S occurs. This also shows that below the indicated range of q only the zero sum can occur. We may exclude that sum. All estimates below are for b sufficiently large.

### 2. Cheap addresses suffice

Here we isolate the input to [W]. Let

```math
k=\lceil\log(m b^{150})\rceil .
```

For a binary $`k\times b`$ matrix P the large labels are $`P\xi`$, and the large table is indexed by $`x\in\mathbb F_2^k`$. Call a frequency of A bad if its label is repeated on A, or if it is either member of a pair $`\xi,\eta\in A`$, possibly equal, with

```math
P(\xi+e_i)=P\eta,\qquad \xi+e_i\ne\eta
```

for some standard basis vector $`e_i`$. Define $`\mathcal E=\{x:P^\top x\in\mathcal I\}`$.

**Proposition 2.** If $`q<1`$, there is a public distribution of P, depending only on the parameters in (1), such that for each F with probability at least $`1/2`$:

* at most $`m b^{-110}`$ frequencies are bad;
* $`|\mathcal E|\le C2^k q`$;
* one can describe, given P and with $`O(Ub)`$ bits, a set $`\mathcal L`$ of table addresses satisfying

```math
|\mathcal L|\le U\,2^{C b^{.99}},\qquad
        |\mathcal E\setminus\mathcal L|\le C2^k q b^{-.05}.          \tag{4}
```

Membership in the address list need not imply activation. In particular, we must not charge one hidden variable per candidate.

We explain at once why this criterion gives Theorem 1. Use the scheme of [W], with its $`q`$ replaced by (1). Its input consists of P at each main round, the bound on bad frequencies for the current residual, and a way of specifying the activated positions on the short tables of the **original** sum. At the first main round use Proposition 2. On every short table the input to the large table is of the form $`R^\top y+z`$ (including the zero translation). The short folds for recovering the original large coefficients in [W, §5] use full row rank R. The candidate matrices of [W, §6] for the b single-bit deletions can also be taken full row rank. Indeed the largest row count is at most $`\lceil\log(512m)\rceil`$; for a uniform full row rank map to l bits the probability of a collision between any specified distinct pair is at most $`2^{-l}`$, and each nonzero $`R^\top y`$ is uniform nonzero. Conditioning on a previously chosen P does not affect these fresh choices. Zero itself is not active.

Thus all short input maps are injective into the large table. There are $`O(\log^2 b)`$ of them, counting also the unselected candidates, of total size $`O(m\log b)`$. As in [W], we can require the following aggregate bounds:

```math
\#\{\text{activated positions}\}\le C U\log b,\qquad
 \#\{\text{activated positions outside the list}\}
                         \le C U b^{-.05}\log b.                    \tag{5}
```

For precision, in each original-coefficient fold require the two bounds scaled by $`m_j/m`$, $`m_j=\lfloor m/2^j\rfloor`$, using the uniform translations and Markov's inequality. Impose also the usual $`O(m_j q)`$ bound for table zero and the singleton bound there. This costs at most a factor two in probability at each fold by increasing the absolute constants. For all deletion candidates together take expectations **before selection** and use Markov, alongside the original per-deletion choice and retry conditions. For the latter one uses a table with at most $`C n_j q`$ activations at dictionary scale $`n_j=\lfloor4m/2^j\rfloor`$ in [W]. The fraction bound on $`\mathcal E`$ and uniformity for nonzero rows suffice. Nothing here assumes independence between positions of one table.

Inside the lists specify the activated positions by subset index among at most $`O(\log^2 b)|\mathcal L|`$ candidates, counting occurrences separately. By (4)–(5) this costs $`O(1+U b^{.99}\log b)=O(Ub)`$ bits, by the binomial sum estimate. Outside the lists use $`O(b)`$ bits per activated position. The lists may be sent by fold, using the scaled bounds and the same candidate universe upper bound per fold: the extra logarithm of $`m/m_j`$ in the binomial estimate sums with weights $`m_j/m`$. For the deletion candidates send the positions together, prior to selecting any of them. Counts and delimiters fit as well. Only activated positions actually used are then treated as variables.

In subsequent main rounds $`s\le m b^{-5}`$ bounds the residual spectrum, the next bound being $`\lfloor s b^{-5}\rfloor`$. Use uniform P with $`\lceil\log(s b^{150})\rceil`$ rows as in [W]. Every nonzero table index gives a uniform original input, so we have the bound for the activated fraction by Markov, and the bad-frequency condition by pair counting for the **fixed current residual**. Write every activated short position in $`O(b)`$ bits: there are $`O(s q\log b)`$ per round, and the geometric tail gives total cost $`O(Ub)`$, including delimiters.

For clarity, the remaining conclusions of [W, §§4–8] needed here are as follows. The first short table in a fold introduces only $`O(m_j q)`$ core variables in the first round (with s replacing m in later rounds). The other shifts are local: [W, Lemma 2] applied to whole sign vectors per bin leaves at most $`m b^{-100}`$ errors on the large labels. A deletion then has four candidate values per label, with at most $`4m b^{-100}`$ exceptions including hidden nonzero labels. Its selected tables use $`O(U)`$ local variables, with at most $`m b^{-11}`$ final errors per deletion. The lift comparison [W, (14)] loses a factor b on the union of discarded labels and still gives the claimed reduction of the residual. These arguments require no randomness of P after its listed conditions hold. In total there are $`O(U)`$ core variables, $`O(U b)`$ bits of symbols and independent-equation addresses, and probability at least $`2^{-O(U b)}`$ for successful public tapes for every representative. The prime-divisor argument of [W, §8] is unchanged: the new address tests are combinatorial and add no field-dependent decisions. This gives (2) by averaging over the tapes.

For $`q=1`$ just write the spectrum and a basis of the Walsh rows at vanishing inputs, recording the characteristic only if at most $`m^{m/2}`$, by the determinant bound. Bounded b is harmless as well. For any pair, over a fixed field, the space supported on E with spectrum in A has dimension at most $`|A||E|/2^b\le U`$, by translating a full rank set of evaluation points and averaging. The finite-field bound follows. The real sign count follows by the hyperplane estimate of [W, §8], using at most $`2^{b+1}`$ forms in this dimension. It remains to prove Proposition 2.

### 3. The hard part of a random fiber

Two ranges in Proposition 2 are immediate. If $`\log(1/q)\le b^{.93}`$, take the whole table as list. If $`\log U\le b^{.93}`$, take a maximal subfamily of witnesses at pairwise Hamming distance greater than $`b^{.95}`$. It has size at most $`4U`$. Indeed all witnesses have size in $`[d-b^{.93},d]`$ by (3), so the intersection of two selected cylinders has measure at most $`2^{-b^{.95}/3}`$ times either measure. The first $`\lfloor4U\rfloor`$ cylinders, if available, have union measure at least

```math
(1-o(1))\lfloor4U\rfloor 2^{-d}>q
```

by the two-term union bound. Write the centers. Every activation misses at most $`b^{.95}`$ bits of some center. These candidate inputs have measure at most $`q\,2^{O(b^{.95}\log b)}`$, by the Hamming ball bound and (3), or by summing the cylinder measures, whose sum is at most $`2q`$. In both cases a uniform P works: take preimages for the list, with the required bounds by expectation and Markov, and count bad frequencies by the union bound. The origin if needed adds only one address.

From now on suppose

```math
\log(1/q)>b^{.93},\qquad \log U>b^{.93}.           \tag{6}
```

Use

```math
L=b^{.6},\qquad \lambda=L/b,\qquad
       \Delta=b^{.39},\qquad r=\lfloor\lambda d-\Delta\rfloor.
```

In particular $`r>0`$. Choose J by independent inclusion with probability $`\lambda`$. For a fair X let

```math
t(X,J)=\Pr(Y\in\mathcal I\mid Y_{J^c}=X_{J^c})
```

with Y fair. The fiber is called hard if $`t(X,J)< b^{20}2^{-r}`$. This property depends only on J and the coordinates of X outside J.

Order the witnesses once and for all. For $`X\in\mathcal I`$, write $`S(X)`$ for the first witness contained in X and

```math
C(X)=\{i\in X:X\setminus\{i\}\notin\mathcal I\}.
```

The latter set consists of the coordinates common to all witnesses contained in X. Write $`a_S`$ for the probability of $`S(X)=S`$ given $`X\supseteq S`$. Equivalently it is the fair measure of a set $`D_S`$ on the coordinates outside S.

**Lemma 3.** For independent J as above and X fair conditioned on activation, except with probability $`O(b^{-.1})`$, if the fiber is hard then

```math
|C(X)|\ge d-b^{.9},\qquad
                  a_{S(X)}\ge 2^{-b^{.95}}.                         \tag{7}
```

**Proof.** In any fixed nonempty fiber of density t the conditional expectation of $`|C(X)\cap J|`$ given activation there is at least $`\log(1/t)`$. Indeed the entropy of uniform X on its activated part is $`|J|+\log t`$, and the sum over J of the one-bit entropies conditional on all the other bits is at most this by the chain rule. Each such entropy is one unless the selected bit is forced, which by monotonicity happens just on the critical event for that bit.

Write H for the hard event. Condition throughout on activation. For fixed X the variable $`|C(X)\cap J|`$ has mean $`\lambda|C(X)|`$ and standard deviation at most $`\sqrt L`$. Hence

```math
\lambda\,\mathbb E[(d-|C(X)|)\mathbf1_H]
        \le \mathbb E[(\lambda d-|C(X)\cap J|)\mathbf1_H]+\sqrt L
        \le \Delta+1+20\log b+\sqrt L .
```

Since $`|C(X)|\le d`$, this proves the first bound with exception probability $`O(b^{-.11})`$.

For the second bound let

```math
p_{S,J}(X)=\Pr(Y_{S^c}\in D_S\mid
                      Y_{S^c\setminus J}=X_{S^c\setminus J}).
```

A useful resampling estimate is

```math
\mathbb E[p_{S,J}(X)\mid S(X)=S]
                          \le a_S^{\,\lambda/(2-\lambda)} .         \tag{8}
```

Indeed, outside S we start with a fair point conditioned to lie in $`D_S`$, then independently refresh each bit with probability $`\lambda`$. For any event D of fair measure a the unconditional probability that the old and refreshed points both lie in D is at most $`a^{2/(2-\lambda)}`$. Here is a short proof of this special hypercontractive inequality. Put $`p=2-\lambda`$. For $`u,v\ge0`$,

```math
\left(\frac{u+v}2\right)^2+(p-1)\left(\frac{u-v}2\right)^2
                         \le\left(\frac{u^p+v^p}2\right)^{2/p}.
```

After scaling to $`u=1+z,v=1-z`$, the even terms in the binomial series for the average are nonnegative. Keep the constant and quadratic terms and use the tangent bound for the power $`2/p`$; endpoints follow by continuity. For the tensor power, the bilinear form of the refresh kernel is positive semidefinite (the character eigenvalues are $`(1-\lambda)^{|\xi|}`$). Split the indicator on the last bit. Use induction for the two diagonal forms on the remaining bits and Cauchy–Schwarz for the mixed form. The last-bit expression is then bounded by the displayed left side with u and v the two section $`L^p`$ norms. This proves the probability bound and (8).

If $`a_S<2^{-b^{.95}}`$, then with conditional failure probability at most $`2^{b^{.52}-b^{.55}/2}`$ we have $`p_{S,J}(X)\le 2^{-b^{.52}}`$. This estimate can be averaged over the first witness **without** counting witnesses. Also, except with probability $`\exp(-\Omega(\Delta^2/L))`$, we have

```math
|S(X)\cap J|\le\lambda d+\Delta                 \tag{9}
```

by the binomial tail bound at fixed X.

Now fix J and the outside bits of a hard, nonempty fiber. Among possible first witnesses satisfying (9), the sets $`V=S\cap J`$ are distinct: for identical V only the earliest applicable witness can occur. Every such V generates a cylinder of measure $`2^{-|V|}`$ in the activated part of the fiber. Thus

```math
\lambda d-2\Delta\le |V|\le\lambda d+\Delta
```

by hardness, for large b. There are at most $`2^{O(\Delta\log b)}`$ possible V. To see this, choose a maximal sublist at distances greater than $`20\Delta`$. Each cylinder has measure at least $`2^{-3\Delta}t`$, and pairwise intersections have measure at most $`2^{-8\Delta}`$ times either cylinder. The first $`\lceil2^{4\Delta}\rceil`$, if present, would already have union measure greater than t. The remaining members lie in the indicated Hamming balls, proving the count.

Finally, in this fiber conditioned on activation, the probability of a particular first S is

```math
2^{-|V|}p_{S,J}(X)/t\le p_{S,J}(X).
```

Indeed, its required bits outside J are already present and the first-witness condition outside S uses only the other bits. The probabilities for first witnesses with $`p_{S,J}(X)\le2^{-b^{.52}}`$ can now be summed over this short fiber list: $`2^{O(\Delta\log b)-b^{.52}}=o(b^{-1})`$. This proves the second assertion. $`\square`$

### 4. Where the hard points can lie

Call a witness S useful if

```math
\Pr\big(S(X)=S,\ |C(X)|\ge d-b^{.9}\ \big|\ X\supseteq S\big)
                                   \ge 2^{-2b^{.95}}.               \tag{10}
```

By Lemma 3, for a fair point conditioned on activation and independent J,

```math
\Pr(H,\ S(X)\text{ not useful})=O(b^{-.1}).       \tag{11}
```

Indeed, for each S meeting the second bound of (7) but failing (10), the conditional probability of the first bound of (7) given that S is first is less than $`2^{-b^{.95}}`$. Average over S again.

The next step uses the spectrum, not just monotonicity.

**Lemma 4.** There is a list of at most $`2^{b^{.9}+5}`$ useful witnesses such that every useful witness is at distance at most $`b^{.98}`$ from a listed one.

**Proof.** For a useful S fix $`R\subseteq S`$, $`|R|\ge d-b^{.9}`$, such that for a fair $`Y\subseteq S^c`$

```math
\Pr\big(C(S\cup Y)\supseteq R\big)\ge 2^{-3b^{.95}}. \tag{12}
```

This is possible because at most $`2^{O(b^{.9}\log b)}`$ choices arise in (10), by deleting at most $`b^{.9}`$ bits from S. In the event in (12), restrict F to $`S\cup Y`$ by zeroing the remaining coordinates. This restriction is nonzero since $`F(S)\ne0`$; it vanishes unless all bits of R are set. Consequently its Walsh coefficients, grouped by their restriction to R, form identical nonzero arrays up to the signs $`(-1)^{|u|}`$ of the R-patterns u. This follows by factoring off the point indicator on R.

For each R-pattern u put $`A_u=\{\xi\in A:\xi_R=u\}`$. All these bins are nonempty. Fix a lightest bin B, of size at most $`2^{b^{.9}+1}`$. At least half the bins $`A_u`$ have size at most $`2^{b^{.9}+2}`$. For every such bin, on the event in (12) there are $`\xi\in A_u,\eta\in B`$ agreeing on $`(S\setminus R)\cup Y`$. In fact the nonzero array has a nonzero entry, and in the restricted sum that entry requires contributors in both bins. This does not assume the absence of cancellation.

If every pair between these two bins differed in more than $`4b^{.95}`$ coordinates outside S, a union bound on agreement on Y would give probability at most $`2^{2b^{.9}+3-4b^{.95}}`$, contradicting (12). Choose one representative $`\xi`$ per such u with at most $`4b^{.95}`$ differences from some member of B outside S. This gives $`M_S\subseteq A`$ with

```math
\begin{gathered}
 |M_S|\ge 2^{d-b^{.9}-1},\qquad
                 \text{all its restrictions to S distinct},\\
 \#\{\xi_{S^c}:\xi\in M_S\}\le 2^{O(b^{.95}\log b)}.
 \end{gathered}                                                        \tag{13}
```

Thus we have forced a large part of the spectrum to lie in a small number of coordinate tubes.

For two useful witnesses separated by more than $`b^{.98}`$, we obtain

```math
|M_S\cap M_T|\le 2^{|S\cap T|+O(b^{.95}\log b)}
                                  \le 2^{d-b^{.98}/3}.
```

Indeed for restrictions to S the coordinates in $`S\setminus T`$ are controlled by the last estimate in (13) for T. The union of the first $`\lfloor2^{b^{.9}+5}\rfloor`$ sets from a separated family, if present, would have size greater than $`2^{d+1}`$ by the two-term union bound, contrary to $`|A|\le m`$. Take a maximal separated family. $`\square`$

Let $`\mathcal B`$ consist of all physical inputs missing at most $`b^{.98}`$ bits of some center in Lemma 4. Describing the centers takes $`O(U b)`$ bits by (6). They have size at least $`d-b^{.9}`$, so

```math
\mu(\mathcal B)\le 2^{-d+O(b^{.98}\log b)}
                                      \le q\,2^{O(b^{.99})}.          \tag{14}
```

We do not claim a small absolute size relative to $`\mathcal I`$. Its purpose is as a pool of potential addresses. By (11) the probability of a hard activation not covered by this pool is $`O(q b^{-.1})`$.

### 5. Protecting the labels

To deal with the remaining, locally abundant activations, we want the sampling matrix P to contain many rows supported on J. First we check that this leaves enough randomness for the labels. This check uses the **original support of frequencies** rather than the witnesses or the physical support.

Let

```math
k_0=\lceil\log m\rceil,\qquad
      h=r+k-k_0,\qquad t_0=k-h=k_0-r .
```

Choose P with its first $`t_0`$ rows independent uniform on the entire cube and its last h rows independent uniform on the coordinate space supported on J. All rows are independent given J. We have $`h\le L+O(\log b)`$, and the last block has $`k-k_0`$ extra rows beyond r.

**Lemma 5.** With probability at least $`1-o(1)`$, P meets the bad-frequency requirement of Proposition 2.

**Proof.** Write $`n=|A|`$. If $`n<m b^{-120}`$, the conclusion is automatic. Otherwise let $`\xi`$ be uniform on A. For fixed J let $`\pi_J`$ be the law of its restriction $`\xi_J`$. We claim

```math
\Pr_{\xi,J}\big\{\pi_J(\xi_J)>2^{-h}b^{-300}\big\}
                                                    \le b^{-600}.     \tag{15}
```

Expose the bits of $`\xi`$ in order and put

```math
w_i=-\log\Pr(\xi_i\mid \xi_1,\ldots,\xi_{i-1})
```

evaluated at the realized bit. The sum is $`\log n`$. Except with probability at most $`2b\cdot b^{-1000}`$, all the $`w_i`$ are at most $`1000\log b`$, by the two choices at each step. At a fixed such word, independently mark the indices in J. Then

```math
\sum_{i\in J}w_i\ge\lambda\log n-b^{.37}
```

except with probability $`\exp(-\Omega(b^{.14}/\log^2 b))`$ by the bounded independent sum estimate (use variance at most $`10^6 L\log^2 b`$).

For any fixed J, the expectation over $`\xi`$ of

```math
\pi_J(\xi_J)2^{\sum_{i\in J}w_i}
```

is at most one. Indeed factor $`\pi_J`$ into conditional probabilities given earlier **selected** bits only. At each selected step the ratio of the new probability to the conditional probability given the full past has conditional expectation at most one. Multiplying in order gives the assertion. By Markov, with exception probability at most $`b^{-1000}`$,

```math
-\log\pi_J(\xi_J)\ge \lambda\log n-b^{.37}-1000\log b
                                  \ge h+300\log b
```

on the preceding good events. The last inequality follows from the slack $`\Delta`$. This proves (15).

Call a restriction heavy if its probability is larger than $`2^{-h}b^{-300}`$. By Markov, except for $`o(1)`$ of J the total probability of heavy restrictions is at most $`b^{-400}`$. For such J also discard from consideration any frequency whose restriction or whose restriction shifted by some $`(e_i)_J`$ is very heavy, meaning probability greater than $`2^{-h}`$. There are at most $`2^h`$ very heavy patterns. Outside the heavy restrictions, their $`b+1`$ preimages under these shifts have total probability at most $`(b+1)b^{-300}`$. Thus the discarded count, including the heavy restrictions, is $`o(m b^{-200})`$.

For every nondiscarded frequency $`\xi`$, and each $`e\in\{0,e_1,\ldots,e_b\}`$, count pairs with a competitor $`\eta\in A`$, $`\eta\ne\xi+e`$. The chance of $`P(\xi+e)=P\eta`$ is $`2^{-k}`$ if the restrictions to J differ, and $`2^{-t_0}`$ otherwise. There are at most $`n2^{-h}`$ competitors of the second kind. Hence the expected number of these coincidences is at most $`2n2^{-k}`$ per nondiscarded frequency and e. Summing, using $`k\ge\log(m b^{150})`$, and applying Markov proves the claim. This counts any bad nondiscarded endpoint, even when its other endpoint was discarded. $`\square`$

### 6. Sharing a small address table

Use P from §5. Except with probability $`o(1)`$ we have $`|J|\le2L`$; assume this size bound when making estimates below. For $`x=(e,v)`$ with $`e\in\mathbb F_2^{t_0}`$, $`v\in\mathbb F_2^h`$, if $`e=0`$ then $`P^\top x`$ is supported on J. It cannot activate by (3), (6). For any fixed $`e\ne0,v`$, the point

```math
X=P^\top(e,v)
```

is uniform on the full cube given J, independently of the h local rows. In particular the large-table fraction bound of Proposition 2 holds with high constant probability by Markov. The number of table addresses with $`e\ne0`$ mapping into $`\mathcal B`$ is at most $`U2^{O(b^{.99})}`$ with high constant probability by (14), since $`2^k\le2m b^{150}`$. The expected number with $`e\ne0`$ giving a hard activation not in $`\mathcal B`$ is $`O(2^k q b^{-.1})`$, by (11). These expectation bounds can use the indicator of the size bound on J; they do not condition on good frequency labels.

For the remaining inputs take the subspace $`V\subseteq\mathbb F_2^h`$ consisting of the first r local coordinates. Mark an exterior label e if

```math
P^\top(e,v')\in\mathcal I
                   \quad\text{for some }v'\in V.
```

The expected number of marked labels is at most $`2^{t_0+r} q\le2U`$ with the size indicator as above. Thus $`O(U)`$ marks suffice with high constant probability. Record them in $`O(U b)`$ bits. This supplies **all** $`2^h`$ addresses above each marked e as candidates.

Fix $`e\ne0,v`$ again. Given J and X, the h local rows still have their original law. If $`v\in V`$, activation already forces a mark. Otherwise the vectors $`v+v'`$ for $`v'\in V`$ are distinct nonzero binary vectors, hence pairwise linearly independent. Therefore, given J and X, the points

```math
X+P^\top(0,v+v'),\quad v'\in V
```

are pairwise independent fair points on the fiber of X. The number of activations among them has mean $`2^r t(X,J)`$ and variance at most the mean. If the fiber is not hard the conditional probability of no mark is at most $`b^{-20}`$. Since the test that X itself is active is fixed in this conditioning, the expected count of nonhard activations missed in this way is at most $`2^k q b^{-20}`$.

Take as $`\mathcal L`$ the union of the candidate addresses from $`\mathcal B`$ at nonzero e and all addresses above the marked labels. Its size is at most $`U2^{O(b^{.99})}`$ under the stated count bounds, since $`h\le L+O(\log b)`$. Apply Markov to the two missed counts. All requirements of (4) and the table fraction bound hold simultaneously with probability at least $`3/4`$ by choosing absolute constants and taking b large. Lemma 5 gives the remaining condition even though it concerns the same P. The descriptions of the centers and the marks meet the bit budget. This proves Proposition 2 and hence Theorem 1. $`\square`$

The local rows serve two different purposes. They supply enough randomness on the projected **frequency** labels because typical restricted words do not have large fibers there. On the **input** side they avoid an extra address cost precisely when the activated fraction of the corresponding fiber is large. Lemmas 3–4 bridge the opposite case. The numerical powers in the construction just separate those tests and are not optimized.
