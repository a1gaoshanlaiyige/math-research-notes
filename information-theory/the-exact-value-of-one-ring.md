# The exact value of one ring
## Conditioning a whole input word, and a family with eight rows

*Research draft. Proposed proof, no external review, formalization or priority claim. We use [P, The price of row variance](the-price-of-row-variance-in-a-singular-channel.md), [C, Cancel the rare word](cancel-the-rare-word.md), [G, An unbounded gap at fixed alphabet size](an-unbounded-gap-at-fixed-alphabet-size.md) and [D, A disk bound for one event](a-disk-bound-for-one-event.md). Here G denotes the indicated gap paper, not the paper on geometric schedules.*

> **导读**　只让接收方响一次铃，不带任何内容，和让它自行挑一个时刻传回此前的全部观测，差别有多大？下面一类信道在 $`\log\log n`$ 这一级没有差别，且能算出精确系数。最小的展示例只用八个输入、十四个输出。码长、错误率和可译列表大小在两种比较中完全相同。
>
> 关键不是给每个字母加一点偏置，而是把一整段本来就可能发出的词分为两组。少数组的方差偏高，其余所有词组成另一组。平时把两组合在一起，输出的概率分布毫无改变；在得分高、少数组还没被排除时，铃声取消接下来的安排。前一篇的圆盘上界正好量出这种做法的极限。

### 1. The result

Fix a finite discrete memoryless channel $`W`$ without input costs. Remove impossible outputs. Suppose that in each column $`y`$ every positive entry is the same number $`w_y`$. Let $`C`$ be capacity in nats, $`Q>0`$ the unique capacity-achieving output, and put
$$
  g(y)=\log(w_y/Q_y),\qquad A=g-C,\qquad V=QA^2=\sigma^2>0.
$$
All rows have $`W_i A\le0`$, called active at equality; $`QA=0`$. In real $`L^2(Q)`$ let
$$
 \begin{split}
    a&=-A^2/(2\sigma),\qquad K=\operatorname{cone}\{W_i/Q-1:W_i A=0\},\\
    b_e&=\|\Pi_K(ea)\|,\qquad c_e=b_e^2/2 \quad(e=\pm 1),\\
    r(i)&=\langle a,W_i/Q-1\rangle=(V-W_i A^2)/(2\sigma),\\
    \nu^2&=\max_{\pi:\,\pi W=Q,\ \pi\ {\rm supported\ on\ active\ rows}}
                                   \sum_i\pi_i r(i)^2 .
 \end{split}                                                         \tag{1}
$$
Projection is metric. The last quantity is a finite linear program over the maximizing input laws. Under each such law $`r`$ is centered. We assume $`\nu>0`$.

Transmit a uniform message in exactly $`n`$ forward uses with list size at most $`d\ge1`$ and error tolerance $`\varepsilon`$. Compare three optimal sizes: $`M_0`$ without feedback, $`M_{\rm bell}`$ allowing one empty ring, and $`M_{\rm packet}`$ allowing one event bearing the whole observed prefix. In either case after each use the receiver may decide from its output history to send the event or stay silent. Both timing and absence are immediately observed at no bit charge. At most one event may occur on any path.

**Theorem.** For average or maximal error, uniformly in $`d`$ and for $`\varepsilon`$ on a compact subinterval of $`(0,1)`$,
$$
 \begin{split}
 c_+ +\sqrt{c_+^2+\nu^2}
 &\le \liminf_{n\to\infty}
          \frac{\log(M_{\rm bell}/M_0)}{\log\log n}\\
 &\le \limsup_{n\to\infty}
          \frac{\log(M_{\rm packet}/M_0)}{\log\log n}
 \le \max_{e=\pm1}\left(c_e+\sqrt{c_e^2+2c_{-e}}\right).
 \end{split}                                                         \tag{2}
$$
The upper bound is [D, (1)]; the new lower bound uses deterministic codes and maximal error. One can of course also take the maximum with [G, (1)]. In particular, if
$$
                          \nu=b_+=b_-=b>0,\qquad c=b^2/2 ,
$$
then for **both** event models
$$
 \boxed{\displaystyle
     \log(M_{\rm event}/d)
      = n C+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
           +\big(c+\sqrt{c^2+2c}\big)\log\log n
           +o(\log\log n) .}                                         \tag{3}
$$
Here $`\Phi`$ is the standard normal distribution function. There is no lattice hypothesis. The tolerances in the proof may depend on the fixed channel. We make no bounded-remainder claim in (3).

For a check on (2), $`\nu\le\min(b_+,b_-)`$. Indeed the residual of the projection of $`ea`$ pairs nonpositively with every active generator. Averaging against a maximizing law gives zero, hence on its support each pairing is zero. Thus $`e r(i)=W_i\Pi_K(ea)`$ there, since the projection has $`Q`$-mean zero, and Jensen proves the claim. Equality for that sign means the projected output function is constant on the support of each row used by an optimizing law in (1). This gives a practical test for the matching case. When some maximizing input has full support the cone is a subspace, so $`b_+=b_-`$ automatically, but Jensen can still be strict.

### 2. Eight inputs and a variable price

Let $`\ell=\log 2`$. Fix $`0<\delta<1/2`$. The input is $`(s,i)`$ with $`s=\pm1`$ and $`i=0,1,2,3`$. Put $`p_s=1/4+s\delta/2`$. Draw $`k=0,1,2`$ with probabilities
$$
                          p_s,\quad 1-2p_s,\quad p_s
$$
and output $`(s,k,i\bmod 2^k)`$. There are $`2(1+2+4)=14`$ outputs. All positive entries of a column equal the corresponding probability. Under the uniform input, $`Q`$ is uniform on the labels at each fixed $`(s,k)`$, and $`g=(1+k)\ell`$. All rows have the same mean $`2\ell`$, which proves capacity and activity by the divergence identity. We get
$$
     C=2\ell,\quad V=\ell^2/2,\quad
     r(s,i)=-s\delta\ell^2/(2\sigma),\quad
     b=\delta\ell/\sqrt2,\quad c=\delta^2\ell^2/4 .                    \tag{4}
$$
Indeed the function $`-bs`$ is the conditional mean of $`a-Qa`$ given the group $`s`$ and belongs to the cone subspace by changing the group probabilities. The remaining component pairs to zero with every generator because the conditional law of $`k`$ within a group is the same on every row. Thus $`\Pi_K(a)=-bs`$ and $`\nu=b`$; (3) follows.

For example, $`\delta=1/4`$ gives coefficient $`0.13026909\ldots`$ for either kind of event. The stationary Gaussian state-tracking model in [C, §2] gives $`2c=0.01501415\ldots`$ instead. More generally the ratio
$$
                       \frac{c+\sqrt{c^2+2c}}{2c}
$$
diverges as $`\delta\downarrow0`$, with the alphabet sizes, capacity and dispersion fixed, and **all** rows used. Take the limit in blocklength separately for each table. Neither the coding gain nor its coefficient is claimed to be large as $`\delta`$ tends to zero: the coding coefficient also tends to zero, but linearly rather than quadratically. This comparison is with the specific Gaussian proxy in [C], not all possible continuous models.

Another example uses two distinguishable erasure channels indexed by $`k=2,3`$. In group $`k`$ an input selects one of $`2^k`$ labels. The output always identifies the group and reveals the label with probability $`1/k`$, otherwise erasing it. Uniform groups with uniform conditional labels give $`C=2\ell`$, $`V=3\ell^2/2`$. The row variances are $`(k-1)\ell^2`$ and the same projection argument gives $`\nu=b=\ell^2/(4\sigma)`$, $`c=\ell^2/48`$. This table has twelve inputs and fourteen outputs.

### 3. Partitioning the input law before transmission

Fix an optimizing $`\pi`$ in (1). Under $`\pi`$ write $`U_i=-r(i)/\nu`$; the random variable $`U`$ is bounded, centered and has variance one. Its sign was chosen so
$$
                      W_i(A/\sigma)^2-1=2\nu U_i/\sigma .             \tag{5}
$$
Fix $`0<u<1`$ throughout the proof and write
$$
 H=\log n,\quad h=\log H,\quad
 p=2^{-\lceil (1-u)\log_2 H\rceil},\qquad
 t_0=n,\quad t_j=\lfloor n H^{-12j}\rfloor,\quad
 J=\max\{j:t_j\ge H^{K_0}\},\quad t_{J+1}=0 .
$$
The cutoff power $`K_0`$ is a sufficiently large fixed constant, say $`10^6`$. Thus $`J\sim H/(12h)`$. Stage $`j`$ goes from $`t_{j-1}`$ remaining uses to $`t_j`$. For each $`1\le j\le J`$, under the product input $`\pi^{m_j}`$ of length $`m_j=t_j-t_{j+1}`$ choose the **upper fraction $`p`$** of the sum of the $`U_i`$'s, splitting ties randomly. Equivalently assign a weight $`q_j(x)\in[0,1]`$ to each word $`x`$ by a threshold on that sum with a fractional weight at equality. Define two word laws by
$$
   \Pi_{j,r}(x)=\pi^{m_j}(x)\frac{q_j(x)}p,\qquad
   \Pi_{j,b}(x)=\pi^{m_j}(x)\frac{1-q_j(x)}{1-p} .
$$
Here $`r`$ denotes a rare tag and $`b`$ the other tag, not the scalar $`r(i)`$ or the length in (3). These are distributions for the **next** stage $`j+1`$. Two facts are decisive:

* For every word in the support of $`\Pi_{j,r}`$,
$$
              \sum U_i\ \ge\ \big(\sqrt{2(1-u)}-o(1)\big)\sqrt{t_j h}.
                                                                        \tag{6}
$$
Indeed $`m_j/t_j=1+O(H^{-12})`$ and $`p=H^{-(1-u)+o(1)}`$. At any fixed multiple of $`\sqrt h`$ strictly between zero and $`\sqrt{2(1-u)}\sqrt h`$ in standardized units, the upper tail exceeds $`p`$ by Berry–Esseen and the Gaussian tail asymptotic, uniformly since $`m_j\ge t_J/2`$. Thus even the split atom lies above the corresponding threshold eventually.
* The mixture of these two laws with probabilities $`p,1-p`$ is **exactly** $`\pi^{m_j}`$. In particular if $`L_{j,l}(v)`$ is the likelihood of the first $`v`$ outputs of this stage under $`\Pi_{j,l}`$ relative to $`Q^v`$, then pointwise at every prefix, including the empty one,
$$
      p L_{j,r}(v)+(1-p)L_{j,b}(v)=1,\qquad
      0\le L_{j,l}(v)\le 1/p_l,\quad p_r=p,\quad p_b=1-p .            \tag{7}
$$
This holds even if the output does not reveal $`U`$. Individual likelihoods can vanish.

The latter identity replaces approximate control of a long mixture product by an exact identity. It is important that the nonrare distribution is the complementary law, not $`\pi^{m_j}`$.

### 4. Code and gates

Use the public tree of [C, §3] with the following parameters. Write $`R=\log(M/d)`$ with $`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+O(h)`$, and
$$
         S_t=\sum_{i=1}^{n-t}g(Y_i),\qquad z_t=(tC+S_t-R)/(\sigma\sqrt t),
              \qquad K_t=\varphi(z_t)/\sqrt t
$$
for $`t>0`$, with $`S_0`$ the total. The density of the standard normal is $`\varphi`$. Take
$$
 \begin{split}
 Jp\overline\Phi(w)&=h^{1/8},\qquad \overline\Phi=1-\Phi,\qquad
 D_0=h^{1/4},\quad w_r=w,\quad w_b=5\sqrt h,\\
 \lambda_j^l&=R-t_j C+\sigma w_l\sqrt{t_j},\qquad
 N_j^r=\lfloor e^{\lambda_j^r}/D_0\rfloor_2,\qquad
 N_j^b=\lfloor e^{\lambda_j^b}\rfloor_2 .
 \end{split}                                                         \tag{8}
$$
The subscript $`2`$ rounds down to a power of two and $`w\sim\sqrt{2u h}`$. From a vertex tagged $`a'`$ of mass $`1/N_{j-1}^{a'}`$ at level $`j-1`$ use $`p_l N_j^l/N_{j-1}^{a'}`$ children tagged $`l`$ of mass $`1/N_j^l`$ for $`l=r,b`$, taking a single root of mass one. The counts are integers for large $`n`$ by the dyadic choice and the diverging log-size gaps, which dominate $`\log H`$.

Draw the stage words on all edges **independently between edges**, using the maximizing product law at the root and $`\Pi_{j,a'}`$ on edges from a level-$`j`$ parent of tag $`a'`$. The new tag of a child does not affect its edge law. The tree through level $`J`$ is public. Independently for each message choose a path by its masses and choose its last word at stage $`J+1`$ by the same parent rule, using fresh randomness. Thus the successive selected tags are independent, with rare probability $`p`$. Averaging over the tree and one assignment, the entire original input word has product law $`\pi^n`$: each stage after the first depends only on the previous tag, and mixing separately gives (7). **Conditional on the tags, letters in a stage need not be independent.**

In stage $`j\le J`$, at the first crossing $`S_t\ge\lambda_j^r`$ ring if some public path through a rare child matches the observed prefix. At the first crossing $`S_t\ge\lambda_j^b`$ ring unconditionally. Use only the first ring. Compatibility means all transitions are positive. No information apart from the time is sent. The levels are ordered and separated by more than $`\max g`$, and $`g\ge0`$. A stage reached in silence starts below its levels. A true rare child always witnesses its gate if reached before any ring.

At a ring in stage $`j`$ with time $`t`$ remaining,
$$
           z_t=C(t-t_j)/(\sigma\sqrt t)+w_l\sqrt{t_j/t}+O(t^{-1/2})
                        \ \ge\ w_l,                                   \tag{9}
$$
where the overshoot is nonnegative and the main expression is increasing for $`t\ge t_j`$ for large $`n`$. Fix $`L=L_0\sqrt h`$ with $`L_0`$ sufficiently large and choose $`L_1`$ so $`z_t\le L`$ implies $`t-t_j\le L_1\sqrt{t_j h}`$. Call rings with the latter time property close. At all close rings $`z_t\le L_2\sqrt h`$ for fixed $`L_2`$.

Use the replacement of [G, (6)–(7)]. At a close ring the new word has independent letters drawn from an active mixture with output
$$
               \widehat q_t=Q(1+b_+ w D_+/\sqrt t),\qquad
               D_+=\Pi_K(a)/b_+ .                                    \tag{10}
$$
Such a mixture exists by a conic representation filled out with a maximizing law. At other rings use $`\pi`$ and $`\widehat q_t=Q`$. Draw all replacements independently in advance, per message and possible ring time. Test own success at $`S'\ge R`$ where
$$
            S'=S_0-\sum_{\rm after\ ring}\log(\widehat q_t(Y_i)/Q(Y_i))
$$
uses the replacement chosen at the ring. The sum is zero without a ring. The receiver need not send its tag decision, and the sender needs only the time to choose the replacement.

### 5. Interference and spurious rings with a nonproduct edge

We verify the changes to [C, §§4–6] and [G, §§4–5], rather than applying their independent-letter estimates inside a conditioned word. Use independent reference outputs $`\mathbb Q=Q^n`$ and average over the public tree at fixed observations by $`\mathbf E`$. Put
$$
 \psi_0=h^{-1}1_{\{0\le S_0-R\le h\}},\qquad
 \psi_1=e^{R-S_0}1_{\{S_0\ge R\}},\qquad
            \langle X\rangle_i=\sqrt n\,E_{\mathbb Q}[\psi_i\,\mathbf E X].
$$
For a prefix in stage $`j`$ form $`Z_{j,l}(t)`$ by multiplying the mass of matching children tagged $`l`$ by $`e^{S_t}`$, excluding descendants of earlier completed vertices tagged $`a'`$ at level $`i'`$ with $`S_{t_{i'}}\ge\lambda_{i'}^{a'}`$. At the stage end put $`X_{j,l}=1_{\{S_{t_j}<\lambda_j^l\}}Z_{j,l}(t_j)`$. These masks are deterministic for a fixed word of observations and remove no possible unreported matches: at a rare crossing without a ring there were no compatible rare children.

Set $`U_1(t)=1`$ and otherwise
$$
                    U_j(t)=\sum_l L_{j-1,l}(t_{j-1}-t)\,X_{j-1,l} .
$$
A single edge from a parent of tag $`a'`$ matches the newly observed segment of length $`v`$ with probability
$$
                   L_{j-1,a'}(v)\exp(-(S_t-S_{t_{j-1}})).
$$
Indeed for each matching input word the likelihood is exactly the product of the $`w_y`$ on that segment, irrespective of dependence among the inputs. At the root use likelihood one. Thus conditional on earlier levels the two random tag masses are independent, with conditional means $`p_l U_j(t)`$ and variances at most $`(e^{S_t}/N_j^l)p_l U_j(t)`$ by the independent draws **between** edges. By (7), $`\mathbf E U_j(t)\le1`$ for every fixed prefix.

Write $`E_{j,l}=X_{j,l}-\mathbf E_{j-1} X_{j,l}`$ for the centered completed mass conditional on earlier levels. Define
$$
                   \mathcal A=p^{-1}\sum_{j=1}^J\sum_l |E_{j,l}|.
$$
By (7) and induction $`U_j(t)\le 1+\mathcal A`$ at every prefix and
$`\sum_l L_{J,l}(m_J)X_{J,l}\le 1+\mathcal A`$. Indeed each pair of conditional means is multiplied in the next stage by likelihoods whose weighted sum is one; masks only decrease these means, and each new centered error is charged at most $`1/p`$ once. For $`i=0,1`$ we have
$$
 \langle 1\rangle_i=O(1),\qquad
 \langle\mathcal A^2\rangle_i=O(H^{-10}),\qquad
 \langle 1_{\{S_{t_j}\ge\lambda_j^l\}}\rangle_i
                   \le C_1(\overline\Phi(w_l)+H^{-10}).               \tag{11}
$$
Constants denoted by $`C_1,c_1`$ may change with the estimate. Here are the details. Under $`\mathbb Q`$, each sum of $`m`$ increments has interval probabilities at most $`C_1(1+r')/\sqrt m`$ at length $`r'`$ by Berry–Esseen. This bounds the first bracket immediately. The part of $`\psi_1`$ beyond $`S_0-R>h^2`$ contributes $`O(e^{-h^2/2})`$ by summing unit intervals. In the other part a gate implies a centered suffix deviation at most $`-\sigma w_l\sqrt{t_j}+h^2`$. Integrate the first $`n-t_1`$ outputs using the interval bound, then the suffix using Berry–Esseen to obtain the last estimate.

For the middle bound, with $`\lambda=\lambda_j^l`$,
$$
           \mathbf E E_{j,l}^2\le
           2D_0 1_{\{S_{t_j}<\lambda\}} e^{S_{t_j}-\lambda}.
$$
Condition on the suffix of length $`t_j`$. Put $`d'=S_0-S_{t_j}-(R-\lambda)`$. Only $`0\le S_0-R<d'`$ contributes. Integrating the other $`n-t_j`$ letters as above, the normalized cost of the indicator and exponential is at most $`C_1(1+d')e^{-d'}`$ for $`\psi_1`$, and at most $`C_1 H e^{-d'}`$ for $`\psi_0`$ because $`e^h=H`$. By the suffix interval bound, summing in unit intervals of $`d'>0`$ gives $`O(H/\sqrt{t_j})`$ for either. Squaring the envelope with $`2J`$ terms yields
$$
                \langle\mathcal A^2\rangle_i
                  \le C_1 p^{-2}J^2 D_0 H/\sqrt{t_J}=O(H^{-10}).
$$

Conditional on the public tree, let $`Z`$ be the output density of one random assignment against the law using $`Q`$ until the first ring and $`\widehat q_t`$ after it. At a first rare ring it is the sum of the two $`Z_{j,l}(t)`$ at that prefix, and at a first ordinary ring just $`Z_{j,b}(t)`$. It is then fixed for the whole continuation. If there is no ring it is $`\sum_l L_{J,l}(m_J)X_{J,l}`$. Consequently for both endpoint weights
$$
         \langle Z^2\rangle_i
          \le C_1(1+JpD_0\overline\Phi(w)+J\overline\Phi(w_b))+o(1)
          =o(h).                                                      \tag{12}
$$
Indeed the upper bound $`1+\mathcal A`$ for the means or the no-ring value is paid **once** since cases are disjoint. Drop the first-ring restriction on squared centered terms and sum over all possible gate crossings, whose positions are fixed by the output word. At a rare gate the overshoot is bounded, $`D_0\le e^{S_t}/N_j^r\le C_1D_0`$, and the ordinary ratio is exponentially small in $`(w_b-w)\sqrt{t_j}`$. At an ordinary gate its own ratio is bounded. The conditional variance bounds, $`\mathbf E U_j(t)\le1`$ and (11) give (12).

A competitor is compatible with probability $`e^{-S'} Z`$ conditional on the public tree and the output. By conditional independence of assignments and Markov's inequality the ensemble interference charge for at least $`d`$ compatible competitors on $`S'\ge R`$ is bounded by the expectation of
$$
                         Z^2 e^{R-S'}1_{\{S'\ge R\}}
$$
under the reference with replacement. For no ring or a nonclose one this costs at most $`\langle Z^2\rangle_1/\sqrt n`$. At a close ring, [G, (8)] bounds the conditional expectation of the exponential test by $`C_1 K_t`$ under (10), while an independent $`Q`$ continuation gives conditional expectation $`(1+o(1))K_t/\sigma`$ for $`\psi_0`$. These are applications to independent **reference** continuations, not to the conditioned input word. Thus the remaining cost is at most $`C_1\langle Z^2\rangle_0/\sqrt n`$. In all, interference costs $`o(h/\sqrt n)`$.

Finally, at a first rare ring in stage $`j`$ with an ordinary true tag the normalized prefix mass is $`Z_{j,b}(t)`$ times the indicator of that first rare ring. A witness needs $`Z_{j,r}(t)\ge D_0`$. By conditional independence of the tag masses, their conditional mean bound and the gate condition, the conditional expectation of this false mass is at most
$$
             1_{\{S_{t_j}\ge\lambda_j^r\}}(p/D_0) U_j(t)^2.
$$
Using (11) and the envelope, the sum of the brackets with $`\psi_0`$ over all stages is $`O(Jp\overline\Phi(w)/D_0)+o(1)=o(1)`$. This bound is for an independent $`Q`$ continuation after the prefix.

### 6. Rows of the selected word and the first ring

Use $`k_t,l_t`$ as in [G, §6], the sums on the last $`t`$ letters of the original input word of
$$
             W_i(A/\sigma)^2-1,\qquad W_i(A/\sigma)^3-\mu_3,
                        \qquad \mu_3=Q(A/\sigma)^3.
$$
Averaging the public tree and one assignment, the following properties hold except on a fraction $`o(1)`$ in expectation:

1. There are $`(1+o(1))Jp`$ rare tags and $`|k_n|\le h^{3/4}\sqrt n`$.
2. For all $`t\ge t_J`$, $`|k_t|+|l_t|\le C_1\sqrt{th}`$.
3. At **every** true rare tag $`j`$ and throughout $`t_j\le t\le t_j+L_1\sqrt{t_j h}`$,
$$
            k_t\ge\left(\frac{2\nu}\sigma\sqrt{2(1-u)}-o(1)\right)
                                      \sqrt{t_j h}.                  \tag{13}
$$

The rare count follows from independence of the tags and $`Jp\to\infty`$. The whole input word before any ring has the unconditional product law $`\pi^n`$. The bounded centered deviations therefore satisfy the first two estimates by concentration, using a maximal inequality on dyadic scales with total exception at most $`C_1 H e^{-c_1 C_1^2 h}=o(1)`$ on choosing a large enough bound in property 2. For (13) the full stage following a true rare tag contributes at least the indicated quantity by (5)–(6). Later stages cost $`o(\sqrt{t_jh})`$ by property 2 and $`t_{j+1}/t_j\le2H^{-12}`$, taking the later contribution zero for $`j=J`$. On the last $`L_1\sqrt{t_jh}`$ letters of the preceding stage the absolute partial sums of the variance deviations, counting backwards, are at most $`(t_j h)^{3/8}`$ with probability $`1-o(1)`$ simultaneously in $`j`$. This follows under the **unconditional** product law by the maximal inequality and a union bound, with exception at most $`C_1 J e^{-c_1(t_J h)^{1/4}}`$. It does not require independence of a preceding segment and a rare tag. Combining these observations proves the three properties.

Fix a realized original word satisfying them, and use independent channel outputs for it to completion, recording the first ring but making no replacements yet. Denote this law by $`\Pr_0`$. Conditional on the word, the output increments are independent and centered after subtracting $`C`$; they need not have equal variances. With $`\mathcal B=\{0\le S_0-R\le h\}`$, Berry–Esseen and [G, (8)] give
$$
 \Pr_0(\mathcal B)=(1+o(1))\frac h{\sigma\sqrt n}
                            \varphi(\Phi^{-1}(\varepsilon)),\qquad
 \Pr_0(\mathcal B\mid\text{close ring prefix})
                            =(1+o(1))\frac h\sigma K_t .               \tag{14}
$$
The second applies since the normalized variance sum is $`t+k_t`$; it holds for the reference continuation as well.

We recall the bridge argument to specify its uniformity. Under $`\Pr_0`$ conditioned on $`\mathcal B`$, the last $`t_1`$ outputs have a law within $`o(1)`$ in total variation of their original law. The density ratio is the shifted interval probability on the preceding $`n-t_1`$ outputs divided by the first probability in (14). It is bounded by Berry–Esseen using properties 1–2 and converges in probability to one since the last centered sum is $`o_{\Pr_0}(\sqrt n)`$. The ratio is also bounded for the last half by the same interval estimate. On $`\mathcal B`$ a check at $`t_j`$ is implied by the corresponding suffix centered sum in units $`\sigma\sqrt{t_j}`$ being at most $`-w_l`$, and implies it is at most $`-w_l+h/(\sigma\sqrt{t_j})`$. Under the original law the rare sufficient tests have probability $`(1+o(1))\overline\Phi(w)`$ each. For two distinct tests, removing the shorter suffix from the longer one changes its normalized sum by more than $`H^{-2}`$ with probability $`O(H^{-8})`$ by the second moment and the ratio of lengths. Berry–Esseen after shifts of $`\pm H^{-2}`$ and independence then give joint probability $`(1+o(1))\overline\Phi(w)^2`$. The same comparison as in [G, §6] is valid here since $`\overline\Phi(w)=H^{-u+o(1)}`$ with $`0<u<1`$ and the cutoff power is large. The expected count on rare tags is $`(1+o(1))h^{1/8}`$, so the probability of missing them all tends to zero by the second moment. Ordinary checks are negligible by the union bound.

Crossings with $`z_t>L`$ have negligible bridge probability by the dyadic maximal bound on the last half as in [G, §6], taking $`L_0`$ sufficiently large; for $`t>n/2`$ the first half would already have reached $`nC-o(n)`$, an exponentially unlikely event. At close crossings, the second part of (14) allows the original continuation probability of $`\mathcal B`$ to be bounded by twice the reference one. Hence the false-mass estimate after (12), divided by the normalization in (14), gives $`o(1)`$ mean conditional probability of false close rings on the good assignments. Exclude another vanishing expected fraction by Markov's inequality. For each remaining assignment the bridge probability of a **first rare ring, true rare tag, $`z_t\le L`$** tends to one. These prefixes satisfy (13). By (14), the sum of their prefix probabilities under $`\Pr_0`$ times $`K_t`$ is
$$
                      (1+o(1))\varphi(\Phi^{-1}(\varepsilon))/\sqrt n.
                                                                         \tag{15}
$$
All other close first rings together have weight $`o(1/\sqrt n)`$.

### 7. Price at the ring and deterministic maximal error

Before replacing any word the own-test probability $`\Pr_0(S_0\ge R)`$ is $`\Phi(z_n)+o(h/\sqrt n)`$ by property 1 and Berry–Esseen. Conditional on a close first-ring prefix, compare the actual test to the original one using the replacement law (10). With the original and replacement input words both fixed, [G, (16)–(18)] gives
$$
 \begin{split}
  P_{\rm new}-P_{\rm old}&=
      \frac{K_t}{\sigma}
      \left\{c_+(2wz_t-w^2)+\frac{\sigma z_t k_t}{2\sqrt t}\right\}
                   +\mathcal R_t,\\
  E_{\rm replacement}|\mathcal R_t|&\le C_1(1+\sqrt h)K_t .
 \end{split}                                                         \tag{16}
$$
These estimates concern fixed old rows, not their ensemble law. Their hypotheses are exactly property 2, $`w,z_t=O(\sqrt h)`$ and independent active replacements as in (10). In particular the common signed correction $`\mu_3(z_t^2-1)\varphi(z_t)/(6\sqrt t)`$ cancels; an unweighted uniform central limit error would not give (16).

On the main prefixes in (15), $`t/t_j=1+o(1)`$ and $`z_t\ge w\sim\sqrt{2u h}`$. By (13) the braces in (16) are at least
$$
                    \{2c_+u+2\nu\sqrt{u(1-u)}-o(1)\}h .              \tag{17}
$$
On other close prefixes they are bounded below by $`-C_1h`$ by property 2. The expected absolute-error charge is $`O((1+\sqrt h)/\sqrt n)`$. For nonclose rings the negative-part estimate of [G, §7] applies without change: the new suffix uses $`\pi`$, all old words satisfy property 2, and $`z_t>L`$. The estimate there is $`C_1 t^{-1/2}e^{-c_1z_t^2}`$ after averaging the replacement. For $`t\le n/2`$ the bounded gate overshoot has probability $`O(1/\sqrt n)`$ at each time by Berry–Esseen on the original first half. Summing per gate by (9) gives $`O(e^{-c'_1 L^2}/\sqrt n)`$, summable over $`2J`$ gates on taking $`L_0`$ large. Earlier crossings have exponentially small probability. Thus these costs are negligible also for the present conditional word law.

Take $`R`$ up to integer rounding to be
$$
 nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
            +\{2c_+u+2\nu\sqrt{u(1-u)}-\eta\}h
$$
for fixed $`\eta>0`$. By Markov's inequality on absolute replacement and interference charges and (14)–(17), outside a vanishing expected fraction of assignments the realized own-test success probability minus interference is at least $`1-\varepsilon`$ for large $`n`$. Fix a realization retaining at least half the messages, **keeping the full public tree, original gates and threshold**. Decode all retained compatible messages if at most $`d`$, otherwise any list of at most $`d`$. Deletion cannot increase the retained messages' interference charge. This produces a deterministic maximal-error code; the factor lost in size and the no-feedback remainder of [P] are bounded on the log scale.

Finally let $`\eta`$ decrease to zero and maximize (17) over $`0<u<1`$. The maximum is the largest eigenvalue of the matrix with diagonal $`2c_+,0`$ and off-diagonal $`\nu`$, namely $`c_++\sqrt{c_+^2+\nu^2}`$. This proves (2)–(3).

The equal-price matching case is a sufficient condition. When the row signal is not completely recoverable from one output, the preceding construction pays for a rare **input** tail, whereas the converse pays for an **output** deviation. The difference between these two prices is not settled here.
