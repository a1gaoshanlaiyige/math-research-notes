# Reusing the rare-word code
## A matching coefficient for every sparse budget on two classes of channels

*Research draft. Proposed proof, no external review, Lean formalization or priority claim. The public-tree constructions come from [C, Cancel the rare word](cancel-the-rare-word.md), [G, An unbounded gap at fixed alphabet size](an-unbounded-gap-at-fixed-alphabet-size.md), and [E, The exact value of one ring](the-exact-value-of-one-ring.md). We use the conditional probability expansion in [G, §7], the no-feedback estimate in [P, The price of row variance](the-price-of-row-variance-in-a-singular-channel.md), and the converse of [M, Why nearby reports cannot multiply an extreme](why-nearby-reports-cannot-multiply-an-extreme.md).*

> **导读**　回传次数 $`B`$ 可以是固定整数，也可以随码长任意慢地逼近 $`\log n`$ 的量级，只要求 $`B/\log n`$ 趋零。以下两类信道的最优收益，在 $`\log`$ 消息数上精确到 $`B\log((\log n)/B)`$ 的系数。一次铃声不带内容，但何时响、何时没有响都看得见。
>
> 直接把 $`B`$ 个独立码接起来并不行：每段都要承担各自的可靠性开销。这里始终只传一条消息，最后只译一次。每次铃响，取消这条消息原本准备发送的高方差片段；到了下一段，再从上次真正用到的分支长出新的候选词。代价是前一轮侥幸存活的假候选会在下一轮被放大。解决办法是把各轮见证的门槛按几何级数调高，最后只付它的对数。另一个问题是如何让每次改写的增益相加：不能让每轮的常数误差连乘。为此另做一次与候选数无关的概率传递估计。

### 1. Theorem

Use exactly $`n`$ forward transmissions over a fixed finite discrete memoryless channel $`W`$ without input cost. Remove impossible outputs. All positive entries in column $`y`$ equal $`w_y`$. Write $`C`$ for capacity in nats and $`Q>0`$ for the maximizing output. Put
$$
 g=\log(w/Q),\quad A=g-C,\quad V=QA^2=\sigma^2>0,\quad
 a=-A^2/(2\sigma).
$$
Thus $`g\ge0`$, $`C>0`$, $`QA=0`$, and $`W_i A\le0`$ for every row. Call the rows attaining equality active. In $`L^2(Q)`$ set
$$
 \begin{split}
 K&=\operatorname{cone}\{W_i/Q-1: W_i A=0\},\qquad
 b_e=\|\Pi_K(ea)\|,\qquad c_e=b_e^2/2 \quad(e=\pm1),\\
 r(i)&=(V-W_iA^2)/(2\sigma),\qquad
 \nu^2=\max_{\pi:\pi W=Q}\sum_i\pi_i r(i)^2 .
 \end{split}                                                         \tag{1}
$$
Here projection is metric and each input law in the maximum is supported on active rows. Assume $`b_->0`$. This is a directional hypothesis.

A uniform message must be decoded to a list of at most $`d\ge1`$ with error at most $`\varepsilon`$. Write $`M_0`$ for the optimum without feedback. For $`M_B^{\rm bell}`$, after each output the receiver may ring or remain silent; the sender immediately learns the decision and nothing else. There are at most $`B`$ rings **on every path**. Time and silence are observed without a bit charge. For $`M_B^{\rm packet}`$ each ring may also transmit the entire observed prefix.

**Theorem.** For any integer sequence $`1\le B=o(\log n)`$, set $`H=\log n`$, $`N=H/B`$, $`h=\log N`$. For either average or maximal error,
$$
 \boxed{\displaystyle
 \liminf_{n\to\infty}\frac{\log(M_B^{\rm bell}/M_0)}{Bh}\ \ge\
 \max\left\{
       c_++\sqrt{c_+^2+\nu^2},\
       \frac{c_++\sqrt{c_+^2+2c_-}}2,\
       2c_-\right\}.}                                                 \tag{2}
$$
The construction is deterministic with maximal error, uniform in $`d`$ and for $`\varepsilon`$ on a compact subinterval of $`(0,1)`$. The $`2c_-`$ bound is [O, One ring can be worth a power of the logarithm](one-ring-can-be-worth-a-power-of-the-logarithm.md), valid for this entire sparse range. We prove the first bound when $`\nu>0`$; when $`\nu=0`$ its value $`2c_+`$ is also covered by [O]. No lattice assumption is needed.

Combining with [M, (2)] and the optimization of [N, The noise inside the cancelled word, §2](the-noise-inside-the-cancelled-word.md) gives, for **either** event model,
$$
             \log(M_B^{\rm event}/d)
  =nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
                         +(\mathcal V+o(1))Bh ,                        \tag{3}
$$
in the following cases:
$$
 \begin{array}{ll}
 c_+=0<c_-:&\mathcal V=\max\{2c_-,\sqrt{c_-/2}\};\\[2mm]
 b_+=b_-=b>0,\ \nu>0,\ c=b^2/2,\
  2(1-\nu^2/b^2)\le1+c/\sqrt{c^2+\nu^2}:&
               \mathcal V=c+\sqrt{c^2+\nu^2}.
 \end{array}
$$
Here $`\Phi`$ and $`\varphi`$ denote the standard normal distribution and density. The second condition holds in particular for $`\nu^2\ge b^2/2`$. These include the eight-input examples of [E] and [N] and the one-sided tables of [C] and [G]. For example the $`65\times14`$ table [C] has coefficient $`(\log2)/(4\sqrt2)=0.122532\ldots`$ and the eight-input table [E] with parameter $`1/4`$ has coefficient $`0.130269\ldots`$. If $`B=\lfloor\sqrt{\log n}\rfloor`$, the first example gains
$$
            \left(\frac{\log 2}{8\sqrt2}+o(1)\right)
                          \sqrt{\log n}\,\log\log n
$$
nats in log message count. Neither example depends on $`n`$. Formula (3) does not assert an $`O(1)`$ remainder, exact equality at finite $`n`$, or a bit-cost model.

The construction below has two options, called **partition** and **shift**. Fix $`0<u<1`$. The respective target coefficients are
$$
   g_{\rm P}(u)=2c_+u+2\nu\sqrt{u(1-u)},\qquad
   g_{\rm S}(u)=c_+u+b_-\sqrt{u(1-u)} .                               \tag{4}
$$
Each option will be proved separately by the same argument using the indicated parameters. Maximization gives the first two terms in (2).

**Proof map.** Each stage checks a prefix for a possible report. Each window contains many stages but permits at most one report. A record is the state at which we leave these stages, either at the first report or, without a report, at the last check. A gap then leads to the next window. Sections 4–7 estimate success of the true message, postponing only the false-report estimate. Sections 8–10 bound interference and false reports, using the true-message **first moment** from §5, which does not need a false-report estimate. Section 11 applies the single terminal list test.

### 2. Time scales and laws of the planned words

All constants may depend on the fixed channel, $`u`$ and the compact error interval, but not on the window number or on $`B`$. Use $`C_1,c_1`$ for positive constants that may change between estimates. For $`b_e>0`$ write $`D_e=\Pi_K(ea)/b_e`$ and otherwise take $`D_e=0`$. For nonzero directions,
$$
  QD_e=Q(AD_e)=0,\qquad QD_e^2=1,\qquad
  \langle A^2,D_e\rangle=-2e\sigma b_e .
$$
These follow from projection and activity. For sufficiently small $`\delta\ge0`$, $`Q(1+\delta D_e)`$ is generated by an active mixture, by scaling the conic representation and filling out with a maximizing law. Fix these representations and a maximizing $`\pi`$ attaining (1).

Use $`B`$ consecutive windows with decreasing remaining times. Put
$$
 \begin{split}
 J&=\lfloor N/(10^6 h)\rfloor,\quad
 s_k=\lfloor n N^{-12k}\rfloor,\quad T_0=s_1,\\
 t_{i,j}&=s_{1+(i-1)(J+1)+j},\quad
         1\le i\le B,\quad 0\le j\le J+1,\\
 T_i&=t_{i,J+1}\quad(i<B),\qquad T_B=0 .
 \end{split}                                                         \tag{5}
$$
Thus window $`i`$ starts at $`T=T_{i-1}=t_{i,0}`$ and ends at $`T'=T_i`$. Inside it abbreviate $`t_j=t_{i,j}`$ for $`0\le j\le J`$ and $`t_{J+1}=T'`$. The omitted positive time $`t_{B,J+1}`$ will serve as a test state in the last window. Consecutive positive times have ratio at most $`2N^{-12}`$ in the decreasing direction. Every positive time displayed in (5) is at least $`n^{1/2}`$ eventually, since $`12(1+B(J+1))h\le12H/10^6+o(H)`$. Nothing requires using all logarithmic scales: $`\log J=h-o(h)`$ suffices. The large spacing constant simplifies uniform moment estimates.

Stage $`j`$ goes from $`t_{j-1}`$ to $`t_j`$. There are two gate types, rare $`r`$ and ordinary $`o`$, with probabilities $`p_r=p`$, $`p_o=1-p`$. Use
$$
 \begin{array}{lll}
   \text{partition:}&p=2^{-\lceil(1-u)\log_2 N\rceil},&
                              w\sim\sqrt{2u h},\\
   \text{shift:}&p=2^{-\lceil(1-u/2)\log_2 N\rceil},&
                              w\sim\sqrt{u h},
 \end{array}
 \qquad
          Jp\overline\Phi(w)=h^{1/8},\quad \overline\Phi=1-\Phi.       \tag{6}
$$
The last equality defines $`w`$; the equivalents follow from the normal tail. In either case $`Jp\to\infty`$ and $`p^{-1}\le2N`$.

In a window where the sender is still following its silent plan, stage one uses independent $`\pi`$ letters. A tag at level $`j`$ specifies the law of the **next** stage of length $`m_j=t_j-t_{j+1}`$, including the final part leading to $`T'`$. The law is independent between edges of the tree defined below.

* In the partition option require $`\nu>0`$. Under $`\pi^{m_j}`$ let $`q(x)`$ select the upper fraction $`p`$ of $`\sum_k -r(x_k)/\nu`$, splitting the threshold atom by a fractional weight as in [E, §3]. Conditional on the rare tag use density $`q(x)/p`$ relative to $`\pi^{m_j}`$, and on the ordinary tag use $`(1-q(x))/(1-p)`$. Every word in the rare class satisfies
$$
       \sum_k\big(W_{x_k}(A/\sigma)^2-1\big)
                \ \ge\ \left(\frac{2\nu}{\sigma}\sqrt{2(1-u)}-o(1)\right)
                                                        \sqrt{t_j h}. \tag{7}
$$
This follows by Berry–Esseen for the standardized input sum and $`m_j/t_j=1+O(N^{-12})`$. The mixture over tags is exactly the original product.
* In the shift option ordinary tags keep $`\pi^{m_j}`$. After a rare tag use independent active inputs with output $`Q(1+\delta_j D_-)`$, $`\delta_j=\sqrt{(1-u)h/t_j}`$. This is [G, (4)] on the present scale. The conditional **mean** of the left side of (7) is
$$
               \left(\frac{2b_-}{\sigma}\sqrt{1-u}+o(1)\right)\sqrt{t_j h}.
                                                                         \tag{8}
$$

Use the same code size $`M`$ in every window. Choose the threshold
$$
                 R=\log(M/d)+\ell_*,\qquad \ell_*=20B\log h ,         \tag{9}
$$
so $`R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)+O(Bh)`$. The extra margin $`\ell_*=o(Bh)`$ will pay for accumulated interference. The exact value of $`M`$ is set at the end.

### 3. One message tree across the windows

Write $`S_t`$ for accumulated adjusted information with $`t`$ uses left. Initially $`S_n=0`$. An ordinary step adds $`g(Y)`$; on the replacement segments below it adds $`g(Y)-\log(\widehat q(Y)/Q(Y))`$. Thus
$$
     x_t=(tC+S_t-R)/\sigma,\qquad z_t=x_t/\sqrt t,\qquad
     K_t=\varphi(z_t)/\sqrt t\qquad(t>0).
$$
The final test is $`S_0\ge R`$. All increments of $`S`$ are nonnegative and uniformly bounded for large $`n`$: $`g-\log(\widehat q/Q)=\log(w/\widehat q)`$ and an output mixture has $`\widehat q_y\le w_y`$. The adjustment is known from the times of rings.

In window $`i`$ set
$$
 D^{(i)}=h^{10i},\qquad
 \lambda_j^l=R-t_j C+\sigma w_l\sqrt{t_j},\quad w_r=w,\quad w_o=5\sqrt h,
 \qquad
 n_j^r=\lfloor e^{\lambda_j^r}/D^{(i)}\rfloor_2,\quad
 n_j^o=\lfloor e^{\lambda_j^o}\rfloor_2,                               \tag{10}
$$
for $`1\le j\le J`$. The subscript $`2`$ means round down to a power of two. Level numbers in a window are local. The levels across windows are ordered chronologically. Each ordinary threshold is followed by a strictly larger rare threshold at the next level. The gaps between real thresholds are much larger than any single increment; across levels the log-size gaps dominate $`\log(1/p)`$ since $`\log D^{(i)}\le10B\log h`$ and all positive scale times in (5) dominate every power of $`H`$.

**Vertices and edges.** A vertex of tag $`l`$ at level $`j`$ has mass $`1/n_j^l`$. From a vertex of mass $`1/n_{\rm old}`$ give it $`p_l n_j^l/n_{\rm old}`$ children of each tag $`l`$ at the next level being used. These counts are positive integers eventually by the gaps and dyadic probabilities. Their masses sum to the parent's mass. The initial parent is a root of mass one. Child labels are chosen by these masses, with all choices for different messages independent conditional on the public tree.

Within a silent window, every edge represents the stage starting at its parent. It carries an independent draw of that stage's word according to §2, based on the **parent** tag but not the child tag. A stage boundary creates a vertex for each possible selected child. During the stage a compatible vertex means the entire path including the observed part of that edge has positive transition probabilities. A gate examines all public compatible paths, not just those used by messages.

In stage $`j`$, at the first crossing $`S_t\ge\lambda_j^r`$, ring if a compatible rare child exists. If no ring has occurred at that gate, ring unconditionally at the first $`S_t\ge\lambda_j^o`$ in this stage, if reached. At a first ring in the window save the current child, with its mass as in (10), as the parent of the **first level of the next window**, skipping all unused levels. A true rare tag must witness its rare gate whenever reached. Failure of that gate test excludes all rare children from further compatibility in the stage. No ring by state $`t_J`$ saves the last child there instead. Call this state of the first ring or $`t_J`$ the record; denote its remaining time by $`s`$. In all cases $`s\ge t_J`$. The receiver and sender both know the record time and whether it was a ring, although the receiver need not know the true tag or vertex.

**Gap law.** From the record at $`s`$ until $`T'`$ use a gap word:
* If there was no ring, it is the stage following the last tag, exactly as in §2.
* At a ring in stage $`j`$, remaining time $`s`$, we have
$$
    z_s=C(s-t_j)/(\sigma\sqrt s)+w_l\sqrt{t_j/s}+O(s^{-1/2})\ge w_l    \tag{11}
$$
by the bounded nonnegative overshoot and monotonicity of the main expression for large $`n`$. Fix a large $`L_0`$ and choose $`L_1`$ such that $`z_s\le L_0\sqrt h`$ implies $`s-t_j\le L_1\sqrt{t_j h}`$. Call rings with the latter time property close; then $`z_s\le L_2\sqrt h`$ for a fixed $`L_2`$. At close rings draw independent active letters with output
$$
                        \widehat q_s=Q(1+b_+ w D_+/\sqrt s).           \tag{12}
$$
Use this adjustment in $`S`$ only from the ring to $`T'`$. At nonclose rings draw independent $`\pi`$ letters with no adjustment. Neither decision needs the gate type.

Except at the final window, the gap word and an independent product $`\pi`$ word for stage one of the **next** window form a **single edge** to each next first child. Each such edge is drawn independently. At the root use a product $`\pi`$ gap from $`n`$ to $`T_0`$ and a product $`\pi`$ first stage on the same edge. In window $`B`$ there are no new children after the record: draw the gap to zero independently per message, according to the indicated rule.

**An early guard.** It would be incorrect to assume that at a new window start the incoming information is still below its first gate. In the gap just before window $`i`$, from the preceding record or root through the state $`T`$, if $`S`$ reaches the incoming $`\lambda_1^r`$, ring immediately **without any witness test**, finish the entire block with independent $`\pi`$ letters per message, stop any previous adjustment and send no more reports. This consumes window $`i`$'s ring. Such a crossing at time $`t\ge T`$ has $`x_t\ge c_1 t`$, since $`t_1/T\le2N^{-12}`$. It is not necessarily unlikely, but it is far above the final decoding threshold on the relevant scale. All other stage crossings then start below their gates. A gap to zero has no such guard. The protocol is causal, with at most one ring charged to each window.

The construction can be generated in advance for every possible record history. Use distinct independent descendant trees after different ring times, and after no ring, from each saved vertex. Histories used for branching require only record times and the presence or absence of a ring, not payloads or extra signals. At an early guard use a separate fresh ending. The public tree consists of all these edge drawings. The remaining random path choices at every possible branch and the private endings are independent per message. At a crossing, the gate rule examines only prefixes of edges already reached. Unused continuations are not inspected. Thus for analysis one may reveal the randomness successively, even though the final code and all its rules are deterministic once fixed.

The reason to join a gap and the next first stage into one edge is that a naive extra vertex at the gap end can run out of distinguishable prefixes on high-information paths. Keeping the saved parent until the next first gate avoids that extra decoding constraint.

### 4. Elementary estimates for a transfer across the gap

We give the quantitative estimates used repeatedly below. Use $`K_t(x)=t^{-1/2}\varphi(x/\sqrt t)`$ in function notation and let
$$
                 J_t(x)=t^{-1/2}\exp(-c_2 x^2/t)
$$
for a sufficiently small fixed $`c_2>0`$. We use $`J_t`$ also for its value at $`x_t`$; the unsubscripted $`J`$ is the number of stages. A record has weight
$$
               W_s=K_s\ \text{at a close ring},\qquad
               W_s=J_s\ \text{otherwise}.                             \tag{13}
$$
The root has weight $`K_n`$. Numerical powers in errors may be weakened from one estimate to the next.

**Local bounds.** Suppose $`s\ge n^{1/2}`$ and there are $`s-v`$ independent bounded score increments in units of $`\sigma`$, of total mean $`O(s^{1/8})`$ and variance $`s-v+O(s^{5/8})`$, $`0\le v\le s/2`$. Write $`Y`$ for their sum. Uniformly in $`x,y`$,
$$
 \Pr\{x+Y\in[y,y+1]\}
        \le C_1 s^{-1/2}e^{-c_1(y-x)^2/s}.                            \tag{14}
$$
Indeed split the independent summands into two parts of variances at least $`c_1s`$, possible by boundedness, and use Berry–Esseen for the interval bound on either part and Hoeffding on the other when a deviation of order $`|x-y|`$ is needed. Shifts by the mean and a unit interval cost a bounded multiplier. The same bound applies with only a linear lower bound on variance and total mean $`O(\sqrt s)`$.

For $`v\ge n^{1/2}`$ we also have
$$
       |E K_v(x+Y)-K_s(x)|\le C_1 n^{-c_3}J_s(x)                       \tag{15}
$$
for some fixed $`c_3>0`$. Berry–Esseen and the total variation of $`K_v`$ as a function on the line give absolute error at most $`C_1/\sqrt{sv}`$ from the Gaussian convolution. Its mean and variance perturbations give an additional $`O(s^{-1/2}s^{-3/8})`$ uniformly by differentiating a Gaussian density. On the other hand (14) integrated against $`K_v`$ bounds both densities by $`C_1s^{-1/2}e^{-c_1 x^2/s}`$, with possibly smaller $`c_1`$. Take a geometric mean of the bounds. All comparisons use $`c_2`$ smaller than the resulting decay exponents.

**Entry from a record.** For a gap from $`s`$ to $`T`$ at the start of a window, $`T/s\le2N^{-12}`$. For both the actual ensemble of transmitted words and the reference experiment of §8, the entry score has, conditionally on the preceding record and chosen parent in the actual experiment, or on the record alone in the reference experiment, the bound
$$
 \Pr\{x_T\in[y,y+1]\}
               \le C_1 W_s \exp(N^{-4}y^2/T).                         \tag{16}
$$
Here one may ignore the guard to bound the mass surviving it. In the reference experiment the gap uses independent outputs of law $`\widehat q_s`$ after a close ring, and $`Q`$ otherwise. The actual ensemble uses these same laws at a previous ring and at the root, since the selected edge is drawn independently of the prefix and its child tag does not influence the gap law. At a previous no-ring record, conditional on the saved tag, in the shift case the gap outputs are independent, centered in score, with nearly unit variance. In the partition case the gap letters conditional on the chosen input word give independent centered increments. Outside probability at most $`2N e^{-c_1s}`$ the summed variance is at least $`s/3`$ by bounded concentration under the product $`\pi`$ and the input density bound $`1/p_l\le2N`$. Thus (14) applies to this mixture as well: even on the exceptional words one has the Hoeffding tail about zero, multiplied by their exponentially small probability. For a nonclose or no-ring record, (14) implies (16) by $`(y-x)^2\ge x^2/2-y^2`$ and $`T/s\le2N^{-12}`$.

For a close ring we need the precise weight $`K_s`$, not a wider Gaussian. The adjusted mixed sum in (12) has mean $`O(h)`$ and variance $`s-T+O(\sqrt{s h})`$ by activity and Taylor expansion. Tilt it by $`-z_s/\sqrt s`$. For $`|z_s|\le L_2\sqrt h`$ its log mgf is at most $`z_s^2/2+o(1)`$ and its tilted variance is of order $`s`$. Undoing the tilt on a unit interval and applying Berry–Esseen gives $`C_1 K_s\exp(|z_s y|/\sqrt s)`$. Absorb the linear exponent using $`N^{-4}y^2/T`$ and $`O(h N^4 T/s)=o(1)`$. The root has bounded $`z_n`$ and satisfies the same estimate.

In the actual experiment the entry includes the realized part of an edge whose remaining stage-one part has not yet been used. In taking (16) the chosen child label may remain unexposed: its gap word law does not depend on its tag or identity. The guard uses **only** the observed score. Thus after averaging over the fresh draws, conditional on any surviving entry history of the true path without exposing this child, the original silent input word inside the window has the fresh law of §2, independent of the entry score. This includes the public tree as a random object in the averaging; it is not an assertion of independence for a fixed code.

**Integrating a crossing.** For a nonnegative entry measure $`\mu`$ on $`x_T`$ suppose
$$
              \mu([y,y+1])\le L\exp(N^{-4}y^2/T).                     \tag{17}
$$
In applications $`\mu`$ includes a factor $`\sqrt n`$ or the corresponding conditional weight. Inside a silent window write $`x_t=x_T+Y(t)`$ for the centered prefix sum under $`Q`$ or any fixed sequence of active rows. At a potential crossing of type $`l`$ in stage $`j`$ at $`t`$,
$$
  x_t\in[d_t,d_t+C_1],\quad
            d_t=C(t-t_j)/\sigma+w_l\sqrt{t_j},\qquad t_j\le t\le t_{j-1}.
$$
We may ignore earlier gates in this necessary condition. Integrating $`x_T`$ first against (17), then taking expectation in the window, gives
$$
 \begin{split}
   \int E\sum_{\text{candidates at }j,l} K_t\,d\mu
            &\le C_1 L\,\overline\Phi(w_l),\\
   \int E\sum_{\text{candidates at }j,l,\ z_t>L_0\sqrt h} J_t\,d\mu
            &\le C_1 L\,e^{-c_1 L_0^2 h},\\
   \int E\sum_{\text{candidates at }j,l} J_t\,d\mu
           +\int E J_{t_J}\,d\mu &\le C_1 L .
 \end{split}                                                         \tag{18}
$$
Here and below sums over candidates can include every $`t`$ satisfying the displayed interval, not only a first crossing. For the proof the extra exponential in (17) costs a factor bounded by $`C_1\exp(C_1 N^{-4}d_t^2/T)`$ since $`Y(t)/\sqrt T`$ has bounded sub-Gaussian tails. The derivative of $`d_t/\sqrt t`$ is between fixed positive multiples of $`1/\sqrt t`$ for $`t\ge t_j`$ and the starting value is $`w_l`$. Summing the Gaussian tails with this mesh proves (18): the exponent perturbation $`O(N^{-4})`$ times $`w_l^2`$ tends to zero, and a possible endpoint term has mesh $`O(t_j^{-1/2})`$. For the second line split off a factor $`e^{-c_1L_0^2h}`$ and use the remaining Gaussian. The last state bound follows by summing unit intervals of $`x_{t_J}`$. Restricted to $`|z_{t_J}|>D`$ it gains a factor $`C_1 e^{-c_1D^2}`$ for fixed $`D\ge1`$.

For later use, two extensions of this integration are recorded here.

1. For fixed true active rows, the integrals on the last line of (18) restricted to any output event of probability $`q`$ for those rows are at most $`C_1 L\sqrt q`$. Indeed after integrating $`x_T`$ use Cauchy–Schwarz on the extra exponential in $`Y(t)`$; the bound holds also for events depending on the assigned rows and tags when these are averaged after the estimate, independently of $`x_T`$. If a fixed output event implies a restriction on the possible $`x_{t_J}`$, one may first integrate over unit intervals of that state, with its Gaussian weight, and use the corresponding event at each interval.
2. Under $`Q`$ the same estimates are valid with a nonnegative additional factor $`F`$ depending only on window outputs, if $`E F\le C_1`$ and $`E F^2\le e^{C_1 N}`$. To see this, truncate $`|Y(t)|`$ at $`N\sqrt T`$. On the inner range the extra exponential involving $`Y(t)`$ is bounded. Outside, Cauchy–Schwarz and the sub-Gaussian tail cost at most $`e^{-c_1N^2+C_1 N}`$ after retaining the Gaussian in $`d_t/\sqrt t`$, and the proof of (18) sums that Gaussian, not the number of steps. The same proof works at $`t_J`$ and for the terminal reference test $`h^{-1}1_{\{0\le\sigma x_0\le h\}}`$ in a window continued silently with $`Q`$ all the way to zero. For this test integrate an interval of length $`h/\sigma`$ in $`x_T`$ and divide by $`h`$; the full centered sum has length $`T`$.

### 5. Propagating the true probability, without an exponential loss in the number of windows

In this section the record law is the **actual** law, averaged also over the random code and a random message. We will need an absolute estimate over messages as well as the ensemble average. For a fixed code and message $`m`$, write $`E_m`$ for expectation over its channel outputs only. Denote the outer average by $`\mathbb E_*`$. Killed paths, here meaning paths that have already ended the protocol by an early guard, contribute zero to all subsequent state weights. In comparing the start of a gap to its end, we can test for that guard at the end: a guard at $`t\ge T`$ has $`x_t\ge c_1t`$, so even if ignored to $`T`$, its expected $`K_T`$ is exponentially small in $`T`$. Indeed the remaining active row increments are bounded with means zero or $`O(\sqrt{h/s})`$ in absolute value under the previous adjustment. Hoeffding gives $`x_T\ge c_1 t/2`$ except with probability $`O(e^{-c_1 t})`$, with a possible decrease in $`c_1`$. Conditional on the prefix and message the planned gap is fixed. The same observation applies to final test failure if the guard is ignored and only a $`Q`$ continuation follows the gap.

We prove, uniformly across the windows,
$$
 \begin{split}
  \sqrt n\,\Pr\{x_T\in[y,y+1],\ \text{entry survives}\}
                        &\le L_* e^{N^{-4}y^2/T},\\
  \sqrt n\,\mathbb E_*\big| E_m K_T-K_n(x_n)\big|&=o(1),\\
  \sqrt n\,\mathbb E_*\big| E_m K_s-K_n(x_n)\big|&=o(1)
                     \qquad(s\text{ the window record}),
 \end{split}                                                         \tag{19}
$$
with a constant $`L_*`$ independent of $`B`$ and the window number. The second and third lines both include the initial real header, not an independent reset to an approximately central state at each entry.

First we detail the word regularity needed for (15). Consider a true selected silent word from $`T`$ to $`T'`$, with the last conditional tag segment included. For any prospective suffix of length $`t-T'`$ with $`t\ge t_J`$, conditional on the tags in the shift case, its summed variance in units $`A/\sigma`$ has mean $`t-T'+O(\sqrt{t h})`$. Indeed the complete shifted stages form a geometric tail of square roots, and in an incomplete stage following level $`j`$ the contribution is at most $`C_1 t\sqrt{h/t_j}`$ for $`t\le t_j`$. In the partition case the unconditional word has product law. In both cases bounded concentration gives for **all** these suffixes
$$
       \left|\sum_{\text{suffix}}\{W_i(A/\sigma)^2-1\}\right|
                           \le C_1 t^{5/8}                            \tag{20}
$$
except with probability $`O(n e^{-c_1 n^{1/8}})`$, by a union bound. The estimates apply also if in the final window we end the suffix at $`v=t_{B,J+1}`$ instead of zero. All these input letters are active, so the conditional mean is identically zero. The same bounds apply to the initial header. In a new replacement gap from $`s`$ to $`T'`$ the chosen row increments include the adjustment. Their conditional means have magnitude at most $`C_1\sqrt{h/s}`$ per letter, with mean over row choices $`O(h/s)`$; the conditional variances have mixed average $`1+O(\sqrt{h/s})`$. The first assertion uses activity and Taylor expansion of the divergence; the second follows by boundedness and (12). Hence the total conditional mean is $`O(s^{1/8})`$ and the variance differs from $`s-T'`$ by $`O(s^{5/8})`$ off a probability $`O(e^{-n^{c_1}})`$ by bounded independent draws. These estimates are for the selected message, not for all vertices at once. Conditional on the current first ring and selected path through it, the new gap draws have not been inspected by the gate. A union bound over $`n`$ possible times would also be harmless.

For any entry use temporarily its best constant $`L_i`$ in the first line of (19), increased to at least one. Let $`v=T'`$ if positive and $`v=t_{B,J+1}`$ otherwise. Follow the old silent word to $`v`$ ignoring a possible ring in this window. By (15), (20) and (17),
$$
 \sqrt n\,\mathbb E_*\left| E_m K_v^{\rm silent}-E_m K_T\right|
                           \le C_1 n^{-c_3} L_i+O(n^{-10}).
$$
Here and through a comparison to the record retain every path entering the window, even if the next window's early guard would later intervene. For this same silent experiment condition at its first ring or the no-ring record. The ring tests are stopping rules for the output given the whole realized code. The old continuation from that state, including the already assigned remainder of a current edge, consists of fixed rows. Thus by (15) and (20) again the absolute difference between $`E_m K_v^{\rm silent}`$ and $`E_m K_s`$ has normalized mean at most
$$
                 C_1 n^{-c_3}(1+J)L_i+O(n^{-10}).                    \tag{21}
$$
Indeed sum the wider weight $`J_s`$ over all potential crossings and the deterministic last state by (18), ignoring the selection rule. Atypical words in (20) and the corresponding probability bounds cost only the stated tiny error since the weights are bounded. For the transition from the record to the actual next entry, when it exists, apply (15) to the new gap on a report or the old one on no report, then remove the negligible guard contribution as at the start of this section. This gives the same bound (21) on the normalized absolute difference of $`E_m K_s`$ and $`E_m K_{T'}`$. All comparisons use the triangle inequality **after** conditioning on the code and message; expectations of a random signed error alone would not suffice.

To close the induction without multiplying constants, put
$$
 R_i^*=\sqrt n\,\mathbb E_* E_m W_s .
$$
For fixed large $`D`$ the near-center part $`|z_s|\le D`$ of a no-ring record is bounded by $`C_D K_s`$. The tail costs at most $`C_1 e^{-c_1D^2} L_i`$ by the end-state estimate in (18). On close reports the weight is exactly $`K_s`$; nonclose reports together cost at most $`C_1 J e^{-c_1 L_0^2h}L_i`$. Consequently
$$
 R_i^*\le C_D \sqrt n\,\mathbb E_* E_m K_s+
                 C_1(e^{-c_1D^2}+J e^{-c_1L_0^2 h})L_i,\qquad
 L_{i+1}\le 1+C_1 R_i^*.                                             \tag{22}
$$
The last inequality is (16). Choose $`D`$, then $`L_0`$ large so the coefficient of $`L_i`$ in this recursion is below $`1/2`$ eventually. The constants of the broad Gaussian bounds for no ring and nonclose reports are independent of $`L_0`$; for close rings the multiplier in (16) is uniformly bounded for all sufficiently large $`n`$ for each fixed $`L_0`$. The root satisfies (16) and the same heat comparison for entry one. As long as the normalized first moments of $`K`$ remain at most two, (22) gives a fixed bound $`L_*`$ by induction. With that bound, the sum of (21) and the entry errors over all windows is $`O(B(1+J)n^{-c_3})+O(B n^{-10})=o(1)`$, since $`BJ\le H`$. Also $`\sqrt n K_n(x_n)=\varphi(\Phi^{-1}(\varepsilon))+o(1)`$. This closes the induction, for instance by stopping at the first putative violation of the bound two, and proves (19).

### 6. Which report carries the weight?

For a realized silent word of a window, append an independent **output** continuation of law $`Q`$ after $`T'`$ when doing a one-window comparison. At any state $`t\ge t_J`$, let $`k_t,l_t`$ be the sums between $`t`$ and $`T'`$ of the row deviations
$$
         W_i(A/\sigma)^2-1,\qquad W_i(A/\sigma)^3-\mu_3,\qquad
                                \mu_3=Q(A/\sigma)^3.
$$
The virtual continuation adds zero deviations. The following properties hold in the fresh silent-window law of §4, uniformly in the entry.

* Except with probability $`O(N^{-20})`$,
$$
                    |k_t|+|l_t|\le C_1\sqrt{t h}
                         \qquad (t_J\le t\le T).                     \tag{23}
$$
Indeed the deterministic means conditional on the tags in shift mode obey the same square-root bound as in §5; in partition mode use the unconditional product. A bounded-increment maximal estimate on the $`O(1+\log(T/t_J))=O(N)`$ dyadic scales proves (23) on choosing a sufficiently large constant. At each such $`t`$ without any exclusion, $`E k_t^2\le C_1 t(1+h)`$. The same argument gives this latter bound for $`l_t`$.
* There are $`(1+o(1))Jp`$ rare tags except with probability $`o(1)`$. Except at a subset of rare tags of expected size $`o(Jp\, h^{-1/8})`$, for all $`t_j\le t\le t_j+L_1\sqrt{t_j h}`$,
$$
          k_t\ \ge\ (\gamma_0-o(1))\sqrt{t_j h},\qquad
          \gamma_0=
          \begin{cases}
          (2\nu/\sigma)\sqrt{2(1-u)},&\text{partition},\\
          (2b_-/\sigma)\sqrt{1-u},&\text{shift}.
          \end{cases}                                                \tag{24}
$$
The count follows by independent tag choices. In partition mode use (7), the later tail bound (23) at $`t_{j+1}`$ (or zero after the last stage), and the maximal bound on the short preceding interval under the unconditional product law as in [E, (13)]: its variance-deviation partial sums exceed $`(t_jh)^{3/8}`$ there with probability at most $`C_1 e^{-c_1(t_j h)^{1/4}}`$. The excluded probability in (23) times $`J`$ is negligible. In shift mode use (8), the geometric ratio of later stages, and bounded concentration conditional on the tags. At each rare location the centered partial-sum error exceeds $`\sqrt{t_j}\,h^{1/4}`$ with probability $`O(e^{-c_1\sqrt h})`$, including the short preceding interval. Its mean contribution there is $`o(\sqrt{t_jh})`$. This proves (24) with deterministic tolerances tending to zero. It does not require uniform concentration over all $`BJ`$ rare opportunities.

The following claim will also use the false-report estimate proved independently in §§8–10:
$$
 \sqrt n\,\mathbb E_* E_m\!\left[
 K_s\,1_{\{\text{not a close first rare ring, true rare tag, (23),(24)}\}}\right]
                                                        =o(1).        \tag{25}
$$
The indicator denotes failure of the conjunction of the stated properties, and (24) is required only at the ring's stage. For a close true rare ring $`z_s`$ is automatically at most $`L_2\sqrt h`$. We verify the other parts of the claim now.

Ordinary crossings cost $`O(J\overline\Phi(5\sqrt h))=o(1)`$ by (18), and nonclose ones cost $`o(1)`$ by the same estimate and large $`L_0`$. The term on failure of (23) at a crossing is $`O(J N^{-20})`$ by applying (18) at fixed rows and then averaging. At a bad true rare tag in (24), apply the first line of (18) at those fixed rows and average the count, giving $`o(Jp h^{-1/8}\overline\Phi(w))=o(1)`$. These uses of (18) rely on (19) and independence of the selected silent word from the entry in the averaged experiment, not on independence of the actual detector from the true word.

It remains to bound the no-ring weight at $`s=t_J`$. Discard $`|x_s|>h\sqrt s`$ by (18). On the remaining part a necessary condition for no ring is that no true rare tag $`j<J`$ has
$$
       \sum_{\text{from }t_j\text{ to }s} A(Y)/\sigma
                                      \le -w\sqrt{t_j}-h\sqrt s .     \tag{26}
$$
Indeed such a tag implies $`x_{t_j}\ge w\sqrt{t_j}`$ and must have a compatible true witness. At fixed silent rows and tags satisfying (23) and the count estimate, the sufficient events (26) have individual probabilities $`(1+o(1))\overline\Phi(w)`$ and pair probabilities $`(1+o(1))\overline\Phi(w)^2`$. The normalized shift $`h\sqrt{s/t_j}`$ is $`O(h N^{-6})`$ and the variance perturbation is $`O(N^{-12}+\sqrt{h/t_j})`$. For a pair remove the shorter segment from the longer: by the second moment the probability of changing the longer normalized value by more than $`N^{-2}`$ is $`O(N^{-8})`$, and the resulting sums are independent. Berry–Esseen with the indicated shifts gives the estimates since $`\overline\Phi(w)\ge N^{-1+o(1)}`$ and $`t_J\ge n^{1/2}`$. Removing the last tag loses at most one from a diverging count. The expected count of (26) is $`(1+o(1))h^{1/8}`$, so the probability of none tends to zero by the second moment. This condition no longer involves $`x_T`$; integrate it against $`K_s`$ by extension 1 after (18). A vanishing fraction of atypical counts and words costs $`o(1)`$ by the same end-state bound. This proves the no-ring estimate. Once the false reports are paid, (25) follows.

### 7. Adding the gains at a single final decision

Define an auxiliary test for each $`m`$ after $`i`$ windows: run the real code through state $`T_i`$, then use independent reference output $`Q`$ to zero, without any further adjustments or reports, and test $`S_0\ge R`$. Include only the guards for windows $`1,\ldots,i`$. Once a guard has fired keep the real, privately assigned ending in this and every later test. For $`i=0`$ use the actual header followed by $`Q`$, ignoring its guard. For $`i=B`$ this is the real test. Denote its success probability at fixed code and message by $`P_{i,m}`$. By Berry–Esseen and bounded concentration on the header rows,
$$
             \mathbb E_*|P_{0,m}-\Phi(z_n)|=O(1/\sqrt n).             \tag{27}
$$
Indeed the variance deviation has mean absolute value $`O(\sqrt n)`$ and the rows are active, with full summed variance at least $`n/2`$ except on exponentially small probability.

Let $`g_*`$ denote the chosen coefficient in (4). We show
$$
 P_{i,m}-P_{i-1,m}
       \ \ge\ \frac{g_* h}{\sigma}K_n(x_n)-e_{i,m},
       \qquad e_{i,m}\ge0,\quad \mathbb E_* e_{i,m}=o(h/\sqrt n),     \tag{28}
$$
uniformly in $`i`$. The guards new to this comparison cost at most $`O(e^{-c_1 T})`$ in negative part, since on firing the privately assigned active ending succeeds except with that probability, uniformly in its rows.

First change the virtual $`Q`$ suffix at a surviving entry $`T`$ to the actual old silent word through $`T'`$ followed by $`Q`$. For fixed rows in the current window the change of conditional test probability is bounded in absolute value by
$$
              C_1 (1+|k_T|/\sqrt T)J_T
$$
when the conditional variance is at least $`T/2`$. In this estimate and below $`c_2`$ in $`J`$ may be fixed smaller if needed. To verify the bound apply [O, (11)] to the two centered sums in the region $`|z_T|\le C_1\sqrt{\log T}`$, using bounded third moments and comparing their normal arguments. For the negative side apply the same tilted estimate to the negated sum with the corresponding strict inequality at the threshold. Outside that region Hoeffding with a sufficiently large comparison constant absorbs the factor $`\sqrt T`$. Variance failure costs $`O(e^{-n^{c_1}})`$ by (20). Integrating against the entry bound (19), independently of the silent word in the ensemble, and using $`E|k_T|/\sqrt T=O(1+\sqrt h)`$ gives mean absolute cost $`O((1+\sqrt h)/\sqrt n)`$.

Next, at a first report in this window compare the old silent suffix and the real replacement through $`T'`$ with the same independent $`Q`$ reference thereafter. The no-report case has no further change. For a close first report and old word satisfying (23), conditional on the prefix and on old and new input rows, the two conditional successes satisfy
$$
 \begin{split}
 P_{\rm new}-P_{\rm old}
     &=\frac{K_s}{\sigma}
       \left\{c_+(1-T'/s)(2w z_s-w^2)
                            +\frac{\sigma z_s k_s}{2\sqrt s}\right\}
                         +\mathcal R_s,\\
 E_{\rm new}|\mathcal R_s|&\le C_1(1+\sqrt h)K_s .
 \end{split}                                                         \tag{29}
$$
The expectation is over fresh replacement choices. They have not been inspected by the present detector. This is [G, (16)–(18)] with a short virtual tail. To check the change, the normalized mean of the new sum averaged over new rows is $`-c_+(1-T'/s)w^2/\sigma+O((1+h)^2/\sqrt s)`$ and the average conditional variance is $`s-4c_+(1-T'/s)w\sqrt s/\sigma+O(1+h)`$. These follow by applying the expansion of (12) on $`s-T'`$ letters and adding $`T'`$ independent centered variance-one increments. The averaged third cumulant is $`s\mu_3+O(\sqrt{s h})`$. The mean absolute deviations of the three conditional quantities are respectively $`O(\sqrt h),O(\sqrt s),O(\sqrt s)`$, by the independent replacement rows. The old sum has zero mean, variance $`s+k_s`$, third cumulant $`s\mu_3+l_s`$. Just as in [G] the signed correction $`\mu_3(z_s^2-1)\varphi(z_s)/(6\sqrt s)`$ in the two tilted expansions is common up to $`O(K_s)`$ and cancels. The uniform Taylor estimates there apply since $`s\ge n^{1/2}`$, $`z_s=O(\sqrt h)`$, and the added virtual letters have bounded support. This proves (29).

On the main events in (25) the braces in (29) are at least $`(g_*-o(1))h`$ by (6), (11), (24) and $`T'/s\le 2N^{-12}`$. On other close rings satisfying (23) they are bounded below by $`-C_1h`$. The corresponding lost weight is $`o(1/\sqrt n)`$ by (25), and the absolute-error charge in (29) is $`O((1+\sqrt h)/\sqrt n)`$ by (19).

For completeness, a rare failure of (23) cannot be priced by a bare probability on this scale. For nonclose rings, or any ring where the old word fails (23), use the wider estimate
$$
  E_{\rm new}(P_{\rm old}-P_{\rm new})_+
                    \le C_1(1+h+|k_s|/\sqrt s)\,J_s                 \tag{30}
$$
apart from exponentially small errors on averaging. For the old law the centered estimate used at entry applies at $`s`$ on (20). For nonclose replacements it applies in mean as in [G, §7], with the new conditional variance deviation of mean absolute size $`O(\sqrt s)`$. For close replacements, compare to the centered bank of $`s`$ virtual $`Q`$ letters by the same expansion as (29) for the new sum alone: the mean and variance shifts cost $`O((1+h)J_s)`$, including the bounded signed correction. There is no need for an old skewness estimate beyond boundedness in this comparison. The probabilities of the large variance or replacement failures are exponentially small in a power of $`n`$ by §5. For nonclose candidates use the second line of (18) and $`E|k_s|/\sqrt s\le C_1(1+\sqrt h)`$ at every deterministic $`s`$, summing $`O(J)`$ gates. For failure of (23), use the last line of (18) and
$$
          E[(1+h+|k_s|/\sqrt s)1_{\{\text{failure of (23)}\}}]
                                \le C_1(1+h)N^{-10}
$$
by the second-moment bound. These multipliers can be inserted before summing over the candidate times: the proof of (18) at each time uses the same uniform fixed-row bound on the centered prefix exponential. Thus the mean total price of (30) on the stated exceptional events is $`o(h/\sqrt n)`$.

Subtract from the leading term of (29) the absolute errors and the missing record weight in (25). By (19) the remaining $`E_m K_s`$ can be replaced by $`K_n(x_n)`$ at normalized mean absolute cost $`o(1)`$. This proves (28) conditional only on the estimate for false reports below. Summing (28) uses no independence of the gains of different windows and no union bound over $`B`$ vanishing error probabilities. Rather, the normalized **mean shortfalls** add, with total $`o(Bh/\sqrt n)`$.

**Continuation.** [Part II, §§8–11: Interference and the final list](reusing-the-rare-word-code-part-ii.md) proves the deferred false-report bound, the terminal decoding estimate and the deterministic maximal-error conclusion.
