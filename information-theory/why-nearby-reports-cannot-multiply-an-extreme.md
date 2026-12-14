# Why nearby reports cannot multiply an extreme
## A coefficient bound for any sparse pathwise budget of timed feedback

*Research draft. Proposed proof; not externally reviewed or formalized. No claim of priority. We use [U, A ceiling on the value of a timed pulse](a-ceiling-on-the-value-of-a-timed-pulse.md), [D, A disk bound for one event](a-disk-bound-for-one-event.md), and [N, The noise inside the cancelled word](the-noise-inside-the-cancelled-word.md).*

> **导读**　只允许一次报告时，可以追问得分和未执行的计划怎样一起达到极值。现在允许报告很多次，时机任意，甚至可能连续报告。能否盯着同一次罕见高分反复取利？
>
> 关键是从这次得分中扣除上次报告时已经知道的那部分。若两次很近，剩余的新信息在这里要考察的尺度上可以忽略。若两次很远，就有足够的时间检验未执行的旧计划。下面对每条路径最多 $`B`$ 次、$`1\le B=o(\log n)`$ 给出统一的系数上界，没有把 $`B`$ 当作固定常数。

### 1. Result

Consider the no-cost, fixed-length finite discrete memoryless channel of [N, §1]. All positive entries in each output column $`y`$ equal $`w_y`$; discard impossible outputs. Use natural logarithms. Let $`C`$ denote capacity, $`Q>0`$ the unique maximizing output, $`A=\log(w/Q)-C`$ and $`V=QA^2=\sigma^2>0`$. In $`L^2(Q)`$ set
$$
 \begin{split}
 K&=\operatorname{cone}\{W_i/Q-1:W_iA=0\},\qquad a=-A^2/(2\sigma),\\
 b_e&=\|\Pi_K(ea)\|,\qquad c_e=b_e^2/2 \quad(e=\pm1),\\
 r(i)&=(V-W_iA^2)/(2\sigma),\qquad
 \nu^2=\max_{\pi:\pi W=Q}\sum_i\pi_i r(i)^2 .
 \end{split}
$$
Here $`QA=0`$, $`W_iA\le0`$, and $`\nu\le\min(b_+,b_-)`$ by [N, (4)]. Assume at least one positive $`b_e`$. For $`b\ge\nu`$ write $`D_0(u)=0`$ if $`b=0`$, and otherwise
$$
 D_b(u)=
 \begin{cases}
 \sqrt2 b-u\sqrt{b^2-\nu^2}, &0\le u\le\sqrt{2(1-\nu^2/b^2)},\\
 \nu\sqrt{2-u^2}, &\sqrt{2(1-\nu^2/b^2)}\le u\le\sqrt2 .
 \end{cases}
$$
Use the single-event number of [N, (3)]:
$$
             \mathcal V=\max_{e=\pm1,\ 0\le u\le\sqrt2}
                       \{c_e u^2+uD_{b_{-e}}(u)\}.                   \tag{1}
$$

The sender transmits a uniform message over exactly $`n`$ forward uses with list size at most $`d\ge1`$, average or maximal error at most $`\varepsilon`$. Write $`M_0`$ for the no-feedback optimum and $`M_B`$ for the optimum with the following feedback. After each forward use the receiver may decide from its observations to return the whole prefix immediately or remain silent. The decision and any payload are known before the next use. At most $`B`$ reports are allowed on **every** path. There is no bit charge for timing, silence or the payload.

**Theorem.** For any integer sequence $`1\le B=o(\log n)`$,
$$
 \boxed{\displaystyle
        \limsup_{n\to\infty}
       \frac{\log(M_B/M_0)}{B\log((\log n)/B)}\le\mathcal V .}          \tag{2}
$$
The bound permits independent random tapes and is uniform in $`d`$ and for $`\varepsilon`$ on compact subintervals of $`(0,1)`$. No lattice restriction is used. In particular (2) applies to empty pulses as well. This is a converse; repeated use of a one-report achievability result cannot simply be assumed.

### 2. Heat and energy on the necessary time range

We give the proof for optimal average size and deterministic codes by fixing tapes. By [P, The price of row variance](the-price-of-row-variance-in-a-singular-channel.md) the average and maximal no-feedback sizes differ by a bounded factor. Use
$$
 H=\log n,\quad h=\log(H/B)\to\infty,\quad G=\log(M_B/M_0),\qquad
 [Y]=\sqrt n\,EY/\varphi(\Phi^{-1}(\varepsilon)).
$$
Here $`\Phi,\varphi`$ are standard normal. Use remaining time $`t`$, output prefix filtration $`\mathcal F_t`$, actual input $`I_t`$, output $`Y_t`$ and predictions $`q_t=E(W_{I_t}\mid\mathcal F_t)`$, $`\delta_t=q_t/Q-1`$. Put $`r_t=r(I_t)`$ and use [D, (2)]'s bounded initial translation and weights
$$
 \begin{split}
 x_n&=(nC-\log(M_B/d))/\sigma+\theta_0,\qquad
 x_{t-1}=x_t+(A(Y_t)-\log(q_t(Y_t)/Q(Y_t)))/\sigma,\\
 z_t&=x_t/\sqrt t,\qquad K_t=\varphi(z_t)/\sqrt t,\qquad
 \omega_t=L_t K_t,\qquad T_t=K_t z_t/\sqrt t .
 \end{split}
$$
The running indicator $`L_t`$ means no exit through state $`t`$ from $`|z_t|\le\sqrt{\lambda_0\log t}`$ with $`\lambda_0>1`$ as in [D]. A step from $`t`$ to $`t-1`$ is included if running at $`t`$. Stop at time $`S`$ defined below. Constants can depend on the fixed channel and error interval.

We need the following extension of [D, (3)]:
$$
 \begin{split}
 X &=\sum_{t>S}[\omega_t(\|\delta_t\|^2-q_t A)]=O(Bh),\\
 G &\le o(Bh)+\sum_{t>S}
      \{[L_t T_t r_t]-(1-o(1))[\omega_t(D(q_t\Vert Q)-q_t A)]\}.
 \end{split}                                                         \tag{3}
$$
The divergence is in nats. The uniform little-oh multiplier here is independent of the choices of mesh and truncation to come.

To prove it we may work on subsequences where either $`B\to\infty`$ or $`B`$ is fixed. Set $`S_0=\lceil H^{k_0}\rceil`$ for a sufficiently large fixed power. On this upper range the proof of [U, (5), (13), (20), (26)] gives, exactly as in [D, §2], that the total bracketed barrier deficit times $`\sigma`$ is at least
$$
          \Delta\log(n/S_0)+(c_0/4)X_0-O(Bh),
$$
with $`\Delta=(c_++c_-)/2`$, $`X_0`$ the energy above $`S_0`$, and $`c_0>0`$ from [U]. Use [U, (4)] and $`G\ge0`$ to conclude $`X_0=O(Bh)`$ and deficit budget $`O(Bh)`$ below $`S_0`$, since $`\log H\le Bh`$ eventually. If $`B\to\infty`$ use $`S=S_0`$: $`\log S_0=o(Bh)`$ by considering $`B\le\sqrt H`$ and $`B>\sqrt H`$ separately. For fixed $`B`$ use the two cutoff proof of [D, §2] down to $`S=\lceil h^{k_1}\rceil`$, since the remaining budget is $`O(h)`$. The heat rules and coefficient retention there prove (3) in both cases.

In particular on $`[S_0,n]`$ we may use [D, (4)–(5)] including the absolute conditional drifts, smooth deterministic backward tests, arbitrary stopped tails within a block of ratio at most two, and raw exit costs. All power-small errors there may be taken $`O(H^{-20})`$ by fixing $`k_0`$ large. On the additional fixed-$`B`$ range the errors are $`O(h^{-20})`$ by the same argument. In statements below using both ranges split any straddling block for these estimates. The weight of the initial state in brackets is $`1+o(1)`$. By stopping at the successive reports, padded at the end if absent, the sum of the weights in brackets at all actual running reports is at most $`B(1+o(1))`$.

### 3. Grouping reports into blocks

Fix $`0<\alpha<1/2`$ and use deterministic blocks from $`s_j=\lfloor n(1+\alpha)^{-j}\rfloor`$ to $`s_{j+1}`$ or $`S`$, as in [D]. A report belongs to the block of its producing step, even if that step ends at a boundary. In each block keep the running prefix through and including the first report-producing step; subsequent running steps in that block form the suffix. Join consecutive prefixes into a run across boundaries with no report and no exit. End the run at its first report, exit or $`S`$. After a report the next run starts at the following block boundary if still running with steps left. Thus there are at most $`B+1`$ runs, but **all** reports during a suffix may affect the next plan. No such report is required to be predictable beforehand.

Let $`\mathcal T`$ be the collection of resulting first-report endpoints $`\tau`$ in blocks with a report at a running state, with a possible endpoint at $`S`$. Let $`\mathcal S`$ denote subsequent run starts $`s`$, excluding the initial run. For sums over these random sets the notation $`[\sum_{\tau\in\mathcal T}\cdots]`$ includes the membership indicators inside the expectation. The total bracketed weight of either collection is at most $`B(1+o(1))`$, by the same stopping-time argument as for reports. For a large fixed $`L`$ we have
$$
 \left[\sum_{v\in\mathcal T\ \mathrm{or}\ \mathcal S}
           \omega_v(1+z_v^2)1_{\{|z_v|>L\sqrt h\}}\right]=o(B h^{-8}).
                                                                         \tag{4}
$$
Indeed there is at most one of each kind per block, so use [D, (5)] and the total number $`O_\alpha(H)`$ of blocks. The estimate follows from $`H=B e^h`$ and a large enough $`L`$ **independent of $`\alpha`$**. For the fixed-$`B`$ lower range there are only $`O_\alpha(h)`$ blocks for its power errors. The same estimate holds for the sum over deterministic steps with factor $`1/t`$.

On suffix steps use $`E(r_t\mid\mathcal F_t)=\langle a,\delta_t\rangle`$ in (3). By the quadratic lower bound for divergence, the signed term minus the price costs at most $`C_1[\omega_t z_t^2 1_{\rm suffix}]/t`$ per step. Thus the sum on suffix steps contributes at most
$$
                         C_1 L^2\alpha Bh+o(Bh),                    \tag{5}
$$
with $`C_1`$ independent of $`\alpha,L`$. For (5) discard the tail by (4)'s deterministic version. In a block propagate weight from the first report to suffix states as in [U, (13)], paying the block's absolute drift error. The sum of $`1/t`$ per block is at most $`2\alpha`$ eventually, including the last partial one. Each first report is paid at most once in summing that bound. This prevents a cluster of many messages from the receiver at the same exceptional score from entering an extreme-value union bound with their full multiplicity.

For a run starting at a subsequent $`s`$ let
$$
               \kappa=\operatorname{clip}(z_s,[-L\sqrt h,L\sqrt h])/\sqrt s .
$$
Use $`\kappa=0`$ on the initial run. Subscripts on $`\kappa`$ will mean the run that contains the specified step or **ends** at the specified report. Throughout a run $`|\kappa|\sqrt t\le L\sqrt h`$.

### 4. The remaining price of an old word

Conditional on a run's starting prefix and the true message, the input plan with no further reports is fixed. Truncate the $`r_t`$ of this plan in every block after the first absolute signed partial sum crossing of $`R\sqrt{s_j}`$, where $`R=M\sqrt h`$ for fixed large $`M`$. Count from the block start each time and include a crossing step. Let $`r_t^\circ`$ be the retained entry. Let $`B_\tau`$ be the sum of retained entries still planned **after** the report-producing step had the old plan continued through $`S`$. By [D, (6)] it has magnitude at most $`C_\alpha R\sqrt\tau`$, and the same bound at any state in the plan. Unlike the first plan, a later plan may depend on all observations communicated earlier.

We claim for arbitrarily small $`\gamma>0`$, choosing $`M`$ large after $`\alpha,L,\gamma`$,
$$
 \begin{split}
 G\le &(C_1 L^2\alpha+\gamma)Bh+o(Bh)
            +\left[\sum_{s\in\mathcal S}\omega_s f(z_s)\right]\\
       &-\left[\sum_{\tau\in\mathcal T}
            \omega_\tau (z_\tau-\kappa_\tau\sqrt\tau) B_\tau/\sqrt\tau\right],
                 \qquad f(z)=c_{\operatorname{sgn}z}z^2,\quad f(0)=0 .
 \end{split}                                                         \tag{6}
$$

Here are the details of the extension of [D, §§3–4]. Sum by parts on each run with test $`T_t-\kappa K_t`$ as in [D, (8)]. The initial endpoint costs $`O_\alpha(M\sqrt h)`$, and the other starts contribute only on the clipping tail (4). The $`S`$ endpoint of the old plan is zero and a raw exit costs a power-small error. The summed conditional means and covariances of the difference terms are $`o(1)`$ by [U, (17)–(19)] as used in [D]. Indeed each block still has only one prefix stretch, the run's multiplier is known at its start, and the extra derivative factor is at most $`1+L\sqrt h`$. The upper range can use $`X+O(H)=O(H)`$ in the covariance bound, the lower one for fixed $`B`$ uses $`O(h)`$. Thus
$$
 \sum_{\rm pre}[T_t r_t^\circ]
  =-\left[\sum_{\tau\in\mathcal T}
            \omega_\tau (z_\tau-\kappa_\tau\sqrt\tau) B_\tau/\sqrt\tau\right]
             +\sum_{\rm pre}[K_t\kappa r_t^\circ]+o(Bh),              \tag{7}
$$
where the running-prefix indicator is included inside each bracket indexed by a prefix step.

For flag removal write $`p_t`$ for the conditional probability of the truncation flag, $`\theta=R^{-2}`$, $`p'`$ the conditional probability of the same old flag after the next letter, and $`e_t=E_t[(p')^{1+\theta}]-p_t^{1+\theta}`$ as in [U, §7]. The same capped counter and flag inequalities [D, (9)–(11)] give
$$
       \sum_{\rm pre}[K_t p_t]/t+\sum_{\rm pre}[K_t e_t]
              \le C_\alpha X/R^2+o(B h^{-6}),                         \tag{8}
$$
by taking $`M`$ sufficiently large to absorb $`O_\alpha(H e^{-cR^2})`$. Their proof uses one prefix stretch per block. Importantly it does not pay a unit charge for each report. For the two coefficients $`k_t=z_t/\sqrt t`$ and $`k_t=\kappa`$ put $`Z_k=\sum_{\rm pre}[K_t k_t^2p_t]`$. Splitting the former at $`\eta R`$ in absolute standardized score for a small fixed $`\eta>0`$ and taking $`M`$ sufficiently large yields
$$
 Z_{z/\sqrt t}\le C_\alpha\eta^2 X+o(B),\qquad
 Z_\kappa\le C_\alpha L^2 X/M^2+o(B).
$$
As in [D], $`p_t^{1-\theta}\le e(p_t+B/H)`$ since $`h=\log(H/B)`$ and $`M\ge1`$. The total $`\sum_{\rm pre}[K_t k_t^2]`$ is $`O_{\alpha,L}(H)`$ for both tests: use the deterministic heat bound for the first and, for the second, propagate from each start with accumulated $`\kappa^2`$ bounded by $`L^2h`$ per run. This gives $`O(L^2 Bh)`$ plus power-small errors since $`Bh\le H`$. By [U, (23)] the cost of restoring each set of omitted entries in (7) is at most
$$
    C_1\sqrt{X Z_k}
       +C_\alpha\sqrt{(Z_k+O_L(B))(X+o(B))}.
$$
Thus both costs together can be held below $`\gamma Bh+o(Bh)`$ by choosing $`\eta`$ small, then $`M`$ sufficiently large. The constant in (3) is fixed in advance.

Finally restore $`r_t`$ and insert the remaining divergence and row prices in (3). By [D, (12)] the term in $`\kappa`$ minus these prices is bounded above by $`(1+o(1))f(\kappa)`$ in units of $`K_t`$. For each run $`\sum_{\rm run} f(\kappa)\le s f(\kappa)\le f(z_s)`$ and the sum is bounded by $`C_1 L^2 h`$. Propagating the weights with this predictable cumulative multiplier as in [D, §4] gives the start term of (6); it is $`O(Bh)`$ by (4). We have used (5) for the suffixes. This proves (6).

### 5. Passing the credit backwards, and short runs

The start term of (6) satisfies
$$
      \left[\sum_{s\in\mathcal S}\omega_s f(z_s)\right]
        \le \left[\sum_{\tau\in\mathcal T}\omega_\tau f(z_\tau)\right]
                                             +O(B)+o(1).              \tag{9}
$$
To see this, each subsequent run starts at the deterministic block boundary $`s`$ at the end of the block of a first report $`\tau`$. Propagate the final test $`f`$ backwards from $`s`$ to $`\tau`$ by [D, (4)], restricting at $`\tau`$ to the actual report event. If a boundary is at $`S`$, adding its nonnegative contribution is harmless. A smooth convolution at width $`H^{-2}`$ above $`S_0`$ or $`h^{-2}`$ on the lower range is allowed by the heat error powers, including summing over all blocks. One can use the lower-range width for a straddling block. The pointwise smoothing error is bounded by $`C_1`$ times the width squared since $`f'`$ is Lipschitz and the kernel can be even. For $`Z`$ standard normal the propagated unsmoothed factor satisfies
$$
 E f(\sqrt{s/\tau}\,z_\tau+\sqrt{1-s/\tau}\,Z)
                  \le(s/\tau) f(z_\tau)+C_1(1-s/\tau)
                  \le f(z_\tau)+C_1 ,
$$
again by the Lipschitz derivative. This proves (9); optional propagation permits arbitrary further decisions after that first report.

Fix any large **constant** $`D_*>1`$. Call a report short if its run started at a subsequent $`s\in\mathcal S`$ with $`s/\tau\le D_*`$. Then
$$
   \left[\sum_{\rm short}\omega_\tau
                       (z_\tau-\kappa_\tau\sqrt\tau)^2\right]=O_{D_*}(B)+o(B).
                                                                         \tag{10}
$$
For a deterministic start $`s`$ test until the first report or the state $`\lceil s/D_*\rceil\vee S`$, whichever comes first. Use the test
$$
    \omega_t\left\{(\sqrt{s/t}\,z_t-z_s)^2-(s/t-1)\right\}.            \tag{11}
$$
Its un-killed factor is a heat test, conditionally on $`z_s`$: the Gaussian transition from state $`t`$ to $`v\le t`$ in [D, (4)] adds variance $`s/v-s/t`$ to $`\sqrt{s/v}\,z_v`$ and gives mean $`\sqrt{s/t}\,z_t`$. Equivalently expand (11) in the three backward tests for $`1,z,z^2`$ at the deterministic end. The coefficients cost $`O_{D_*}(1+z_s^2)`$, absorbed by the error powers since a running start has $`z_s^2=O(\log s)`$. On windows straddling $`S_0`$ one has $`s\le C_{D_*} S_0`$, hence for fixed $`B`$ this multiplier is $`O_{D_*}(h)`$ there. Apply optional summation restricted to the start indicator, which is known at $`s`$. The initial test is zero. Dropping nonnegative squared terms on paths not ending in a short report costs nothing. The remaining variance charge is at most $`D_*`$ times the starting weight plus power errors. Summing over deterministic starts gives (10) for unclipped $`\kappa_\tau=z_s/\sqrt s`$, since the desired square is at most the squared term in (11). The clipping difference contributes $`o(B)`$ after propagating its squared tail from the starts by the heat drift rule and using (4). This proves (10).

By (10), Cauchy–Schwarz, and the bound on $`B_\tau`$, the entire short-report **cancellation** term of (6) costs only $`O_{\alpha,M,D_*}(B\sqrt h)=o(Bh)`$. The credit $`f(z_\tau)`$ from (9) is still included. For all other reports, called long, $`|\kappa_\tau|\sqrt\tau\le L\sqrt{h/D_*}`$, including the initial run where the value is zero. Hence replacing the residual score by $`z_\tau`$ on long reports costs at most
$$
                     C_\alpha ML\, Bh/\sqrt{D_*}\ (1+o(1)).           \tag{12}
$$
This constant can be made arbitrarily small after all truncation choices. This use of (11) is necessary: a short-run report can share almost the entire extreme value of a preceding score.

### 6. Extreme tests on long reports

We explain why the tests [D, §§5–8] and [N, §§3–6] apply with $`h=\log(H/B)`$ and the **sum** of the weights of the long reports, up to $`o(B)`$ exceptions. The following details specify the quantifiers when $`B`$ is allowed to grow. Omit finitely many top blocks and all blocks reaching below a fixed multiple of $`S_0`$. There are only $`O(1)`$ of the latter for $`B\to\infty`$ since $`S=S_0`$, or $`O(h)`$ for fixed $`B`$. On these blocks the total weighted score square at first reports is $`O(B(1+\log h))`$ by splitting at a large multiple of $`\sqrt{\log h}`$ and using stopped tails. Thus the omitted terms in (6), (9) are $`o(Bh)`$ by Cauchy–Schwarz.

For fixed $`u>0`$ and sign $`e`$ consider long reports with $`e z_\tau\ge u\sqrt h`$. Use the earlier anchors $`r=4^l s_j`$, $`1\le l\le N`$, for reports in block $`j`$, with $`N`$ sufficiently large for a fixed small $`\delta>0`$. Increase $`D_*`$ to exceed $`2\cdot4^N`$ so all those anchors occur within a long report's run. For an initial run just omit the top blocks whose anchors would be out of range. At an anchor require only that it is running and $`|z_r|\le\delta\sqrt h`$. The case of no such anchor has total weight
$$
           O_{\alpha,N}(H e^{-4h}+H^{-9})=o(B)
$$
by the joint smoothed Gaussian estimate of [D, §6], propagated to the first report in the block or its end. There is only one endpoint of interest per block, irrespective of earlier reports. At a qualifying anchor the pointwise ratio is
$$
                 \omega_\tau\le C_{\alpha,N} e^{(\delta^2-u^2)h/2}\omega_r .
                                                                         \tag{13}
$$
In particular $`u>\sqrt2`$ is excluded up to $`o(B)`$ weight by summing over the $`O_{\alpha,N}(H)`$ anchors and taking $`\delta`$ small. This part does not require the report to be long and applies also to short reports.

For the joint tests impose additionally $`-eB_\tau\ge b v\sqrt{\tau h}`$ with $`b=b_{-e}>0`$ and $`v>0`$. From an anchor prefix and each message, form the hypothetical plan under continued silence from there. On the paths being bounded it agrees with the report's old plan from that anchor onwards because **there is no report from the anchor to the producing step**. Truncation in block $`j`$ and later blocks begins at deterministic block boundaries, so the required plan properties in [D, §5] or [N, §4] depend only on that message and the anchor prefix. This works for a first report at the very last step in block $`j`$: the interval from the resulting boundary down to the lookahead end still has the required length. When bounding the anchor weights of the plan sets one can drop the intervening-silence condition, using a fresh watch from each anchor.

Specifically for $`\lambda=1-\nu^2/b^2>0`$, exclude tests
$$
            0<v\le y\le\sqrt2,\qquad
                        u^2+y^2-(y-v)^2/\lambda>2 .                  \tag{14}
$$
Take the slacks, mesh, truncation and lookahead as in [N, §§4–5]. For an anchor $`r`$, let $`E_{j,r}`$ denote the requisite plan properties of [N, §4] with the plan just described, $`J_r`$ the anchor qualifier. The product-law probability in [N, (14)] is now at least
$$
           \exp\{-(C_4\delta^2+L_\zeta+o(1))h\},\qquad
                       L_\zeta=(y-v+3\zeta)^2/(2(\lambda-2\zeta)).
$$
The estimates are uniform since the tested time lengths are bounded below by a fixed multiple of $`H^{k_0}`$, $`h\to\infty`$ and $`h\le\log H`$. The watch in [N, (16)] stops at the **first** report after the anchor if it has not already stopped; there is no condition on reports before the anchor. Its hidden row-deficit trigger still does not enter the visible stopping rule. The conditional entropy, likelihood and empirical-mark estimates of that proof therefore apply verbatim, using $`e^h`$ in place of the sparse scale denoted there by $`H`$ in exponential estimates, not in counts of tested blocks. The visible report costs summed over tests are at most a fixed multiple of $`B(1+o(1))`$: each actual report lies in boundedly many tested time ranges, even if it was not a first report of a block. Energies cost $`O(Bh)`$ by (3) and the same bounded overlap. The mark reference probabilities are paid at $`O_{\alpha,N}(H)`$ anchors. Thus the replacement for [N, (17)] is
$$
 \sum_{j,r}[1_{J_r}\omega_r1_{E_{j,r}}]\le
 C_*\exp\{(C_6\delta^2+L_\zeta+o(1))h\}
             \{O(Bh)+H\exp(-(y-\zeta)^2 h/2+o(h))\}.                 \tag{15}
$$
As there, $`C_6`$ is independent of time ratios, $`\delta`$ and the fixed number of anchors. Multiply by (13), use $`H=B e^h`$, and choose $`\zeta`$ and then $`\delta`$ small using (14). The result is $`o(B)`$.

For $`\lambda=0`$ the argument of [D, (20)] gives (15) with $`L_\zeta=0`$ and $`y-\zeta`$ replaced by $`v/\sqrt{1+\alpha}-4\zeta`$ for $`v\le2`$. The same argument works for any positive $`b`$ to discard $`v\ge2`$, taking the test at $`v=2`$. For $`b=0`$ it excludes any fixed positive threshold on $`-eB_\tau/\sqrt{\tau h}`$ by the row deficit or the saturation test with $`3-\zeta`$ in place of $`y-\zeta`$. None of those tests assumes the anchor is at the beginning of the code.

### 7. Final bound and order of the choices

In (6)–(9) assign to each report endpoint the term $`f(z_\tau)`$, and only to long endpoints the additional term $`-z_\tau B_\tau/\sqrt\tau`$, subject to (12). For short endpoints the coefficient is at most $`2c_e`$ up to arbitrary tolerance outside $`o(B)`$ weight by (13) and (4). For long endpoints the tests in §6 give exactly the optimization in [N, §3], with total exception weight $`o(B)`$ instead of $`o(1)`$. We detail the choices to avoid dependence on an increasing separation $`D_*`$.

Fix a tolerance. Take $`L`$ sufficiently large for (4). On the compact square $`0\le u,v\le2`$ the points where $`c_eu^2+buv`$ exceeds $`\mathcal V`$ by the tolerance can be forbidden by finitely many lower thresholds with strict test margins: use the score test, (14), or the disk test for $`\lambda=0`$ as in [N, §3]. Now take $`\alpha`$ small enough for those margins and (5), then $`\gamma`$ small and $`M`$ large enough for (6). For these choices the score region near zero is harmless by $`|B_\tau|\le C_\alpha M\sqrt{\tau h}`$. Away from zero discard $`v\ge2`$ or, in the zero-length case, any sufficiently small fixed positive threshold, as at the end of §6. Choose the lookahead, anchor tolerances and anchor counts for all these finitely many tests, and **finally** fix $`D_*`$ large enough for every anchor and (12). The $`O_{D_*}(B)`$ cost in (10) is still $`o(Bh)`$ for the fixed choice. On the score tail use (4) and the bounded normalized plan; elsewhere the forbidden weights of size $`o(B)`$ cost $`o(Bh)`$.

The sum of the bracketed weights of all these first reports is at most $`B(1+o(1))`$. This gives (2) after sending the tolerance to zero. In particular the same coefficient bound holds even when $`H/B`$ tends to infinity arbitrarily slowly. The proof would not justify replacing a pathwise report limit by the same numerical limit in expectation under an unweighted output law.
