# An unbounded gap at fixed alphabet size
## A one-ring lower bound from a square root of the variance price

*Research draft. Candidate proof, not externally reviewed or formalized. No claim of priority. We use [P, The price of row variance in a singular channel](the-price-of-row-variance-in-a-singular-channel.md), [O, One ring can be worth a power of the logarithm](one-ring-can-be-worth-a-power-of-the-logarithm.md) and [C, Cancel the rare word](cancel-the-rare-word.md). In particular [C, §§3–6] supplies a finite public-tree construction. Here we extend it beyond its special symmetric row distributions and lattice, and combine cancellation with a second change of the suffix.*

> **导读**　有一种看上去很自然的近似：把一次回传当成一次观测连续高斯过程的机会，响铃时甚至可以送回整个历史。但对真实的固定长度信道码，这个近似可以低估到任意倍。下面固定输入、输出的个数，固定容量、色散，甚至把每个普通输入的得分分布固定，只改变一行在其中一条支路上的影响权重。
>
> 原因是：把少量高方差安排藏进消息分组，等接收方在高分时刻辨认出它们，临时敲铃取消，可以得到与方差方向的**长度**成正比的收益。单纯跟踪得分的最优收益则与这个长度的**平方**成正比。这里比较的是 $`\log\log n`$ 前面的系数，不是容量，也不是说一次回传胜过逐次反馈。每张信道表都先固定，再令 $`n`$ 增大。

### 1. Statement

Fix a finite discrete memoryless channel $`W`$ without input constraints. Remove impossible outputs. In each column $`y`$ every positive entry is $`w_y`$. Let $`C`$ be capacity, $`Q>0`$ the unique capacity-achieving output, and use natural logarithms. Put
$$
 g(y)=\log(w_y/Q_y),\qquad A=g-C,\qquad V=QA^2=\sigma^2>0.
$$
Here $`g\ge0`$, $`QA=0`$ and $`C>0`$. A row $`W_i`$ is active if $`W_i A=0`$; all rows satisfy $`W_i A\le0`$. In real $`L^2(Q)`$ let
$$
 K=\operatorname{cone}\{W_i/Q-1:W_i A=0\},\qquad
 c_\pm=\frac{\|\Pi_K(\mp A^2)\|^2}{8\sigma^2},\qquad b_\pm=\sqrt{2c_\pm},
$$
using metric projection. Assume $`c_->0`$ for the new bound. The other price may vanish. No row equality of higher moments, nonlattice hypothesis or availability of all active rows in a maximizing law is needed.

Use exactly $`n`$ forward transmissions of a uniform message with list size at most $`d\ge1`$ under average or maximal error tolerance $`\varepsilon`$. Let $`M_0`$ be the optimum with no feedback and $`M_1`$ the optimum permitting **one** empty return event on each path. The receiver may decide after each output whether to ring, and the sender observes the decision without delay before its next transmission. Time and silence are observed, not charged in bits.

**Theorem.** Uniformly in $`d`$ and in $`\varepsilon`$ on compact subintervals of $`(0,1)`$,
$$
 \boxed{\displaystyle
 \liminf_{n\to\infty}\frac{\log(M_1/M_0)}{\log\log n}
 \ge \max\left\{2\max(c_+,c_-),\
              \frac{c_++\sqrt{c_+^2+2c_-}}2\right\}.}                 \tag{1}
$$
Achievability is deterministic with maximal error. The first entry of the maximum is [O, (2)]. The new entry is
$$
 \max_{0\le u\le1} \{ c_+ u+b_-\sqrt{u(1-u)}\},                        \tag{2}
$$
the largest eigenvalue of the symmetric matrix with diagonal $`c_+,0`$ and off-diagonal $`b_-/2`$. We prove the bound for each fixed $`0<u<1`$. The constant $`u`$ allocates the opportunity between a high score and the rarity of the changed word. At $`c_+=0`$ this gives $`\sqrt{c_-/2}`$.

For the stationary continuous Gaussian benchmark of [C, §2] with profile $`f(z)=c_+(z_+)^2+c_-(z_-)^2`$, the optimal coefficient is $`2\max(c_+,c_-)`$. Its proof there carries over directly: upper bound $`f(z)`$ by $`\max(c_+,c_-)z^2`$ and on the grid select visits on the more valuable side. The true coding constant in (1) is only bounded from below. The ratio of that lower bound to the Gaussian optimum is unbounded even with a fixed number of rows and columns.

### 2. A family with 65 rows, 28 columns, fixed capacity and fixed dispersion

Start with the $`65\times14`$ table $`W^0`$ of [C, §1]. Its three groups have sizes $`2,4,8`$ and masses $`1/4,1/2,1/4`$ under the output $`Q^0`$ uniform within groups. The $`64`$ ordinary rows pick one label per group with those masses. The extra row puts $`1/4`$ on each label in the first group and on each of two fixed labels in the third group. Fix any ordinary row $`W^0_i`$.

For $`0<\rho<1`$ use two labeled copies of the outputs with probabilities $`\rho,1-\rho`$, independent of the input. Ordinary inputs act as their old rows on both branches. The extra input uses the old extra row on the first branch but **the fixed ordinary row** $`W^0_i`$ on the second. All columns remain singular. Under the uniform ordinary input, the output $`Q`$ is the labeled mixture of the two $`Q^0`$ laws. Write $`\ell=\log 2`$. The values of $`g`$ are $`\ell,2\ell,3\ell`$ on both copies, and all rows have expectation $`C=2\ell`$, proving optimality. Thus $`V=\ell^2/2`$ independently of $`\rho`$. The extra row's variance is $`(1+\rho)V`$.

Let $`D=(1,-1,1)`$ on the three old groups. In $`L^2(Q^0)`$ decompose the old extra row density minus one as $`D+E`$ and the fixed ordinary row density minus one as $`F`$. Both $`E`$ and $`F`$ have zero mean in each group. The ordinary rows generate exactly the space of pairs $`(G,G)`$ with $`G`$ of zero mean within groups: change individual base labels and use the positive relation from the uniform input. Modulo orthogonal projection onto this space, the extra generator is
$$
 R_\rho=\big(D+(1-\rho)(E-F),-\rho(E-F)\big),\qquad
 s_\rho^2=\|R_\rho\|^2=\rho+\rho(1-\rho)\|E-F\|_{Q^0}^2 .
$$
The remaining cone is the positive ray through $`R_\rho`$. Now $`A^2=V(1+D)`$ on each copy and $`\langle A^2,R_\rho\rangle=\rho V`$. Hence
$$
 c_+=0,\qquad c_-=\frac{\rho^2\sigma^2}{8s_\rho^2},\qquad
 \frac{\sqrt{c_-/2}}{2c_-}=\frac{s_\rho}{\rho\sigma}
       \ \ge\ \frac1{\sigma\sqrt\rho}.                                \tag{3}
$$
This proves the announced separation once (1) is established. The input and output dimensions, the ordinary score laws and the capacity and dispersion do not vary. Constants in the coding proof can depend on the **fixed** table, including $`\rho`$. No uniform joint limit in $`\rho,n`$ is asserted.

### 3. The two directions and the ring rule

When $`b_\pm>0`$ set
$$
 D_\pm=\Pi_K(\mp A^2/(2\sigma))/b_\pm .
$$
Use $`D_+=0`$ if $`b_+=0`$. The nonzero vectors have norm one, are orthogonal to $`1,A`$, and satisfy
$$
 \langle D_\pm,A^2\rangle=\mp 2\sigma b_\pm .
$$
These follow by conic projection and activity. For sufficiently small $`\delta\ge0`$, $`Q(1+\delta D_\pm)`$ is an output of a mixture of active rows: write the direction as a nonnegative combination of the generators, scale by $`\delta`$ and fill the remaining probability with a maximizing law. Fix such representations. All constants below may depend on the channel, the fixed $`u`$ and the error interval.

Use remaining times and notation as in [C, §3]:
$$
 H=\log n,\quad h=\log H,\quad
 R=\log(M/d),\quad S_t=\sum_{i=1}^{n-t}g(Y_i),\quad
 x_t=(t C+S_t-R)/\sigma,\quad z_t=x_t/\sqrt t,\quad K_t=\varphi(z_t)/\sqrt t .
$$
Take $`z_n=-\Phi^{-1}(\varepsilon)+O(h/\sqrt n)`$. Use the same $`t_0=n`$, $`t_j=\lfloor n H^{-12j}\rfloor`$ through $`J=\max\{j:t_j\ge H^{K_0}\}`$ and $`t_{J+1}=0`$, where $`K_0`$ is a sufficiently large fixed constant. Stage $`j`$ ends at the state $`t_j`$. Use
$$
 p=2^{-\lceil(1-u/2)\log_2 H\rceil},\qquad
 Jp\,\overline\Phi(w)=h^{1/8},\qquad D_0=h^{1/4},\qquad w_b=5\sqrt h ,
$$
so $`w\sim\sqrt{u h}`$ and $`\overline\Phi(w)=H^{-u/2+o(1)}`$. The rare tag $`r`$ has probability $`p`$ and the ordinary tag $`b`$ has probability $`1-p`$. Use the same levels and vertex masses as [C, (6)]:
$$
 \lambda_j^l= R-t_j C+\sigma w_l\sqrt{t_j}\quad(w_r=w),\qquad
 N_j^r=\lfloor e^{\lambda_j^r}/D_0\rfloor_2,\qquad
 N_j^b=\lfloor e^{\lambda_j^b}\rfloor_2 ,
$$
where $`\lfloor\cdot\rfloor_2`$ rounds down to a power of two. As in [C], a vertex of tag $`a`$ at level $`j-1`$ has $`p_l N_j^l/N_{j-1}^a`$ children of tag $`l`$, each of mass $`1/N_j^l`$, where $`p_r=p,p_b=1-p`$ and the single root has mass one. These numbers of children are integers for large $`n`$, since consecutive log sizes increase by much more than $`\log H`$.

Draw independent stage words on the edges, using independent letters. After an ordinary tag, including at the root, use a fixed maximizing law. After a rare tag at $`j`$, use throughout stage $`j+1`$ the active mixture with output
$$
        q_j=Q(1+\delta_j D_-),\qquad \delta_j=\sqrt{(1-u)h/t_j}.       \tag{4}
$$
This **increases** the mixed variance of $`A/\sigma`$ by $`2b_-\delta_j/\sigma`$. Through level $`J`$ the tree is public. Independently per message choose a path with the given masses, then independently draw the final-stage word by the same rule. The chosen child's tag is independent of its word given the parent in the ensemble. As in [C], the first crossing of the rare level in each stage $`j\le J`$ causes a ring precisely if some public path to a rare child remains compatible. The first crossing of the ordinary level rings unconditionally. Use only the first ring. Nonnegative increments $`g`$ of bounded size suffice for this construction; earlier stages are left below their ordinary levels if there has been no ring.

**After a ring.** The sender can read $`j,t`$ from its time, though not necessarily the gate type. Fix a large $`L_0`$ and put $`L=L_0\sqrt h`$. Choose $`L_1`$ so large that at either crossing with $`z_t\le L`$ we have $`t-t_j\le L_1\sqrt{h t_j}`$. This is possible by
$$
 z_t=C(t-t_j)/(\sigma\sqrt t)+w_l\sqrt{t_j/t}+O(1/\sqrt t),             \tag{5}
$$
with nonnegative overshoot. The expression without the overshoot is increasing in $`t\ge t_j`$ for large $`n`$, so $`z_t\ge w_l`$. A ring with $`t-t_j\le L_1\sqrt{h t_j}`$ will be called close. At every close ring $`z_t\le L_2\sqrt h`$ for a fixed $`L_2`$. Replace the remaining word by independent draws from the active mixture with output
$$
 \widehat q_t=Q(1+b_+ w D_+/\sqrt t)                                  \tag{6}
$$
at a close ring, and use $`\widehat q_t=Q`$ otherwise. Draw the replacements in advance independently per message and possible ring time, independently of the original assignments. The new law in (6) moves variance in the opposite direction to (4).

For the success test, after a ring use the adjusted total
$$
                 S'=S_0-\sum_{\rm after\ ring}\log(\widehat q_t(Y_i)/Q(Y_i)).
                                                                         \tag{7}
$$
Before a ring all scores and gates still use $`Q`$; if there is no ring take $`S'=S_0`$. The test is $`S'\ge R`$. This adjustment is essential to price the competitors after a change to (6).

### 4. Endpoint weights without a lattice

Let $`\mathbb Q=Q^n`$ and let $`\mathbf E`$ denote expectation over the public tree at fixed output word. Replace the two reference weights of [C, §5] by
$$
 \psi_0=h^{-1}1_{\{0\le S_0-R\le h\}},\qquad
 \psi_1=e^{R-S_0}1_{\{S_0\ge R\}},\qquad
 \langle U\rangle_i=\sqrt n\, E_{\mathbb Q}[\psi_i\,\mathbf E U].
$$
The first interval grows to cover possible gaps in the distribution; its length is negligible compared with the square root of any suffix used at a gate. The second weight here still uses **unadjusted** reference outputs.

We record two comparisons. Given the prefix, consider independent bounded suffix variables $`X_i`$ in units of $`\sigma`$, of total mean $`O(h)`$ and variance $`t+O(\sqrt{th})`$, and set
$$
                       D'=\sigma(\sqrt t\,z+\textstyle\sum X_i).
$$
Uniformly for $`t\ge t_J`$ and $`0\le z\le L_2\sqrt h`$,
$$
 h^{-1}\Pr(0\le D'\le h)=(1+o(1))\,\frac{\varphi(z)}{\sigma\sqrt t},
 \qquad E[e^{-D'}1_{\{D'\ge0\}}]\le C_1\frac{\varphi(z)}{\sqrt t}.     \tag{8}
$$
Indeed tilt the suffix sum by parameter $`-z/\sqrt t`$. The log mgf there is $`z^2/2+o(1)`$ by boundedness and the mean and variance bounds. The tilted sum has mean $`-z\sqrt t+O(h)`$ and variance $`t+O(\sqrt{th})`$. Under the tilted law the first interval has probability $`(1+o(1))h/(\sigma\sqrt{2\pi t})`$ by Berry–Esseen with absolute error $`O(1/\sqrt t)`$; any unit interval has probability $`O(1/\sqrt t)`$. On undoing the tilt the multiplier is $`e^{-z^2/2+o(1)+zD'/(\sigma\sqrt t)}`$. For the second claim sum over unit intervals, using $`z/(\sigma\sqrt t)<1/2`$. This proves (8), including endpoints.

This applies to $`X=A/\sigma`$ under $`Q`$ and to $`X=(A-\log(\widehat q_t/Q))/\sigma`$ under $`\widehat q_t`$ in (6). Indeed the mixture is active, and the per-letter mean is $`-D(\widehat q_t\Vert Q)/\sigma=O(h/t)`$ with variance $`1+O(\sqrt{h/t})`$. In particular the interference test using (7) under the replacement law at a close ring costs at most a constant times the conditional expectation of $`\psi_0`$ with a reference continuation.

### 5. Public-tree estimates and the adjusted competitor test

We give details of the changes to [C, §§4–6] since a small probability of a false witness under arbitrary output sampling would not suffice. Use exactly the masked masses $`Z_{j,l}(t),X_{j,l}`$ of [C, §4]: take the cumulative mass of compatible children of tag $`l`$ through the fixed prefix and multiply by $`e^{S_t}`$, discarding descendants of earlier completed vertices whose own levels were reached in their stage. At completion $`X_{j,l}=1_{\{S_{t_j}<\lambda_j^l\}} Z_{j,l}(t_j)`$. Masks are deterministic at a fixed output word. Use the stage likelihoods
$$
 L_j^{\rm word}=\prod_{\text{stage }j+1}(1+\delta_j D_-(Y_i)),\qquad
 F_j=1-p+pL_j^{\rm word}
$$
and their partial versions. Denote by $`F_*`$ the maximum of the running product of the mixture likelihoods, including partial stages and the initial one, and by $`F_{<j}^*`$ that maximum through factor $`j-1`$. To shorten notation in this section only let $`L_j^*`$ be the maximum partial single-stage likelihood $`L_j^{\rm word}`$. Then under $`\mathbb Q`$,
$$
 \begin{split}
 E(L_j^{\rm word})^2&\le H^{1-u},\qquad
 E F_*^2\le 4(1+p^2 H^{1-u})^J=O(1),\\
 E(L_j^*)^4&\le C_1 H^6 .
 \end{split}                                                         \tag{9}
$$
Use $`QD_-=0`$, $`QD_-^2=1`$ and $`t_j\delta_j^2=(1-u)h`$ for the first line with Doob's inequality. For the second, the fourth moment per letter is $`1+6\delta_j^2+O(\delta_j^3)`$ and $`t_j\delta_j^3=o(1)`$. In particular $`Jp^2 H^{1-u}=O(1/h)`$.

As in [C, (9)], given previous levels, each tag mass has conditional mean $`p_l U_j(t)`$ and conditional variance at most
$$
                  (e^{S_t}/N_j^l)\,p_l U_j(t),
$$
where $`U_j`$ is the previous ordinary mass plus the previous rare mass multiplied by the current partial likelihood, or one at the root. This only uses independent edge draws and singularity. In particular $`\mathbf E U_j(t)\le F_{<j}^*`$. The envelope [C, (11)] is unchanged:
$$
 U_j(t)\le F_{<j}^*+\mathcal A,\qquad
 X_{J,b}+L_J^{\rm word} X_{J,r}\le F_*+\mathcal A .
$$
Here $`\mathcal A`$ sums the absolute conditional centered errors of individual $`X_{j,l}`$ multiplied by $`L_j^*`$ and by the maximum running mixture product for factors after $`j`$. These inequalities are pointwise by iteration.

For either endpoint weight,
$$
 \begin{split}
 \langle F_*^2\rangle_i&\le C_1,\qquad
 \langle\mathcal A^2\rangle_i\le C_1 H^{-10},\\
 \langle 1_{\{S_{t_j}\ge\lambda_j^l\}}(F_{<j}^*)^2\rangle_i
             &\le C_1(\overline\Phi(w_l)+H^{-10}).
 \end{split}                                                         \tag{10}
$$
Here is the verification without a fixed lattice. A sum of $`m`$ independent copies of $`g`$ under $`Q`$ has probability at most $`C_1(1+r)/\sqrt m`$ in any interval of length $`r`$ by Berry–Esseen. Integrating the first $`n-t_1`$ letters and using this bound for $`\psi_0`$, or summing unit intervals for $`\psi_1`$, proves the first bound by (9). Outside $`S_0-R\le h^2`$ the same argument for $`\psi_1`$ costs $`O(e^{-h^2/2})`$. On this range a gate requires a centered suffix sum at most $`-\sigma w_l\sqrt{t_j}+h^2`$. This event is independent of $`F_{<j}^*`$, and its probability is at most $`\overline\Phi(w_l)+O(H^{-10})`$ by Berry–Esseen, giving the last line.

For the centered errors, square with a factor $`2J`$ and use their individual conditional variance bounds, as in [C, (13)]. With $`\lambda=\lambda_j^l`$, after factoring out $`2D_0\prod_{k<j}F_k`$, the weight to integrate over the first $`n-t_1`$ positions is bounded by
$$
          \sqrt n\,\psi_i 1_{\{S_{t_j}<\lambda\}}e^{S_{t_j}-\lambda}.
$$
Write $`d'=S_0-S_{t_j}-(R-\lambda)`$; only $`d'>0`$ can contribute. For $`\psi_1`$ the integrated bound is $`C_1(1+d')e^{-d'}`$ by the interval estimate. For $`\psi_0`$ the integrand without $`\sqrt n`$ is at most $`h^{-1}1_{\{0\le S_0-R\le h\}}e^{h-d'}`$ on this support, giving a bound $`C_1 H e^{-d'}`$. In stage $`j+1`$ use Cauchy–Schwarz, (9) and the interval bound summed with exponential weights, obtaining at most $`C_1 H^4 t_j^{-1/4}`$ after including $`(L_j^*)^2`$, uniformly in all later letters. The earlier product has mean one and the later maximum has bounded second moment. Thus the cost is $`O(J^2D_0 H^4 t_J^{-1/4})`$, sufficient for (10).

For a fixed tree and word, let $`Z`$ be the output density of the random message assignment relative to the reference using $`Q`$ before ringing and the prescribed $`\widehat q_t`$ afterwards. As a function of the word and tree, $`Z`$ equals the final expression $`X_{J,b}+L_J^{\rm word}X_{J,r}`$ without ringing. At a first ring it equals the sum of the two tag masses at a rare crossing, or just the ordinary mass at an ordinary crossing. It then stays fixed. These identities hold because the replacement assignments are independent of the tree. The same disjoint-case argument as [C, (15)] gives, using the **reference endpoint weights**,
$$
                   \langle Z^2\rangle_i=o(h),\qquad i=0,1.             \tag{11}
$$
Indeed pay the square of $`F_*+\mathcal A`$ once for the means. At a rare crossing the summed centered variances are at most $`C_1 pD_0 F_{<j}^*`$ after tree averaging, since the overshoot is bounded by $`\max g`$; at an ordinary crossing the ordinary variance is at most $`C_1 F_{<j}^*`$. Sum over potential crossings using (10). The two extra charges are $`O(JpD_0\overline\Phi(w))+o(1)=O(h^{3/8})+o(1)`$ and $`O(J\overline\Phi(w_b))+o(1)=o(1)`$.

Given the tree and output, one other assignment is compatible with probability $`Z e^{-S'}`$. Hence the ensemble-mean probability charge on $`S'\ge R`$ for at least $`d`$ competitors is bounded by the expectation of
$$
                         Z^2 e^{R-S'}1_{\{S'\ge R\}}
$$
under the reference with the replacement law after a ring, averaging trees. On no ring or a nonclose ring this is bounded in expectation by $`\langle Z^2\rangle_1/\sqrt n`$. At a close ring, condition on the prefix; $`Z`$ is fixed, so (8) bounds the contribution by $`C_1\langle Z^2\rangle_0/\sqrt n`$ after restoring the reference continuation. The total charge is $`o(h/\sqrt n)`$.

Finally, the sum of $`\langle 1_{\{\text{first ring at rare gate }j\}} Z_{j,b}(t)\rangle_0`$ over those crossings is $`o(1)`$. As in [C, (17)], a witness needs rare mass at least $`D_0`$ there; conditional independence of ordinary and rare children bounds the conditional expectation by
$$
 1_{\{S_{t_j}\ge\lambda_j^r\}}\,(p/D_0)\,U_j(t)^2 .
$$
Apply (10) and $`Jp\overline\Phi(w)/D_0=h^{-1/8}`$. This is a false-witness bound with a **reference** continuation at the endpoint.

### 6. The original word and its exceptional stages

Fix one realization of one message's original word. Run it to completion without replacing any suffix, recording the first ring as a statistic of the outputs. Call this law $`\Pr_0`$. Given the word, the increments $`A/\sigma`$ are independent and centered, but now their variances and third moments can change. Let $`k_t,l_t`$ be the sums on the last $`t`$ letters of the original word of the respective row deviations
$$
          W_i(A/\sigma)^2-1,\qquad W_i(A/\sigma)^3-\mu_3,
             \qquad \mu_3=Q(A/\sigma)^3 .
$$
In particular $`k_t`$ is **signed**. We record properties holding outside an expected fraction $`o(1)`$ of assignments. This assertion averages the public tree as well.

1. The number of rare tags is $`(1+o(1))Jp`$. Also $`|k_n|\le h^{3/4}\sqrt n`$.
2. For all $`t\ge t_J`$, $`|k_t|+|l_t|\le C_1\sqrt{th}`$, with $`C_1`$ fixed sufficiently large.
3. Except for at most $`o(Jp\,h^{-1/8})`$ of the rare-tagged stages $`j`$, uniformly for $`t_j\le t\le t_j+L_1\sqrt{t_j h}`$,
$$
       k_t=\left(\frac{2 b_-}{\sigma}\sqrt{1-u}+o(1)\right)
                                              \sqrt{t_j h}.           \tag{12}
$$

To check them, conditional on the tags the selected word has independent letters in the ensemble. The two row deviations are bounded. Their means are zero in ordinary stages and $`O(\delta_j)`$ in the stage following rare tag $`j`$, with the first mean exactly $`2b_-\delta_j/\sigma`$. Contributions from later stages form a geometric tail by (4), hence absolute means of the sums are $`O(\sqrt{th})`$ for every $`t\ge t_J`$. This includes a possibly incomplete stage, whose contribution is at most $`C_1 t\sqrt{h/t_j}`$ when inside the stage following tag $`j`$. For the centered parts, the bounded-increment maximal inequality on dyadic scales costs $`O(H e^{-c C_1^2 h})=o(1)`$ with a sufficiently large multiplier. The first assertion follows by the same bounds and concentration of the independent tags. At a rare-tagged $`j`$ the first mean at $`t_j`$ is as in (12) up to $`o(\sqrt{t_j h})`$, since $`t_{j+1}/t_j\le2H^{-12}`$. A partial preceding stage of length at most $`L_1\sqrt{t_j h}`$ contributes $`o(\sqrt{t_j h})`$ to its mean. The probability of a centered deviation larger than $`\sqrt{t_j}\,h^{1/4}`$ anywhere in this range is $`O(e^{-c\sqrt h})`$ by the same maximal inequality. Markov's inequality on the number of bad rare tags proves the third assertion. It would not be enough to claim a vanishing relative error simultaneously at all $`J`$ gates by this last tail estimate.

Call such assignments good, taking uniform vanishing tolerances in the statements above. Let $`\mathcal E=\{0\le S_0-R\le h\}`$. We have
$$
 \Pr_0(\mathcal E)=(1+o(1))\frac h{\sigma\sqrt n}
                       \varphi(\Phi^{-1}(\varepsilon)),\qquad
 \Pr_0(\mathcal E\mid\text{crossing prefix})
      =(1+o(1))\frac h\sigma K_t                                     \tag{13}
$$
in the second comparison whenever the crossing is close. Use Berry–Esseen for the first and (8) for the second; the whole suffix has variance $`t+k_t`$ in the normalized units. The same prefix comparison holds with a reference continuation.

Under $`\Pr_0(\cdot\mid\mathcal E)`$ the last $`t_1`$ outputs have law within $`o(1)`$ in total variation of their unconditioned law. Indeed the density ratio is given by the probability for a shifted interval of length $`h`$ on the preceding $`n-t_1`$ letters, divided by $`\Pr_0(\mathcal E)`$. The variance on this first segment in normalized units is $`(1+o(1))n`$ by property 2. Thus the ratio is bounded by an absolute constant for the fixed channel and error interval, and tends to one in probability by Berry–Esseen since the suffix centered sum is $`o_{\Pr_0}(\sqrt n)`$. A bounded ratio suffices and holds also for the last half of the block by the same argument.

Consequently on this bridge there is a rare-tagged check $`S_{t_j}\ge\lambda_j^r`$ with probability $`1-o(1)`$. Here are details allowing for the interval rather than a single endpoint. On $`\mathcal E`$ the check is implied by
$$
                 (S_0-S_{t_j}-t_j C)/(\sigma\sqrt{t_j})\le -w
$$
and implies this same inequality with $`h/(\sigma\sqrt{t_j})`$ added on the right. Under the unconditioned suffix law both events have probability $`(1+o(1))\overline\Phi(w)`$ by property 2 and Berry–Esseen. For two tests at indices $`i<j`$, deleting the last $`t_j`$ centered increments from the longer sum changes its normalized value by more than $`H^{-2}`$ with probability $`O(H^{-8})`$ by the second moment and the ratio of times. The two resulting sums are independent. Using shifts $`\pm H^{-2}`$ gives the pair probability $`(1+o(1))\overline\Phi(w)^2`$. Apply the second moment method to the sufficient tests, whose expected count is $`(1+o(1))h^{1/8}`$, then the total variation comparison. The union of checks at bad rare tags in property 3 has probability $`o(1)`$ by its count and the necessary tests. So does the union of ordinary checks, using $`w_b`$.

Crossings with $`z_t>L`$ are also negligible on the bridge for $`L_0`$ sufficiently large. For $`t\le n/2`$ they require a suffix centered deviation of size at least $`\sigma L\sqrt t-h`$; use the bounded density ratio for the last half and the dyadic maximal bound $`C_1 H e^{-c L^2}=o(1)`$. Earlier crossings require the first half already to reach $`\lambda_1^r=nC-o(n)`$ and are exponentially unlikely even after conditioning. Finally the mean conditional probability of a false rare ring for good messages is $`o(1)`$. On $`z_t\le L`$, replace the original continuation probability for $`\mathcal E`$ by at most twice that of a reference continuation by (13), drop the restriction to good messages, and use the false-witness bound after (11) with the normalization in (13). This use of the original continuation comes **before** replacing any scores by (7).

Taking another vanishing exceptional fraction by Markov's inequality, we conclude that for each retained assignment
$$
 \Pr_0\{\text{first ring at rare gate with actual rare tag, }
                  z_t\le L\text{ and (12) valid}\mid\mathcal E\}
       =1-o(1).                                                       \tag{14}
$$
A crossed rare check at a true rare tag necessarily rings if no earlier ring occurred. The integrated $`K_t`$ at the events in (14) is $`(1+o(1))\varphi(\Phi^{-1}(\varepsilon))/\sqrt n`$ by (13), while at **all** close first rings it is at most this up to the same relative order. The difference therefore has weight $`o(1/\sqrt n)`$.

### 7. The gain at a ring

For a fixed retained assignment before drawing the replacements the original own test $`\Pr_0(S_0\ge R)`$ is
$$
         \Phi(z_n)+o(h/\sqrt n)                                       \tag{15}
$$
by property 1 and Berry–Esseen. Compare the new test $`S'\ge R`$ to this one at each first ring prefix. Conditional on the realized original and replacement words, let $`P_{\rm old},P_{\rm new}`$ be the respective conditional success probabilities of the two tests. At a close ring, uniformly over the good original words and such prefixes,
$$
 \begin{split}
 P_{\rm new}-P_{\rm old}
  &=\frac{K_t}{\sigma}\left\{c_+(2w z_t-w^2)
                     +\frac{\sigma z_t k_t}{2\sqrt t}\right\}
                   +\mathcal R_t,\\
 E_{\rm replacement}|\mathcal R_t|
  &\le C_1(1+\sqrt h)\,K_t .                                          \tag{16}
 \end{split}
$$
The absolute error helps obtain deterministic maximal rather than average error. In particular the two displayed terms are **added**, not alternatives.

Here is the expansion. Write $`z=z_t`$. For the old word the normalized sum of the remaining $`A/\sigma`$ has variance $`t+k_t`$ and standardized third cumulant
$$
 (t\mu_3+l_t)/(t+k_t)^{3/2}=\mu_3/\sqrt t+O(\sqrt h/t).
$$
Its normal argument for success is
$$
                   z-z k_t/(2t)+O((1+h)^2/t).
$$
For the new word use the adjusted variables $`(A-\log(\widehat q_t/Q))/\sigma`$. Let $`M',V',T'`$ be the mean, variance and third cumulant of their sum conditional on its rows. The expectations over the independently drawn rows satisfy
$$
 \begin{split}
 E M'&=-c_+ w^2/\sigma+O((1+h)^2/\sqrt t),\\
 E V'&=t-4c_+ w\sqrt t/\sigma+O(1+h),\\
 E T'&=t\mu_3+O(\sqrt{th}).
 \end{split}                                                         \tag{17}
$$
For the first use activity and the expansion of $`D(\widehat q_t\Vert Q)`$. For the second, the linear change of the mixed second moment is $`\langle\widehat q_t/Q-1,A^2\rangle/\sigma^2`$ since every active direction is orthogonal to $`A`$. Subtracting squared conditional means costs $`O(h)`$ in total since each mean is $`O(\sqrt{h/t})`$. The third estimate follows by the same boundedness, activity and (6). The mean absolute deviations of these three quantities are respectively $`O(\sqrt h),O(\sqrt t),O(\sqrt t)`$. Except on a set of replacement probability $`O(e^{-c t^{1/4}})`$, their absolute deviations are at most $`\sqrt h\,t^{1/8},t^{5/8},t^{5/8}`$, by bounded independent summands and the conditional mean bound. On that set's complement the standardized third cumulant is $`\mu_3/\sqrt t+O((1+\sqrt h)t^{-7/8})`$, and
$$
 \frac{\sqrt t\,z+M'}{\sqrt{V'}}
 = z+\frac{c_+}{\sigma\sqrt t}(2wz-w^2)
        +\frac{M'-E M'}{\sqrt t}
        -\frac{z(V'-E V')}{2t}
        +O((1+h)^p t^{-3/4}) ,                                       \tag{18}
$$
where $`p`$ in a polynomial error denotes only a fixed power.

Apply [O, (11)] to both words at the negatives of these normal arguments. It gives the normal success probability plus the signed third-cumulant correction and allows an error $`O(K_t)`$ even for lattice laws. Since $`z=O(\sqrt h)`$, the shifts are $`O((1+h)^p t^{-3/8})`$ and $`t\ge H^{K_0}`$, both signed corrections equal
$$
                 \mu_3(z^2-1)\varphi(z)/(6\sqrt t)
$$
up to $`O(K_t)`$. Keeping this **common** term until subtraction matters; either correction alone could be of the order of the gain. Taylor expand the two normal terms, using the mean absolute deviations for the linear random terms in (18) and the stated uniform shift bounds for the quadratic error. The exceptional probability is $`o(K_t)`$, proving (16).

On the events of (14), $`t/t_j=1+o(1)`$ and $`z_t\ge w`$. Since $`w\sim\sqrt{u h}`$, the quantity in braces in (16) is at least
$$
             \{c_+ u+b_-\sqrt{u(1-u)}-o(1)\}h .                       \tag{19}
$$
On all other close rings it is bounded below by $`-C_1 h`$ by property 2 and (5). Their total weight is $`o(1/\sqrt n)`$ after (14). The expected absolute-error charge in (16) over all close rings is $`O((1+\sqrt h)/\sqrt n)`$ by (13).

**Nonclose rings.** The replacement uses the maximizing law without adjustment, and $`z_t>L`$. We bound the expected negative part, uniformly in the original good word. For $`L<z\le C_2\sqrt{\log t}`$ with a sufficiently large fixed $`C_2`$, [O, (11)] and $`|k_t|\le C_1\sqrt{t h}`$ bound the original test probability by
$$
  \Phi(z)+C_1 t^{-1/2}(1+z^2+z\sqrt h)e^{-c z^2}.
$$
The same error controls the mean absolute deviation of the replacement test probability from $`\Phi(z)`$. Indeed its conditional variance differs from $`t`$ by at most $`t^{5/8}`$ off a set of probability $`O(e^{-c t^{1/4}})`$ and in mean absolute value by $`O(\sqrt t)`$, with zero mean for the sum by activity. On that good set use [O, (11)] with bounded third cumulant per letter and the normal argument change, then take expectations. For larger $`z`$, the negative part is at most one minus the replacement test probability. Averaged over replacements this is bounded by $`e^{-c z^2}`$ by the bounded centered increments, hence at most $`t^{-1/2}e^{-c' z^2}`$ by the choice of $`C_2`$. Combining the ranges and using $`z>L`$ gives
$$
           E_{\rm replacement}(P_{\rm old}-P_{\rm new})_+
                 \le C_1 t^{-1/2}e^{-c' z^2} .
$$
Integrate at the gates as in [C, §8]. For $`t\le n/2`$ the probability of the bounded overshoot interval at this step is $`O(1/\sqrt n)`$ by Berry–Esseen on the first half of the original word and independence. For each gate the sum of the remaining bound over possible $`t`$ is $`O(e^{-c'' L^2})`$ by (5) and
$$
           \sum_{t\ge t_j}t^{-1/2}\exp(-c(t-t_j)^2/t)\le C_1 .
$$
Choose $`L_0`$ large in terms of the channel, then $`L_1,L_2`$ as specified, and $`K_0`$ large enough for the previous estimates. With $`J=O(H)`$ these charges total $`o(1/\sqrt n)`$. Crossings at $`t>n/2`$ are exponentially unlikely by §6.

Combining (13)–(19), outside another expected fraction $`o(1)`$ of messages the realized own test for $`S'\ge R`$ is at least
$$
 \Phi(z_n)+\frac{\varphi(\Phi^{-1}(\varepsilon))}{\sigma\sqrt n}
              \{c_+u+b_-\sqrt{u(1-u)}-o(1)\}h .                       \tag{20}
$$
We used Markov's inequality on the absolute replacement charges; no independence across different prefixes at the same ring time is required. Section 5 gives an additional vanishing expected fraction to discard for interference charge $`o(h/\sqrt n)`$. Choose a realization retaining at least half the messages satisfying both bounds, keeping the original public tree, tests and gates. List all retained compatible messages whenever there are at most $`d`$, otherwise any list of at most $`d`$. The interference charge cannot increase upon deletion. Taking
$$
 R=nC+\sigma\sqrt n\,\Phi^{-1}(\varepsilon)
        +\{c_+u+b_-\sqrt{u(1-u)}-\eta\}h
$$
up to integer rounding, with $`\eta>0`$ fixed, gives maximal error at most $`\varepsilon`$ for sufficiently large $`n`$ by (20). The deletion and [P]'s bounded no-feedback remainder do not change the coefficient. Let $`\eta\downarrow0`$ and maximize over $`u`$ to prove (1).

The asymmetry between the two prices in (2) is deliberate. Running out of matching public vertices is controlled by a **high** cumulative information level. The hidden word therefore increases variance and the optional replacement decreases it. Interchanging the signs would require a different argument.
