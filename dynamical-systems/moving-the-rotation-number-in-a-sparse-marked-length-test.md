# Moving the rotation number in a sparse marked length test
## A finite list of rational obstructions, with no bound on the excursion count

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　每个尺度只取一个转数，允许分母任意大，甚至直接取无理数。对有一条双曲极大周期轨、一条最优正向接轨的解析凸台球，假定局部回归有非线性，并排除一种等斜率相切。若两桌沿测试序列的平均最优长度相同，却没有相同的局部解析动力学，那么所选的转数必须满足很强的算术限制。把相邻两个整等待数中少数一方的占比记作 $`\rho`$，它必须落在有限张图上：一个实系数有理函数，外加一个有理函数乘指数小量，再加指数级更小的误差。第一项不可能就是全部答案。
>
> 关键在于长轨道的每一阶展开只看有界长度的子词。子词的频率分段仿射，所以在任何极限占比处，只要看取值和一侧导数，就没有丢掉沿这一侧逼近的任何有限阶信息。冻结两类等待的作用后，读两次导数便能决定接轨的反向歧义。结论只到标记轨道的解析辛胚，不是整张桌子的刚性。

### 1. The marks

Use strictly convex planar billiards with regular real analytic boundary. In a positive period-one parameter let $`L_{P,Q}`$ be the maximum perimeter with Q steps, winding P and lifted steps in $`[0,1]`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$ with its continuous convex extension.

Fix a reduced $`v=p/q\in(0,1)`$. On each of two tables require:

* A unique maximizing v-orbit up to cycling, with hyperbolic q-return.
* A unique increasing minimizing connection up to time shift and lift. For lifted periodic sites $`a_i`$ in increasing order, $`a_{i+q}=a_i+1`$, this minimizes excess negative chord length from $`a_{jp}`$ to $`a_{1+jp}`$ in phase j, removing lift p and subtracting $`q\beta(v)`$ per q steps, as in [D, §1] below.
* The connection is transverse or is tangent with **unequal** slopes. This last condition means $`M\ne1`$ in the action coordinates (6) below.

On at least one table the exponent $`\Phi`$ in the analytic area normal form of the q-return must be nonconstant. Agreement of the **marked germs** will mean analytic symplectic conjugacy on neighborhoods of the compact marked periodic and connecting sets, allowing instead an anti-symplectic conjugacy to the inverse with overall reversal. This does not mean congruence of the tables.

Take $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. Fix $`e=0`$ or 1. For positive integers n and real $`0<\rho<1/2`$ put

```math
       z_n=n+e+(1-2e)\rho,\qquad
       w(n,\rho)=\frac{p z_n+h}{q z_n+b},
       \qquad d_*(\rho)=\min(\rho,1/2-\rho).
                                                                    \tag{1}
```

Take any set of distinct pairs $`(n,\rho)`$ with unbounded n. The data assumption is

```math
      \beta(w(n,\rho))-\widetilde\beta(w(n,\rho))
                  =O_C(d_*(\rho)e^{-Cn})\qquad\text{for every }C>0,
                                                                    \tag{2}
```

uniformly on all samples with sufficiently large n. In particular exact data suffice. At rational $`\rho=j/d`$ in lowest terms the mark is the primitive pair

```math
  (P,Q)=(pA+dh,qA+db),\qquad A=d z_n .
```

Indeed the matrix with columns $`(p,q),(h,b)`$ has determinant $`-1`$. As $`d_*(\rho)\ge1/(2d)`$, discrepancies $`O_C(e^{-Cn})`$ for every C in the **total perimeters** imply (2), without any restriction on d.

**Theorem 1.** Under (2), either the marked germs agree, or both of the following hold.

1. There is a finite list of triples $`R,S,\gamma`$, with $`R,S\in\mathbb R(n)`$ rational functions, S not identically zero, $`\gamma>0`$, and a constant $`c_1>0`$, such that each sample at sufficiently large n satisfies, for some triple,

```math
         \rho=R(n)+e^{-\gamma n}S(n)
                              \{1+O(e^{-c_1 n})\}.                  \tag{3}
```

The R's have finite limits, possibly 0 or $`1/2`$. In particular no fixed convergent real Puiseux germ at infinity can equal $`\rho`$ on an unbounded subsequence.
2. There are $`c>0`$ and an integer J such that for all large X there are at most J rational samples in

```math
                       n\ge X,\qquad nd\le e^{cX}.                 \tag{4}
```

Thus on **any** unbounded sequence of scales, taking a fixed minority proportion strictly between the endpoints is enough for recovery. This includes a fixed irrational proportion. So is taking $`\rho=n^{-1/2}`$, or $`\rho=1/2-1/n`$, or using proportions with infinitely many distinct limit points. If d is at most a fixed power of n, arbitrarily many samples in $`[X,e^{cX}]`$ for every $`c>0`$ suffice, with no further rule for the proportions. More generally any unbounded counts in $`[X,2X]`$ with uniformly subexponential denominators suffice. If a subsequence of rational samples converges faster than every inverse power of n to a fixed irrational algebraic proportion and $`\log d=o(n)`$ there, (3) is again impossible: the rational function would be constant, and the minimal polynomial gives a lower bound by a fixed inverse power of d. These are sufficient tests, not claims of necessity for recovery.

Here are the inputs.

* [D, *A diagonal in the double Farey spectrum of a convex billiard*](a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md), §§1–2 for uniform localization at crossings and the action, including its inputs.
* [N, *One mark per scale at a nonlinear billiard saddle*](one-mark-per-scale-at-a-nonlinear-billiard-saddle.md), §§2–3,5–8 for the coordinates, the small-edge method, variation of the letter ratio and the last gauge calculation. We give the extensions we need. The integer test is related to [N, §4] but here one needs only a perturbation of an ordinary rational function.
* [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §§2,8 for graph coordinates and transport of the conjugacy.

The case of fixed counts is already covered, with different hypotheses, by [*Splitting a wait in the marked length spectrum of a convex billiard*](splitting-a-wait-in-the-marked-length-spectrum-of-a-convex-billiard.md) when $`j,d`$ are fixed, and [N] treats $`1/2-\rho=1/(2d)`$ even at equal slopes under its sampling assumptions. We do not use their inverse conclusions. The point here is that **both the numerator and the denominator may change**, with no chosen repetitions of the word. No priority assertion is intended.

### 2. A uniform word model

Use a large common integer cut parameter R, separate from the rational functions in (3). Write

```math
 \begin{gathered}
   (X_0,Y_0)\longmapsto(X_0e^{-\Phi(I)},Y_0e^{\Phi(I)}),
   \quad I=X_0Y_0,\quad\ell=\Phi(0)>0,\quad\mu=e^{-\ell},\\
   \Omega(I)=\int_0^I(\Phi(v')-\ell)\,dv',
   \qquad k=n-2R,\qquad t=\mu^k .
 \end{gathered}                                                      \tag{5}
```

The excursion between $`-Rq,Rq+b`$ on the connection sends
$`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$ and has primitive $`dS=r\,dI+s\,dJ`$, normalized by $`S=I=J=0,\ r=s=r_*`$ at the connecting point. Set $`a=-e^{2r_*}`$, $`\widehat S=S-r_*(I+J)`$. At transversality S is analytic in I,J; use $`\nu=1`$. At tangency [S] gives analytic regular coordinates $`I,s`$ with

```math
 \begin{split}
 J&=MI+c^{-\nu}(s-r_*)^\nu+
                  O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),\\
 r&=r_*-M(s-r_*)+O(I,(s-r_*)^2),
       \qquad c>0,\quad \nu\ge3\text{ odd}.
 \end{split}                                                       \tag{6}
```

Reverse if necessary to take $`0<M<1`$; reversal transposes the action graph and the samples are unchanged. Use $`\tau=t^{1/\nu}`$. Write $`s_\tau(X,Y)=\widehat S(tX,tY)/t`$ on the projected branch. Before projection, as in [N], one uses the partial Legendre transform $`K=S-Js`$, substitutes $`s=r_*+c\tau W`$ in $`K+Js`$ with the prescribed J, subtracts the linear terms and divides by t. At stationarity

```math
 \begin{aligned}
 Y&=MX+W^\nu+O(\tau W^{\nu+1},\tau XW,tX^2),\\
 (r-r_*)/(c\tau)&=-MW+O(\tau W^2,\tau^{\nu-1}X).
 \end{aligned}                                                       \tag{7}
```

The auxiliary value is analytic, beginning with
$`c\tau[W(Y-MX)-W^{\nu+1}/(\nu+1)]`$; its W derivative is $`c\tau`$ times the residual of the first equation. The two projected gradients are $`r-r_*,s-r_*`$.

Call the two wait types X,Y, with $`e_X=e,\ e_Y=1-e`$, $`a_i'=a\mu^{e_i}`$ for $`i=X,Y`$. At each site use the corresponding subscript of its letter. Generate a two-sided word by

```math
    \mathbf1_{\{Y\}}(j)=
       \lfloor v_0+(j+1)\rho\rfloor-\lfloor v_0+j\rho\rfloor ,
              \quad j\in\mathbb Z,\qquad v_0\ \text{uniform in }[0,1).
                                                                    \tag{8}
```

Expectation over this intercept is written $`\mathcal A_\rho`$; we allow the endpoint words $`\rho=0,1/2`$ in the formulas. No two Y's are adjacent.

For rational $`\rho`$, all words in (8) are cyclic shifts. In fact they are precisely the words permitted by the crossing estimate of [D, §2]. For the rational mark above the crossing indices $`M_i`$ there have each difference $`M_{i+r}-M_i`$ between the floor and the ceiling of $`rA/d`$, because the comparison numerator is $`id-rA`$ for the time shift $`iq+rb`$ with lift $`ip+rh`$. The actual waits are the consecutive differences minus $`2R`$. Hence the Y-count on every string of length r lies between $`\lfloor r\rho\rfloor`$ and $`\lceil r\rho\rceil`$, for either e. In one period subtract $`i\rho`$ from each Y-prefix count of length i. The resulting numbers have range strictly less than one by these bounds; taking their maximum for the intercept gives (8). Conversely (8) has these counts, and shifting cycles through all the intercept intervals by coprimality. The uniform localization proof of [D, §2] uses only $`A/d\to\infty`$ and the crossing comparison. It gives the same limiting connector at every crossing, independent of d, and puts all waits in the normal chart.

In particular, with $`T=k`$, define

```math
 \begin{split}
 f_i(B)&=B\{\log(B/a_i')-1\}+(T+e_i)\Omega(tB)/t ,\\
 \mathcal V(\rho)&=\mathcal A_\rho\big[
        f_{i_0}(B_0)-s_\tau(B_0,B_1)\big].
 \end{split}                                                       \tag{9}
```

Here $`i_j`$ is the type at site j; the $`B_j`$ solve the stationary equations, i.e. $`f'_{i_j}(B_j)`$ equals the sum of the preceding second and following first graph gradients. By [D, §2] the physical data give

```math
     (q z_n+b)\{\beta(w(n,\rho))-\beta(v)\}
                           -\beta'_+(v)/q=t\mathcal V(\rho).        \tag{10}
```

For now this is at rational proportions. The intercept average just divides the cyclic sum by d. All optimizers have $`B_j\to a'_{i_j}`$ uniformly, with each W tending to the real odd root of the corresponding leading difference.

**Uniform analytic solutions.** Let l be the least positive order with nonzero coefficient in either exponent above its constant. Write $`\Phi(I)=\ell+gI^l+O(I^{l+1})`$, allowing g zero for now on one side. Use independent small parameters

```math
 \theta=Tt^l,\qquad (u,z)=
       \begin{cases}(t,\theta)&\nu=1,\\
                     (\tau^{1/\nu},\theta/\tau)&\nu>1 .
       \end{cases}
 \quad\text{Physically}\quad u=e^{-\omega k},\quad z=k u^B,
 \quad \omega=\ell/\nu^2,\quad
 B=\begin{cases}l&\nu=1,\\ \nu^2l-\nu&\nu>1.\end{cases}             \tag{11}
```

The zero-t letter $`x_i=x_i(\theta)`$, with $`x_X=x,\ x_Y=y`$, and its pivot are determined by

```math
                \log(x_i/a_i')+g\theta x_i^l=0,\qquad
                D_i=(1+lg\theta x_i^l)/x_i\ne0.                    \tag{12}
```

If no limiting edge difference is zero, invert $`f'_i`$ at the two incident graph gradients, using the analytic simple roots in (7) when necessary. The gradients and their derivatives are $`O(\tau)`$ on fixed complex neighborhoods. This is a reset of Lipschitz constant $`O(u)`$ in maximum norm, for finite or infinite words.

The only possible zero at tangency is when $`M=\mu`$ on a short-to-long edge, where short and long refer to the two wait lengths. These edges are isolated. Take displacements $`B_j=x_{i_j}+\tau A_j`$. On each small edge put $`W=u w_1`$ and divide the first equation of (7) by $`\tau`$ after subtracting its leading linear part. At $`u=z=0`$ the right side for $`w_1^\nu`$ is

```math
               A_{\rm long}-\mu A_{\rm short}
                      =-\mu ac(w_-+\mu w_+)<0,                    \tag{13}
```

where $`w_\pm`$ are the two neighboring limiting roots. Indeed the letter displacement at this order is $`c a_i'`$ times preceding root minus M times following root. Both neighbors are negative even when one joins two X's. The divided residual is analytic since $`x_{\rm long}-\mu x_{\rm short}=O(\theta)`$. Solve at the real simple root in (13). In the reset, now subtracting $`x_i`$ and dividing by $`\tau`$, regular roots have displacement derivatives $`O(\tau)`$, small roots $`O(u)`$. This gives the same contraction from fixed neighborhoods of finitely many local initial types. Localization captures the physical solutions: the log equations first force the limiting displacements, then the divided roots. This is the small-edge calculation of [N, (12)].

Consequently the site cost in (9) is uniformly analytic on a common small bidisk. After j iterations from the local starting values, it is correct through u degree $`j-1`$, with error $`O((C_0|u|)^j)`$ for some fixed $`C_0`$. The approximation sees just a block of radius $`O(j+1)`$. Its average is continuous in $`\rho`$ by (8), including at rational intercept changes; the changed intercepts have measure tending to zero. This proves continuity also for the limit. Thus (10) holds for all real proportions by continuity of $`\beta`$.

### 3. Two numbers per local observable

The left-hand data recover in order $`\beta(v),\beta'_+(v)`$, by the limit and the one-sided difference quotient in (10), and then $`\ell,a`$. Indeed

```math
          \mathcal V(\rho)=-(1-\rho)a_X'-\rho a_Y'+o(1)
```

uniformly, with a positive leading term bounded away from zero. After its subtraction the transverse remainder is $`O((1+k)t)`$, whereas the tangent remainder is

```math
 -\frac{c\nu}{\nu+1}\tau\left[
 (1-2\rho)|(1-M)a_X'|^{1+1/\nu}
    +\rho |a_Y'-M a_X'|^{1+1/\nu}
    +\rho |a_X'-M a_Y'|^{1+1/\nu}\right]+o(\tau).                  \tag{14}
```

This follows from the auxiliary value in (7); the individual leading wait is stationary, its displacement is $`O(\tau+kt)`$, and the frequencies of XX, XY, YX are $`1-2\rho,\rho,\rho`$. The bracket stays strictly positive including at the two endpoints because $`M<1`$. So $`\nu`$ is common as well. By (2) the difference in $`\mathcal V`$ is $`O_C(d_*e^{-Ck})`$ for all C, absorbing the polynomial and exponential normalizations.

Here is the role of varying the proportion. For a bounded observable F of the letters at $`-j,\ldots,j`$, its average (8) is continuous piecewise affine on $`[0,1/2]`$, with slopes bounded by

```math
                   C(j+1)^2\|F\|_\infty .                         \tag{15}
```

Indeed divide the intercept circle at the points $`-i\rho\bmod1`$, $`-j\le i\le j+1`$. Between coincidences their order is fixed and the interval lengths are affine. Their coincidences require denominators at most $`2j+1`$. Alternatively, when the parameter moves, the total probability of any letter change is bounded by the sum of the changes of the floor tests, giving (15). The statement applies also to complex F.

For any $`\alpha\in[0,1/2]`$ and one of its available sides, define the affine functional in a variable r

```math
  \mathcal A_{\alpha;r} F
   =\mathcal A_\alpha F+(r-\alpha)\partial_{\rho,\rm side}
                                            \mathcal A_\rho F|_\alpha .
                                                                    \tag{16}
```

Use also its extension to an exponentially convergent series of local observables with radii growing at most linearly. This is legitimate by (15), with the one-sided derivative of the sum given by the series, by dominated convergence. In particular the extension is independent of the particular series. It acts on the successive differences of the iterates in §2, uniformly on smaller bidisks, and it commutes with analytic continuation along paths admitting such locally uniform representations. More explicitly, the expectation and its side derivative are separately holomorphic by normal convergence. On overlaps the site costs for each word agree by uniqueness in the local charts, so both averages agree there.

Write $`\mathcal V_{\alpha;r}`$ for (9) with (16). At any fixed order i in u the coefficient is exact locally on the given side:

```math
 [u^i]\mathcal V(\rho)=[u^i]\mathcal V_{\alpha;\rho}
       \qquad(\rho\text{ sufficiently near }\alpha\text{ on that side}),
                                                                    \tag{17}
```

with z still free. Indeed this coefficient is local by §2. The interval needed in (17) may shrink with i. We are **not** asserting that the full analytic sum is affine on any fixed interval. The true average and all the side values on bounded r-sets have uniformly bounded Taylor remainders on smaller bidisks. For the true average, the same bounds apply to differences at two proportions divided by their distance, by (15) and the iteration estimates. In particular after putting $`z=ku^B`$ the remainder beyond any fixed u-degree i is $`O_i((1+k)^{i+1}|u|^{i+1})`$, also in this Lipschitz norm. To see this last estimate one can apply the one-variable Taylor bound on a disk of radius $`c/(1+k)`$.

### 4. An identity to be inverted

Fix a side as in (16). Let $`P_0(k)`$ be a convergent real Puiseux germ at positive infinity, with finite limit $`\alpha`$, not identically 0 or $`1/2`$. It need not approach $`\alpha`$ from the indicated side: (16) makes sense by affine extension. Suppose that in

```math
  \mathcal V_{\alpha;P_0(k)}-\widetilde{\mathcal V}_{\alpha;P_0(k)},
                    \qquad z=ku^B,                               \tag{18}
```

every coefficient of u vanishes identically in k as a Puiseux germ. We show in §§4–6 that this forces marked germ agreement.

We may work with independent small u and z and the scalar

```math
                           k=z/u^B=\theta/t^l
```

inside $`P_0`$, initially for sufficiently large positive k. Indeed the individual Taylor coefficients in (18) are sums of two polynomials in k, the second multiplied by the same $`P_0(k)`$. Their identities hold on a common eventual interval by analyticity of that germ. For each such fixed k the Taylor series converges to the asserted identity whenever u and $`ku^B`$ are small, by bidisk convergence. At fixed small positive u one may continue in z around zero with $`|k|`$ large, using a common branch of the scalar for the two tables.

First recover g. At tangency fix small z and let $`u\to0`$. In the difference (18) the leading constants agree identically in the proportion. At order $`\tau`$, the only z-dependent contribution comes from the wait term, with coefficient of z

```math
                     \frac{g}{l+1}
        \big((1-\alpha)(a_X')^{l+1}+\alpha(a_Y')^{l+1}\big).        \tag{19}
```

At this order nonzero limiting edges are independent of z; small roots are $`O(u)`$ and contribute no such term. At transversality take $`u\to0`$ at fixed $`\theta`$; differentiating the limiting stationary value in $`\theta`$ at zero gives (19) as well. The multiplier of g does not vanish. Thus g is common and nonzero.

Next continue to a fixed small real open interval of $`\theta`$, away from zero, for all sufficiently small positive t. In the presence of any $`M=\mu`$ use the side with $`H(\theta)=x_{\rm long}(\theta)-\mu x_{\rm short}(\theta)<0`$; the derivative at zero is nonzero by (12). The ordinary simple roots cause no problem. For the small edges the continuation of [N, §5] works uniformly: in the variables of (13) their equation reads

```math
 W^\nu=H(\theta)+\tau(A_{\rm long}-\mu A_{\rm short})
                   +O(\tau |W|+\tau |W|^{\nu+1}+t).
```

The second term has strictly negative real leading coefficient on sufficiently small real neighborhoods of the starting displacements. On dividing W by $`(|\theta|+\tau)^{1/\nu}`$ there is a simple negative real root uniformly separated from zero. It persists locally analytically, including on fixed small complex neighborhoods in the displacements. Its derivative in these variables in the original W units is
$`O(\tau/(|\theta|+\tau)^{1-1/\nu})=O(u)`$. Thus the reset remains contracting in the scaled displacements, staying in their original neighborhoods after taking the upper bound for $`|\theta|`$ small. These assertions hold simultaneously on all words since there are only finitely many local types. The estimates (15)–(16) therefore continue the identity. At fixed nonzero $`\theta`$ we are again on simple projected edges using the unscaled letters; shrink the interval to avoid all limiting edge zeros on both tables.

We claim that now x,y and $`\theta`$ can be made **independent** in the identity, if we replace the waits by

```math
    f_i(B')= B'\{\log(B'/x_i)-1-g\theta x_i^l\}
                         +(\theta/t^l+e_i)\Omega(tB')/t .            \tag{20}
```

These are the same waits on (12), where

```math
       \xi=y/x,\qquad \xi_0=\mu^{1-2e},\qquad
       Z_0=g\theta x^l=\frac{\log(\xi/\xi_0)}{1-\xi^l}.             \tag{21}
```

The ratio ranges over an open interval. We give the argument to keep track of the possibly nonconstant scalar $`P_0`$.

The new leading letters are $`x_i`$ by construction; at any regular point of (21) the pivots are nonzero. The reset on a smaller patch is analytic in a fixed root of t, with the cover chosen also for $`P_0(\theta/t^l)`$. Each coefficient of the observed value is algebraic over $`\mathbb C(x,y,\theta)`$. Indeed the log is expanded at $`B'=x_i`$, the edge expansions use only algebraic operations and the simple leading roots, and each finite coefficient is obtained by finitely many iterations followed by (16) on local observables. In particular only finitely many terms of $`P_0`$ occur. The change

```math
        x,y,\theta,t\ \longmapsto\
        b_1 x,b_1 y,b_1^{-l}\theta,t/b_1
```

with $`b_1>0`$ close to one multiplies the values by $`b_1`$: scale the letters likewise, so unscaled actions and the argument of $`P_0`$ do not change. Thus the coefficient at $`t^a`$ divided by $`(-x)^{1+a}`$ is algebraic in $`\xi,Z_0`$ alone, by this homogeneity. A nonzero such difference cannot vanish along (21): a nonzero constant coefficient of its minimal polynomial after clearing denominators would give a polynomial relation, excluded by the infinite monodromy of the logarithm. All the coefficients agree identically, proving the independent-parameter identity by convergence.

### 5. The frozen actions and the two exceptional proportions

Put $`\lambda=1/\theta`$ and multiply the costs by $`\lambda`$. Write $`\mathcal W_{\alpha;r}`$ for the stationary average in these units. The terms and the scalar for the observation are

```math
 \begin{gathered}
     H_i(B')+\lambda f_i^0(B'),\qquad -\lambda s_\tau,\qquad
                        \pi=P_0(1/(\lambda t^l)),\\
 H_i(B')=\Omega(tB')/t^{l+1}-g x_i^l B',\qquad
 f_i^0(B')=B'(\log(B'/x_i)-1)+e_i\Omega(tB')/t .
 \end{gathered}                                                      \tag{22}
```

Continue $`\mathcal W_{\alpha;\pi}=\widetilde{\mathcal W}_{\alpha;\pi}`$ along a bounded complex path in $`\lambda`$ ending radially at zero, avoiding the two forbidden zero-t pivots $`lg x_i^{l-1}+\lambda/x_i=0`$. On this compact path they stay uniformly nonzero on smaller x,y patches. For all small t the simple-edge reset with (22) therefore works uniformly, by the same local inverse construction at the leading letters. Use (15) once more. Only the scalar may need a cover at zero; $`\pi\to\alpha`$ on every such continuation. The values at fixed r are analytic in $`\lambda`$ through zero.

Now fix small positive t. At $`\lambda=0`$ each letter is independent of its neighbors: let $`U,V`$ be the solutions near $`x,y`$ of $`H_X'(U)=H_Y'(V)=0`$. The limiting observed value is

```math
                        (1-\alpha) H_X(U)+\alpha H_Y(V).
```

Differentiation in x reads U, as $`(1-\alpha)lg x^{l-1}\ne0`$. Varying U in its stationary equation gives equality of $`\Phi`$ and hence of $`\Omega`$; the solutions U,V are now common and are independent local coordinates. Thus the zeroth values agree for **every** r.

At fixed r write $`\Delta`$ for the difference of the two tables' values and use

```math
                 E(U)=s_\tau(U,U),\qquad
                 A(U,V)=s_\tau(U,V)+s_\tau(V,U)
```

and the analogous tilded functions. By stationarity and the edge frequencies, the first coefficient of $`\Delta\mathcal W_{\alpha;r}`$ in $`\lambda`$ is

```math
                        -(1-2r)\Delta E-r\Delta A .                \tag{23}
```

For this computation and the next one one can work on rational cycles first: the coefficients through any fixed degree are local, since the coupling is multiplied by $`\lambda`$. Taking their continuous averages and then the one-sided slopes gives (16).

For $`\alpha>0`$, (23) vanishes at $`r=\alpha`$. At tangency this first determines M and c. Indeed take the leading $`\tau`$ term and differentiate in V. At fixed U the two nonconstant terms before differentiation are proportional to

```math
           c\{(V-MU)^{1+1/\nu}+(U-MV)^{1+1/\nu}\},
```

using real odd roots. Their derivatives have the two distinct branch lines at $`V/U=M,1/M`$; each has a nonzero singular term and the other is regular there. Analytic continuation of this leading identity therefore determines M since $`0<M<1`$, and then c. At transversality there is no branch issue.

We may evaluate the coefficient identities of (23) also at $`V=U`$ using the ordinary real diagonal edge. For transversality they are polynomial identities. At tangency the coefficients of a projected edge are Laurent polynomials in $`W_0=(V-MU)^{1/\nu}`$ with polynomial coefficients in U, by (7) and recursion at a simple root. The reversed edge uses the analogous root of $`U-MV`$. Fix U negative. By loops about the two distinct zeros one can choose the two final determinations independently to reach the real odd roots at $`V=U`$; now M is common. The diagonal term itself does not move. At the diagonal $`A(U,U)=2E(U)`$; hence (23) gives $`\Delta E=0`$, then $`\Delta A=0`$. This argument is coefficientwise, so equality of the convergent germs follows without a uniform continuation radius in t across a branch line.

If $`\alpha=0`$, (23) gives $`\Delta E=0`$ directly. Consequently the exact all-X average at zero proportion agrees for small $`\lambda`$: solve the common one-letter stationary equation with diagonal edge E. Since (16) is affine and $`\pi`$ is not identically zero, subtraction of this value and division by $`\pi`$ give equality of the entire side derivatives in r. Thus (23) gives also $`\Delta A=0`$. If needed this determines M and c as above.

At the other endpoint $`\alpha=1/2`$, the exact alternating value is likewise common: its two-letter cost involves only A. Here subtract this value and divide by $`\pi-1/2`$, nonzero on the punctured final segment sufficiently near zero. Again the side derivatives agree. In the interior we simply use the vanishing of the difference at $`r=\pi`$; since the zeroth and first coefficients agree for all r, the second coefficients must agree at $`r=\alpha`$. Thus a drifting proportion, even one with a fractional power correction at $`\lambda=0`$, no longer affects the next calculation.

### 6. The two ends of a run

Write

```math
 \begin{aligned}
 R_1&=\partial_1 s_\tau(U,V),& R_2&=\partial_2 s_\tau(V,U),\\
 E_1&=\partial_1 s_\tau(U,U),& E_2&=\partial_2 s_\tau(U,U),\qquad
 B_0=(f_X^0)'(U).
 \end{aligned}
```

Both sums $`R_1+R_2,E_1+E_2`$ agree between the two tables. At fixed proportion, the second coefficient in $`\lambda`$ is minus one half the average of the squared perturbing gradient at each letter divided by $`H_i''`$ there. Indeed for a finite stationary sum the Hessian at zero is diagonal and ordinary implicit differentiation gives this formula. Its locality justifies passage to (16).

A Y always has both neighbors X. At any letter with identical neighbors the squared term is common by A or E. At an X with two different neighbors, the two possible gradients are

```math
                    B_0-R_1-E_2,\qquad B_0-R_2-E_1 .
```

Each orientation occurs with frequency

```math
                           L(\rho)=\min(\rho,1-2\rho).               \tag{24}
```

For example, these are the two ends of X runs of length at least two. When $`\rho\le1/3`$ each Y begins such a run, and when $`1/3\le\rho\le1/2`$ each XX marks exactly one such run, by the counts on three-letter strings. At the endpoints use continuity. In the interior $`L(\alpha)>0`$; at the endpoints its inward side derivative is nonzero. Applying the appropriate second-coefficient comparison of §5, the sums of the two squared gradients agree. Their sum **before** squaring is also common. Therefore

```math
       (R_1-R_2-E_1+E_2)^2=
       (\widetilde R_1-\widetilde R_2-\widetilde E_1+
                                         \widetilde E_2)^2.          \tag{25}
```

By analytic factorization choose one sign on the common regular patch, jointly in U,V and small positive t. Differentiating in V and using the mixed derivative of A gives either

```math
      \partial_{12}s_\tau(U,V)=\partial_{12}\widetilde s_\tau(U,V)
 \quad\text{or}\quad
      \partial_{12}s_\tau(U,V)=\partial_{12}\widetilde s_\tau(V,U).
```

The reverse comparison follows from A. At tangency the second choice is impossible by the distinct branch lines of the leading mixed derivative
$`-cM\tau/(\nu W_0^{\nu-1})`$. At transversality transpose the second graph if needed; this is overall reversal.

For clarity on the last gauge, the coefficients of the remaining difference at tangency are Laurent polynomials as in §5. Their mixed derivative vanishes as a Laurent identity. The first U derivative at fixed V is thus independent of $`W_0`$ and polynomial in U. The V derivative is polynomial in V by changing variables to $`U=(V-W_0^\nu)/M`$. At transversality this is immediate. By homogeneity and equality of A the remaining terms give only a pure difference $`B(I)-B(J)`$ in unscaled action, starting above linear degree. The two orientations use the same Laurent formulas. On a single fixed regular ray the first derivative is analytic in $`\tau`$, giving convergence of the one-variable series $`B'`$ in I. As in [N, §8], the shear of the hyperbolic axes removes this difference, so equality on an open sector gives equality of the analytic graph germs in regular coordinates. Transport as in [S, §8] proves the marked conjugacy. This completes the inversion of (18).

### 7. Finite obstructions without a fixed word

Assume now the marked germs do not agree. Fix any $`\alpha`$ and side as in §3. Upon $`z=ku^B`$, the coefficients of the difference of the two side values are

```math
                       A_i(k)+r B_i(k),\qquad i\ge0,                \tag{26}
```

for real polynomials $`A_i,B_i`$. Some coefficient is nonzero as a polynomial in k,r. Otherwise take any $`P_0`$ tending to $`\alpha`$, avoiding the two identically excluded germs, and use (18).

Take the first such coefficient, at degree i. On a sufficiently small side interval **including** $`\alpha`$, all the true coefficients through i are exactly (26) at $`r=\rho`$, by (17). If $`B_i`$ vanishes identically, there are no sufficiently large samples in this interval: the leading polynomial cannot be exponentially small by (2), (10), (17). Otherwise every such sample satisfies

```math
        \rho=R_0(k)+O(e^{-\omega k/2}),\qquad R_0=-A_i/B_i ,
```

by the same Taylor estimate. If $`R_0`$ does not tend to $`\alpha`$, shrink the interval and again discard all sufficiently large samples there.

Suppose $`R_0\to\alpha`$. Unless $`R_0`$ is identically 0 or $`1/2`$, (18) gives a first index $`i+j,\ j\ge1`$, at which

```math
                        T(k)=A_{i+j}(k)+R_0(k) B_{i+j}(k)
```

is not identically zero. This also applies to an identically excluded germ if such an index exists. Shrink the interval once more so (17) holds through this degree. At the samples in this interval divide the difference by $`u^i`$; the result reads

```math
  (\rho-R_0)\big\{ B_i+\textstyle\sum_{h=1}^j u^h B_{i+h}\big\}
       +u^j T+O(k^{C_2}u^{j+1})= O_C(e^{-Ck})
```

for all C, with a fixed $`C_2`$. Hence (3) holds there: in k units the second term is $`-u^j T/B_i`$ up to exponentially smaller relative error, since nonzero rational functions are bounded above and below by powers at infinity. The translation $`k=n-2R`$ only changes the rational functions and a constant factor.

There remains the case when $`R_0`$ is a constant endpoint and every coefficient vanishes there. Then $`\alpha=R_0`$, so the two **true** endpoint averages agree exactly for all sufficiently large k by convergence. Subtract their difference at this endpoint. The Lipschitz remainder of §3 now gives

```math
 \mathcal V(\rho)-\widetilde{\mathcal V}(\rho)
    =u^i(\rho-\alpha)\big\{B_i(k)+O(k^{C_3}u)\big\}
```

on a fixed side interval, with $`C_3`$ fixed. This contradicts (2) on every sufficiently large sample there, even at distances from the endpoint smaller than all exponentials. This is the reason for the factor $`d_*`$ in (2).

Combining the two sides at every interior $`\alpha`$ gives an open cover in the relative topology of the closed half-interval. Take a finite subcover. All thresholds on n and the constants in the relative errors can therefore be made uniform, proving (3). In particular, on an unbounded sequence where the proportions equal a single convergent Puiseux germ, pass to one triple and subtract its R. A nonzero Puiseux germ cannot be exponentially small along that sequence, while the zero germ contradicts the relative estimate in (3).

### 8. Integer separation

It remains to prove (4). Fix one triple of (3). Write $`R=P/Q_0`$ in lowest terms over the reals, with degree bounds $`a=\deg P,\ b_0=\deg Q_0`$, taking $`a=b_0=0`$ when $`R=0`$. Use the following $`J_0=a+b_0+2`$ columns:

```math
                   n^i\ (0\le i\le a),\qquad
                   \rho n^j\ (0\le j\le b_0).                     \tag{27}
```

At $`\rho=R(n)`$ their only constant linear relation up to scaling is $`Q_0\rho-P`$, by coprimality. We check that on **any** $`J_0`$ sufficiently large samples of this triple at distinct n the determinant is nonzero.

Indeed interpolate the selected proportions by a smooth function

```math
           F(x)=R(x)+e^{-\gamma x}S(x)+E(x),\qquad
       |E^{(h)}(x)|\le C_h e^{-(\gamma+c_1/2)x}
                       \quad(0\le h<J_0).
```

Use disjoint smooth translates of a fixed bump of radius $`1/3`$ and height one at the sampled integers with amplitudes the residuals. The bounds are uniform in the choice of nodes, by (3). Apply a constant invertible column transformation in (27) taking the last column to $`Q_0 F-P`$. Multiply the rows at x by $`Q_0(x)`$. At $`F=R`$ the remaining columns span all polynomials through degree $`a+b_0`$ by dimension, so choose them to reduce to the consecutive powers $`1,x,\ldots,x^{a+b_0}`$.

For the actual F the initial Wronskians through size $`J_0-1`$ are nonzero constants plus exponentially small errors. The full Wronskian is asymptotic to

```math
  \Big(\prod_{h=0}^{J_0-2}h!\Big)
    (-\gamma)^{J_0-1} e^{-\gamma x} Q_0(x)^2 S(x).
```

Indeed the last column is $`Q_0^2(F-R)`$, and using an error term also in any earlier column costs another exponential. Differentiating a rational factor instead of the exponential loses at least one inverse power. Nonvanishing of all initial Wronskians implies a nonsingular evaluation matrix at distinct nodes on this half-line: divide by the nonzero first function, differentiate the remaining quotients, and use Rolle's theorem inductively. Their initial Wronskians are the next old ones divided by the corresponding powers of the first function, by the product rule. All lower thresholds here are uniform.

Now take rational samples with $`n\ge X,\ nd\le e^{cX}`$ for a sufficiently small fixed c. Two of this triple cannot have the same n there: their distance would be at least $`e^{-2cX}`$, but (3) makes it $`O(e^{-\gamma X/2})`$. On $`J_0`$ such rows multiply the original determinant by the product of their denominators d. The result is a nonzero integer. Yet replacing one column with the nontrivial relation $`Q_0\rho-P`$, choosing a column of nonzero coefficient, multiplies this integer by a fixed nonzero constant. In the replaced column before multiplication by d the entries are $`O(e^{-\gamma X/2})`$; all other entries and all denominators are bounded by $`\exp(C_4 cX)`$ for fixed $`C_4`$. Expansion of the determinant gives a contradiction for c sufficiently small. Thus there are at most $`J_0-1`$ rows per triple. Taking the minimum c and adding the bounds over the finite list proves (4) and Theorem 1. $`\square`$

The argument uses neither rationality of the table coefficients nor uniformity of the count J over different pairs of tables. It does not handle a tangent connection with $`M=1`$, where XX itself has a vanishing leading edge difference. At that value it is not enough to continue a single projected branch through the rotation family.
