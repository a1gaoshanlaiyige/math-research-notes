# Sparse marked lengths at a chain of tangent billiard orbits
## Recovering the dynamics from a positive fraction of the squares

*Research draft. Not externally reviewed or formally verified.*

> **导读**　设一次绕行数和反弹数给定时，有几条并列最长的周期轨。附近的最优轨道要在这些周期轨之间分配等待时间。把标号取得很稀，甚至只保留平方数里任意正比例的一部分，还能分辨每条长轨道，以及从一条轨道向下一条的衔接吗？
>
> 若各周期轨是双曲的、扩张率的对数的倒数有理线性无关，且每个间隙的优选衔接只有一条，答案是肯定的。这里允许任意阶的有限相切，也不要求局部正规形含有非线性项。两条并列轨道时，我们用第二串标号分清两次衔接。三条或以上只需第一串。
>
> 文末给出一类解析桌面，可以预先指定每处衔接的相切阶数，同时指定各局部正规形任意有限阶的非线性系数。反演恢复的是轨道群附近保面积换坐标意义下的动力学，不是桌面的全局形状。

### 1. What is measured?

Let $`f`$ be the collision map of a bounded planar strictly convex billiard with regular real analytic boundary. In a positive parameter of period one let $`L_{P,Q}`$ denote the **maximum** perimeter of a Q-step inscribed polygon with winding P, with lifted parameter increments in $`[0,1]`$. As usual $`\beta(P/Q)=-L_{P,Q}/Q`$ has a continuous convex extension on $`(0,1)`$.

Fix a reduced $`v=p/q\in(0,1)`$. Use

```math
  0<b<q,\quad pb\equiv-1\bmod q,\quad h_*=(1+pb)/q,
 \qquad (P,Q)=(pA+dh_*,qA+db).
  \tag{1}
```

The following two lists have coprime markings and $`qP-pQ=d`$:

```math
  d=1:\ A=n,\qquad d=2:\ A=2n+1 .  \tag{2}
```

In each list independently, use only

```math
  n=P_d(m),\qquad m\in E_d\subset\mathbb N .
```

Here $`P_d`$ is any fixed nonconstant integer polynomial with positive leading coefficient. We require

```math
 \limsup_{H\to\infty}\ \sup_{L\ge0}
 \frac{\#(E_d\cap(L,L+H])}{H}>0,  \tag{3}
```

with L,H integers. Thus one can take $`P_1(m)=m^2`$ and use, for example, a different positive fraction of each of a sequence of arbitrarily late and arbitrarily long intervals of m, discarding all other indices. Finitely many initial terms are immaterial.

Assume:

* All maximizing periodic orbits at v are hyperbolic. Denote their number by r, counting cyclic shifts once. The expanding multipliers of their q-step returns are $`e^{\ell_j}`$, with $`1/\ell_j`$ rationally linearly independent.
* There is just one increasing minimizing connection in each gap, modulo block shifts, as specified in §2.

Let $`\mathcal K`$ be the compact union of all these periodic and connecting orbits, including every collision.

**Theorem 1.** In this class the first list alone determines r and the individual expanding multipliers. For $`r\ge3`$ it determines the real analytic symplectic dynamics as a germ along $`\mathcal K`$, up to reversal. For $`r=2`$ the two lists together give the latter conclusion.

More precisely, compare two such tables whose lengths agree on the specified samples. One can allow errors $`O_C(e^{-Cn})`$ for every $`C>0`$ on each sampled list. The germ conclusion means there is an analytic diffeomorphism between neighborhoods taking one marked invariant set to the other with either

```math
 \Psi f=\widetilde f\Psi,\quad\Psi^*\widetilde\omega=\omega,
 \qquad\text{or}\qquad
 \Psi f=\widetilde f^{-1}\Psi,\quad\Psi^*\widetilde\omega=-\omega
  \tag{4}
```

as germs, with $`\omega`$ the canonical area form. In particular this recovers the order of the labeled saddles up to orientation, all their symplectic normal forms and the contact orders of their connecting orbits when $`r\ge2`$.

There is **no transversality assumption** and no nonlinearity assumption on any of the returns. For smooth boundaries and finite contact orders, the normal forms and excursion jets match to all orders modulo the same choices (§7), not necessarily as maps on open sets. For a single saddle this paper asserts only the multiplier conclusion.

**Theorem 2.** Fix $`p/q,\ r\ge1`$, and arbitrary odd positive integers $`\nu_0,\ldots,\nu_{r-1}`$. There are open intervals of choices for the r numbers $`\ell_j`$ such that, for any tuple from the intervals satisfying the indicated independence, one can realize the hypotheses by a positively curved analytic table, with these contact orders in order ($`\nu=1`$ means transverse). Moreover one can simultaneously prescribe arbitrary real coefficients of the positive powers through any given finite degree in each return function $`\Phi_j`$ of (5) below. This is not a claim that one can prescribe an entire convergent normal form.

**Inputs and comparison.** We use the following companion results.

* [W, *The winding factor in the marked length spectrum of a convex billiard*](the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md), §2 and the variational setup, and [P, *The prefactor in the marked length spectrum of a convex billiard*](the-prefactor-in-the-marked-length-spectrum-of-a-convex-billiard.md), §§2, 4, 7.
* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §§2–3, 8–9. Its result for tied saddles assumes transverse connections and uses complete lists. We use its localization, chart transport and transverse examples. Its coefficient separation for analytic powers does not apply directly to the singular powers considered here.
* [T, *An inverse test at a tangent billiard connection*](an-inverse-test-at-a-tangent-billiard-connection.md), §2 for local coordinates and §§7–8 for pinned half-paths. That one-saddle argument uses a nonlinear return and a further sequence at each center.

For related work including the announced work of Kaloshin, Leguil and Zhang, see [C, §1]. No priority claim is intended.

### 2. Saddles, cuts and the actual closing cost

Use $`S(x,y)=-|\gamma(y)-\gamma(x)|`$ in the strip $`0\le y-x\le1`$ for the boundary parametrization $`\gamma`$. The maximizing sites are isolated and finite modulo one. Their increasing lifts $`a_i`$ satisfy $`a_{i+rq}=a_i+1`$; one step on them advances $`rp`$ indices. Orbits correspond to indices modulo r. For gap i the connecting path z minimizes the total excess negative length, subtracting $`q\beta(v)`$ per q steps, with

```math
 z_{\ell q+t}-\ell p\longrightarrow
 \begin{cases}a_{i+trp}&(\ell\to-\infty),\\
  a_{i+1+trp}&(\ell\to+\infty),\end{cases}
 \qquad 0\le t<q.
```

Equivalently subtract also the integral in [P, (7)], a nonnegative normalization of the block costs changing the total by a fixed end term. Only these action minima are required to be unique modulo $`z_t\mapsto z_{t+q}-p`$; there is no assertion about other connecting paths.

Take representatives in gaps $`0,\ldots,r-1`$. At the periodic phase $`a_j`$ use symplectic coordinates with area $`dX\wedge dY`$ and q-return

```math
 F_j(X,Y)=(Xe^{-\Phi_j(I)},Ye^{\Phi_j(I)}),\quad I=XY,\qquad
 H_j(I)=\int_0^I\Phi_j(u)\,du=\ell_j I+\Omega_j(I).  \tag{5}
```

This uses Moser's normal form, with the smooth and analytic references in [C, §3]. Orient both positive axes towards increasing boundary position; the eigenvectors in this order have positive determinant by [P, (6)].

Cut each excursion from time $`-Rq`$ to $`Rq+b[j=r-1]`$, R fixed sufficiently large. Indices on types and their edge data are cyclic. The excursion from j to $`j+1`$ has graph coordinates

```math
  (I/w,w)\longmapsto(u,J/u),\qquad
 \alpha=\log w,\quad \beta_e=\log(-u).
```

We use $`\beta_e`$ for an edge coordinate, distinct from the mean action $`\beta`$. The limiting cuts have $`I=J=0`$ and $`(\alpha,\beta_e)=(\alpha_j^*,\beta_j^*)`$, with finite logarithms. There is a function $`S_j`$ on this graph, normalized to vanish at the cut, satisfying

```math
  dS_j=\alpha\,dI+\beta_e\,dJ.  \tag{6}
```

Indeed the area forms at the two ends are $`dI\wedge d\alpha`$ and $`-dJ\wedge d\beta_e`$. At a transverse cut, $`J_\alpha\ne0`$ in $`(I,\alpha)`$ coordinates. At a tangent cut, use $`(I,\beta_e)`$ instead. With $`z=\beta_e-\beta_j^*`$, one has

```math
 \begin{aligned}
 J&=M_j I+D_j z^{\nu_j}
  +O(I^2+|Iz|+|z|^{\nu_j+1}),\\
 \alpha&=\alpha_j^*-M_j z+O(|I|+z^2),
 \qquad M_j,D_j>0,\qquad \nu_j\ge3\ \text{odd}.  \tag{7}
 \end{aligned}
```

These facts use the local argument of [T, §2], which works between different periodic ends. Namely, the common decaying Jacobi field has one strict sign in position: taking absolute values cannot increase the nonnegative action Hessian with strictly negative neighboring terms; a kernel vector with a zero after this operation would vanish everywhere. As the two axes project regularly with the orientations just chosen, $`(\beta_e)_\alpha<0`$ at the cut. Equation (6) gives $`M_j=-\alpha_{\beta_e}>0`$. At $`I=0`$ the derivative of the pinned action of the two tails equals J times a positive unit in the $`\beta_e`$ parameter: use the momentum difference at the pin and $`u<0`$ as in [T]. This action has a strict local minimum by uniqueness. Analyticity excludes infinite flatness, and in the smooth statement we assumed finite order. This gives the odd leading term in (7). On this chart $`S_j=K+J\beta_e`$, where $`dK=\alpha\,dI-J\,d\beta_e`$.

For each list every maximizer for large n makes d successive circuits of these r excursions, converging to the chosen cuts, with

```math
  k_i=N_i-2R\ \text{local q-returns just before edge i},
 \qquad N_i\longrightarrow\infty,\qquad \sum_i N_i=A .
```

As in [C, §2] before transversality is used, repeat q times, take the q-step samples and apply [P, Lemma 5] at successive gap crossings. To normalize gap $`i=mr+j`$ advance $`mb`$ steps and adjust the lift by $`mh_*`$, since $`i+mbrp-mh_*rq=j`$. Conversely a small closing solution with these cuts and sufficient waits gives a genuine competitor of the prescribed marking.

Use $`I_i`$ at occurrence i; edge i ends with $`J=I_{i+1}`$. The closing equations and centered cost are

```math
 \begin{aligned}
   \log(-I_i)+k_i\Phi_i(I_i)&=\alpha_i+(\beta_e)_{i-1},\qquad I_i<0,\\
   D_d(n)&=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q,\\
 \mathcal D&=\sum_i\{I_i(\log(-I_i)-1)+k_i H_i(I_i)\}
  -\sum_i S_i(I_i,I_{i+1}).  \tag{8}
 \end{aligned}
```

Here $`\mathcal D`$ gives the centered cost of the closing solution; the minimum among competitors including a maximizer equals $`D_d(n)`$. To see the identity, correct the local primitive to $`Y\,dX`$; local return and excursion contribute, apart from constants, $`H-I\Phi`$ and $`I\alpha+J\beta_e-I-S_i`$, respectively, by differentiation. Endpoint corrections telescope. Matching the axes gives the log equation and hence the last line. The remaining constant per circuit is zero by taking a maximizing sequence: the displayed cost tends to zero, as does the centered cost by convexity and (1). In fact

```math
 \begin{split}
   I_i&\sim -A_i^*e^{-\ell_i k_i},\quad
  A_i^*=\exp(\alpha_i^*+\beta_{i-1}^*),\\
 \mathcal D&=\sum_i K_i e^{-\ell_i N_i}
  +o\!\left(\sum_i e^{-\ell_i N_i}\right),
 \qquad K_i=A_i^* e^{2R\ell_i}.  \tag{9}
 \end{split}
```

First the closing equation gives $`k_iI_i\to0`$, then the first line. At (7), $`|z|^{\nu_i}=O(|I_i|+|I_{i+1}|)`$ and $`K+J\beta_e`$ gives the stated linear terms of $`S_i`$ up to little-oh of this sum. This proves (9) also before any comparability of waits is known. The constants $`K_i`$ are independent of R. Replacing representative j by its translate through $`s_j`$ blocks multiplies $`K_j`$ by $`e^{\ell_j(s_j-s_{j-1})}`$ in the simultaneous change of representatives, since one outgoing log increases by $`\ell_j s_j`$ and the preceding incoming log decreases by $`\ell_j s_{j-1}`$.

### 3. An expansion away from finitely many directions

In this section let $`r\ge2`$. Choose a base integer $`N_j`$ for each type; in the first list it occurs once, in the second twice with one occurrence at one type upgraded by an extra return. Write $`e_i=0`$ except at the upgrade, where $`e_i=1`$, and $`j=j(i)`$ for the type. We first treat these as proposed allocations. For variables $`t_j>0,\ T_j`$, introduce

```math
 \begin{split}
 \mathcal A(I;t,T)=
 \sum_i\{I_i(\log(-I_i/t_{j})-1)+e_i H_{j}(I_i)+T_{j}\Omega_{j}(I_i)\}
  -\sum_i S_i(I_i,I_{i+1}) .
  \tag{10}
 \end{split}
```

The physical values are
$`t_j=\exp(-\ell_j(N_j-2R)),\ T_j=N_j-2R`$.
On regular branches matching is stationarity of (10). Put

```math
 t_j=s c_j,\quad I_i=s y_i,\qquad
 u_i=-A_j^*c_j\mu_j^{e_i},\qquad \mu_j=e^{-\ell_j},\qquad c_j>0.
```

Use directions in compact neighborhoods where every edge with (7) satisfies

```math
  u_{i+1}\ne M_i u_i.  \tag{11}
```

There are only finitely many excluded ratios. For $`s>0`$ small, bounded c in such a neighborhood, and $`sT`$ small, there is a unique critical solution near these cuts with y near u. It tends to u for $`s,sT\to0`$, and it is the only possible solution approaching the cuts for the physical waits in this regime.

Indeed at a tangent edge set $`z=s^{1/\nu_i}Z`$ in (7) and solve for Z after division by s. The limiting root $`D_i Z^{\nu_i}=y_{i+1}-M_i y_i`$ is real, unique, nonzero and simple. The division is regular in the indicated root of s, by Taylor's formula also for smooth inputs. Any approaching physical solution has $`y\to u`$ by (9); the bound on z there gives bounded Z. At other edges just use $`S_i(I_i,I_{i+1})`$ in the ordinary way. With these substitutions $`\mathcal A/s`$ is regular in $`s^{1/N},sT,c,y`$, where N is any common multiple of the contact orders. Its leading critical equations at $`s=sT=0`$ have diagonal derivative $`1/u_i`$. This proves the assertion by the implicit function theorem. Matching supplies a real orbit, since on the waits the absolute X decreases and the absolute Y increases between the two small cuts.

Denote the stationary value of (10) by $`\mathcal D_d(t,T)`$ for this pattern. We record three details of the expansion, including for smooth tables.

1. Each edge value $`S_i(sX,sY)`$, for $`X,Y<0`$ off its excluded ray, expands in powers of $`s^{1/N}`$ starting at order s. Its coefficients of degree $`\lambda`$ are homogeneous of degree $`\lambda`$ in $`X,Y`$. They are ordinary polynomials at transverse cuts. At (7) they are polynomials in X,Y and the real odd root $`(Y-M_iX)^{1/\nu_i}`$ and its inverse. Indeed the finite-order recursion divides only by the constant times $`Z^{\nu_i-1}`$ in the simple-root equation. The degree one term is $`\alpha_i^*X+\beta_i^*Y`$. All expansions here permit differentiation on compact angular patches.
2. For bounded T, or $`T=O(1+|\log s|)`$, the stationary value has an expansion

```math
 \mathcal D_d(sc,T)\sim
 \sum_{\lambda\ge1}s^\lambda P_\lambda(c,T),
 \qquad \lambda\in N^{-1}\mathbb Z .  \tag{12}
```

Each $`P_\lambda`$ is a polynomial in T, with coefficients homogeneous of degree $`\lambda`$ in c, real analytic and algebraic there. To see algebraicity, write $`y_i=u_i(1+v_i)`$; the logarithm at the leading position is a constant since $`u_i/c_j`$ is constant. Expand in v and solve to successive orders using the diagonal linearization. The operations use only rational functions of the c's and the indicated odd radicals. Scaling s against c in (10) gives homogeneity at fixed T. Remainders through degree $`\lambda`$ are $`O(s^{\lambda+1/N}(1+|T|)^B)`$ for some B depending on that order, by Taylor expansion in $`s^{1/N},sT`$.
3. Equalities between these coefficients on a nonempty angular patch continue uniquely across all the excluded rays, as identities off the rays. On a line crossing a ray, each term has a convergent Laurent series in a real odd root of the line parameter about the crossing. This uses the explicit coefficient descriptions above, with denominators only at zero coordinates and excluded linear forms. The two real sides are therefore linked by the very same Laurent series, even for poles. Take a common odd multiple of all orders; continue across one wall at a time along generic segments and use ordinary analytic continuation between walls. Coincident walls cause no change. This observation concerns **coefficients**; actual closing solutions are not continued across singularities.

### 4. The clocks can be matched on a small set

Introduce

```math
 \sigma=\sum_j\ell_j^{-1},\qquad \omega_j=1/(\sigma\ell_j),
 \qquad
 B(n)=\min_{\sum_j N_j=n,\ N_j\in\mathbb Z}
 \sum_j K_j e^{-\ell_j N_j}.
  \tag{13}
```

Write $`x_j=N_j-\omega_j n`$ at an optimum. Rounding gives $`B(n)=O(e^{-n/\sigma})`$. Positivity and the sum constraint give $`x_j=O(1)`$ and $`B(n)\asymp e^{-n/\sigma}`$. The rescaled minimum is a continuous function of the offsets $`\omega n`$ modulo the integer lattice, on the torus $`\sum_j t'_j=0\bmod1`$. Indeed one takes a minimum of finitely many translates of $`\sum_j K_j e^{-\ell_jx_j}`$ locally, with $`\sum x_j=0`$.

Except on a set of measure zero on this torus, the optimal x and the type with the largest next saving are locally fixed choices of lifts and labels. The next savings in scaled units are

```math
  K_j(1-\mu_j)e^{-\ell_j x_j}.
```

Two distinct allocations do not have identical costs on an open patch, since the exponential linear forms are distinct on $`\sum x_j=0`$ and a changed integer changes a coefficient. The same is true of any two distinct next savings. For the second list take two copies of each optimum $`N_j`$ and upgrade at the largest next saving. This is optimal at the leading scale by decreasing marginal savings: each previous saving at the original optimum is at least each next saving, and in a strict optimum the only possible equality between distinct slots would allow an exchange. There is only a cyclic choice of which copy receives the upgrade. For $`r\ge2`$, (11) for either pattern removes just another null set, since the adjacent labels are distinct and each ratio varies on an open patch of offsets.

On a sufficiently small compact patch of good offsets, (9) and §3 force actual maximizers to use the indicated pattern. Indeed the proposed pattern supplies a trial and forces bounded deviations for every maximizing allocation, by (9) and the sum constraint. Among these bounded deviations there is a strict scaled leading gap uniformly on a compact subpatch. In particular

```math
  e^{n/\sigma}D_1(n)
  =\sum_j K_j e^{-\ell_j x_j}+o(1)  \tag{14}
```

there. If $`r=1`$, for the first list (14) holds directly by localization and (9) with $`N=n`$, without any test on directions.

**How to obtain a common patch.** We give details since matching the multipliers using an entire consecutive string of measured lengths would beg the question. For either list consider the two candidate schedules $`\omega,\widetilde\omega`$ simultaneously. Choose $`1,\lambda_1,\ldots,\lambda_s`$ as a rational basis of the span of 1 and all entries of both schedules, and put their coefficient vectors over one positive integer denominator D. Restrict m to one residue class modulo D in which the retained set has positive upper interval density; this is possible by (3). The two offsets are now fixed translations of integer linear images of

```math
  (\lambda_i P_d(m)/D\bmod1)_{i=1}^s .
```

This vector, on **all** m of that residue, becomes uniformly distributed as the interval length tends to infinity, uniformly over starting points. Indeed each nonconstant character gives a polynomial with irrational leading coefficient on the progression. For degree one use a geometric sum. For higher degree average H fixed translates of the exponential sequence, losing negligible endpoints, and apply Cauchy. The squared mean has upper limit at most $`1/H`$ by induction on each fixed nonzero difference of shifts, whose leading coefficient is again irrational. Let H tend to infinity and approximate continuous functions by trigonometric polynomials.

Consequently along a subsequence of the long intervals witnessing (3), the retained points, weighted by the reciprocal of the total progression count there, have a weak limit of positive mass dominated by normalized Lebesgue measure on this s-dimensional torus. For dimension zero use the point mass. Each schedule projects with full differential rank onto its own offset torus: an integral relation giving a rational linear combination of its entries must have all coefficients equal, by independence of the $`1/\ell_j`$. Since the linear coefficient matrices are rational, this suffices for full real rank. Thus bad offsets for either table have null preimage. We may choose a small lifted open patch with closure good for both, on which the limiting measure has positive mass, and take sequences of retained points to its support in that patch. Every analytic identity obtained by a continuous limit on that support holds on the entire connected open patch since a nonzero real analytic function has zero set of measure zero.

**Comparison.** The first measured list gives the same $`\beta(v)`$ and $`\beta'_+(v)`$ for both tables, by (1), since

```math
 \lim -L_{P,Q}/Q=\beta(v),\qquad
 \lim(-L_{P,Q}-Q\beta(v))=\beta'_+(v)/q .
```

On a common patch (14) first gives the same $`\sigma`$ by exponential rate, then gives an analytic identity of sums of exponentials of affine forms in the lifted torus variable. In each sum all linear parts are distinct by full projection; at a single saddle there is just one, the zero form. Independence of distinct exponentials follows on a generic line by differentiating at one point and using a Vandermonde matrix. Thus the numbers of terms agree and the linear parts match up to permutation. This rules out confusing a single saddle with several.

For $`r\ge2`$, the unique linear relation up to scale among the forms $`\ell_j\,dx_j`$ has coefficients $`1/\ell_j`$, by full projection. Knowing their sum $`\sigma`$ fixes the scale. Thus the actual $`\ell_j`$'s match. After this relabeling the differences of corresponding x's are constant integers, since on the retained samples they are differences of integral allocations. Their sum is zero. Comparing coefficients in (14) now shows the $`K_j`$'s agree up to precisely those shifts. On any cyclic order, an integral vector of sum zero consists of differences of successive integers. By the representative freedom after (9), match the K's exactly and choose R large and common. This works before the cyclic order has been recovered.

### 5. Separating the integer time from the exponential

We now compare (12) on a common patch with the matched schedules. At a given type j the physical data use

```math
  s=e^{-n/\sigma},\quad
  c_j=e^{-\ell_j(x_j-2R)},\quad T_j=\omega_j n+x_j-2R.  \tag{15}
```

For $`r\ge2`$ the first list determines **all coefficients in (12), with the $`T_j`$'s independent parameters**. The same is true for $`r=2`$ and the second list with the upgrade fixed to one type that occurs on a common patch. We need not specify in advance which type this is. Indeed we can repeat the common-patch construction for that list, using its own $`P_2,E_2`$; the K's and schedules already match.

Here is a proof. Use a common denominator N in (12). At each successive degree the difference of its two proposed coefficients, on (15), is a polynomial in n with analytic coefficients in the offsets. The difference must be exponentially small on the retained samples in the patch, by the remainder estimate and equality to the accuracy stipulated. Divide by the highest power of n and pass to the support from §4. Full projection and analyticity show that the highest coefficient vanishes identically on the open patch. Descending through the remaining powers proves the polynomial identity there. Thus n in this identity can now vary over the reals.

Let P denote the coefficient difference as a function of $`c,T`$. Write $`u_j=x_j-2R+\omega_j n`$. Then $`c_j=\exp(n/\sigma)e^{-\ell_j u_j}`$. By homogeneity we have

```math
  P\big((e^{-\ell_j u_j})_j,u\big)=0  \tag{16}
```

on an open set of independent real u, since $`\sum x_j=0`$ and $`\sum\omega_j=1`$. Polynomial coefficients of P are algebraic functions on the corresponding positive open set of the first arguments. Each therefore has only finitely many branches. The independent logarithms $`-(\log c_j)/\ell_j`$ cannot satisfy a nonzero polynomial relation over this field. For an explicit verification work in a small complex polydisk about a regular point and freeze all variables but one. Continue around zero in that coordinate avoiding the finitely many exceptional points of the radicals and denominators, and return. Some positive power of this loop restores all coefficients while translating that one logarithm by a nonzero constant. Thus the polynomial in this logarithm has infinitely many roots. Its coefficients vanish at the remaining logarithms, and one repeats coordinate by coordinate. Thus $`P=0`$ as a germ, not just on (16). By §3 the coefficient identities hold on every regular patch for the same pattern.

**The first list.** At $`T=0`$ the identities of stationary functions give, with gradients taken in the independent t coordinates,

```math
  -t_j\partial_{t_j}\mathcal D_1(t,0)=I_j,\qquad
 \partial_{T_j}\mathcal D_1(t,0)=\Omega_j(I_j).
  \tag{17}
```

These follow by differentiation of (10) at its critical point. They may be used directly in the expansions since differentiation on angular patches is allowed, $`t_j\partial_{t_j}=c_j\partial_{c_j}`$ at fixed s. The first identity identifies every action series; the second identifies every normal form since $`I_j/s\to-A_j^* c_j\ne0`$. In particular no part of this argument needs a nonzero derivative of $`\Phi_j`$.

Evaluation of (10) now identifies the expansion of

```math
 \mathcal S(I)=\sum_j S_j(I_j,I_{j+1})  \tag{18}
```

in independent negative actions. Indeed if there were a first discrepancy of homogeneous degree $`\lambda`$, evaluating it at the leading arguments $`(-A_j^*c_j)_j`$ would have to give zero on an open set. All lower coefficients can legitimately be substituted at the common action series, since the strict angular conditions persist. The leading map has full rank, so §3 gives the coefficient identity everywhere off the excluded rays. In the analytic case the expansions converge on compact angular patches for small s by the implicit function theorem in $`s^{1/N},sT`$.

**Mixed and pure parts.** For $`r\ge3`$ the mixed second derivatives of (18) detect adjacency: every pair is used at most once and on an edge $`(S_j)_{12}=1/J_\alpha`$, a nonzero function already at its first asymptotic order. At (7) it is $`\alpha_{\beta_e}/J_{\beta_e}`$ with leading order $`s^{1/\nu_j-1}`$, and at regular cuts its limit is nonzero. Thus we have the undirected cycle. Orient it, transposing the edge roles on the second table if necessary. Then the mixed derivatives agree to all orders on each corresponding edge.

We record a fact about any homogeneous coefficient P of a single edge, a transposed edge, or a linear combination of these. If $`P_{12}=0`$ on an angular patch, then

```math
  P(X,Y)=a(-X)^\lambda+b'(-Y)^\lambda  \tag{19}
```

on all regular directions. In particular if $`\lambda`$ is not integral both constants are zero. Indeed $`\lambda>0`$, so separation and homogeneity on the patch give (19), and §3 continues it. The coefficients are analytic at each negative half-axis away from the origin, by the explicit odd radicals and $`M_j>0`$, so a fractional pure power cannot occur. This is one reason to keep the actual odd order, rather than an unspecified estimate for the singularity.

Consequently the differences in the edge expansions are pure **ordinary** series. The cyclic sum of these differences is zero by (18), so they are precisely

```math
  B_j(I)-B_{j+1}(J),\qquad B_j(0)=0.  \tag{20}
```

For $`r=2`$ we have at this point only the expansion of the sum $`S_0(X,Y)+S_1(Y,X)`$. The next section recovers its summands up to the same ambiguities.

### 6. The two-saddle obstruction

Label the upgraded type 0. With both edges expressed in the order of types $`0,1`$, put

```math
 S_{\rm av}=(S_0+S_1^{\mathsf t})/2,\qquad
  \Delta=(S_0-S_1^{\mathsf t})/2,\qquad
  S^{\mathsf t}(X,Y)=S(Y,X).
```

Use the cyclic action variables $`X,Y,U,V`$, where X has the extra return. Relative to the averaged potential we must subtract

```math
  U_\Delta=\Delta(X,Y)-\Delta(U,Y)
  -\Delta(X,V)+\Delta(U,V).  \tag{21}
```

We know the coefficients of the averaged potential and all coefficients of the corresponding stationary value with (21) included. In particular we can put $`T_0=T_1=0,\ t_i=sc_i`$ in the expansion, keeping the extra $`H_0(X)`$ from (10). The leading arguments divided by s are

```math
  x=\mu_0 u,\quad u=-A_0^*c_0,\qquad
  y=v=-A_1^*c_1 .
```

For the comparison use the same averaged potential and the same normal forms throughout; in the smooth case replacing one version with another having identical series changes stationary values only by flat errors. This follows by interpolation at the uniformly invertible scaled critical equations of §3; the first variation is just evaluation of the perturbation at the critical point. Work where both ordered argument pairs avoid all the excluded rays of all functions being used.

For a homogeneous coefficient P of $`\Delta`$ or its linear combinations, define

```math
  g_P=P_2(\mu_0 u,y)-P_2(u,y).
```

If P has a nonzero mixed part, $`g_P`$ is **not** identically zero on any open patch. Otherwise §3 continues the equality to all ratios. The function $`w\mapsto P_2(-w,-1)`$ is analytic near $`w=0`$; invariance under multiplication by $`\mu_0<1`$ makes it constant near zero and hence on the regular positive axis by the same continuation. This gives $`P_{12}=0`$, a contradiction. One cannot justify this test just by assuming a convergent series in both original action variables at their common zero.

Suppose two candidates $`\Delta,\widetilde\Delta`$ differ modulo pure parts and also do not agree after a change of sign modulo pure parts. Then

```math
  A'=(\Delta+\widetilde\Delta)/2,\qquad
  B'=(\Delta-\widetilde\Delta)/2
```

have first coefficients with nonzero mixed part, say $`P_a,P_b`$ at degrees $`\lambda_a,\lambda_b>1`$. Earlier pure terms cancel identically in (21) by (19). Choose c on an open patch making both $`g_{P_a},g_{P_b}\ne0`$, which is possible by the preceding test. Let $`J(a,b')`$ denote the stationary value with $`\Delta`$ replaced by $`a A'+b' B'`$, for $`-1\le a,b'\le1`$. The interpolation is uniformly regular for small s: the linear terms in (21) cancel, and the remaining Hessian after multiplication by s tends to zero. Thus for the full Hessian $`\mathcal H`$ in action variables,

```math
  s\mathcal H\longrightarrow
 \operatorname{diag}(1/x,1/y,1/u,1/y).
```

Interchanging Y,V gives $`J(-a,-b')=J(a,b')`$. Differentiating the critical equations gives

```math
 \begin{aligned}
  J_{a b'}&=-(\nabla U_{A'})^{\mathsf t}\mathcal H^{-1}
 \nabla U_{B'}\\
  &=-2 y\,g_{P_a}g_{P_b}\,s^{\lambda_a+\lambda_b-1}
  (1+o(1)).  \tag{22}
 \end{aligned}
```

Indeed the leading gradient for each is supported at Y,V with opposite entries, since $`y=v`$. The integral over the square is $`2(J(1,1)-J(1,-1))`$, zero to all orders by the comparison of (12). This contradicts (22). So one choice of sign gives equal mixed parts, and the sign change amounts exactly to transposing and exchanging the two edges under reversal. The pure parts obey (20) by the already known average.

### 7. Recovering the maps through the singular projections

We explain the passage from expansions on angular patches to germs in nonsingular graph coordinates. For analytic tables, the pure series in (20) converge: differentiate the differences in the first argument and evaluate on a fixed regular ray $`I=-s,\ J=-cs`$. The convergent series in $`s^{1/N}`$ has only nonnegative integral powers, by (19), and equals the series of $`B'_j(-s)`$. For smooth tables realize the required one-variable jets by smooth functions, for instance summing the individual Taylor monomials with cutoffs equal to one near zero and supported so narrowly that all derivatives through order half the monomial's degree have summable norms for the large degrees.

A change of local coordinates

```math
  (X,Y)\longmapsto(Xe^{-B_j'(I)},Ye^{B_j'(I)})
```

commutes with (5), is symplectic and adds (20) to the edge potentials. Choose the signs to match the two series. The limiting logarithms now coincide too. We may increase R on both sides to accommodate the coordinate changes; the extra returns subtract the same $`H_j(I)+H_{j+1}(J)`$ on corresponding edges, exactly or to all orders, respectively. Equivalently the comparison can first be made as graph germs at the cuts, then transported to deeper points using (5).

On any open regular patch we now have matching series for $`\alpha,\beta_e`$ as functions of $`I,J`$. Their mixed derivative test above shows matching orders $`\nu_j`$, including transversality. For completeness take the actual, nonsingular graph with inputs $`I,\alpha`$ of the first table. Write

```math
  I=-\tau^{\nu_j},\qquad
 \alpha=\alpha_j^*+\tau v'.
```

At a tangency $`J/\tau^{\nu_j}`$ has limiting value $`-M_j+D_j(-v'/M_j)^{\nu_j}`$. In the transverse case the limiting value is an affine function of $`v'`$ with nonzero slope, by the nonzero $`J_\alpha`$. Thus for $`v'`$ in some open interval the leading pair is strictly negative and regular for both tables. Substitute into the matched series. For the second graph, solving in $`I,J`$ and substituting back in $`I,\alpha`$ is the identity on these angular patches. Hence the two maps

```math
  (I,\alpha)\longmapsto(J,\beta_e)
```

agree to all orders in $`\tau`$ for every $`v'`$ in that interval. This follows also by the bounded first derivatives of the original nonsingular graph maps: a flat input error gives a flat output error. But these are now ordinary map jets; the coefficient of $`\tau^k`$ is a polynomial in $`v'`$ with distinct powers for the different monomials of weighted degree k. It vanishes identically in the difference. This proves equality of the ordinary Taylor series and hence of the analytic germs when analytic.

As in [C, §8], reversing is allowed once globally, using $`(X,Y)\mapsto(-Y,-X)`$ on the inverse dynamics, which interchanges the two logs and transposes an edge. Match the phase charts and transport the identifications by the corresponding collision maps. If the allocation of the extra b steps in an excursion differs, write the differences of the two lists of durations as successive differences of integers, possible since the totals agree, and transport the target base phases by these integer times. The q-returns and excursion maps now ensure consistency on the periodic phases, both tails and all the finitely many intermediate points. Along sufficiently deep tails the normal-form identifications themselves apply, and the remaining points are isolated. Shrinking the charts gives (4) in the analytic case, with injectivity following from compactness and injectivity on $`\mathcal K`$. For the smooth statement we clarify the jet convention below.

In the smooth case these are compatible infinite-order identifications along the marked set. The q-return jets at every point of either axis depend only on the Taylor series of $`\Phi_j`$ at zero, since $`I=0`$ there. Hence all transports of the axis jets match, and the remaining isolated points are treated by finite transport, using the matched excursion jets. No assertion about convergence of the formal normal forms or equality of smooth maps off the marked set follows from this. This finishes Theorem 1.

### 8. Prescribing jets and flattening a pin

We prove Theorem 2. The difficulty is to flatten the pinned cost while keeping positive curvature, and to do it separately at every desired gap. All constructions until the last step are smooth.

**Periodic data.** Start as in [C, §9] with radius $`1+\epsilon\cos(rq\vartheta)`$ about an interior origin, for small positive $`\epsilon`$. At v exactly r regular stars maximize, and they are hyperbolic. Indeed an outermost vertex at every corner with equal turns attains the disk upper bound, with equality forcing both conditions as in [C]. The equal endpoint Hessians and twist at those stars give hyperbolicity. Inward perturbations quadratic at one vertex per star, with disjoint supports and fixing the points and tangents, vary the $`\ell_j`$'s over independent intervals as in [P, §7]. They preserve all maximizers and create no new ones. We can thus take any independent tuple in the resulting product of open intervals.

We next show that **arbitrary finite** nonlinear return jets can be imposed while fixing the periodic two-jets and preserving the selection of periodic sites. At one vertex of a star take a radial perturbation whose first term in the local parameter is of degree $`2k+2`$, $`k\ge1`$, supported away from all other periodic sites. Normalize its leading coefficient to one. The first change of the local q-step generating function, to that order, is

```math
  c_1 x^{2k+2}+c_2 y^{2k+2},
 \qquad c_1+c_2\ne0,  \tag{23}
```

where x,y are endpoint displacements at that vertex. Indeed the pinned interior variables are stationary with nonsingular Hessian, the interior phases miss the support, and the radial derivative of the sum of adjacent lengths is nonzero. For any amplitude the change of this jet is linear in the amplitude since all changed terms start at that degree.

For detail let $`L(X,Y)=aX+b'Y`$ be the linear endpoint displacement in symplectic eigen-coordinates; $`ab'\ne0`$ by the twist. Denote the linear return by N. The map change in degree $`2k+1`$, pulled back by $`N^{-1}`$, is a vector field V with

```math
 \iota_V(dX\wedge dY)=-d\{c_1 L^{2k+2}+c_2(L\circ N)^{2k+2}\}.
```

This is the generating variation in [T, §8], obtained by differentiating the two endpoint momentum equations. The coefficient of $`(XY)^{k+1}`$ inside braces is
$`\binom{2k+2}{k+1}(ab')^{k+1}(c_1+c_2)\ne0`$.
Consequently the resonant first-coordinate coefficient at $`X^{k+1}Y^k`$ changes nontrivially. All lower normalizations may be made identically since the lower jets agree. The degree $`2k+1`$ conjugating change adds only $`N^{-1}V_{2k+1}\circ N-V_{2k+1}`$ there, zero at that monomial. To justify the common lower choices, a first disagreement between two normalizations of the same lower jets solves the homogeneous resonant equation after matching the lower invariants. Its symplectic resonant vector field has the form $`(Xg(I),-Yg(I))`$ and is removed by an exact commuting rescaling of the normal coordinates. This follows successively by projecting the conjugacy equation onto resonant monomials, starting with the diagonal linear rescaling. Thus the $`I^k`$ coefficient of $`\Phi_j`$ changes by a fixed nonzero multiple of the amplitude, regardless of the lower coefficients. The jets in question use only the table through degree $`2k+2`$.

Choose the amplitudes successively. Even for a large amplitude each bump can be made arbitrarily small in $`C^2`$ by narrowing its support. Compactness and the definite periodic Hessians then keep exactly the same maximizing stars. The Hessian is positive for negative length at a periodic minimum since a kernel would yield a periodic Jacobi field, excluded by hyperbolicity. Positive curvature persists. We now have the desired finite jets. The smooth inward selection of [C, §9], flat at all periodic sites and quadratic at an isolated site on each retained connection, gives unique transverse minimizing connections while preserving all these jets.

**Pinned values.** On every selected connection that is to have contact order $`\nu\ge3`$, choose one collision as pin. Use a local parameter x with zero at the pin, and the same interior radial origin. Each pin is isolated among all retained sites; the time shifts of one connector can have sites only in the gaps of its own type, with no repetitions by strict order. We take small pairwise disjoint arcs around the pins containing no other retained sites.

Each half-orbit projects regularly at the pin: a vertical stable tangent would yield a decaying right Jacobi field zero at the pin. Extended by zero to the left it has zero quadratic form by the Jacobi equation, hence lies in the kernel of the bounded nonnegative Hessian, impossible by the nonzero neighboring coefficients. Similarly on the left.

Move just the pinned point to $`(1+u)\gamma(x)`$ while all other sites use the old table. Continue the two half-paths with the new endpoint, imposing reflection away from the pin. Their total raw excess is a smooth function $`B(x,u)`$ near $`(0,0)`$. For the stable and unstable tails use the weighted contraction of [T, §7], which gives exponential decay with derivatives with the periodic endpoints fixed. A finite number of reflections then brings each branch to the pin. The last segment is matched by the ordinary implicit function theorem: the radial endpoint perturbation is a parameter in that last chord, and at zero the matching derivative is nonzero by regular projection. Equivalently one intersects the incoming or reversed incoming ray with the varied pin arc for each fixed small u, then uses position along the arc as parameter. This proves the stated smoothness, also with respect to finite-dimensional variations of the table fixing the periodic phases and with continuous dependence in sufficiently high smooth norms. The excess converges with derivatives by the exponential tail bounds. Shrink the arcs if needed: near each base pin all **other** sites in its half-paths stay away from all these arcs by uniform convergence on the tails.

At zero,

```math
    B_x=0,\qquad B_u<0,\qquad B_{xx}>0 .
```

The first is reflection and the second follows by the radial vertex derivative. The pinned action is minimized and its second derivative cannot vanish: the derivative of the spliced halves would then satisfy the Jacobi equation at the pin as well, contradicting transversality. We need the following strict inequality, where $`\boldsymbol n`$ denotes the unit outward normal and $`\kappa`$ the curvature at the pin:

```math
  0<\frac{B_{xx}}{-B_u}
  <\frac{\kappa|\gamma'|^2}{\boldsymbol n\cdot\gamma}.
  \tag{24}
```

Let $`e_-,e_+`$ be the unit vectors from the two neighbors to the pin, and $`d_-,d_+`$ the chord lengths. Their sum is $`c\boldsymbol n,\ c>0`$, so $`-B_u=c\boldsymbol n\cdot\gamma`$. The second variation with all other sites fixed is

```math
  c\kappa|\gamma'|^2
  -\sum_\pm\frac{|\gamma'|^2-(e_\pm\cdot\gamma')^2}
  {d_\pm}.
```

Both subtracted quantities are strictly positive. This variation bounds $`B_{xx}`$ above: the derivative field of the actual pinned family has unit displacement at the pin and solves the Jacobi equation elsewhere; subtract it from the fixed-neighbor trial field. The cross term with the difference is zero and the quadratic form of the difference is nonnegative. This proves (24).

**Flattening.** Fix $`c_0>0`$. Solve for $`u_0(x)`$ near zero by

```math
  B(x,u_0(x))=B(0,0)+c_0 x^{\nu+1}.
```

Then $`u_0(0)=u_0'(0)=0,\ u_0''(0)=B_{xx}/(-B_u)>0`$. Cut this nonnegative outward displacement off between $`\delta^2`$ and $`\delta`$ on the two sides, writing $`u_\delta=\chi_\delta u_0`$. Use a fixed smooth transition from one to zero in $`\log(|x|/\delta^2)/\log(1/\delta)`$, with $`0\le\chi_\delta\le1`$. Thus

```math
 \|u_\delta\|_{C^1}\to0,\quad
  \sup(|x\chi_\delta'|+|x^2\chi_\delta''|)=o(1),\quad
  u_\delta''(x)\le u_0''(0)+o(1).
```

By (24), $`(1+u_\delta)\gamma`$ remains positively curved: the normal component of its second derivative is changed, to leading order, by $`u_\delta''\boldsymbol n\cdot\gamma`$ with $`u_\delta''`$ bounded. Make these changes simultaneously at the chosen pins. They leave each selected orbit and its reflection equations unchanged. The unique roots of minimum cost on the small pinned arcs are still the original pins, since

```math
  B(x,u_\delta(x))\ge B(0,0)+c_0 x^{\nu+1}
```

on a fixed small neighborhood. Equality holds for $`|x|\le\delta^2`$. This uses monotonicity in u and the avoidance of all other changed arcs by the other sites. At untouched transverse pins the same argument uses the old strict minimum, without flattening.

Here the changes need not tend to zero in $`C^2`$. We verify that the local test really selects the global minimizing connections. The periodic maxima remain exactly the old ones by compactness, since fixed neighborhoods of all periodic phases are untouched and the parametrizations converge uniformly. Suppose minimizing connectors on the changed tables for $`\delta\to0`$ are normalized at midpoint crossings as in [P, §2]. They have a subsequence converging sitewise to a minimizing connector of the original table. To see this, one has the same ordering bounds with the fixed periodic sites. The block minima converge uniformly by convergence of the parametrizations, as the constraints use only parameters. The primitives of the diagonal final momenta in [P, (7)] converge uniformly as well: the minimizing pinned paths at equal reduced endpoints are unique except at countably many parameters by the fixed-end ordering in [P, §7], and at uniqueness the terminal momenta converge by $`C^1`$ convergence and interiority. Use bounded convergence. Thus finite windows of the nonnegative block costs converge. The limiting cost is at most the old minimum by taking the old connector as trial, unchanged in raw cost, and passing first on finite windows. Monotonicity, the midpoint crossing and finiteness force the two indicated ends, by the lower bound on block costs for the **old** table. Intermediate sites follow by pinned uniqueness, as in [P, §2].

Consequently after a bounded block translation the limiting connector is the selected one. Tail positions of the approximants are uniformly close to the periodic ends outside a fixed large window, by monotonicity and then compactness of pinned q-step minima. There the maps are unchanged. The finite intervening portions, except the pin, avoid the small arcs. The approximants therefore use exactly the two continued half-paths defining B. Their cost cannot exceed that of the retained connector. The pin inequality forces x to be zero, and local uniqueness of the halves then forces the entire old connector. This contradiction to any extra selection proves simultaneous uniqueness for all small enough $`\delta`$. The derivative of the pinned cost is the difference of momenta, so the exact contact order is $`\nu`$ at each changed pin.

### 9. Keeping the contacts under analytic approximation

Fix one resulting smooth table. Keep the prescribed finite jets at every periodic site, through at least order two and high enough for all requested invariants. For each pin marked for flattening impose the $`\nu`$ equations

```math
 \frac{d^i}{dx^i}B_{\rm pin}(0)=0,
 \qquad 1\le i\le\nu,  \tag{25}
```

now using the pinned excess of the varied table. Regular projection of the halves persists: their matching at the exact pin uses the same endpoint and tangent, and the other sites and their neighborhoods are unchanged. The order $`\nu+1`$ derivative is strictly positive on a small arc and stays so under small perturbations in sufficiently high norms. At each untouched transverse gap choose an isolated pin as well; the corresponding second derivative remains strictly positive.

At a changed pin use $`\nu`$ smooth radial variations supported there, with profiles equal to $`x^i`$ near zero for $`1\le i\le\nu`$. For all sufficiently small pin positions the other sites in any of the finitely many families avoid these supports. The derivative of the excess is just the pin contribution, by reflection at the other vertices. Hence each profile varies the pinned value to first order by that profile times a common function nonzero at zero, with no variation at the other pins. The Jacobian of (25) is block triangular with invertible diagonal blocks.

Approximate the table and this finite family of variations by real trigonometric polynomials keeping the periodic jets exactly. Indeed after Fourier approximation correct the finite errors with fixed interpolation functions, component by component. At one site multiply a polynomial in the sine of the parameter difference there by high powers of $`1-\cos`$ of differences from every other site. This kills the unwanted jets and leaves an invertible triangular system for the desired jet. Corrections tend to zero. For the resulting finite families the pinned functions converge with the needed derivatives by the hyperbolic tail and finite matching arguments in §8. The invertible Jacobian thus gives coefficients tending to zero restoring (25), by the implicit function theorem, or the contraction test with the original inverse Jacobian.

For sufficiently close such approximations the same stars are maximizing by compactness and their definite periodic Hessians. Any normalized minimizing connector must be represented at its corresponding pin after a block translation, by the compactness argument of §8, now with convergence in high smooth norms. In the tail boxes use the continued stable and unstable graphs; they include all small bounded tails by the contraction construction. The pinned cost has a unique critical point near the old pin: at a flattened pin use (25) and the positive $`(\nu+1)`$-st derivative, at an unchanged type use the positive second derivative. Hence the orbit remains unique modulo shifts, with exactly the asserted contact. This yields the analytic examples and completes Theorem 2. $`\square`$

No numerical conditioning estimate is claimed.
