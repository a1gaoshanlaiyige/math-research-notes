# The prefactor in the marked length spectrum of a convex billiard
## A second discrete action, a modular inverse and separation of return multipliers

*Research draft. Not externally reviewed or formally verified.*

> **导读**　取一条最优的五角星。要从它附近的最长周长看出双曲性，只求一个对数极限就够了。若想知道指数项前面的系数，却要先问：多出来的反弹能否在星形的各个顶点之间平分？余数会保留在答案里，偏移量是一个模逆元。
>
> 对一般双曲情形，前因子本身由另一个离散变分问题决定。若有几条并列最长轨，上一层对数极限只能看到回归指数的调和和；在本文的唯一连接、非共振条件下，看前因子就能逐条分出回归乘子。我们不假设连接横截，也不从最长周长推断任意非极大轨道的谱。

### 1. What follows the logarithmic limit?

Use the setting and the basic one-dimensional variational estimates of
[W, *The winding factor in the marked length spectrum of a convex billiard*](the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md).
Let the table be bounded, planar, strictly convex, with a regular positively oriented $`C^3`$ parametrization $`\gamma`$ of period one. Write $`L_{P,Q}`$ for the longest perimeter of a Q-step polygon making P turns, each parameter increment in $`[0,1]`$; $`0<P<Q`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, with its continuous convex extension. Fix coprime $`0<p<q`$, $`v=p/q`$. **All maximizing orbits at v are assumed hyperbolic.** Number these orbits, up to cyclic shift, by $`j=0,\ldots,r-1`$. Their expanding multipliers for q steps are $`e^{\ell_j}>1`$. Put

```math
 \begin{gathered}
 f(u)=\beta(v+u)-\beta(v)-u\beta'_+(v),\qquad
 \sigma=\sum_{j=0}^{r-1}\ell_j^{-1},\\
 0\le b<q,\qquad pb\equiv-1\pmod q,\qquad h_*=(1+pb)/q,\qquad
 X=\frac1{q^2u}-\frac bq .                                          \tag{1}
 \end{gathered}
```

We consider the right side, $`u>0`$. The other side is obtained by replacing $`p`$ by $`q-p`$, since reversal replaces $`\beta(w)`$ by $`\beta(1-w)`$. In particular the modular inverse for the other side must be recomputed.

**Theorem 1 (effective action).** There is a positive decreasing convex function $`\mathcal B`$ on the whole real line such that

```math
 \begin{aligned}
 f(u)&=q u\,\mathcal B(X)(1+o(1)),\qquad u\downarrow0,\\
 \mathcal B(x)&=e^{-x/\sigma}
       H\left(\frac{x}{\sigma\ell_0},\ldots,\frac{x}{\sigma\ell_{r-1}}\right).
 \end{aligned}                                                       \tag{2}
```

Here H is positive continuous and of period one in every argument. In particular, for one orbit the prefactor is periodic in x, even if the optimal connecting orbits are not unique. Section 5 gives a formula for $`\mathcal B`$ in terms of the two tails of the optimal connections. Only the restriction of H to the closure of the indicated line is used. The marked lengths arbitrarily close to v on the right, with the value at v, determine $`\sigma`$ and the **whole** function $`\mathcal B`$ uniquely within (2).

The factors in (2) have a simple form when in each gap between spatially adjacent maximizing sites there is only one action-minimizing connection in the increasing direction, modulo translation in block time. This is the **unique-connection condition** of §2. It does not refer to other homoclinic or heteroclinic trajectories. Write

```math
 L_\ell(n+t)=e^{-\ell n}(1-t+te^{-\ell}),
                \quad n\in\mathbb Z,\quad 0\le t\le1.
```

**Theorem 2 (reading the slopes).** Under the unique-connection condition there are constants $`K_j>0`$ such that

```math
 \mathcal B(x)=\min_{\substack{y_j\in\mathbb R\\\sum_jy_j=x}}
                         \sum_j K_j L_{\ell_j}(y_j).                \tag{3}
```

Thus $`\mathcal B`$ is linear on every unit interval with integer ends. As a multiset,

```math
 \left\{-\log\big(\mathcal B(n)-\mathcal B(n+1)\big):
                   n\in\mathbb Z\right\}
        =\bigsqcup_j\left\{-\log(K_j(1-e^{-\ell_j}))+\ell_j\mathbb Z\right\}.
                                                                         \tag{4}
```

In particular, within this class with $`\ell_i/\ell_j`$ irrational for distinct orbits, the marked lengths determine r and **each** return multiplier, without knowing r in advance. No such nonresonance assumption is needed for (3) or (4).

For one orbit set $`\ell=\ell_0`$. Consider the sampling and centering of [Huang–Kaloshin–Sorrentino, Theorem 15, pp. 12–13 of the arXiv author text](https://arxiv.org/pdf/1603.08838#page=12), with the negative-perimeter convention of [W]. Put

```math
 \begin{aligned}
 D_N&=N L_{p,q}-L_{Np,Nq-1}-(v\beta'_+(v)-\beta(v))\\
    &=(Nq-1)f\left(\frac p{q(Nq-1)}\right).
 \end{aligned}
```

In (1) this is $`X=(N-h_*)/p`$. Equations (2)–(3) yield

```math
 \begin{array}{ll}
 D_N=p\,\mathcal B((N-h_*)/p)(1+o(1)),
       \quad D_{N+p}/D_N\longrightarrow e^{-\ell}
       &\text{for one orbit},\\[2pt]
 D_N=p K_0 L_\ell((N-h_*)/p)(1+o(1))
       &\text{also assuming unique connection}.
 \end{array}                                                           \tag{5}
```

Thus the rate in [W] is not the only effect of winding. For $`p\ge3`$ in the second case, **even on the coprime sequence** $`\gcd(Np,Nq-1)=1`$, $`e^{N\ell/p}D_N`$ has at least two different subsequential limits. Indeed coprimality means $`\gcd(N-h_*,p)=1`$, so the fractional parts $`t=1/p,1-1/p`$ both occur infinitely often. The limits are $`pK_0 e^{\ell h_*/p}G(t)`$ with $`G(t)=e^{\ell t}(1-t+te^{-\ell})`$. For $`0<t<1/2`$,

```math
 G(1-t)-G(t)=2t\sinh((1-t)\ell)-2(1-t)\sinh(t\ell)>0 .
```

At $`p=2`$ only the fractional part $`1/2`$ survives coprimality, and at $`p=1`$ only zero.

**Theorem 3 (scope).** In the $`C^s`$ class of positively curved tables for each integer $`s\ge3`$, the hypotheses of (5) including unique connection hold simultaneously at all reduced rationals on a residual set. At any one rational with tied hyperbolic maximizers, one can arrange unique connection by an arbitrarily small perturbation preserving the maximizing polygons and their return multipliers. One can instead also arrange pairwise irrational exponent ratios, keeping the maximizing polygons. Here residual means containing a countable intersection of open dense sets.

The proof first analyzes transmission through one hyperbolic site by a determinant. We then keep the integer lengths of **every** long interval between successive connecting pieces. A time shift through one round of the sites is not a spatial shift through one round in the same order. Accounting for that discrepancy in the tail constants gives b in (1).

### 2. The minimizing connections

We recall the inputs from [W, §§2–5]. Put $`S(x,y)=-|\gamma(y)-\gamma(x)|`$ on $`0\le y-x\le1`$, and

```math
 h(x,y)=\min_{x_0=x,\ x_q=y+p}\sum_{t=0}^{q-1}S(x_t,x_{t+1}),\quad
 e=-L_{p,q},\qquad J(x,y)=h(x,y)-e-\int_x^y g .
```

Here $`g(s)`$ is a bounded periodic choice of final momentum for a minimizing q-step path from s to $`s+p`$. It equals $`h_2(s,s)`$ near each maximizing site. Subscripts denote partial derivatives. Write $`\bar g=\int_0^1g`$. We use:

* $`S_{12}<0`$ in the open strip, and reflection determines both the future and the past for an interior orbit. For any fixed number of steps and net displacement in a compact subinterval of the open feasible range, minimizing steps are uniformly interior. Periodic minimizers are uniformly interior for rotation numbers in compact subintervals of $`(0,1)`$, even with unbounded periods.
* The maximizing sites, the zeros of $`h(a,a)-e`$, form a discrete periodic set. Enumerate their lifts by $`a_i`$, strictly increasing, with $`a_{i+rq}=a_i+1`$. Periodic minimizers are strictly ordered unless identical. In this enumeration one billiard step sends $`a_i`$ to $`a_{i+rp}`$: the lifted order-preserving permutation is a shift, and its q-th power adds p periods. Thus the index modulo r numbers the orbits. Write $`\ell_i`$ also for the periodic extension with period r.
* J is continuous, $`J(x,y)\ge h(x,x)-e+c|y-x|^2`$. Near $`(a_i,a_i)`$, h is $`C^3`$ and

```math
 B_i=-h_{12}(a_i,a_i)>0,\qquad
   h_{11}(a_i,a_i)+h_{22}(a_i,a_i)=2 B_i\cosh\ell_i .               \tag{6}
```

The q-step local map is generated by h, using initial momentum $`-h_1`$ and terminal momentum $`h_2`$.
* For N blocks with total excess displacement one (after subtracting p at each block), the minimum sum of J decreases to $`E_\infty=\beta'_+(v)-\bar g`$. Centering the minimizing paths in each gap at a crossing of its midpoint yields complete increasing paths going from $`a_i`$ to $`a_{i+1}`$, of total J cost over the gaps modulo one at most $`E_\infty`$.

For precision we keep the individual billiard times as well as the block times. A competitor in gap i is a doubly infinite admissible billiard **path**, not required to reflect, with

```math
 z_{nq+t}-np\ \longrightarrow\
 \begin{cases}a_{i+trp}&n\to-\infty,\\
               a_{i+1+trp}&n\to+\infty
 \end{cases}
 \qquad(0\le t<q).
```

Let $`Z_n=z_{nq}-np`$. Its cost is the sum over $`n\in\mathbb Z`$ of

```math
          \sum_{t=nq}^{nq+q-1} S(z_t,z_{t+1})-e-\int_{Z_n}^{Z_{n+1}}g .
                                                                         \tag{7}
```

Each summand is at least $`J(Z_n,Z_{n+1})\ge0`$. Let $`c_i`$ be the infimum. The same infimum is obtained by finite block paths from $`a_i`$ to $`a_{i+1}`$ of arbitrary length: these extend by the periodic endpoints; conversely truncate a finite-cost path and add one block at either end at vanishing cost, using continuity. In particular, concatenation and the last input above show

```math
                 \sum_{i\bmod rq}c_i=E_\infty ,
```

and each infimum is attained. Indeed the complete paths in that input can be filled with minimizing q-step pieces; on their tails the intermediate sites converge to the indicated maximizing phases by uniqueness of the pinned paths there. The concatenation bound has the other direction since the minimum with total excess one is always at least $`E_\infty`$.

Call a minimizing path a **connector**, and let $`\mathcal Z_i`$ be their set. The map $`\tau z=(z_{t+1})_t`$ takes $`\mathcal Z_i`$ bijectively to $`\mathcal Z_{i+rp}`$. In fact it takes competitors bijectively to competitors and changes a finite sum of (7) on consecutive blocks only by end terms. As the two ends go to infinity the difference tends to a fixed constant depending on the endpoint orbits and phases, not on the competitor. For the integrals this uses telescoping and the periodicity of g, or just the differences of a primitive on each end. Integer spatial translation adds $`rq`$ times that integer to i. In particular

```math
                Tz=\tau^q z-p
```

acts bijectively on each $`\mathcal Z_i`$. **Unique connection** means one T-orbit in every $`\mathcal Z_i`$.

Here are order and compactness details used below.

1. Every connector minimizes on every finite segment with its ends fixed, by finite replacement. It stays strictly between the two bounding periodic orbits. To see the latter, sort it against either periodic orbit by taking minimum and maximum at every site. This yields a competitor and a path with equal limits at both ends of zero or greater cost, using the corresponding periodic phase in the boundary conditions. Sorting cannot increase the sum of the two costs: the two integrals still telescope to the same total and the chord terms use the rectangle inequality from $`S_{12}<0`$, as in [W, §2]. Thus the sorted paths minimize, and the path with equal limits is the periodic one, by the lower bound on J and uniqueness of the pinned paths. This gives weak order first. Now all connector q-step displacements, including the time shifts, lie in a compact subinterval of $`(0,q)`$, since every gap has length strictly less than one. So the paths are uniformly interior and reflect. At a contact of ordered paths, the reflection equations and $`S_{12}<0`$ force coincidence of both neighbors and then of the entire paths.
2. Two connectors in a gap are strictly ordered unless identical. The same sorting keeps both competitors in that gap, so the sorted paths minimize. A strict interchange across an edge is impossible by the strict rectangle inequality. A contact is impossible for distinct paths by applying the preceding contact test to the sorted pair. In particular $`Tz>z`$ site by site: the opposite order contradicts the endpoints. Hence $`Z_n`$ is strictly increasing.
3. Representatives crossing the midpoint at $`Z_{-1}\le(a_i+a_{i+1})/2\le Z_0`$ form a compact set in pointwise convergence. Any subsequential limit stays weakly between the bounds, is nondecreasing in block time, crosses this midpoint and has cost at most $`c_i`$ by nonnegativity. Its endpoint limits have to be maximizing sites by the bound on J, hence are the indicated two. Intermediate sites tend to the appropriate phases by pinned uniqueness. The limit therefore belongs to the set. Tail convergence on these representatives is uniform by compactness and monotonicity (and then by pinned uniqueness).

### 3. The price of joining two tails

Work at $`a=a_i`$ in translated coordinates $`a=0`$, and write $`B=B_i,\ \ell=\ell_i`$. For small $`\delta>0`$ and ends $`x,y\in[-\delta,\delta]`$ let $`H_n(x,y)`$ be the minimum sum of J in n steps with all sites in this interval. Define

```math
              H^-(x)=\lim_n H_n(x,0),\qquad
              H^+(y)=\lim_n H_n(0,y).
```

The limits exist by appending or prepending a zero step and by nonnegativity.

**Lemma 4.** Fix $`\ell/2<\alpha<\ell`$. Uniformly in small $`\delta`$, $`0\le u,w\le\delta`$,

```math
 \begin{split}
 H_n(-u,w)-H^-(-u)-H^+(w)
    &= 2B\sinh\ell\,uw\,e^{-n\ell}
                     (1+O(\delta)+O(e^{-2n\ell}))+\mathcal R,\\
 0\le\mathcal R&\le C(u^2+w^2)e^{-2\alpha n}.
 \end{split}                                                           \tag{8}
```

The pure terms $`H^-,H^+`$ are continuous. They equal the minimum costs of the corresponding semi-infinite tails tending to zero in the interval.

**Proof.** The integrals in J telescope. For the sum of h with fixed ends, the interior Hessian is uniformly positive definite by (6): its diagonal is close to $`2B\cosh\ell`$, and each off-diagonal neighbor entry close to $`-B`$. At an interior index with value $`\delta`$ the derivative of the sum is positive, since reducing either neighbor from $`\delta`$ increases that derivative and the diagonal test gives $`(d/dx)h(x,x)>0`$ at $`\delta`$. At $`-\delta`$ it is negative. The minimum is therefore unique, interior in all free sites, and depends smoothly to order two on the ends. The minimizing path satisfies

```math
                    |x_j|\le |x|e^{-\alpha j}+|y|e^{-\alpha(n-j)}.
                                                                         \tag{9}
```

Indeed its equations minus the zero equations have coefficients obtained by averaging the Hessian along a straight segment. For small $`\delta`$ the right hand side is a supersolution by $`\cosh\ell>\cosh\alpha`$, and a positive interior maximum of the difference is impossible by diagonal dominance.

For the tridiagonal interior Hessian D and $`B_j'=-h_{12}(x_j,x_{j+1})`$,

```math
                 -(H_n)_{12}(x,y)
        =\frac{\prod_{j=0}^{n-1}B_j'}{\det D}
        =\frac{B\sinh\ell}{\sinh(n\ell)}\exp(O(\delta)).              \tag{10}
```

The first formula follows by differentiating the stationarity equations and taking the corner cofactor in the inverse; it includes $`n=1`$ with empty determinant. At the zero path, the determinant is $`B^{n-1}\sinh(n\ell)/\sinh\ell`$ by its two-term recurrence. By (9) the total absolute change in the entries of D from the zero path is $`O(\delta)`$, since h is $`C^3`$. Integrating the trace formula for $`\log\det`$ on the segment of the two matrices, whose inverses have uniformly bounded operator norm, gives an $`O(\delta)`$ logarithmic change. The product has the same bound.

Limits of the finite pure minimizers give semi-infinite minimizing tails by (9), compactness and nonnegativity, since any competing tail can be truncated and joined to zero at vanishing extra cost. Conversely each such limiting tail can be cut after $`n-1`$ steps and joined to zero at cost $`O(|x|^2e^{-2\alpha n})`$ by (9) and the quadratic upper bound for J near zero, and likewise for y in reverse. Thus the two finite pure terms converge uniformly, with nonnegative errors bounded as in (8). Finally integrate (10) over $`[-u,0]\times[0,w]`$, noting $`H_n(0,0)=0`$. This proves the lemma. $`\square`$

A connector tail lying in the interval realizes the corresponding pure value: replacing it by a better tail would improve (7). In particular either pure value is independent of the choice of small containing interval for an end sufficiently close to zero, also directly by (9).

**Tail amplitudes.** At the left end of gap i and right end of gap $`i-1`$, respectively, put

```math
 \begin{aligned}
 U_i(z)&=\lim_{n\to\infty}e^{n\ell_i}(Z_{-n}-a_i),
                  &&z\in\mathcal Z_i,\\
 V_i(z)&=\lim_{n\to\infty}e^{n\ell_i}(a_i-Z_n),
                  &&z\in\mathcal Z_{i-1},\\
 W_i&=2B_i\sinh\ell_i .
 \end{aligned}                                                       \tag{11}
```

Both limits are positive and finite, continuous on the compact representative sets. They are strictly increasing and strictly decreasing, respectively, in the order on the relevant connectors. They are multiplied by $`e^{\ell_i}`$ and $`e^{-\ell_i}`$, respectively, on applying T.

For a proof, in either direction toward the endpoint take the positive distance $`d_n`$ to the periodic orbit in block coordinates. The same argument works for the positive difference of two distinct ordered tails. Subtract the equations on a sufficiently late half-line. Their tridiagonal coefficients differ from the constant ones in (6) by $`O(e^{-\alpha n})`$, by (9) on tails (apply first on finite segments and send the far end to infinity). A fixed start index on the compact representative sets suffices. By the same comparison as (9), $`d_{n+j}\le d_n e^{-\alpha j}`$ there. Compare next with $`d_n e^{-\ell_i j}`$ on $`j\ge0`$. Under the constant coefficient operator the difference has zero boundary data at zero and infinity and right side of sup norm $`O(e^{-\alpha n}d_n)`$. The positive diagonal gap bounds its sup norm by a constant times that quantity. Hence

```math
                     d_{n+1}/d_n=e^{-\ell_i}+O(e^{-\alpha n}).
```

The positive ratio products after scaling converge, uniformly for single tails on the compact sets. Applying the argument to differences gives strict order of the amplitudes. Arbitrary translates reduce to these representatives and the scaling rule.

We record the effect of one billiard time shift:

```math
 W_{i+rp}\,U_{i+rp}(\tau z)\, V_{i+rp}(\tau z')
              =W_i\,U_i(z)\,V_i(z'),\qquad
                 z\in\mathcal Z_i,\quad z'\in\mathcal Z_{i-1}.       \tag{12}
```

Indeed in site and momentum coordinates the unstable and stable tangent vectors with first coordinate one have second coordinates $`-h_{11}+B_i e^{\ell_i}`$ and $`-h_{11}+B_i e^{-\ell_i}`$. Their absolute determinant is $`W_i`$. By the tail limits and the first derivative formula for the initial momentum, the scaled phase displacements converge to those vectors times $`U_i`$ and $`-V_i`$. A one-edge billiard step takes these limits to the corresponding limits at $`i+rp`$, by differentiation. Its derivative preserves determinant, directly from the coordinates $`(x,-S_1(x,y))\mapsto(y,S_2(x,y))`$. This proves (12) and the same assertion for every iterate, including of course integer changes of lift.

### 4. A fixed number of turns

Let m be a fixed positive integer. For N blocks of total excess m, the minimum of the sum of J is

```math
 E_{N,m}=Nq\{\beta(v+m/(Nq))-\beta(v)\}-m\bar g,\qquad
 \Delta_{N,m}=E_{N,m}-m E_\infty=Nq f(m/(Nq)).
```

Make $`m r q`$ consecutive choices $`z^i\in\mathcal Z_i`$, with $`z^{i+mrq}=z^i+m`$. Use midpoint representatives from §2. Put

```math
 \mathcal F_{N,m}=
  \min_{\substack{z^i\ \text{as above},\ n_i\in\mathbb Z\\\sum n_i=N}}
         \sum_{i\bmod mrq}
            W_i U_i(z^i) V_i(z^{i-1}) e^{-\ell_i n_i}.               \tag{13}
```

Here and below sums over repeated periods count every index. All coefficients in (13) are bounded above and away from zero. By rounding $`N/(m q\sigma\ell_i)`$ to integers of prescribed sum, and then bounding each term in an optimizer separately, we have

```math
 \mathcal F_{N,m}\asymp_m e^{-N/(m q\sigma)},\qquad
 n_i=N/(m q\sigma\ell_i)+O_m(1)                                    \tag{14}
```

at the minimum. Indeed the upper bound forces this lower bound on every $`n_i`$ up to an additive constant, hence also the upper bounds by summation. The compact choices and finite range on sublevels give attainment. One could use arbitrary representatives if one also allows changing $`n_i`$ by differences of integer translations: the minimum is unchanged by (11).

**Lemma 5.** For each fixed m,

```math
                         \Delta_{N,m}\sim\mathcal F_{N,m}
                            \qquad(N\to\infty).                       \tag{15}
```

**Upper estimate.** Take optimizing choices in (13). At gap i keep the part of its connector with block indices $`-R,\ldots,R`$, R fixed large. From the right cut of $`z^{i-1}`$ to the left cut of $`z^i`$ use a minimizing interval of $`n_i-2R`$ blocks in a box about $`a_i`$ as in Lemma 4. Use a common small radius $`\delta_R\to0`$ containing all these tails, by compactness, enlarging it slightly for later use. These pieces join to an admissible path of the required length and displacement. The baseline cost $`m E_\infty`$ includes the two discarded pure tails at each join. By (8) their replacement costs, above baseline,

```math
       W_i U_i(z^i)V_i(z^{i-1})e^{-\ell_i n_i}
                       (1+o_R(1)+o_{N;R}(1)).                       \tag{16}
```

Here $`o_R(1)\to0`$ as R increases, and $`o_{N;R}(1)\to0`$ for fixed R as N increases. This follows from uniform convergence in (11); the remainder in (8) is negligible for fixed R by $`2\alpha>\ell_i`$ and positivity of the cut distances uniformly for that R. This proves the upper estimate.

**Lower estimate.** Along a minimizing path the block sites are strictly increasing, by comparison with its q-step translate minus p ([W, §3]). Every straddling step at a minimizing site tends to zero in size, uniformly over the finitely many crossings per period. Indeed [W, (13)] gives the same bound

```math
          E_{N,m}-E_{N+1,m}\ \ge c\max(|x-a_i|,|y-a_i|)^2
```

for a straddling step $`(x,y)`$: the proof inserts one site and varies it, using only the uniform interior bounds, unaffected by m. The left side tends to zero since $`E_{N,m}\to m E_\infty`$. Thus the midpoint crossings of successive gaps have separations tending to infinity, by continuity of any fixed number of iterates at the fixed pair from (6).

On any subsequence, take a further subsequence along which the paths about these crossings converge on all finite windows. Each limit is a connector: the limits are complete paths in the prescribed gaps by monotonicity, the shrinking crossings, finite cost and the argument of §2. Their costs sum to at most $`m E_\infty`$ by disjoint finite windows and nonnegativity. This is exactly the sum of the lower bounds $`c_i`$. The limit $`z^i`$ is normalized by the chosen midpoint. Denote the actual distances **in blocks** from one center to the next, across $`a_i`$, by $`n_i`$; these sum to N and each tends to infinity.

Cut at the indices $`\pm R`$ from each center. Each remaining long interval lies in the box used for (8), by monotonicity and convergence at the two cuts. Replace it in the lower bound by the two pure tails at its actual cut ends and the mixed price in (8). The pieces at all centers now completed with pure tails cost **at least** $`\sum c_i`$ over that period, exactly the baseline. No rate of approach of those central pieces to optimality is needed. The mixed prices alone give (16) as a lower bound, with the limiting connectors and actual $`n_i`$, since for fixed R both actual cut distances tend to the indicated positive distances. The sum in (16) without its errors is at least (13), whether or not these $`n_i`$ are optimal. First take the lower limit with R fixed and then send R to infinity. This proves (15). $`\square`$

### 5. Folding the q phases

Use the r gap types $`0,\ldots,r-1`$ with their indicated lifts. For $`j=1,\ldots,r-1`$ put $`C_j(z)=W_j V_j(z)`$ for $`z\in\mathcal Z_{j-1}`$. At the seam use

```math
 C_0(z)=W_0 V_0(\tau^b z-h_*),\qquad z\in\mathcal Z_{r-1}.            \tag{17}
```

Indeed $`r-1+brp-h_*rq=-1`$. Extend the notation for the types, their connector sets and the functions $`U_j,C_j,\ell_j`$ periodically with period r, **reusing the same r sets**. For $`a\in\mathbb Z,\ d\ge1`$ integer, set

```math
 \mathcal B(a/d)=\frac1d
  \min_{\substack{z_i\in\mathcal Z_{i\bmod r}\\ z_{i+rd}=T^{-a}z_i}}
                  \sum_{i=1}^{rd} C_i(z_{i-1}) U_i(z_i).             \tag{18}
```

These choices range over whole connector sets, not just midpoint representatives. We will prove that (18) is independent of the representation. Equivalently one uses cyclic midpoint representatives and puts factors $`e^{-\ell_i n_i}`$ in the sum, with integer $`n_i`$ of total a. In fact write $`z_i=T^{s_i}z_i^0`$ with $`z_i^0`$ cyclic, so $`n_i=s_{i-1}-s_i`$, and conversely integrate these differences. In (17) the seam shift commutes with T. Compactness and the argument for (14) give attainment for any d,a.

**Why this seam?** For $`k\in\mathbb Z`$ define $`0\le t_k<q`$ by $`pt_k\equiv k\bmod q`$ and put $`m_k=(pt_k-k)/q`$. The map

```math
                 \Phi_k z=\tau^{t_k}z-m_k
```

takes gap j to $`j+rk`$, and $`\Phi_{k+q}z=\Phi_k z+1`$. Thus write the connectors in (13) as $`\Phi_k z_i^0`$, $`i=j+rk`$, transporting types to the desired lifts. We may use any such system of representatives by the observation after (14), since T commutes with these maps. When $`j>0`$, (12) identifies the coefficient of $`e^{-\ell_i n_i}`$ with $`C_j(z_{i-1}^0) U_j(z_i^0)`$. At $`j=0`$ write

```math
        \chi_k=\frac{t_k+b-t_{k-1}}q\in\mathbb Z,\qquad
        \Phi_k(\tau^b z-h_*)=T^{\chi_k}\Phi_{k-1}z .
```

Thus at the seam the actual incoming V is $`e^{\ell_0\chi_k}`$ times the transported one in (17), by (11). Subtract $`\chi_k`$ from $`n_i`$ there. Over q consecutive k the total subtracted is b, and hence over m turns it is $`mb`$. With the displayed representation on the right this gives

```math
                    \mathcal F_{N,m}
                  =mq\,\mathcal B\left(\frac{N-mb}{mq}\right).      \tag{19}
```

The subtraction is a displacement in the second action, not a correction to the original logarithmic rate.

**Convexity and repetitions.** Each term $`C_i(z)U_i(w)`$ is submodular in two ordered variables: C decreases and U increases. For ordered or unordered configurations with the same boundary rule, taking componentwise minima and maxima therefore cannot increase total cost. In particular the minimum of two minimizing configurations is also minimizing. If $`a,d`$ are replaced by $`la,ld`$, repetitions first give an upper bound. For the other direction take a minimizer for the longer problem and take the componentwise minimum over its translates by the operation $`z_i\mapsto T^a z_{i+rd}`$. This operation preserves cost by (11), and its l-th power on these configurations is the identity. The resulting minimizer is invariant and gives a configuration of the shorter period. This proves consistency of (18).

For fixed d take minimizers z,w of windings $`a-1,a+1`$, respectively, with the sign of a as in (18). Translate w by a common power of T to achieve $`z_0\le w_0\le T z_0`$. This is possible by the endpoint limits in §2. At the last index $`rd`$ their order has reversed. Sort the two finite strings. The lower one goes from $`z_0`$ to $`T^{-a-1} w_0`$; append the upper one translated by $`T^{-a-1}`$. It ends at $`T^{-2a}z_0`$. The cost of this admissible double string is at most the sum of the two original costs. Hence (18) is convex on every rational grid, by consistency. It extends uniquely and continuously to a convex function on $`\mathbb R`$. In detail, convexity bounds values from above locally using integer ends and we have the uniform lower bound zero, so secant slopes are bounded on each compact interval by using two more integer ends.

For all x one has

```math
                    c e^{-x/\sigma}\le\mathcal B(x)
                                     \le C e^{-x/\sigma}.            \tag{20}
```

For rational x round $`x/(\sigma\ell_i)`$ over the $`rd`$ sites keeping the total a, to get the upper bound. For the lower bound use the positive lower bound on the coefficients on representatives, then weighted Jensen on $`e^{-\ell_i n_i}`$ with weights $`1/(d\sigma\ell_i)`$. This proves (20) by continuity, and strict decrease follows from positivity, decay at $`+\infty`$ and convexity. Also $`\log\mathcal B`$ is globally Lipschitz, by bounding left derivatives via the preceding unit interval and (20).

**From fixed turns to all real u.** For $`u=m/(Nq)`$, (15) and (19) give $`f(u)/(q u)\sim\mathcal B(X)`$ since $`Nq\cdot qu=mq`$. For fixed m this is an arithmetic grid in X of mesh $`1/(mq)`$. Both quantities are decreasing in X, for the first by convexity of $`\beta`$. Thus at every sufficiently large X the error in their log ratio has limsup in absolute value at most $`C/(mq)`$, with C independent of m, by the log Lipschitz estimate. Now let m increase. This step does not need a uniform shadowing estimate with increasing turn count.

**The continuous torus factor.** For each real vector t of length r let $`\mathcal B_t`$ be the action (18) with terms multiplied by $`e^{\ell_i t_{i\bmod r}}`$. Everything in the convexity and repetition argument still holds. The logarithmic change from changing t is bounded uniformly by $`\max_i\ell_i|\Delta t_i|`$, so the family is jointly continuous. Define

```math
                      H(t)=\mathcal B_t\left(\sum_j t_j\right).
```

For every integer vector k the change $`t\mapsto t+k`$ can be absorbed into the integer counts by adding $`k_j`$ to each $`n_i`$ of type j and increasing the argument by $`\sum k_j`$. This proves periodicity first for rational arguments of $`\mathcal B_t`$, then for all arguments. On the line in (2) every term receives the same multiplier $`e^{x/\sigma}`$, proving that equation.

The logarithmic limit first determines $`\sigma`$ by (20) or [W]. If two functions of the stated form agree to relative $`o(1)`$ at $`+\infty`$, their normalized factors differ by $`o(1)`$ there. There are arbitrarily large positive translations tending to the identity simultaneously on both tori: take a convergent subsequence of positive integer translates of the joint origin and differences with gaps tending to infinity. Applying these translations at any fixed x proves equality everywhere. This completes Theorem 1. $`\square`$

### 6. Slopes, resonances and a test for a constant prefactor

Suppose there is just one connector modulo T in every gap, choosing one representative $`z_j^0`$ per type. Put

```math
                   K_j=C_j(z_{j-1}^0)U_j(z_j^0)
```

with cyclic indices. Formula (18) becomes the discrete allocation among d copies of each type with integer budget a and costs $`K_j e^{-\ell_j n}`$. For any allocation, averaging within types and using convexity gives the lower bound in (3). Conversely take a real minimizing allocation for $`x=a/d`$ in (3); existence follows since unbounded allocations force a coordinate to tend to $`-\infty`$ along a subsequence. Fix the unit box containing that allocation. The cost is linear there, so we can choose a minimizer with at most one noninteger entry, by moving two such entries oppositely until one reaches the boundary. The remaining entry is then a multiple of $`1/d`$. Using floor and ceiling in the appropriate number of copies gives equality. This proves (3) on rational x and, by continuity, everywhere. The real minimum is continuous by convexity and finiteness.

For explicit accounting define the marginal savings $`d_{j,n}=K_j(1-e^{-\ell_j})e^{-\ell_j n}`$ for raising the count of type j from n to $`n+1`$. A threshold $`s>0`$ selects all savings $`>s`$ and rejects all $`<s`$: put the count at the dividing integer for each j, allowing the tied unit intervals to be used fractionally. These allocations are optimal at their respective totals because they minimize $`K_j L_{\ell_j}(y)+sy`$ separately. As s decreases from infinity to zero, the totals increase from $`-\infty`$ to $`+\infty`$, by one unit per marginal including repetitions, with only finitely many switches in each compact subinterval of positive s. Thus $`\mathcal B`$ is linear on integer cells and (4) holds, counting repeated equal savings on successive unit intervals.

To recover the periods in the incommensurate case let $`\Xi`$ be the multiset in (4), and $`c_j=-\log(K_j(1-e^{-\ell_j}))`$. From this multiset form, for real $`\xi`$,

```math
 \lim_{R\to\infty}\frac1{2R}
    \sum_{\substack{w\in\Xi\\|w|\le R}} e^{2\pi i\xi w}
             =\sum_{j:\ell_j\xi\in\mathbb Z}
                              \frac{e^{2\pi i\xi c_j}}{\ell_j}.      \tag{21}
```

This is a finite sum of geometric-series limits. If the ratios of distinct exponents are irrational, each positive frequency on the right comes from at most one progression. Group the positive frequencies with nonzero limit by rational ratios. The number of classes is r; the least member of each class is $`1/\ell_j`$ and its phase recovers $`c_j\bmod\ell_j`$. This proves Theorem 2. Resonant unions of progressions need not have a unique decomposition in the abstract, so we do not infer a general uniqueness statement from this argument.

For example, the two equirate cases in [W, §8] with exponents $`(2l,2l)`$ and $`(3l,3l/2)`$ become distinguishable under unique connection, irrespective of the offsets. At frequency $`1/(3l)`$ the second multiset has a nonzero limit in (21) and the first has zero. By §7 the two examples can be perturbed to satisfy the condition while preserving the maximizing polygons and their exponents.

**When r is one, without assuming unique connection**, set $`K=\min_{z\in\mathcal Z_0} C_0(z)U_0(z)`$; the product is unchanged by T. Write

```math
 \mathcal D=\left\{\frac{\log U_0(z)}{\ell_0}\bmod1:
                    C_0(z)U_0(z)=K\right\}\subset\mathbb R/\mathbb Z.
```

This is a nonempty compact set. We have

```math
                  K e^{-\ell_0 x}\le\mathcal B(x)\le K L_{\ell_0}(x).
                                                                         \tag{22}
```

The upper bound uses one minimizing representative and its shifts. For the lower bound take the geometric mean in (18): the products $`C_0(z_{i-1})U_0(z_{i-1})`$ are at least K and the successive U ratios telescope. For rational x equality on the left requires, and is implied by, $`\mathcal D`$ containing a whole orbit of translation by x on the circle. Indeed all the same-site products must be K and each successive U ratio must be $`e^{-\ell_0 x}`$; conversely use shifts to realize those ratios, closing the string by $`T^{-a}`$. Consequently $`e^{\ell_0 x}\mathcal B(x)`$ is constant if and only if $`\mathcal D`$ is the whole circle. Necessity uses the equalities at $`x=1/d`$ for arbitrarily large d and closedness, and sufficiency uses all rationals. In particular finitely many connections modulo T never give a constant prefactor as a function of real x.

### 7. Perturbations and uniqueness

In this section the curvature is positive, to allow arbitrary small $`C^s`$ changes with $`s\ge3`$. We give details because a unique maximizing orbit by itself is not being used as a substitute for unique connection.

**Selecting connections while keeping the maximizing data.** Choose a connector in each of the r base gaps. Include all their time and integer spatial shifts, and the maximizing orbits. Let K on the parameter circle consist of the sites thus obtained. It is closed: each chosen path has only its limiting periodic sites as possible accumulations. Use a smooth nonnegative periodic function $`\psi`$ with zero set K and with all derivatives zero there. For example sum nonnegative bumps supported on a countable collection of closed subintervals of the complement whose interiors cover the complement, with positive coefficients decreasing so that the series converges in every $`C^j`$ norm. With the origin in the interior replace

```math
                         \gamma(x)\ \text{by}\
                          (1-t\psi(x))\gamma(x)
```

for arbitrarily small positive t. All maximizing polygons remain and there are no new ones, by the radial argument of [W, §8]: near the compact set of maximizers the perimeter derivative with respect to an outward radial motion of any vertex is uniformly positive, while away from a neighborhood there is a fixed gap. Positions, first and second derivatives at the maximizing vertices are unchanged. Thus the return multipliers are unchanged as well.

For any connector of the changed table, all its steps stay uniformly interior as $`t\to0`$, by §2: the q-step displacement bounds use the same fixed gaps. The finite-length compactness argument applies uniformly as the table varies, since neighboring minima have minimizing limits. At each vertex of a changed connector the derivative of the sum of the two adjacent lengths in the outward radial direction $`\gamma(x)`$ is bounded below by a fixed positive constant. Indeed reflection makes the gradient outward normal; both unit vectors from the neighboring vertices toward that vertex have strictly positive outward normal component by strict convexity, uniformly so on the compact step range. The radial vector has uniformly positive outward projection. The same lower bound, after a fixed reduction, holds on the whole segment of parametrizations back to the original one at these fixed parameter values, by uniform continuity.

For each gap compare using the **raw** sum of q-block costs minus e, dropping the integral in (7). It differs from the nonnegative sum by a fixed finite constant $`\int_{a_i}^{a_{i+1}}g`$ depending on the table and the gap but not on the competitor. Evaluate both tables on a changed connector z in the same parameters. The old path is an admissible competitor since the periodic endpoints are unchanged. On a finite interval of blocks the new raw sum minus the old one is at least

```math
                     c t\sum_{\rm interior}\psi(z_j)
                        -C t\sum_{\rm ends}\psi(z_j)
```

by integrating the derivatives just established; e has not changed. The end term vanishes in the limit. The new raw sum is finite and the old one bounded below by the integral just noted, so this comparison also gives finiteness of the old sum. The chosen old connector for that gap has unchanged raw cost as a trial on the new table. Hence the new minimum equals the old one and every new connector is an old minimizing connector with sites in K.

In any given gap all the members of K strictly in that gap come from just the selected connector there and its T-translates: shifting time advances $`rp`$ indices, and returning to the same gap modulo one requires a multiple of q steps. This also holds for sites reached at intermediate times by taking the corresponding time shift. By strict order no two distinct connectors in that gap can agree at the zeroth site. Thus the perturbed table satisfies unique connection.

**Varying the ratios.** Before the preceding selection one can change each $`\ell_j`$ independently by a small one-sided interval while preserving all maximizing polygons. Use an inward nonnegative radial perturbation supported near one phase per orbit, vanishing quadratically there, with distinct disjoint supports avoiding every other maximizing site. The same radial argument keeps exactly the old maximizers. At the chosen phase as pinned site, the q-block action Hessian changes only in the two pure endpoint entries: the first derivatives of the parametrization are fixed and no interior phase is touched. The sum of these increments is strictly positive and linear in the amplitude, by the positive radial perimeter derivative, and the mixed derivative is unchanged. This follows also by eliminating the interior Hessian by a Schur complement, whose correction matrix is unchanged. By (6) this permits the stated variation. Avoid the countably many rational exponent ratios and then select the connectors without further multiplier change.

**Residual assertion.** For a fixed $`p/q`$ let $`\mathcal U`$ be the open dense locus of a single hyperbolic maximizing orbit from [W, §8]. Its phases vary continuously locally, by nondegeneracy and compactness. On $`\mathcal U`$ the normalized connector sets of §2 have closed graph and locally precompact union in the topology of coordinatewise convergence, using a local continuous labeling of the phases and lifts. Here is a verification.

Along convergent tables the block functions h converge uniformly, by the common step constraints. The diagonal momenta g converge almost everywhere and their integrals between varying bounded ends converge. Indeed the limiting diagonal pinned path is unique except at countably many starts: two choices have different first interior sites by reflection, and the open intervals between these first sites are disjoint for distinct starts by the fixed-end ordering in [W, §2]. At a unique choice compactness gives convergence, and all momenta are uniformly bounded. Thus J converges uniformly on compact feasible sets. The connector minimum $`c_i`$ is upper semicontinuous: use the finite endpoint description after (7), adding one block at each end to pass between old and new phases at vanishing cost. For a converging sequence of normalized connectors the limit has cost no greater than the lower limit of the costs by finite windows in (7). Its midpoint and monotonicity properties persist, so the endpoint argument of §2 gives a connector and the required closed graph. Local precompactness follows from the periodic bounds at each fixed index.

On the compact normalized set in each gap take the maximum over pairs $`z,z'`$ of

```math
             \min_{k=-1,0,1}\operatorname{dist}(z,T^k z')
```

for a product metric invariant under simultaneous integer spatial translation, for instance the sum of $`2^{-|t|}\min(1,|z_t-z'_t|)`$ over $`t\in\mathbb Z`$. Take the maximum over the q gaps. This number is upper semicontinuous by the preceding paragraph and independent of cyclic relabeling. It vanishes exactly under unique connection, since two representatives of one T-orbit normalized across the same midpoint differ by at most one block. Its sublevels with strict positive thresholds are open and dense in $`\mathcal U`$, by the first perturbation above. Intersect for thresholds tending to zero and all the countably many reduced rationals. This proves Theorem 3. $`\square`$

The arguments concern maximizing marked lengths and action-minimizing connections. They give no information about a prescribed nonmaximizing orbit merely from its rotation number.
