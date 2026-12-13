# A sharp remainder at every phase
## Primitive weird pairs, two approximation exponents and logarithmic Hausdorff measure

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　固定 $x$，沿整数上限 $\lfloor8^Jx/2\rfloor$ 数指定距离带中的两奇素原始怪数。计数有一套自然的倒对数系数。它们几乎处处对到任意阶，但对一类稠密相位，连第一阶都不能用。以下给出每个相位、每个正实阶的精确判据：把上下误差分开，两侧余项的全部聚点由两个逼近常数决定。这一现象来自整数上限几乎撞上一条分支的中心，不是素数估计产生的误差。

### 1. The remainder law

Count primitive weird numbers
$$
 2^kpq\le N,\quad k\ge1,\quad p<q\text{ odd primes},\qquad
 M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta,\quad M=2^{k+1}-1.
$$
Weird means that the proper divisors have sum greater than the integer but no subset sums to it; primitive excludes any proper weird divisor. Denote the count by $W(N)$. As in [A dense staircase][S], fix the band
$$
                     2/3-\eta<\alpha<\beta<32/45
$$
with the absolute $\eta$ there, and let $d_0=\beta-\alpha$. Throughout $2<x<16$ is fixed, and
$$
 \begin{gathered}
 N_J=\lfloor8^Jx/2\rfloor,\qquad
 V_J(x)=\frac{(\log N_J)W(N_J)}{d_0 N_J^{1/3}},\\
 D=\log 2,\qquad L=JD,\qquad s=\tfrac13\log(x/2).
 \end{gathered}
$$
Unless the base is specified logs are natural. The centres and weights are
$$
  c_{ih}=8^{-h}\lambda_i,\qquad
   \lambda_i=i+2+1/i,\qquad
   w_1=1/2,\quad w_i=\frac{2}{i(i+1)}\ (i\ge2),
   \qquad h\ge0,\ i\ge1 .
$$
The centres are all distinct by [S, §4][S]. For each sign take the nearest centre at level h **strictly** on that side, and write
$$
 E_h^\pm(x)=\max\left(\{0\}\cup
       \{\log_2(1/|c_{ih}-x|):\ \pm(c_{ih}-x)>0\}\right).
$$
Thus a positive sign means the centre is above x. For $A>0$ put
$$
 \begin{gathered}
  B_A^\pm(x)=\limsup_{h\to\infty}2^{-7h}(E_h^\pm(x))^A,\\
  g(r)=\min\left(1,\frac{(\beta-1+1/r)_+}{d_0}\right)
                    \quad(r>0),\qquad g(0)=1,\\
  C_A(x)=\frac{3e^{-s}}{2x^2}\max_{r\ge0} r^A g(r).
 \end{gathered}                                                      \tag{1}
$$
This last constant is positive and finite. All cluster sets below are in the extended real line.

**Theorem 1.** There are explicit coefficients $a_n(x)$, given in §2. For every real $A>0$ the cluster set of
$$
 J^A\left[V_J(x)-
        (1+s/L)\sum_{0\le n\le A} a_n(x)L^{-n}\right]                 \tag{2}
$$
is exactly
$$
                  [-C_A(x)B_A^-(x),\ C_A(x)B_A^+(x)].                \tag{3}
$$
For every x the full expansion holds on one subsequence simultaneously to every fixed order. Thus no other coefficients could give an expansion along all J to any specified order. For rational x it holds along all J, including the special cases where x itself is a centre.

For an individual direction, the endpoint in (3) is zero below the threshold
$$
       A_\pm=\frac{7}{\limsup_h h^{-1}\log_2(1+E_h^\pm(x))}
$$
and infinite in magnitude above it, using the usual conventions for zero and infinity. This follows immediately from (1). At a finite positive threshold the exact limsup in (1) is needed.

**Theorem 2.** Fix $A>0$. In every open subinterval of $(2,16)$ and for each sign separately, the set where $B_A^\pm=\infty$ has infinite Hausdorff measure for the gauge
$$
                     f_\sigma(r)=(\log_2(1/r))^{-\sigma},
                      \qquad \sigma=3A/7.                            \tag{4}
$$
For every larger $\sigma$ even the set where $B_A^\pm>0$ has zero such measure. In particular almost every x has the full expansion; yet a dense $G_\delta$ set of Hausdorff dimension zero has both endpoints infinite in magnitude for **every** $A>0$. Finally for each fixed A and any prescribed $b_-,b_+\in[0,\infty]$ there are irrational x in every such subinterval for which $B_A^\pm=b_\pm$.

### 2. The formal coefficients and a centre correction

Use the definitions of [Factorial expansions][F], with a modification at exact equality. Put
$$
 \begin{gathered}
 A_i=\log(1+1/i),\qquad B_i=\log(i+1),\\
 R_{ih}(u)=
 \frac{1-hDu}{(1+(A_i-hD)u)(1+(B_i-hD)u)},\\
 a_n(x)=\frac32 e^{-s}\sum_{h\ge0}2^{-h}
           \sum_{i\ge1} w_i[u^n]\big(R_{ih}(u)T_{ih}(u)\big).
 \end{gathered}                                                      \tag{5}
$$
For $c_{ih}<x$ use $T_{ih}=1$, for $c_{ih}>x$ use 0. At equality use $1/2$ for $i\ge2$. The only other possibility is $x=4,\ i=1,\ h=0$. For this term set
$$
 T_{10}(u)=\frac{(\min(\beta,2/3)-\alpha)_+}{d_0}
            +\frac{\mathcal K(\beta)-\mathcal K(\alpha)}{d_0}u,
$$
where
$$
 \mathcal K(v)=
 \begin{cases}
  0,&v<2/3,\\
  (-2/16+1/(2\cdot16^2))/3,&v=2/3,\\
  (\log16-3/2)/3,&v>2/3 .
 \end{cases}                                                        \tag{6}
$$
Absolute convergence follows from the polynomial bound in $1+h+\log(i+1)$ on each fixed Taylor coefficient and the summable weights with all such moments.

We recall the precision of the arithmetic input. For any positive integer K, the argument of [F, §2][F] keeps
$$
 h\le H=\lceil(K+5)\log_2 L\rceil,\qquad i\le I=L^{K+6}.
$$
After normalization the tails cost $O_K(L^{-K})$. By [S, (4)–(5)][S] and [F, (5)][F] the retained contribution before Taylor expansion is
$$
 \frac32 e^{-s}(1+s/L)
       \sum_{h\le H,\ i\le I}2^{-h}w_i R_{ih}(1/L)\,t_{ih,J}
                         +O_K(L^{-K}),                              \tag{7}
$$
where $0\le t_{ih,J}\le1$ is the fraction of the full branch included by the shell integrals at cutoff $N_J$. The smooth prefactors may be evaluated at x rather than $2N_J/8^J$ by exponential accuracy. The cutoff inside $t_{ih,J}$ is not rounded this way. For every retained branch outside $|x-c_{ih}|\le2^{-J/10}$ the fraction is the corresponding indicator. There is at most one retained centre within this distance: distinct centres have rational denominators at most $I8^H$.

Here are the fractions at exact equality, including the second-order turn. Write $M=2^{J-h}-1$. The argument of the cutoff functions in [S, (4)][S] is
$$
 \xi_i=\frac{N_J}{2^{J-h-1}}-\lambda_i M^2-(i+1)M
      =(x-c_{ih})8^h(M+1)^2+O((i+1)M).                             \tag{8}
$$
If $i\ge2$ and $x=c_{ih}$, precisely the negative sign is included for large J, since the two cutoff functions after division by $MU$ in a shell of radius U are $\pm(i-1)R/(iU)$, $U\le R\le2U$. Thus the fraction is $1/2$. If $x=4$ the single sign is positive, and the triangular area fraction at distance R is
$$
 \left(1-\frac{R^3}{16M^2}\right)_+^2
$$
up to an error smaller than a negative power of M, uniformly on the band. Indeed the shell variable w in the unit triangle of [S] must exceed $R^3/(16M^2)-\xi_1R/(4M^2)$, and the latter correction has size $O(M^{\beta-1})$. The area fraction is Lipschitz after clipping at both ends. Integrating in $dR/R$ and substituting $v=R^3/(16M^2)$ gives
$$
 \int_{M^\alpha}^{M^\beta}\left(1-\frac{R^3}{16M^2}\right)_+^2
             \frac{dR}R
 =(\min(\beta,2/3)-\alpha)_+\log M
      +\mathcal K(\beta)-\mathcal K(\alpha)+O(M^{-\delta})
$$
for some $\delta>0$ depending on the band. On $v\le1$ the primitive is $(\log v-2v+v^2/2)/3$. Division by $d_0\log M$ proves (6), with $\log M$ replaced by L at exponentially small cost.

Consequently (7) differs from its formal truncation through $n<K$ in (5) by $O_K(L^{-K})$, except possibly for a **single** nonequal centre within $2^{-J/10}$. In that case add the actual minus formal term
$$
 \frac32 e^{-s}(1+s/L)2^{-h}w_i R_{ih}(1/L)
                     \left(t_{ih,J}-1_{\{c_{ih}<x\}}\right).         \tag{9}
$$
The Taylor errors here and in extending the coefficients back to the full range are exactly those estimated in [F, §2][F]. This deduction uses absolute errors and no relative count estimate at a small jump.

### 3. A resolved transition on the log scale

On any sequence on which (9) is needed, $h\to\infty$: bounded h would give only finitely many centres near x, none equal to x in (9). Thus $i\sim8^h x$. Write $E=\log_2(1/|c_{ih}-x|)\ge J/10$ and pass to a subsequence with $J/E\to r\in[0,10]$ and fixed sign of $c_{ih}-x$. Spacing within the layer is at least $8^{-h}/2$, so $E=E_h^\pm(x)$ for this sign. We claim
$$
             t_{ih,J}-1_{\{c_{ih}<x\}}\ \longrightarrow\
                         \pm\tfrac12 g(r).                          \tag{10}
$$
Indeed in the shell integrals use $\nu=\log R/\log M$, uniformly distributed over $[\alpha,\beta]$. For each of the two signs the test compares $\xi_i$ with $\pm(1-1/i)MR$. The error in (8) divided by $MR$ tends uniformly to zero. The absolute main term in (8) divided by $MR$ is
$$
                2^{-E+(1-\nu)J+O(h+1)} .
$$
When $1-\nu>1/r$ the formal indicator wins, and when $1-\nu<1/r$ just one sign wins. For $r=0$ the latter alternative holds throughout. The equality case has measure zero; bounded convergence gives (10).

The remaining factor in (9) is
$$
                  \left(\frac{3 e^{-s}}{x^2}+o(1)\right)2^{-7h},      \tag{11}
$$
since $w_i\sim2/i^2$ and $h,\log i=O_K(\log J)$. The power seven has two sources: the branch number grows by eight and its weight is inverse square, while each earlier layer loses another factor of two.

### 4. All cluster points

Take $K=\lfloor A\rfloor+1$ in §2. For any direction in which $B_A^\pm$ is finite, (9)–(11) bound the corresponding endpoint by (1) after multiplication by $J^A$: use
$$
               J^A2^{-7h}=(J/E)^A E^A2^{-7h}.
$$
For an infinite endpoint there is nothing to bound. A branch with the opposite sign cannot enlarge a one-sided bound, since the difference in (9) has the specified sign and the prefactor is positive for large J.

There is always a common subsequence giving zero at every order. For rational x every distinct centre with $h\le(\log J)^2$ and $c_{ih}$ near x is separated from x by at least a constant times $8^{-2h}$, so all large J work. For irrational x there are infinitely many J having no centre within $2^{-J/10}$ at $h\le(\log J)^2$. Otherwise for consecutive large J the two offending centres have denominators at most $\exp(O((\log J)^2))$, hence must coincide by rational separation. This would make x their fixed rational value. On the resulting common subsequence every fixed K is eventually covered by the absence condition. This proves the expansion and uniqueness statements of Theorem 1.

Now suppose $0<B_A^\pm<\infty$. Take levels along which $2^{-7h} E^A\to B_A^\pm$, with $E=E_h^\pm$ and its realizing centre. For any fixed $0<r\le1/(1-\beta)<10$ take J nearest to $rE$. The centre is within $2^{-J/10}$ and is retained, since
$$
 h=(A/7)\log_2 J+O(1),\qquad i=O(J^{3A/7}).
$$
Hence (9)–(11) give precisely the limits
$$
             \pm\frac{3e^{-s}}{2x^2}\,B_A^\pm\, r^Ag(r).
$$
Continuity gives the entire segment. For $B_A^\pm=\infty$ take levels where the defining terms tend to infinity. For any fixed $c>0$, taking J nearest to $c\,2^{7h/A}$ again retains the centre and now $J/E\to0$. The resulting limit is $\pm3e^{-s}c^A/(2x^2)$. Closedness in the extended real line gives the infinite endpoint as well. This proves (3). $\square$

### 5. How many exceptional phases?

There are $O(8^h)$ relevant centres at level h, in any fixed enlargement of $[2,16]$. If $B_A^\pm>0$, then for some fixed integer $m\ge1$ infinitely many of the radii
$$
                        2^{-2^{7h/A}/m}
$$
give hits. Summing their costs in (4) proves the upper assertion for $\sigma>3A/7$, since the bound is geometric for each m. All these exceptional sets have ordinary Hausdorff dimension zero.

For the lower assertion set $\sigma=3A/7$, $b=1/(2\sigma)$ and $\rho_h=2^{-h^b 2^{7h/A}}$. Use balls of radius $\rho_h/4$ centred at
$$
                         c_{ih}\mp \rho_h/2
$$
for the respective sign. Infinitely many hits force $B_A^\pm=\infty$. Their enlargements to radii $f_\sigma(\rho_h/4)\sim h^{-1/2}8^{-h}$ have full Lebesgue limsup measure in $(2,16)$. To see this, take $h=j^2$ only. The centres differ from the complete local lattice $(i+2)8^{-h}$ by $O(8^{-2h})$. Require the next $\lceil\log_8(4j)\rceil$ octal digits of x after the first h fractional digits to be zero. This places x within $8^{-h}/(4j)$ of that lattice, hence gives an enlarged hit for large j. The digit blocks are eventually disjoint, and their probabilities sum to infinity, proving the assertion by independence.

Apply the [Beresnevich–Velani mass transference principle, Theorem 2][BV]. The gauge in (4) near zero has $f_\sigma(r)/r$ decreasing and can be extended beyond a small fixed radius by a linear function through zero with the matching slope from the origin. For the whole-line formulation supplement the balls by finite covers at stage n of the part of $[-n,n]$ at distance at least $1/n$ from $[2,16]$, with original radii at most $1/(3n)$ and centres outside at this distance. These give no original hits inside and ensure the full-measure hypothesis. Thus the original limsup has infinite measure in gauge (4) on every open subinterval, as asserted.

For either sign the condition $B_A^\pm=\infty$ is a dense $G_\delta$ by the open strict one-sided tests at arbitrarily late levels. Intersect these sets for both signs and $A=1,1/2,1/3,\ldots$. The conclusion then holds simultaneously for every $A>0$. On the other hand, taking a countable union of the zero-dimensional positive-limsup sets at positive integral orders proves the almost-everywhere assertion.

### 6. Independent prescription on the two sides

Fix $A>0$ and $b_\pm\in[0,\infty]$. We construct a sequence of centres $c_j=c_{i_j,h_j}$, starting at a sufficiently high level inside any given open subinterval. Alternate signs $\sigma_j\in\{+1,-1\}$. With $h=h_j$ choose a positive integer $T_j$ nearest to
$$
 2^{7h/A}
 \begin{cases}
    b_{\sigma_j}^{1/A},&0<b_{\sigma_j}<\infty,\\
    1/h,& b_{\sigma_j}=0,\\
    h,& b_{\sigma_j}=\infty .
 \end{cases}
$$
Choose $h_{j+1}=T_j^2$ and take $c_{j+1}$ at that level within $O(8^{-h_{j+1}})$ of $c_j-\sigma_j 2^{-T_j}$, possible by the spacing. The limit x stays inside the prescribed interval and satisfies
$$
                    c_j-x=\sigma_j 2^{-T_j}(1+o(1)).
$$
It is irrational by the rational lower bound of §4. On each selected level the opposite direction has $E_h^{-\sigma_j}=O(h)$ by spacing.

To exclude unintended hits, any two distinct relevant centres at levels $h,h'$ are separated by at least $c\,2^{-6(h+h')}$ for an absolute $c>0$, by their rational denominators. For $h_j<h<h_{j+1}$ compare first with $c_j$ if $h\le T_j/12$; this makes both $E_h^\pm$ at most $O(h)$ since $h_j=o(T_j)$. Otherwise compare with $c_{j+1}$ to get $E_h^\pm=O(h_{j+1}+h)=O(h^2)$. These bounds contribute zero to both limsups. The selected levels give exactly the two prescribed values, proving Theorem 2. $\square$

[S]: a-dense-staircase-for-primitive-weird-pairs.md
[F]: factorial-expansions-at-the-two-extremes.md
[BV]: https://arxiv.org/pdf/math/0412141#page=7
