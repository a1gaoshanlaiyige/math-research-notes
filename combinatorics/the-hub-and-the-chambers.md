# The hub and the chambers

## A conditional description of one-sided triangles on a projective plane

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 在射影平面三角剖分里看见很多单侧三角形，它们是散开的，还是挤在一起？给定面数 $`2m`$ 和单侧三角形数 $`j`$，只要 $`j`$ 趋于无穷但不超过 $`m`$，除去指数小的概率，它们就全经过同一个顶点。沿这个顶点剪开，整张图几乎可以由独立拼片在总面积约束下重建。这个点在 $`j`$ 仅为对数级时就有机会夺走最大度；在临界权重下，它的度约为 $`7m/17`$。然而一旦 $`j>m`$，这种共同顶点反而在组合上不可能存在。

## 1. A conditional law

Take uniform flag-rooted simplicial triangulations of the projective plane, with $`2m`$ faces. Forgetting the flag gives weights $`1/|\operatorname{Aut}|`$ on isomorphism types, up to normalization. Each simple one-sided circuit of length three is counted once. Denote their number by $`A`$. Work conditionally on $`A=j`$, and call a vertex common to all $`j`$ triangles a **hub** when $`j\ge1`$.

For the sampling rule, a chamber is a triangulated disc with two distinguished distinct rim edges, initial and final. Its boundary order is specified: start with the initial edge directed from the lower to the upper rail, proceed along the upper rail, then over the final edge to the lower rail and back. The rails have respective lengths $`b_1,b_2`$ in edges. Either may have length zero; its single vertex then remains on that rail. The chamber has no chord joining the two rails. The total advance is $`D=b_1+b_2\ge1`$; with $`k`$ interior vertices the size is $`\xi=D+k`$. All ordered disc types are counted once, without an automorphism divisor, since their orders remove the symmetries.

Use the series and parameters

```math
 \begin{gathered}
 z=\frac v{(1+v)^4},\quad v(0)=0,\quad y=(1-v)(1+v)^2,\quad
 P(z)=1-\frac{zy}{y-1},\qquad \rho=27/256,\\
 P(\rho)=13/40,\qquad
 \mu=\frac{459}{130},\qquad
 a=\frac{3}{4\sqrt\pi}\frac{486}{65}\sqrt{\frac32}.
 \end{gathered}                                                       \tag{1}
```

The law $`\mathbb P_\zeta`$ assigns each chamber probability $`\zeta^\xi/P(\zeta)`$, $`0<\zeta\le\rho`$. At zero use the continuous limit, uniform on the two triangles of size one.

Here is the sampler. Take $`j`$ independent chambers with law $`\mathbb P_\rho`$, **condition** on the sum of their sizes being $`m`$, and glue them in order along the end edges preserving upper and lower, except that the end of the last joins the beginning of the first with a twist, interchanging the rails. Cone the resulting rim from one new vertex. Keep the first oriented seam with the choice of its forward side. The probability on lists is uniform for fixed $`j,m`$; any $`0<\zeta\le\rho`$ gives the same conditional law. If the construction is defective it can return a failure symbol.

**Theorem 1.** There are absolute constants $`c_1,C_1>0`$ such that, for every sufficiently large $`j`$ and **every** $`m\ge j`$:

* The event $`A=j`$ is possible. Conditionally on it, all the one-sided triangles go through a unique common vertex except with probability at most $`C_1e^{-c_1j}`$.
* Given uniqueness, choose uniformly one of the $`j`$ opposite edges, one of its orientations and one of its sides. On failure of uniqueness record a failure. The law of this decorated map, with its original flag forgotten, is within $`C_1e^{-c_1j}`$ in total variation of the sampler. The sampler fails with at most this probability. A fresh uniform flag can be supplied in either law.
* Writing $`Z_{m,j}`$ for the inverse-automorphism mass on $`A=j`$,

```math
                Z_{m,j}=\frac{[z^m]P(z)^j}{4j}
                                     (1+O(e^{-c_1j})).               \tag{2}
```

* Every vertex other than the hub has degree $`O(\log m)`$ with probability tending to one, as $`j\to\infty`$. If instead $`j>m`$, a common vertex is impossible, deterministically.

The last distinction matters: for $`m\ge8`$ the maximum is $`m+3`$, not $`m`$. We use [The projective triangle polynomial](the-projective-triangle-polynomial.md), abbreviated [P], and [Two windows before the triangle jump](two-windows-before-the-triangle-jump.md), abbreviated [W]. A leading generating function by itself need not count a geometrically identifiable class. We will construct an injection of good lists and prove the matching upper bound, including at the ends of the whole range $`j\le m`$.

### The size of the hub

Use one chamber to define

```math
 \begin{split}
 \mu_\zeta&=\mathbb E_\zeta\xi,\qquad
       \eta_\zeta=\mathbb E_\zeta D,\\
 V_\zeta&=\operatorname{Var}_\zeta D-
       \frac{\operatorname{Cov}_\zeta(D,\xi)^2}
                         {\operatorname{Var}_\zeta\xi}
                 \qquad(0<\zeta<\rho).
 \end{split}
```

At $`\rho`$ set $`V_\rho=\operatorname{Var}_\rho D`$. We will see that

```math
 \mu_\rho=\mu,\qquad \eta_\rho=189/130,\qquad
         V_\rho=5724/4225,\qquad \eta_\rho/\mu=7/17.                 \tag{3}
```

Let $`B`$ denote the degree of the unique hub, set to zero when there is none. In the following limits $`j\to\infty,\ j\le m`$, and normal approximations are rounded to the nearest integer.

**Theorem 2.** If $`m-j\to\infty`$, choose $`\zeta=\rho`$ for $`m\ge\mu j`$, and otherwise take the solution of $`\mu_\zeta=m/j`$ in $`(0,\rho)`$. Then

```math
             B\ \text{is within } o(1) \text{ in total variation of }
                     \mathcal N(j\eta_\zeta,j V_\zeta).              \tag{4}
```

If $`m-j`$ stays bounded, $`B-j`$ is within $`o(1)`$ of $`\operatorname{Bin}(m-j,1/2)`$. In either case $`B`$ is the unique maximum degree with high probability whenever $`j/\log m\to\infty`$.

Under the unconditioned map law reweighted by $`u_*^A,\ u_*=40/13`$, the unique hub exists with high probability and

```math
             B/m\ \longrightarrow\ 7/17
                     \qquad\text{in probability}.                 \tag{5}
```

More precisely, put $`\tau=(486/65)\sqrt{3/2}`$, and let $`S`$ have characteristic function $`\exp(\tau(-it)^{3/2})`$ with the principal power. Then

```math
 \left(\frac{A-m/\mu}{m^{2/3}},
                \frac{B-\eta_\rho A}{\sqrt{m V_\rho/\mu}}\right)
       \ \Longrightarrow\ (-\mu^{-5/3}S,\ \mathcal N(0,1))             \tag{6}
```

with independent coordinates. In the last real-weight window of [W, Theorem 3], $`u=\lambda(2^m/(2m))^{1/3}`$, fixed $`\lambda>0`$, the probability of a unique hub tends to $`1/(1+\lambda^3)`$; on that event it is adjacent to all the other vertices with conditional probability tending to one.

### The logarithmic contest

Write

```math
 \begin{gathered}
 q=3/4,\qquad
 p_i=\frac{8(i-2)}{4i^2-1}\binom{-3/2}{i}(-q)^i\quad(i\ge3),\\
 L_m=\frac{\log m-\tfrac12\log\log m}{\log(4/3)},\qquad
 d_m=\lceil(1-10^{-4})\log_{4/3}m\rceil .
 \end{gathered}
```

**Theorem 3.** Suppose $`j\to\infty,\ j=O(\log m)`$. Other than the hub, let $`Y_i`$ count vertices of degree $`i`$. The joint law

```math
                        (B,(Y_i)_{i\ge d_m})
```

is within $`o(1)`$ in total variation of the independent product of the rounded law in (4) and Poisson laws of means $`mp_i`$ for $`i\ge d_m`$. In particular if

```math
                  \frac{j\eta_\rho-L_m}{\sqrt{j V_\rho}}\to s
                          \in[-\infty,\infty],
```

the probability that the hub is the unique maximum tends to $`\Phi(s)`$, the standard normal distribution function, and its probability of tying for the maximum tends to zero.

## 2. Orders, cuts and what can go wrong

Deleting the open star of a common vertex leaves a Möbius band, with a simple boundary given by its link. A one-sided triangle through this vertex uses exactly one internal edge of the band between rim vertices: its lift in the infinite strip joins the two rails. Indeed closing this edge by way of the removed vertex tests its parity in the fundamental group of the band, reduced modulo two. Boundary edges themselves are excluded.

Lift all these edges at once. The spanning arcs in the strip are linearly ordered by separation, including when two share an endpoint; order there is given by the sectors of the half-disc at that endpoint. This follows by cutting at one spanning arc: the others are disjoint through the interiors, so their endpoints on the two boundary paths are weakly in the same order. A generator of the deck group shifts this order by $`j`$ positions and exchanges the rails. Between consecutive arcs lies a disc with no remaining spanning chord. Two consecutive arcs cannot have both endpoints the same: distinct edges with these endpoints are impossible in a simplicial triangulation, and deck translates sharing the same endpoints would fix a point after at most two steps. Thus the sum of the two rail advances for each disc is at least one. Across a period their total is the link length since the two paths project to a partition of the rim edges. In particular $`j`$ cannot exceed that length, itself at most $`m`$, since the whole plane has $`m+1`$ vertices by Euler's formula. Cutting here and below keeps the distinct corners of every piece, even when they have the same projection.

Conversely, repeat an ordered list of $`j`$ chambers indefinitely, interchanging the upper and lower roles after a period. Shared endpoints persist along a rail until it advances. Call a list good if every block of $`\lfloor j/10\rfloor`$ consecutive chambers of this strip advances on **both** rails. We use this condition only for large $`j`$. It suffices to test one period of starting positions. Each vertex of the infinite strip occurs in a consecutive interval of chambers of length at most $`\lfloor j/10\rfloor+1`$; this includes a boundary endpoint at an advancing step. The infinite strip is simple: ordered gluing adds only fresh vertices except for the shared edge, and the repeated endpoints introduce no further edges between old vertices. Since the occurrence intervals have length less than $`j/4`$, no chamber can meet its own nontrivial translates even at a vertex. Two projected vertices connected by two edges would lift, on matching one endpoint, to two edges at the same vertex whose other endpoints belong to the same orbit. Both these endpoints occur within the first vertex's interval, so must themselves be equal. The same argument applies to faces. The quotient is therefore a simplicial Möbius band, with one simple rim; coning it yields a simplicial plane. The count of faces is

```math
                   \sum_i(2k_i+D_i)+\sum_i D_i=2\sum_i\xi_i .
```

The only one-sided triangles through the new vertex use the $`j`$ seams, by the chord test. Choose four seams spaced as evenly as possible in one period. Their endpoint sets are disjoint by the good condition. In the projective plane any two one-sided simple circles meet, since the complement of either is a disc. A triangular circuit not through the new vertex could not meet all four. Thus all the one-sided triangles have been found, and the common vertex is unique.

For each good list the seam at the start comes with the order of its endpoints and the forward side. This makes the list recoverable from the output; in particular the decorated map has no automorphism, as one of the faces at that seam with its ordered edge is fixed. There are $`4j`$ decorations per uniquely centered map before quotienting by its automorphisms. Consequently the total possible mass of decorated outputs, if all maps had a unique hub, would be $`4j Z_{m,j}`$, while good lists count with weight one. Goodness itself is preserved under the choice of starting position, direction and rail. Thus to prove the first parts of Theorem 1 it suffices to establish (2) and show that the fraction of bad lists at the prescribed size is exponentially small. No claim that every formal list is a valid gluing is needed.

## 3. The joint chamber series

Let $`D_l(z)`$ be the disc series with a specified cyclic boundary of length $`l`$, each internal triangular face weighted by $`\sqrt z`$; include the empty edge $`D_2=1`$. Use [P, §2.1]:

```math
  F(s)=\sum_{l\ge2}D_l(z)z^{(l-2)/2}s^{l-1},\quad
  zs F(s)^2+(1-(1+zy)s)F(s)=s-s^2,\qquad F(1)=y .
```

Then for the chamber series $`\mathcal P(z;s,t)`$ with weights $`z^\xi s^{b_1}t^{b_2}`$,

```math
  \frac1{1-\mathcal P(z;s,t)}
        =\frac{F(s)-F(t)}{s-t},\qquad
  \mathcal P(z;s,s)=1-\frac1{F'(s)},\qquad \mathcal P(z;1,1)=P(z).    \tag{7}
```

Indeed the right side of the first identity sums over choices of a second end edge with the two advances marked, plus one empty chain. Cutting at all chords joining the rails is an ordered chain decomposition with additive advances and sizes. This proves (7), in particular that the sampler gives a probability.

The variables $`s,t`$ can be taken in a fixed complex neighbourhood of 1 uniformly at critical size. Here are details for the coefficient estimates we use. Near $`s=1`$ the implicit derivative in $`F`$ at $`s=1`$ equals $`zy`$, nonzero on the closed $`z`$-disc $`0<|z|\le\rho`$. At $`z=0`$ one can instead use ordinary convergence on a small disc, by $`b_1+b_2\le\xi`$ and (7) at 1 for the chamber series (or $`F(1)=y`$ for the disc series). The divided difference at $`s=t=1`$ is $`1/(1-P)`$ and is nonzero. These facts and compactness give analytic continuation on a common slit neighbourhood as in [W, §2]. At its positive singularity $`v=1/3`$, both $`z`$ and $`y`$ have vanishing first derivative in $`v`$, and the implicit equation there involves only $`z,y`$ besides the marking variable. Thus no square-root term in $`1-z/\rho`$ occurs in the chamber series near $`s=t=1`$. The expansion at the next half-power, by [W, (12)] at $`s=t=1`$, is nonzero there. By the convergent Puiseux expansion and coefficient transfer,

```math
 \begin{split}
  &\mathbb P_\rho(\xi=l)\sim a l^{-5/2},\\
  &\sup_{l\ge1}\mathbb E_\rho[(1+\varepsilon)^D\mid \xi=l]<\infty
                      \quad\text{for some }\varepsilon>0 .          \tag{8}
 \end{split}
```

The second bound follows by dividing the coefficient at $`s=t=1+\varepsilon`$ by the ordinary coefficient; every size is possible by triangulating a triangular chamber with an arbitrary number of interior vertices. The conditional law of $`D`$ here is independent of positive $`\zeta`$. Moreover as $`l\to\infty`$ it converges in total variation to a law with probability generating function near 1 equal to the ratio of the two coefficients at power $`3/2`$ in the singular expansions. Indeed exponential tails give tightness and convergence of the generating functions near 1 identifies every subsequential law.

At $`z=\rho`$ the first three Taylor coefficients of $`F(1+w)-F(1)`$ are $`40/27,14/27,13/27`$, obtained successively from its quadratic equation. Substitution in (7) gives the two constants for $`D`$ in (3). Also $`\mu_\zeta=\zeta P'(\zeta)/P(\zeta)`$ is strictly increasing because its derivative in the log parameter, namely $`\zeta\,d\mu_\zeta/d\zeta`$, is the variance of $`\xi`$, positive for $`0<\zeta<\rho`$. Its limits are 1 and $`\mu`$. The covariance of $`D,\xi`$ stays bounded by (8). In particular $`\eta_\zeta=\eta_\rho+O(\rho-\zeta)`$ near $`\rho`$, and $`V_\zeta\to V_\rho`$ because the variance of $`\xi`$ diverges. The three pairs $`(\xi,D)=(1,1),(2,1),(2,2)`$ have multiplicities two each (triangular chambers without and with an interior point, and quadrilaterals with one stationary rail). Thus all interior covariance matrices are nonsingular and the difference lattice is full. As $`\zeta\downarrow0`$,

```math
   \mu_\zeta=1+2\zeta+O(\zeta^2),\qquad
   \eta_\zeta=1+\zeta+O(\zeta^2),\qquad
   V_\zeta=\zeta/2+O(\zeta^2).                                     \tag{9}
```

## 4. A conditioned-sum lemma

Take $`j`$ independent chambers and write $`S_j=\sum\xi_i,\ T_j=\sum D_i`$. We give the probability details including the two ends of the range to ensure uniformity even for very slowly diverging $`j`$.

**Lemma 4.** Use $`\zeta`$ of Theorem 2, including $`\zeta=0`$ for $`m=j`$. The following bounds hold for all sufficiently large $`j`$:

```math
 \begin{array}{ll}
 \Pr_\rho(S_j=m)\gg m^{-5/2},&m\ge\mu j,\\
 \Pr_\zeta(S_j=m)\gg j^{-2/3},&j\le m\le\mu j .
 \end{array}                                                        \tag{10}
```

Conditionally on $`S_j=m`$, $`T_j`$ obeys precisely the approximations in Theorem 2 for $`B`$.

If $`x=m-\mu j`$ satisfies $`x/j^{2/3}\to\infty`$, the conditional law of the **entire list** is within $`o(1)`$ in total variation of this experiment: choose a uniform index, fill the other $`j-1`$ positions independently at $`\rho`$, and give the last position a uniform chamber of the remaining size (record a failure if that size is nonpositive). The selected chamber is the unique largest with high probability.

### Critical joint local law

At $`\rho`$, Fourier inversion as in [W, (16)] gives

```math
  \frac{S_j-\mu j}{j^{2/3}}\ \Longrightarrow\ S.
```

The limiting density $`f`$ is strictly positive on the real line. Indeed it is real analytic by exponential integrability of the absolute characteristic function against any fixed linear exponential. Thus its zeros are isolated, and it is the convolution of two copies scaled by $`2^{-2/3}`$, proving strict positivity.

For the joint local law use the characteristic function with coordinates $`(\theta,\lambda)`$ for $`(\xi,D)`$. Near zero at $`\rho`$ its modulus is at most $`\exp(-c_2(|\theta|^{3/2}+\lambda^2))`$. In fact the expansion in $`\lambda`$ has quadratic variance term for $`D`$ and the mixed error in its logarithm is $`O(|\theta\lambda|)`$, by bounded $`\mathbb E_\rho[\xi D]`$ from (8). This error is absorbed since
$`|\theta\lambda|\le \delta\lambda^2+\theta^2/(4\delta)`$ for arbitrarily small fixed $`\delta>0`$. Use [W, (12)] for the pure size term. Away from zero in the Fourier square use the full lattice from §3. The centred rescaled powers therefore converge under the integral to the product of the stable and normal characteristic functions; the mixed error on these scales is $`O(j^{-1/6})`$ at fixed Fourier arguments. Thus uniformly in lattice positions $`(m,l)`$,

```math
 j^{2/3}\sqrt{jV_\rho}\,\Pr_\rho(S_j=m,T_j=l)
    = f\left(\frac{m-\mu j}{j^{2/3}}\right)
       \varphi\left(\frac{l-j\eta_\rho}{\sqrt{jV_\rho}}\right)+o(1),
                                                                    \tag{11}
```

where $`\varphi`$ is the standard normal density. The one-coordinate law has the corresponding local estimate by [W, (16)]. For bounded first arguments, division proves the conditional approximation in the sum of absolute masses: first sum on a fixed compact normal interval, then exhaust the line, using total mass one. The difference between point densities times the mesh and the rounded law tends to zero in this norm.

For $`m\ge\mu j`$ the first lower bound in (10) also follows without a bound on the first argument. Require $`S_{j-1}`$ to be between $`\mu(j-1)-2j^{2/3}`$ and $`\mu(j-1)-j^{2/3}`$, an event of probability bounded below. Use (8) at the remaining size.

### One large chamber

Suppose $`x=m-\mu j`$, $`w=x/j^{2/3}\to\infty`$. We prove

```math
                       \Pr_\rho(S_j=m)\sim a j x^{-5/2}.             \tag{12}
```

The part with a summand at least $`x/100`$ can be computed by designating that summand. For the other $`j-1`$ the remaining size divided by $`x`$ converges in probability to one. Its required mass times $`\mathbf1_{\{\text{remaining size}\ge x/100\}}`$, divided by $`a x^{-5/2}`$, is bounded and converges in probability to one by (8). Overcount is negligible since the probability that any of these other summands exceeds $`x/100`$ is $`O(jx^{-3/2})=o(1)`$.

If all summands are smaller, split into halves. One half must have centred sum at least $`x/2`$; the other half pays a local probability $`O(j^{-2/3})`$ by [W, (16)]. On the first half use exponential Markov at $`\theta=10\log w/x`$. The truncated centred exponential expectation for one term is at most $`1+C\theta^2 x^{1/2}\exp(\theta x/100)`$, since the linear term is nonpositive and (8) bounds the truncated second moment. The $`j`$-th power of this upper bound is bounded by $`\exp(O(w^{-3/2+1/10}\log^2 w))`$. Thus the small-summands contribution is $`O(j^{-2/3}w^{-5})=o(jx^{-5/2})`$, proving (12).

The same bounded density argument for the $`j-1`$ remaining chambers proves convergence in total variation to the experiment in the lemma. Their sizes have maximum $`o_{\mathbb P}(x)`$, by (8). The $`D`$ of the designated chamber may be replaced in total variation by an independent variable with its limiting law by §3, as the remaining size tends to infinity in probability. The sum for the other positions has the ordinary one-dimensional lattice normal approximation by (8), the support in §3 and Fourier inversion. An independent tight shift changes that rounded normal approximation by $`o(1)`$ in total variation. This proves (4) for the sampler through the whole range $`m\ge\mu j`$.

### Smaller total sizes

For $`m\le\mu j`$, take the tilt in Theorem 2. We argue by subsequences, covering each limiting behaviour. If $`\zeta\to\rho`$, write $`t=-\log(\zeta/\rho)`$. When $`t j^{2/3}`$ stays bounded, $`\mu-\mu_\zeta=O(\sqrt t)`$ and the critical first argument in (11) stays bounded. At $`S_j=m`$ the change of measure from $`\rho`$ is

```math
                 \exp(-tm-j\log G(e^{-t})),\quad
                 G(s)=P(\rho s)/P(\rho),
```

bounded above and below by positive constants since $`\log G(e^{-t})=-\mu t+O(t^{3/2})`$. The conditional law is unchanged. Replacing $`\eta_\rho,V_\rho`$ by their tilted values is harmless because $`\sqrt j\,t\to0`$ and §3 applies.

For $`tj^{2/3}\to\infty,\ t\to0`$, let $`\sigma_\zeta^2=\operatorname{Var}_\zeta\xi\asymp t^{-1/2}`$ as in [W, §3.2]. We have a joint normal local limit on scales $`\sigma_\zeta\sqrt j,\sqrt{jV_\rho}`$, with limiting covariance the identity after this scaling. To see the pointwise convergence, the mixed covariance is bounded; the third absolute centred size moment is $`O(t^{-3/2})`$ and the third moment in $`D`$ is bounded. The third-order error on the normalized scale is thus $`O(j^{-1/2}t^{-3/4})=o(1)`$ for bounded Fourier arguments. For inversion the modulus of the characteristic function near zero is at most

```math
        \exp\{-c_3(\theta^2\max(t,|\theta|)^{-1/2}+\lambda^2)\}.
```

Indeed the first-coordinate estimate in [W, §3.2] is obtained by retaining sizes up to $`1/\max(t,|\theta|)`$ against a summand at size one in the independent-copy identity for the squared modulus. The $`O(|\theta\lambda|)`$ error is absorbed as in (11), uniformly by (8). After taking powers and rescaling the dominating function is a constant times
$`\exp(-c_4(\min(y^2,|y|^{3/2})+z^2))`$ in the new Fourier coordinates $`y,z`$, since $`j^{1/4}t^{3/8}\to\infty`$. Compact arcs outside the small neighbourhood are exponentially negligible by span. This proves the joint and marginal local limits. The marginal at the mean is asymptotic to $`1/(\sqrt{2\pi j}\sigma_\zeta)`$, at least a constant times $`j^{-2/3}`$; the conditional normal limit follows by division just as after (11).

If $`\zeta`$ stays in a compact subinterval of $`(0,\rho)`$, use the ordinary joint normal local limit at scale $`\sqrt j`$, with the true covariance matrix, by the uniform third moments and uniform full-lattice bound. The conditional variance constant is now the Schur complement $`V_\zeta`$ exactly in the normal approximation. The same reasoning applies as $`\zeta\downarrow0`$ when $`j\zeta\to\infty`$ on scale $`\sqrt{j\zeta}`$: the covariance divided by $`\zeta`$ tends to the matrix with rows $`(2,1),(1,1)`$ by the three low pairs of §3. Third absolute centred moments are $`O(\zeta)`$. The three pairs bound the characteristic function in modulus by $`\exp(-c_5\zeta(\theta^2+\lambda^2))`$ on $`[-\pi,\pi]^2`$, by using the two differences $`(1,0),(1,1)`$ against the first pair. In these regimes the marginal mean probability is again $`\gg j^{-2/3}`$.

Finally if $`j\zeta=O(1)`$, put $`h=m-j=O(1)`$. When $`h=0`$ the claim is immediate. For fixed $`h>0`$, the number of size-two chambers converges to $`\operatorname{Poisson}(h)`$ and the probability of any larger one tends to zero by (9), so the conditioning event has probability bounded below. Conditionally, up to $`o(1)`$ there are just $`h`$ size-two chambers among the others of size one, and each independently advances by one or two with equal probability. This yields the binomial law and finishes Lemma 4. $`\square`$

## 5. The exponential comparison

We now justify the claimed uniform geometric model. Under any $`\mathbb P_\zeta`$, either specified rail has a uniformly positive chance to advance, from the two size-one chambers. Thus failure in a given block tested in §2 has probability at most $`C e^{-c_6j}`$. A block crossing the twist merely changes which rail is tested. For $`j\le m\le\mu j`$, (10) after summing over the $`j`$ starts gives exponential decay also under conditioning. For $`m\ge\mu j`$ the direct loss $`m^{5/2}`$ need not be affordable. Instead at least one chamber has size at least $`m/j`$. Designate one such chamber, ignore its advance in the test, and use the other independent chambers. Even on fixing all others the designated chamber has unconditional probability at most $`C(j/m)^{5/2}`$ to furnish the required size at that threshold, by (8). The test still uses at least $`\lfloor j/10\rfloor-1`$ independent chambers. Summing over the $`j^2`$ choices of start and designation and dividing by (10) proves the same exponential conclusion.

Next we show that the rational correction in [P] cannot compete. Put $`x=(y-1)/y`$ as a function of $`z`$. For $`m\ge\mu j`$, take $`u_*<U_0<32/5`$. The error in (2) before division by the leading term, scaled by $`\rho^m`$, is $`O(m^{-5/2}U_0^{-j})`$ by [W, §2] and Cauchy's bound. The leading term scaled in this way is

```math
                    P(\rho)^j\Pr_\rho(S_j=m)/(4j).
```

Thus (10) proves an exponentially small relative error.

For $`j\le m\le\mu j`$, use instead [W, (22)]:

```math
 Z_{m,j}-\frac{[z^m]P(z)^j}{4j}
   =[z^m]\frac{x^{j-1}}{12j}
          \sum_{i=0}^2\binom{j+2-i}{3-i}H_i(z)
                       \qquad (j>10).
```

The three functions $`z^i H_i(z)`$ are bounded on $`|z|\le\rho`$. Indeed their expressions in [P, (11)] are regular after removal at zero, as the remaining denominators involve $`1\pm v,1-v-v^2`$, with $`|v|\le1/3`$. Use also nonnegativity of $`x`$ and the continuous strict bound

```math
                         \max_{0\le t\le\rho} x(t)/P(t)<1
```

from [W, (11)] and $`x/P\to1/2`$ at zero. On $`|z|=\zeta>0`$, division of the coefficient bound by $`\zeta^{-m}P(\zeta)^j/(4j)`$ gives at most

```math
                       C j^3\zeta^{-3}(x(\zeta)/P(\zeta))^j.
```

For $`m>j`$ we have $`\zeta\gg1/j`$ by (9). For $`m=j`$ use $`\zeta=j^{-2}`$ for this bound; then $`\Pr_\zeta(S_j=m)\to1`$. In both cases division by the probability costs at most a polynomial by (10). This proves (2).

By §2 the good lists, as decorated maps, already contribute a fraction $`1-O(e^{-c_1j})`$ of the entire available mass $`4j Z_{m,j}`$, reducing $`c_1`$ as needed. On this image the two sampling measures are proportional, so their common restriction after normalization is identical. All other maps together, as well as all other lists, have exponentially small probability. This proves the total variation assertion without any positivity requirement on the correction. On the common image $`B=T_j`$ exactly.

### Degrees away from the hub

Let $`M_1`$ denote the largest vertex degree within one chamber (including its rim). We claim a uniform exponential moment for it under the unconditioned laws $`\mathbb P_\zeta`$. Cone the chamber off to obtain a sphere with $`2(l+1)`$ faces when $`\xi=l`$. A sphere with a distinguished cone vertex and ordered rim data has at most a fixed polynomial in $`l`$ choices of such marks, and the markings remove automorphisms. The critical sphere mass is polynomially bounded after multiplication by $`\rho^{l+1}`$, and the probability of a degree at least $`b`$ is at most $`C(l+1)e^{-c_7 b}`$ by [Degree extremes, (3)](degree-extremes-on-surfaces.md), denoted [D]. Thus

```math
            \Pr_\rho(\xi=l,M_1\ge b)
                      \le C(l+1)^{C'}e^{-c_7 b}.
```

Sum through $`l\le\exp(c_8 b)`$ with sufficiently small $`c_8>0`$; for larger $`l`$ use (8). This proves the claim at $`\rho`$ and hence uniformly since $`(\zeta/\rho)^l P(\rho)/P(\zeta)`$ is bounded for $`l\ge1`$.

In a good list a surviving rail vertex sees an interval of chambers. Except possibly in the first and last, its rail cannot have advanced. For either rail $`i`$ and sufficiently small $`\lambda>0`$,

```math
       \sup_\zeta\mathbb E_\zeta[e^{\lambda M_1}\mathbf1_{\{b_i=0\}}]<1
```

by the exponential moment and the positive advance probability. The degree of this vertex is at most one plus the sum of the chamber maxima on its interval. For a fixed candidate interval of length at most $`j`$, even crossing the twist, the independent exponential bound with the indicated nonadvance restrictions is at most $`C e^{-\lambda b}`$ for a sum at least $`b`$; the two end chambers are unrestricted. There are $`O(j^2)`$ possible intervals and rail choices. Single chamber maxima also bound degrees of interior vertices. Conditioning costs at most $`C m^{5/2}`$ by (10), so all these degrees are $`O(\log m)`$ with high probability. This finishes Theorem 1.

### Reweighting

Lemma 4 now proves the degree approximation of Theorem 2. The hub has degree at least $`j`$ on the good event, giving the maximum assertion. At $`u=u_*`$, [W, Theorem 1] gives the first coordinate law in (6). On $`|j-m/\mu|\le C m^{2/3}`$ the conditional law is given by (11) with centering $`j\eta_\rho`$ and variance scale $`jV_\rho`$, uniformly for fixed $`C`$. Thus the second standardized coordinate has the same limiting normal law on every such band. Letting $`C`$ increase proves independence and (5)–(6). In the last window [W, Theorem 3] leaves only $`j=m,m+3`$ in limiting ratio $`1:\lambda^3`$. The latter has no hub by §2, the former has $`B=m`$ with high probability by Theorem 1 and the sampler. This proves the last assertion.

## 6. How a sphere keeps its extremes

Now let $`j=O(\log m)`$ tend to infinity. Use the last experiment of Lemma 4. With probability tending to one, the total size outside the largest chamber is at most $`(\log m)^2`$, by Markov's inequality and the finite mean. In particular the large chamber has size $`l=m-O((\log m)^2)`$ with high probability. For clarity we show why its coned sphere is effectively unbiased for the extreme-degree calculation, rather than assuming a disc with no crossing chords is a typical disc.

For a sphere $`S`$ with $`2(l+1)`$ faces let $`C_d(S)`$ count choices of a vertex of degree $`d+2`$, a directed initial edge on its link, and a distinct last edge of that link, such that on deleting the open star the two rails have no chord between them. The directed edge orders the link cycle. Put $`C(S)=\sum_d C_d(S)`$. Each choice is an ordered size-$`l`$ chamber with advance $`d`$, after quotienting by automorphisms. Conversely the cone construction yields every choice, and its stabilizer is trivial. For the uniform flag-rooted sphere, regarded without its flag, write $`\mathbb E_l`$ for expectation. Then

```math
 \mathbb E_l C(S)=
       \frac{[z^l]P(z)}{\bar a_{\mathbb S^2,l+1}}\asymp l ,          \tag{13}
```

where $`\bar a_{\mathbb S^2,l+1}`$ is the inverse-automorphism sphere mass, of order $`\rho^{-(l+1)}(l+1)^{-7/2}`$ by the rooted count in [D, §2] or the triangular disc formula there. We used (8). Uniform chambers at size $`l`$ therefore induce on their coned spheres with the advance recorded the weight $`C_d(S)/\mathbb E_l C(S)`$, relative to the ordinary sphere law times counting measure on $`d`$.

For every fixed $`d`$ the statistic $`C_d`$ is a fixed finite template sum as in [Every connected subgraph, Theorem 1](connected-subgraphs-on-surfaces.md). Specify a wheel with all of its center triangles actual faces in order and forbid the cross-rail chords between the displayed vertices. The triangles already close the link, so there can be no further neighbours of the center. Thus

```math
               l^{-1}\mathbb E_l|C_d-\mathbb E_l C_d|\to0.
```

Indeed the cited theorem gives convergence in probability after division by $`l`$, and the fixed-$`d`$ count is deterministically $`O_d(l)`$. Moreover
$`\mathbb E_l \sum_{d>K} C_d/\mathbb E_l C`$ is exponentially small in $`K`$ uniformly by (8). Summing the last convergence through fixed $`K`$ and then increasing $`K`$ proves

```math
             \sum_d\frac{\mathbb E_l|C_d-\mathbb E_l C_d|}
                              {\mathbb E_l C}\ \longrightarrow\ 0. \tag{14}
```

Consequently the unmarked sphere and the recorded advance are within $`o(1)`$ in total variation of an ordinary sphere independent of that advance. This argument concerns the whole sphere, without the location of the marked star; it is not an assertion that a given star has unbiased surroundings.

We check explicitly that the vertices affected by the replacement do not enter the high-degree process. In the coned sphere, the chance that the chosen cone point or one of its neighbours has degree above $`d_m/2`$ tends to zero. To see this, truncate the maximum sphere degree at $`C_2\log m`$ with $`C_2`$ large: the lost probability is negligible even after weighting by $`C(S)/\mathbb E_l C`$, by the polynomial bound on $`C(S)`$ and (3) of [D]. For each high vertex there are now $`O((\log m)^3)`$ incident or neighbouring star choices, counting their two marks. By (13) and the same exponential estimate (3) of [D], their expected total divided by $`\mathbb E_l C`$ tends to zero.

For the independent $`j-1`$ other chambers the exponential interval estimate of §5, **without** paying for conditioning, bounds all contributions away from the giant by $`O(\log(j+1))`$ with high probability. For an interval meeting the giant use the two separate remaining runs, each with its own two unrestricted ends. Goodness holds with high probability by Lemma 4 and Theorem 1. On this event the giant rim vertices stay distinct; apart from the coning edge their degree can increase by at most the two additional interval charges and a constant. The other new vertices except the hub have only the small contributions. Interior giant vertices do not change degree at all. Since $`\log(j+1)=o(\log m)`$, the sphere's vector above $`d_m`$ is exactly the nonhub profile with high probability.

Finally [D, Theorem 1] on the sphere of half-size $`l+1`$ gives the independent Poisson model. If its threshold is one step higher than $`d_m`$ (possible when $`l+1>m`$), take $`j`$ large so the other chambers have total size at least two, excluding this case. If it is lower, restrict the model to $`i\ge d_m`$. The difference between means $`(l+1)p_i`$ and $`mp_i`$, summed over these coordinates, tends to zero by the exponential tail of $`p_i`$ and the polylogarithmic size change. This bounds the total variation cost by coordinatewise Poisson coupling. All these errors tend to zero uniformly for the stated possible giant sizes. By (14) we may take the new Poisson vector independent of both the outside chambers and the advance in the giant. Their total advance is the hub degree, so (4) gives the joint assertion of Theorem 3. Formula (2) of [D] puts the other maximum at $`L_m+O_{\mathbb P}(1)`$. The rounded normal has diverging scale and largest atom tending to zero. This proves both contest conclusions. $`\square`$
