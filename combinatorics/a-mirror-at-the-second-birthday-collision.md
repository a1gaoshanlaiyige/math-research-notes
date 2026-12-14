# A mirror at the second birthday collision

## A uniform cut estimate and a necessary boundary for hiding all odd differences

*内部候选证明。未外审，未形式化。*

> **导读**　任意平移蓝列的地址，再忘掉颜色，所见必须是完全独立均匀的表。如果恰有一对完整的列相同，它在每次投影里都还在。其他列会不会在同一次投影里也碰到一起？本文先证明一条关于这个问题的均匀估计，即使先看完真表，再任选两大组红蓝列也有效。
>
> 把第二对重合的列和第一对连起来，其地址差可能在剩余列中再次出现。新估计让我们能精确收费给这类“镜像”。所得界在颜色偏置接近三分之一时，比只用三列重合的界严格强。它还给出普通泊松上界可达的必要条件。我们证明这个条件的边界与文中提取的矩约束相容，不把相容当成随机表的实际构造。

### 1. Results

Each of b labelled columns consists of a color (red 0 or blue 1) and an address
$`(\epsilon_i,z_i)\in\mathbb F_2\times G`$, where $`G=\mathbb F_2^d,\ q=2^d`$.
Assume that

```math
(z_i+\epsilon_i D)_{i\le b}
       \quad\text{is uniform on }G^b\quad \text{for each }D\in G .       \tag{1}
```

Only the marginal law of each projected table is specified. Let X count unordered pairs of identical full columns, and put $`H=|b^{-1}\sum_i(-1)^{\epsilon_i}|`$. Take

```math
d\to\infty,\qquad \binom b2/q\to x=2\lambda>0 .
```

Use the conventions of [O, When all odd differences can be hidden](when-all-odd-differences-can-be-hidden.md). Write $`P=P_\lambda(h)`$ for the largest possible mass at $`(1,h)`$ in a weak limit of $`(X,H)`$, **divided by** $`x e^{-xg}`$, where

```math
0\le h\le1,\qquad a=(1+h)/2,\quad c=1-a,\qquad
                j=2ac,\quad g=1-j=a^2+c^2 .
```

We recall the elementary bounds from [O, (2)]:

```math
1/\max(1,3c)\le P\le1.
```

The upper bound uses the probability of one collision in a projected table and the conditional probability of seeing no additional opposite-color matches there. Tightness and a diagonal selection allow taking the largest mass.

**Theorem 1.** For every $`\lambda>0`$ and $`0\le h\le1`$,

```math
(1-h^2)P^2-\left(1+\tfrac13e^{-2\lambda}\right)P
                      +\tfrac49 e^{-2\lambda}\le0.                    \tag{2}
```

It is strict if $`P<1`$. In particular

```math
P=1\quad\Longrightarrow\quad
                       h\ge\tfrac13 e^{-\lambda}.                     \tag{3}
```

For all $`0\le h\le1/3`$, uniformly as $`\lambda\downarrow0`$,

```math
P\le\frac1{3c}
        \left[1+\lambda\min\left\{\frac{4a^3}{3c},\
                             \frac1{2h}-1\right\}+O(\lambda^2)\right],
                                                                        \tag{4}
```

with the second entry infinite at zero. The second entry is the improvement: it applies for h above the unique root in this interval of
$`3-11h-6h^3-2h^4=0`$. Near $`h=1/3`$ it rules out saturation for
$`h=1/3-u\lambda`$ with any fixed $`u>1/3`$ and $`\lambda`$ small. The first entry alone would rule it out only for $`u>64/81`$ by this expansion.

For a second result, count all pairs having opposite colors and address difference D; call their number $`C_D`$. Let $`\mathcal R,\mathcal B`$ denote the red and blue indices and put $`j_b=2|\mathcal R||\mathcal B|/b^2`$. For each ordered red-blue pair $`i,k`$, the shift making it a projected equal pair is $`z_i+z_k`$. Its number of **other** red-blue matches is $`C_{z_i+z_k}-1`$.

**Theorem 2.** Under (1),

```math
\sup_{I\subseteq\mathcal R,\ K\subseteq\mathcal B}\frac1{b^2}
 \left\|
      \sum_{i\in I,\ k\in K}\delta_{C_{z_i+z_k}-1}
          -|I||K|\,{\rm Poi}(xj_b)
 \right\|_1\ \longrightarrow 0                                         \tag{5}
```

in probability, and also in mean. The norm is the sum of absolute masses on the nonnegative integers. The subsets are arbitrary functions of the full table. The same holds within either color, for ordered distinct indices and the same-color pair counts $`S_s`$, with parameter $`x(1-j_b)`$; use the number of ordered distinct indices in the rectangle instead of $`|I||K|`$.

This is not a claim of conditional independence at arbitrary selected **single** pairs. The scale in (5) is $`b^2`$ even for small sets. For our use, the selected sets will depend on triples centered at a distinguished, repeated full column.

### 2. Pair counts at ordinary and shifted targets

Here are some elementary Poisson estimates, including the uniformity needed for (5). For an iid table $`W=(W_i)`$ in G, write $`N_s`$ for the number of unordered pairs of distinct indices with sum s. At any fixed number of distinct targets their counts tend jointly to independent Poisson variables of mean x, uniformly over the targets. Indeed in a mixed factorial moment of fixed order only disjoint pairs contribute in the limit. A consistent overlapping configuration on v vertices with l nontrivial components costs $`q^{-(v-l)}`$ by a spanning forest, with $`O(b^v)`$ choices and $`v>2l`$; repeating an edge at distinct targets is impossible. The disjoint matchings give the product moments. This argument works after deleting boundedly many **prescribed** labels. It also gives bounded second moments at any target.

For fixed $`\delta\ne0`$, the empirical law over uniform s of $`(N_s,N_{s+\delta})`$ tends in probability in total variation to the product of two $`{\rm Poi}(x)`$ laws, with bounds uniform in the choice of $`\delta`$. Indeed test each pair of values by indicators and average, using the preceding estimate on four targets for the second moment; overlaps of the targets from two independently chosen s have probability $`O(1/q)`$. Truncate the counts. One may therefore take $`\delta`$ itself uniform and independent, ignoring its zero value.

Return to (1) and take uniform independent $`\delta`$. Given the table and $`\delta`$, let $`\pi_S,\pi_C`$ be the empirical laws over s of
$`(S_s,S_{s+\delta})`$ and $`(C_s,C_{s+\delta})`$.
Then

```math
\begin{split}
      \pi_S&={\rm Poi}(x(1-j_b))^{\otimes2}+o_{\Pr}(1),\\
      \pi_C&={\rm Poi}(xj_b)^{\otimes2}+o_{\Pr}(1),                 \tag{6}
 \end{split}
```

in total variation. To see this, average the preceding iid estimate over D. The empirical law so averaged is exactly $`\pi_S*\pi_C`$, since
$`N_s(W_D)=S_s+C_{s+D}`$ for the projection $`W_D`$. The two empirical laws are tight as random probability measures, with empirical second moments bounded in expectation by comparison to the unshifted iid table. In any subsequential joint limit, retaining $`j_b`$ as well, the convolution is the indicated product almost surely. The means pass to the limit by truncating and using the second moment bound. They are prescribed by the two color counts, up to $`o(1)`$.

For clarity, each factor of this product convolution is itself a product Poisson law. Its generating function is entire by coefficient comparison, since the other factor has positive constant term. The product has no zeros and the growth of each factor is at most exponential in the norm of its argument. Restrict to any complex line through zero. The entire logarithm on the line is affine: on a circle of radius R its real part is bounded above by $`O(1+R)`$ and has fixed mean, so all Fourier coefficients are $`O(1+R)`$; send R to infinity at orders at least two. The value and first derivative at the origin thus give the exponential formula on every line, proving the assertion. This proves (6) and its one-target marginal version. It also proves them with boundedly many arbitrary indices removed from the counts, since for a uniform s the fraction of affected targets is $`O(b/q)`$.

There is one useful change of sampling in (6). One may take
$`\delta=z_i+z_l`$ for a uniformly sampled ordered distinct pair of indices, retaining a restriction to same-color pairs as an **indicator**. Indeed the density relative to uniform $`\delta`$, given the table, is at most $`qN_\delta(W_0)/\binom b2`$, bounded in joint second moment. The zero difference can again be ignored. This proves the change by Cauchy–Schwarz. We have not asserted a simultaneous bound for every difference.

### 3. The cut estimate

For distinct indices i,k of an address table W define

```math
D_{ik}(W)=\#\{\{u,v\}:u\ne v,\ \{u,v\}\cap\{i,k\}=\varnothing,\
                                    W_u+W_v=W_i+W_k\}.
```

Fix $`0<z<1`$ and let $`m(z)=\exp(x(z-1))`$.
For iid W, in mean over tables and a uniform row index i of this **pair matrix**,

```math
b^{-1}\sum_{k\ne i} z^{D_{ik}(W)}=m(z)+o_{L^1}(1).
```

Likewise for a uniformly selected distinct pair of rows i,l,

```math
b^{-1}\sum_{k\ne i,l} z^{D_{ik}(W)+D_{lk}(W)}
                          =m(z)^2+o_{L^1}(1).                        \tag{7}
```

For both statements use the second moment of the average. After exposing the at most four named indices in one term of that moment, distinct pairs among them give distinct target sums except with probability $`O(1/q)`$. Any extra contribution from pairs touching those named indices in a count is negligible: other named pairs give the exceptional equal sums, and a new index has probability $`1/q`$ of giving the required sum. The rest uses §2. Coincident summation indices occupy a vanishing fraction.

For the true table define $`L_{ik}`$ by counting in $`D_{ik}(W_0)`$ only pairs whose color sum modulo two equals $`\epsilon_i+\epsilon_k`$. Put

```math
d_{ik}=\begin{cases}
         x j_b&\epsilon_i=\epsilon_k,\\
         x(1-j_b)&\epsilon_i\ne\epsilon_k ,
         \end{cases}\qquad
  A_{ik}=z^{L_{ik}} e^{d_{ik}(z-1)},\qquad A_{ii}=0.
```

The exponent uses the intensity of the **other** color sum. The uncounted part in $`D_{ik}(W_D)`$ is exactly the corresponding C or S count at $`z_i+z_k+D`$, removing pairs touching i,k. Thus

```math
\mathbb E_D z^{D_{ik}(W_D)}
                       =A_{ik}+o_{L^1}(1)
```

uniformly in the indices, by the one-target estimate. For two same-color rows i,l the two uncounted parts use the same kind of target and their arguments differ by $`z_i+z_l`$. By (6) with the change of sampling, for a uniform ordered pair i,l and $`k\notin\{i,l\}`$,

```math
{\bf1}_{\epsilon_i=\epsilon_l}
   \left\{\mathbb E_D z^{D_{ik}(W_D)+D_{lk}(W_D)}- A_{ik}A_{lk}\right\}
                                  =o_{L^1}(1).
```

The bound after averaging D is independent of the choice of k: use the larger of the errors for S,C and $`O(b/q)`$ for the omitted indices.

At each D the iid estimates including (7) apply by (1); average them over D. Subtracting the one-row estimates twice, we get

```math
\frac1{b^2}
 \sum_{i,l:\epsilon_i=\epsilon_l}
  \left|\frac1b\sum_k (A_{ik}-m(z))(A_{lk}-m(z))\right|
                       \longrightarrow0                            \tag{8}
```

in mean. The diagonal is harmless. By Cauchy–Schwarz in k, (8) gives
$`\sum_{I\times K}(A_{ik}-m(z))=o_{\Pr}(b^2)`$ simultaneously for all sets I in one color and all K. This use of same-color rows does not prespecify the color of the summation column.

For opposite-color rectangles divide out $`e^{x(1-j_b)(z-1)}`$. We obtain the generating function version of (5), with $`L_{ik}`$ in place of $`C_{z_i+z_k}-1`$. For same-color rectangles divide out the other factor instead. These are estimates on bounded measures with the correct total masses. To pass to the sum of absolute masses, take a countable dense set of z's in $`(0,1)`$. If the claim failed one could choose violating rectangles, pass to subsequences with convergence of their masses and $`j_b`$, and with all generating function errors tending to zero almost surely. Any coordinatewise limit of the count measures has the prescribed generating function by geometric truncation. It therefore equals the limiting scaled Poisson law, including its total mass. This proves convergence in the desired norm, and boundedness gives convergence in mean.

Finally $`L_{ik}`$ equals the relevant full count minus one, unless an endpoint has another identical full column. The number of such exceptional ordered pairs is at most $`4bX`$, with $`EX=O(1)`$ by (1). This proves Theorem 2. $`\square`$

### 4. The two distributions at a true pair

On $`X=1`$ use the true repeated pair as anchor and call its color red, exchanging colors if necessary. Recenter the addresses there. Under (1) the centered addresses of **other** labels now change by D just at the new blue labels. For another label k count its degree $`L_k`$ in the triples of other labels having address sum zero and an even number of blues. These are exactly the triple equations unchanged by the shift. Use the two empirical subprobabilities

```math
r_i=b^{-1}\#\{k\text{ red, not an anchor label}: L_k=i\},
     \qquad s_i=b^{-1}\#\{k\text{ blue}: L_k=i\}.                  \tag{9}
```

Take any joint subsequential limit with $`X,H`$, and restrict to the atom $`X=1,H=h`$ of positive mass $`w=x e^{-xg} P`$. We may use an optimizing limit here and below. The two color masses are $`a,c`$ in some random order.

We justify that no mass is lost in (9). The sum of all degrees is bounded by three times the number of triples centered at the projected anchor, since every counted triple is visible there. For iid projected addresses, conditional on a prescribed pair being equal, the centered other addresses are iid uniform. Their expected triple count is $`\binom{b-2}{3}/q=O(b)`$. Summing over all possible anchors costs only $`\binom b2/q=O(1)`$. This gives tightness in mean, using subprobabilities set to zero off $`X=1`$.

Write the limiting generating functions with scale and mass factors included as

```math
R(t)=e^{xg}\sum_{i\ge0}r_i(t/x)^i,\qquad
        B(t)=e^{xj}\sum_{i\ge0}s_i(t/x)^i .
```

Here and below the same letters denote subsequential limits. The following identity holds almost surely:

```math
R(t)e^{jt}+B(t)e^{gt}=e^t,\qquad
       e^{-xg} R(x)+e^{-xj}B(x)=1,\quad
       e^{-xg} R(x)e^{-xj}B(x)=ac .                                 \tag{10}
```

To prove it, choose one anchor index i. The projected degree of k in the triples at this anchor is $`D_{ik}(W_D)`$ excluding the second anchor index in the witness pair. Its unchanged part is $`L_k`$. The first row estimate in §3 still holds for the average of these projected degrees **tested by** $`z^{\rm degree}`$, with this choice of anchor: condition on each possible projected equality, omit the second index and sum the $`L^1`$ errors as above. This is first at any fixed D using (1), then averaged over D. Equivalently delete one copy of the anchor and apply the iid row estimate to that table. For the unchanged and moving parts the one-target argument of §3 applies directly to this random anchor with the extra index omitted; (6) is unchanged by color exchange. Passing to the limit gives

```math
e^{xj(z-1)}\sum_i r_i z^i+e^{xg(z-1)}\sum_i s_i z^i=e^{x(z-1)}
```

for a countable dense set of z's in $`(0,1)`$. First set $`t=xz`$. Identity of series and nonnegativity show that both R and B are entire, each bounded coefficientwise by $`e^t`$. This proves (10), including the evaluations from the color masses.

Use $`\preceq`$ for inequality of power series coefficient by coefficient and E below for expectation in the conditional limiting law at the atom.

**Theorem 3 (two tests).** Together with (10) one necessarily has

```math
3P\,E B(t)\preceq e^t,\qquad
             4P\,E[R(t)B(t)]\preceq e^t.                            \tag{11}
```

In particular it is the expectation of a **product** in the second test, not the product of two expectations.

### 5. Finding the two witnesses

Choose a uniform shift D independently. All applications of the cut estimate below are under the original sampling, not conditional on the occurrence of any rare projected event. In passing from finite tables to the atom, first restrict $`H`$ to a neighborhood of h with continuity endpoints, then shrink the neighborhood, always requiring $`X=1`$. We may pass limits of the coordinates in (9) and their products in these restrictions by boundedness.

**The triple.** Consider a projected table with precisely one tripleton, i doubletons and all other addresses single. Its probability, multiplied by $`q/b`$, tends to

```math
\frac x3 e^{-x}\frac{x^i}{i!}.
```

Indeed specify the triple at cost $`q^{-2}`$, with $`\binom b3`$ choices. Among the rest, a further hit on that value or any further triple has probability $`O(b/q+b^3/q^2)=o(1)`$; apply §2 at target zero.

On our restricted tables every blue label k gives a distinct shift producing a tripleton at the anchor: namely the address of k, in the centered convention of §4. Distinctness follows from $`X=1`$. No other label can join the anchor and there are no other tripletons since each color separately has no remaining repetitions. The doubletons away from the anchor correspond exactly to triples counted in $`L_k`$: the two other vertices of such a triple have opposite colors and their address difference equals that of k from the anchor. Hence

```math
w E s_i\le \frac x3 e^{-x}\frac{x^i}{i!}.
```

This gives the first assertion of (11).

**The mirror.** In a projected table having exactly two doubletons, at distinct addresses A and U, with all other addresses single, call an unordered pair of the remaining singletons a mirror if its address difference is $`A+U`$. For every fixed $`m\ge0`$, the probability of this projected pattern with **exactly m mirrors** tends to

```math
\frac{x^2}{2}e^{-2x}\frac{x^m}{m!}.             \tag{12}
```

Indeed specify the two disjoint equalities in $`3\binom b4`$ ways, at cost $`q^{-2}`$, and expose A and U. Except with probability $`o(1)`$ these are distinct and neither value occurs among the remaining labels. Apply §2 on those remaining labels at the distinct targets 0 and $`A+U`$, requiring zero and m pairs respectively.

On a restricted true table choose a nonanchor red label y and a blue label z. Write $`v_y,v_z`$ for their centered addresses. Use the shift $`D=v_y+v_z`$ if

```math
C_D-1=0 .
```

The shifted table then has the required two doubletons: the anchor at zero, and the pair $`y,z`$ at $`v_y\ne0`$. Under this condition a shift determines the chosen pair uniquely. Its number of mirrors is exactly

```math
L_y+L_z .
```

Indeed a mirror between two remaining labels of the same color has original difference $`v_y`$ and gives a triple at y. One between opposite colors has original difference $`D+v_y=v_z`$ and gives a triple at z. These operations are reversible. There is no triple counted in (9) containing both y and z, as a third label there would have to be blue at address D, hence would also hit the anchor. Using $`C_D`$ for **all** red-blue pairs has excluded this case.

Apply (5) to the rectangles of choices $`L_y=i,L_z=m-i`$, excluding the anchor. This is legal also when the color names were switched, since we can transpose the rectangle. The mass at zero of the Poisson law in (5) gives the fraction of accepted choices, with absolute error $`o_{L^1}(1)`$ after division by $`b^2`$. As $`b^2/q\to 2x`$, comparison with (12) gives

```math
2x w e^{-xj} E\sum_{i=0}^m r_i s_{m-i}
                 \ \le\ \frac{x^2}{2}e^{-2x}\frac{x^m}{m!}.
```

Substituting $`w=x e^{-xg}P`$ proves the second assertion of (11). $`\square`$

### 6. Coefficientwise slack and the boundary

By (11), the entire function

```math
F(t)=e^t-4P E[R(t)B(t)]
          =e^t\{1-P+P E(1-2e^{-jt}B(t))^2\}                       \tag{13}
```

has all Taylor coefficients nonnegative. The identity uses (10). Thus F is nondecreasing on the positive axis, strictly increasing if $`P<1`$, since then it is unbounded. Evaluate at t equal to x and to zero. The product identity at x yields

```math
F(x)=e^x(1-P+Ph^2).
```

On the other hand $`E B(0)\le1/(3P)\le1/2`$ by (11) and $`P\ge2/3`$, so

```math
F(0)\ \ge\ 1-P+P\left(1-\frac{2}{3P}\right)^2
                 =\frac4{9P}-\frac13 .                              \tag{14}
```

The comparison $`F(x)\ge F(0)`$ proves (2) with the asserted strictness, and substitution of 1 gives (3).

To see (4), the first bound in the minimum is [O, (3)]. For $`h`$ bounded away from zero, use the larger root of (2). At $`\lambda=0`$ it is $`2/(3(1-h))`$; the derivative of the quadratic in P there is $`4h/3`$, and its derivative in $`\lambda`$ is $`4(2h-1)/(9(1-h))`$. This gives the stated second bound by Taylor's theorem, uniformly, for example on $`[1/5,1/3]`$. The two entries cross as indicated by direct multiplication, so the first bound suffices below $`1/5`$. At $`h=1/3-u\lambda`$ the prefactor is $`1-(3u/2)\lambda+O_u(\lambda^2)`$ and the two entries at $`1/3`$ are $`32/27,1/2`$. This proves Theorem 1. $`\square`$

The strictness has a quantitative version. For any $`z>x`$ and positive integer N, write $`T_N(z)=\sum_{k>N}z^k/k!`$ and $`L=4/(9P)-1/3`$. Since $`F\preceq e^t`$ and $`F(z)\ge(1-P)e^z`$, one can strengthen the lower bound on $`F(x)`$ to

```math
L+(x/z)^N\big[(1-P)e^z-L-T_N(z)\big]_+ .
```

Indeed retain powers 1 through N at z and transfer them to x. The expression with $`F(0)`$ in place of L is nondecreasing in that argument, giving the claim.

Finally, suppose that $`P=1`$ and $`h=\tfrac13e^{-\lambda}`$. Then $`F(x)=1/9`$, so (14) and coefficientwise positivity force

```math
F(t)\equiv1/9,\qquad B(0)=1/3\quad\text{a.s.}
```

In particular (12) is exhausted by our chosen pairs for every $`m\ge1`$, and the triple test with $`i=0`$ is exhausted even on the scale $`q/b`$. More precisely the mass not accounted for, including tables outside the restrictions at the start of §5, tends to zero on the respective scales, in the indicated order of limits.

There is no contradiction within (10)–(11) alone. At this value of h take deterministic functions

```math
R(t)=\tfrac12 e^{gt}+\tfrac16 e^{h^2t/2},\qquad
       B(t)=\tfrac12 e^{jt}-\tfrac16 e^{-h^2t/2}.
```

Both have nonnegative coefficients since $`j\ge4/9`$ and $`h^2\le1/9`$. They satisfy (10) with red mass a and blue mass c, and
$`4RB=e^t-1/9`$, $`3B\preceq e^t`$. Each represents a subprobability in the normalization of §4. This verifies sharpness **only for these moment constraints at the boundary**, leaving the existence of true tables there open.
