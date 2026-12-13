# Polynomial patterns around almost every prime
## Independent factor partitions with a prime anchor or nearby prime choices

> **导读**　以几乎每个素数为中心，让多项式的参数在固定次幂长度内变化，或只取让指定坐标平移后为素数的参数。对各差都非常数的多项式，其余项的素因子对数列趋向独立 PD(1)。另证两个独立素数的外插项与任意分腿有界权解耦；仅在加入 p−1、q−1 两列的推论时，才以 OpenAI 的前驱素因子定理为输入。本文为研究稿，未经同行评议。

### 1. Two orders of sampling

For $n>1$, list its prime factors in decreasing order with multiplicity, take their logarithms, divide by $\log n$ and append zeros. Denote this vector by ${\bf p}(n)$. Use the compact space ${\cal D}$ of nonincreasing nonnegative sequences of sum at most 1 in the product topology. Write $\Pi$ for the Poisson–Dirichlet law with parameter 1, the decreasing rearrangement of

```math
1-U_1,\quad U_1(1-U_2),\quad U_1U_2(1-U_3),\quad\ldots
```

for independent uniform variables on $[0,1]$.

Take fixed polynomials $P_1,\ldots,P_k\in\mathbb Z[z_1,\ldots,z_b]$ of degree at most d, **all nonconstant and with all pairwise differences nonconstant**. In particular their leading terms need not be distinct. Let $X\to\infty$ through the positive integers, $[M]=\{1,\ldots,M\}$, and allow any lengths satisfying

```math
X^\theta\le M,\qquad M^d=o(X)
                                                        \tag{1}
```

for a fixed $\theta>0$. Write

```math
{\cal P}_X=\{p\in(X,2X]: p\text{ prime}\},\qquad
 Z(p)=\{m\in[M]:p+m\text{ prime}\}.
```

**Theorem 1.** Each of the following empirical laws converges in probability to $\Pi^{\otimes k}$.

1. Pick $p$ uniformly in ${\cal P}_X$. Form the empirical law of

```math
({\bf p}(p+P_i(z)))_{i=1}^k
```

over $z\in[M]^b$. Optionally restrict any fixed subset of coordinates $z_j$ to $Z(p)$ instead. In that case none of the $P_i$ may differ by a constant from a restricted coordinate polynomial $z_j$.
2. Pick p as above and independently pick $z$ uniformly in $[M]^b$. Form the empirical law of

```math
({\bf p}(q+P_i(z)))_{i=1}^k
```

over the primes $q\in(p,p+M]$.

Every empirical law uses the **actual number** of samples. An empty sample may be assigned any probability law. The assertions hold also if one samples the starting prime from any subset of relative density bounded away from zero. No prime number theorem in almost all intervals of length M is needed.

For example, take $M=\lfloor X^{1/5}\rfloor$. For almost every prime p as above, take the primes q in its forward window and write $m=q-p$. The proportion for which

```math
p-m,\qquad p+m^2,\qquad p+m^2+m
```

all have a prime factor larger than their own square root tends to $(\log 2)^3$. Without the prime restriction on m one can instead test $p+m,p+m^2,p+m^2+m$. These are continuity sets; the one-point probability is $\log 2$ by [the one-integer law][G]. Here and below the assertion about almost every choice in a growing finite set means convergence in probability, not an assertion about infinitely many samples on a joint probability space. Nothing here singles out $m=1$.

There is also a full-scale example. Let p and q be independent uniform members of ${\cal P}_X$.

**Theorem 2.** For all continuous $\Psi$ on ${\cal D}^2$, uniformly in arbitrary complex functions $a_X,b_X$ of modulus at most 1,

```math
\mathbb E_{p,q}a_X(p)b_X(q)
 \left[
 \Psi({\bf p}(2p-q),{\bf p}(2q-p))-\Pi^{\otimes2}\Psi
 \right]=o(1).                                         \tag{2}
```

Thus, taking as input the [prime-predecessor theorem in the OpenAI preprint][O], the four vectors for

```math
p-1,\qquad q-1,\qquad 2p-q,\qquad 2q-p
```

have joint limiting law $\Pi^{\otimes4}$. The input is needed only for the first two **marginals**. Formula (2) itself makes no use of that preprint or of an assertion for fixed shifts.

The main inputs to (1)–(2) are the [short-interval Gowers estimate after centering][G] and [Tao–Ziegler's polynomial transference and concatenation estimates][TZ]. We use their published theorem numbering below. No priority claim is made.

### 2. Decoupling criterion

Write $\lambda_X(t)=(\log X)1_{\{t\ {\rm prime}\}}$. In this and the next two sections we allow the larger range

```math
M\ge X^\theta,\qquad M^d\le C X                       \tag{3}
```

with fixed $C>0$.

**Lemma 3.** Let $S_0=0,S_1,\ldots,S_{D-1}$ be fixed integer polynomials in r variables of degree at most d, with all differences nonconstant, $D\ge2$. There is a distinguished slot $S_1$ with input

```math
F_1(t)=1_{\{cX\le t\le C'X\}}\,
                   (\psi({\bf p}(t))-\Pi\psi),                        \tag{4}
```

where $\psi$ is a fixed continuous real function, $0<c<C'$ are fixed, and the input is zero off the indicated range. For every other slot choose any function of its single argument bounded by 1 or by $\lambda_X$. Then, uniformly in those other inputs,

```math
\mathbb E_{X<n\le2X}\mathbb E_{m\in[M]^r}
                \prod_{j=0}^{D-1}F_j(n+S_j(m))=o(1).                \tag{5}
```

For prime-weighted slots we require support on $[cX,C'X]$, enlarging this fixed range if needed. Intervals here may have either convention at either end. The lemma itself supposes no positive lower bound on the frequency of a prime constellation.

By separating real and imaginary parts and scaling, take real inputs with (4) of modulus at most 1. We prove the lemma in §§3–4. In particular the estimate will not require the prime inputs to have small Gowers norms on intervals of length M. It is the *bounded* distinguished slot that must pass the uniformity test.

### 3. Reduction to short boxes of a bounded function

Set $N'=\lfloor C_0 X\rfloor$ with $C_0$ a sufficiently large fixed constant. In the notation of [Tao–Ziegler, (32)–(34)][TZP] take

```math
W=\prod_{\ell\le w,\ \ell\ {\rm prime}}\ell,\qquad
 N=\lfloor N'/W\rfloor,\qquad A=W^{1/\kappa}.
```

Here $1/\kappa$ is a sufficiently large fixed integer depending on the fixed dimensions and degrees, and w tends to infinity sufficiently slowly; use $d_0=1$ throughout their results. The coordinate cutoff $R=N^\kappa$ in (34) is below all the prime arguments in our application after the change of scale.

We include some details about residues. Write $n=Wu+b$ and $m=Wv+\alpha$, $b\in[W],\alpha\in[W]^r$. Take the length $M_0$ of each v-coordinate to be $\lfloor M/W\rfloor-1$, with $v\in[M_0]^r$. The total error from ignoring end strips and adjusting the m-normalization is $O(W(\log X)^D/M)$. For each j put

```math
b_j\equiv b+S_j(\alpha)\pmod W,\quad b_j\in[W],\qquad
 R_j(v)=\frac{b+S_j(Wv+\alpha)-b_j}{W}.
```

These are integer polynomials with coefficients $O(W^{d-1}+1)$, bounded by A. Differences retain their degrees. In particular $R_0=0$.

Work on the cyclic group $\mathbb Z/N$, using representatives $u\in[N]$. Cut off $F_0$ to $(X,2X]$. All other functions can be cut off to a symmetric interval about zero of length $O(X)$ containing all their arguments. If such an input takes negative arguments, periodize its values on its progression from that interval, setting it to zero elsewhere in the period. Since $NW$ is sufficiently large compared with the full range, the resulting values at $u+R_j(v)$ are precisely the desired values at $n+S_j(m)$ whenever the anchor is nonzero. For the targets and prime slots the support is positive and uses the ordinary representatives.

For every prime-weighted slot require $(b_j,W)=1$, since otherwise its contribution is zero. Multiply its input by $\varphi(W)/(2W)$ so the result is majorized by $\Lambda'_{b_j,W}$ as defined in (34) of [TZ][TZP]: on the support $\log t\ge(\log X)/2$. All bounded slots satisfy the required pointwise majorant $1+\Lambda'_{\tilde b,W}$ for **any** reduced residue $\tilde b$. The majorant does not require changing their actual residues, even if some are nonunits.

Let t be the number of prime-weighted slots. The relative number of surviving residue tuples is

```math
\prod_{\ell\mid W,\ \ell\ {\rm prime}}
 \left(1-\frac{1}{\ell}\,
          \mathbb E_{\alpha\bmod\ell}
           \#\{S_j(\alpha)\bmod\ell:j\text{ a prime slot}\}\right)
                 \ll (\varphi(W)/W)^t .                            \tag{6}
```

Indeed at every sufficiently large prime each pair coincides for only $O(1/\ell)$ of the parameters, by the polynomial zero bound, so the factor is $1-t/\ell+O(1/\ell^2)$. Thus the losses on undoing all the normalizations of prime inputs cost a bounded factor in total. The cyclic average has only the further factor $NW/X=O(1)$ relative to the n-average. It suffices to prove uniform cancellation on each progression **after** these normalizations.

Here is the exact application of the two estimates. By [TZ, Theorem 13, (56)–(57)][TZ], with slot 1 distinguished, the normalized average is bounded in magnitude by a constant times a fixed positive power of an averaged box norm of the transformed $F_1$, plus $o(1)$. Indeed $(\log N)^{1/\kappa}\le M_0\le AN^{1/d}$. The box norm has bounded order $D'$, is averaged over the parameter box of side $M_*=\lfloor M_0/A\rfloor$, and has directions of the form

```math
Q_i(v)[-M_*,M_*]
```

for nonzero polynomials of degrees between 0 and $d-1$, coefficients $O(A^{O(1)})$. Integer parts are understood in the direction intervals too.

Choose $A'=A^{C_1}$ for a fixed exponent large enough to dominate the coefficient bounds. By [TZ, Theorem 9, (19)–(20)][TZB], it will suffice that for some sufficiently large fixed s, uniformly in all $b_1\in[W]$,

```math
\max_{1\le q\le(A')^s}
       \|f\|_{U^s_{q[L]}(\mathbb Z/N)}=o(1),\qquad
 L=\lfloor (A')^{-2s}M_*\rfloor,\qquad f(u)=F_1(Wu+b_1).           \tag{7}
```

Use a common sufficiently large s for the finitely many possible orders. Here $N>(A')^{-1}M_*^d$ by (3) and the scale choices. The small norm threshold in Theorem 9 for each fixed desired accuracy does **not** depend on $A'$; its lower bound on $M_*$ may depend on $A'$, accommodated by the slow growth of w. As usual, one may impose the requirements successively for accuracies $1/j$ by delaying each increase of w, also observing the slow-growth requirements of Theorem 13. This step invokes Theorem 9 only for a 1-bounded function.

### 4. Verification on every required progression

By the multiset convention of [TZ][TZB], the $2^s$-th power in (7) is

```math
\mathbb E_{u\in\mathbb Z/N}\,
 \mathbb E_{v_i,v_i'\in[L]}
     \prod_{\omega\subseteq[s]}
       f\left(u+q\sum_{i\in\omega}(v_i-v_i')\right).                \tag{8}
```

Here f is real and all $2s$ shift variables are independent. We give details that allow (3) even at the full scale $M\asymp X,\ d=1$.

Take an integer $B=\lfloor X^{\theta/2}/(Wq)\rfloor$. Split all the shift intervals into complete blocks of length B. Incomplete tails cost $O_s(B/L)=o(1)$. Condition on any choice of blocks, writing $v_i=a_i+t_i,\ v'_i=a'_i+t'_i$ with the new variables in $[B]$. Translate u by a further independent $t_0\in[qB]$, without changing the complete u-average. Set

```math
Y=WqB,\qquad x_u=Wu+b_1 .
```

For all but $O(qB+1)$ values of u, the empty-vertex input is either identically zero or just

```math
g(x_u+z_0),\qquad
         g(t)=\psi({\bf p}(t))-\Pi\psi,\quad z_0=Wt_0\in W[qB].
```

Indeed only the endpoints of the support and the period need be excluded. In the latter case $x_u\asymp X$. The other inputs are bounded functions of

```math
z_0+\sum_{i\in\omega}(z_i-z_i'),\qquad
     z_i=Wqt_i,\quad z_i'=Wqt_i',\qquad\omega\ne\varnothing .
```

They absorb the fixed offsets involving $a_i,a_i'$ and u. This remains exact across a wrap of their cyclic indices: define them arbitrarily at unused arguments, and at multiples of W use the indicated translated cyclic input.

Embed the $2s+1$ variables in a prime field of order comparable to Y, with a sufficiently large fixed ratio depending only on s. Impose the progression indicators separately on $z_i,z_i'$, and use the target

```math
1_{[1,Y]}(z_0)1_{W\mid z_0}g(x_u+z_0).
```

Converting the product-box normalization to the complete average costs $O_s(W(Wq)^{2s})$. No wrap occurs in reading the linear forms on the box, by the choice of the prime. All nontarget forms, including the individual coordinate indicators, are nonproportional to $z_0$. The complete average is bounded by the cyclic Gowers norm of the target of order $s'=2s+2^s-1$, by Cauchy–Schwarz once per other factor as in [G, §5][G].

Expand $1_{W\mid z_0}$ into W additive phases with coefficients $1/W$ on the integer support. The triangle inequality and $s'\ge2$ bound this cyclic norm by a constant times

```math
\|g\|_{U^{s'}(x_u,x_u+Y]} .
```

Indeed any supported cube lifts to an integer cube by lifting its origin and adjacent vertices, taking the field sufficiently large depending on $s'$. On these cubes the linear phases cancel, whether or not they are characters of the ambient field. The normalizing factor for the indicator of the interval is bounded.

The average of these interval norms over the relevant u is at most W times a constant times the average over all integer starts in a fixed multiple range about X. The latter is $o(1)$ by [G, Theorem 1][G], since $Y\asymp X^{\theta/2}$; integer and continuous starts give identical interval averages up to endpoints. Use finitely many dyadic intervals, and let w grow sufficiently slowly to absorb the fixed powers of W and q in this argument. The bound is independent of the chosen blocks and $b_1$; the excluded u cost $O((qB+1)/N)=o(1)$ directly in (8). This proves (7) and Lemma 3.

### 5. Prime anchoring, in both orders

We prove Theorem 1 first for real products $\prod_i\psi_i$ of continuous functions of the individual partitions. Subtract the product of their means and telescope, leaving a centered factor in a distinguished slot. By scaling we may suppose the remaining inputs bounded by 1. It suffices to deal with one telescoping term

```math
T(n,z)=\prod_i f_i(n+P_i(z))
```

with one centered input. In view of (1) all arguments used below are in $[X/2,3X]$, so we may give all the inputs that support.

In the first order of sampling, let $J\subseteq[b]$ be the set of coordinates required to give primes. Then

```math
\mathbb E_{p\in{\cal P}_X}
 \left|\mathbb E_{z\in[M]^b} T(p,z)
                   \prod_{j\in J}\lambda_X(p+z_j)\right|^2=o(1).    \tag{9}
```

Indeed, insert $\lambda_X(n)$ on the anchor, using the prime number theorem for its total mass. Expand the square using independent copies $z,z'$. All polynomial differences in the expanded list are nonconstant. For the two copies this uses nonconstancy in their own variables, and within each copy this uses precisely the extra restriction concerning J. In particular the anchor itself occurs only once. Lemma 3 applies to this list, proving (9).

For the second order, similarly

```math
\mathbb E_{p\in{\cal P}_X,\ z\in[M]^b}
 \left|\mathbb E_{v\in[M]}
              \lambda_X(p+v)\,T(p+v,z)\right|^2=o(1).              \tag{10}
```

Now the list after squaring is

```math
0,\quad v,\quad v',\quad (v+P_i(z))_i,\quad
                                           (v'+P_i(z))_i .
```

Again every difference is nonconstant, even though the same z occurs on both sides. This use of independent offsets avoids treating a product of two prime weights on the same variable as if it were a single prime weight.

For normalization put $D_p=|Z(p)|\log X/M$. For every fixed $0<\rho<1$,

```math
\Pr_{p\in{\cal P}_X}(D_p<\rho)\ll \rho+o(1).       \tag{11}
```

Partition $(X,2X]$ into at most $X/M+1$ successive intervals of length at most M. Only the last $\lceil \rho M/\log X\rceil$ primes in each interval could be exceptional, since all later primes of that interval would be available. Divide by $|{\cal P}_X|$. Thus dividing the inner averages of (9) and (10) by $D_p^{|J|}$ and $D_p$, respectively, still gives convergence to zero in probability: first restrict to $D_p\ge\rho$, then let $\rho$ decrease. This proves both assertions for products. It uses neither an unproved uniform count of prime pairs nor an almost-all short-interval prime asymptotic at the small positive powers in (1).

Finite linear combinations and uniform approximation give the claims for continuous tests, then a countable dense family gives weak convergence in probability. The bounded continuity-set extension follows, for instance, by passing to almost surely convergent subsequences. Restricting the starting prime to a subset of fixed positive relative density multiplies exceptional probabilities by a bounded factor. This proves Theorem 1.

### 6. A full-scale four-term progression

In Theorem 2 the two outside terms are always positive and greater than 1 for integer $X\ge2$. First discard samples with either outside term at most $\delta X$, for fixed $0<\delta<1/4$. This costs $O_\Psi(\delta)+o(1)$ by the ordinary prime number theorem: such a sample has its smaller prime at most $(1+\delta)X$. Also omit the negligible diagonal $p=q$.

Consider $q>p$, writing $p=n,\ q=n+m,\ m\in[X]$. Normalize both primes with $\lambda_X$, at bounded total conversion cost. The slots in Lemma 3 have polynomials

```math
0,\qquad m,\qquad -m,\qquad 2m .
```

The first two inputs include the original prime weights $a_X,b_X$ and the dyadic restrictions. As before approximate $\Psi$ by sums of products and telescope each product, cutting both outside slots to $(\delta X,3X]$. The factor that is centered is now of the precise form (4), with that cutoff. Lemma 3 in the full range (3) gives $o(1)$ for each such term. Uniform approximation costs only the uniform error times an absolute constant, since the sum is over independent primes before restriction. The other ordering follows by exchanging p and q. Let $\delta\downarrow0$ to obtain (2).

Finally, take $a_X(p)$ and $b_X(q)$ to be continuous tests of ${\bf p}(p-1)$ and ${\bf p}(q-1)$. Assuming just [the displayed marginal limit in the preprint][O], its dyadic version follows by subtraction. Tests of finitely many coordinates suffice by compactness. Since the two primes are independent, (2) then gives the fourfold law by taking products and using uniform approximation. No recursive independence assumption about factors of prime predecessors is involved.

[G]: local-poisson-dirichlet-laws-for-prime-factor-patterns.md
[TZ]: https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B46C46EEC613F34152B7904E83EA0E3F/S2050508617000038a.pdf/polynomial_patterns_in_the_primes.pdf#page=41
[TZP]: https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B46C46EEC613F34152B7904E83EA0E3F/S2050508617000038a.pdf/polynomial_patterns_in_the_primes.pdf#page=27
[TZB]: https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B46C46EEC613F34152B7904E83EA0E3F/S2050508617000038a.pdf/polynomial_patterns_in_the_primes.pdf#page=21
[O]: https://github.com/openai/math/blob/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/build/sections/01-introduction.tex#L29-L44
