# Many targets on a minimal integer
## Positive-density families of prime cubes, with a power of the integer many representations at each vertex

> **导读**　若某整数有一个约数等于若干其他不同约数之和，而每个真约数都不再允许这样的等式，看似只能靠唯一的一条关系。这里证明，奇无方情形中依然有达到倒数和正确数量级的一族，其正比例的约数各有至少 m 的 0.0003 次幂种表示；还可以固定任意 K，让同一组 K 个素数的全部开关组合都能作目标。逐点下界仍限于所写尺度。本文为研究稿，未经同行评议。

### 1. Result

A **target** of m is a divisor a of m expressible as a sum of distinct divisors of m other than a. Count representations as subsets, not orderings. We work with the odd squarefree integers m that have a target, although no proper divisor of m has any target. Denote their set by $\mathcal V_o$, as in [Odd squarefree cores][O]. This is the minimality condition of the second sequence in [Benkoski–Erdős, p. 620](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4), not the requirement that a equal m.

Minimality imposes two restrictions on **each** identity: the terms including the target have gcd one and lcm m. Nevertheless the target may vary over a large family and each target can carry many identities. Below, a fixed positive fraction always means one independent of m, not an explicit numerical percentage.

Let $\delta=\log 2$, use natural logarithms and put

```math
\alpha=(1+\log\delta)/\delta,\quad
  H(X)=(\log X)^\alpha(\log\log X)^{-3/2},\qquad D(X)=H(X)/\log X .
```

Call a target rich if

```math
m^{.30}<a<m^{.31},\qquad
        \#\{\text{representations of }a\}\ge m^{.0003}.
```

For $K\ge0$ a K-cube is the family $a_0 d$ over **all** divisors d of a product of K distinct primes dividing m but not $a_0$.

**Theorem.** For each fixed integer $K\ge0$ there is $c_K>0$ such that the following subfamily $\mathcal W_K$ has the bounds below. Keep $m\in\mathcal V_o$ for which at least $c_K\tau(m)$ pairwise disjoint K-cubes consist entirely of rich targets. All the cubes for m must use the same K primes. Here $\tau$ counts divisors. Then

```math
\begin{split}
 \sum_{\substack{m\in\mathcal W_K\\ m\le X,\ P^+(m)>X^{.1}}}m^{-1}
        &\asymp_K H(X),\\
 \sum_{\substack{m\in\mathcal W_K\\ y<P^+(m)\le y^2}}m^{-1}
        &\asymp_K H(y),\\
 \mathbb P\big\{n_{\le y^2}\in\mathcal W_K,\
         \#\{p\mid n:y<p\le y^2\}=4\big\}&\asymp_K D(y).
                                                        \tag{1}
\end{split}
```

Here $P^+$ is the largest prime factor, $n_{\le z}$ the part of n supported on primes up to z, and the probability is natural density or relative density among odd squarefree integers.

For some constant $.82<A<.85$, for every sufficiently large integer j, $t=2^j$ and

```math
A+4\cdot2.604\le(\log X)/t\le A+4\cdot2.606
```

we moreover have

```math
\#\{m\in\mathcal W_K:\ .67X<m<.86X,\ \tau(m)=16t\}
                   \asymp_K X D(X).                               \tag{2}
```

This last assertion concerns scales of positive lower logarithmic density, not all X. No uniformity in K or priority is claimed.

For $K=0$ the theorem follows by counting incidences in [O]; this part needs no new sieve. A positive fraction of targets alone does not imply the cube assertion: a parity constraint on the number of prime factors could forbid even one edge. We obtain the stronger conclusion by comparing different rows of the construction in mean square at the **same** prime tuple. In this comparison we sieve only for rough integers. No asymptotic for a prescribed two-row system in primes is used.

### 2. Incidences without the cube constraint

Here and below take the odd squarefree cores b of [O, §§2–4], so that

```math
\tau(b)=t,\quad At\le\log b\le(1+4\cdot10^{-7})At,\quad
 \sigma(b)\le3b,\qquad\sum_b 1/b\gg H(\exp t).
```

There are $\gg\log b$ scales T, divisors of b in $[b^{.9999},b]$ separated by ratios at least two. For an ordered quadruple of these, repetitions allowed, write

```math
P=\left(\frac{X\prod T_i}{4b}\right)^{1/4},\quad
 Y_1=3P/T_1,\quad Y_i=P/T_i\ (i=2,3,4),\quad V=\prod Y_i=3X/(4b).
```

Take primes $q_i\in Y_i I_i$, $I_1=[.9,1.1]$, $I_i=[1,1.01]$ for $i>1$.
For independent subset sums on b, retaining each available bit with probability $1/2$, set

```math
x_0=U_*,\quad x_1=T_1-U_{T_1},\qquad x_i=T_i+U_{T_i}\quad(i>1),
```

where $U_*$ uses all divisors, $U_T$ the set in [O, §4] of total $\le .01T$ excluding T. Define

```math
Z(q)=\Pr\left(x_0-x_1q_1+\sum_{i=2}^4x_iq_i=0\right).
```

In this notation [O, (9), (11)] give

```math
\sum_q P Z(q)\gg V/(\log b)^4,\qquad
 \sum_q(P Z(q))^2\ll V/(\log b)^4.                              \tag{3}
```

The prime tuples number $O(V/(\log b)^4)$. Thus at least $\gg V/(\log b)^4$ satisfy $P Z(q)\ge c$ for a fixed $c>0$, by first discarding the smaller values and then using Cauchy–Schwarz. By [O, §§6–7] repeated primes and **all** tuples making some proper divisor of $m=b\prod q_i$ represented cost $o(V/(\log b)^4)$ per box, without weighting by Z.

Each surviving tuple has rich target $T_1q_1$. Indeed the log of m is between $11.23t$ and $11.28t$, that of each $q_i$ between $2.603t$ and $2.607t$, giving the target size bounds. Every bit assignment satisfying the equation gives a different subset: the five columns have distinct large-prime parts $1,q_1,\ldots,q_4$, and the first prime's column excludes $T_1q_1$. For $i>1$ the term $T_iq_i$ is always included. By [O, §§2,6], with $\beta=\delta/A-.001>.814$, the probability of each assignment is at most $b^{-5\beta}$ and

```math
P b^{-5\beta}<e^{-.004t}.
```

Consequently the number of representations is at least $c e^{.004t}>m^{.0003}$ for t large.

**Vary the first scale as well.** For fixed $T_1$ the ordered boxes as $T_2,T_3,T_4$ vary are disjoint by the ratios $q_i/q_1$. Over **all** these scales the prime tuples, counted just once, number

```math
O(V/\log b).
```

In fact each prime is between $b^3$ and $b^4$. Sum over the first three using bounded reciprocal sum on this interval; for the fourth use the prime-count upper bound up to $O(V/(q_1 q_2 q_3))$, whose log is $\gg\log b$ whenever the range contributes. On the other hand we have $\gg V$ incidences of prime tuples with distinct $T_1$'s, by (3) summed over the four scales. A tuple has $O(\log b)$ incidences. Hence $\gg V/\log b$ tuples each have $\gg\log b$ different rich targets, all with the same large prime $q_1$.

This proves the lower bound in (2) for $K=0$ on summing over b: the four primes are the largest four and hence recover b and the tuple up to $4!$ choices. The rest of the passage to (1) is given in §7. Next we show that the incidences can be required to come in entire cubes.

### 3. Moving a scale without moving the box

Keep the notation of [O, §§3–4]: $t=2^{a+k+L}$, $M=2^L,\ N=2^J,\ MU=At,\ \eta=10^{-7}$. The indices J and L are fixed before a, and k tends to infinity. In addition to the requirements there, take L so large that $2^K N/M<10^{-6}$. For any one retained b choose one valid construction of it. Its last L primes $\pi_1,\ldots,\pi_L$ encode a binary translation array: $\Pi_h$ is the product of the primes $\pi_{J+1},\ldots,\pi_L$ indicated by the bits of h, low bit first. Thus

```math
hNB\le\log\Pi_h\le hNB+\eta U,\qquad
                  (1+\eta)U\le B\le(1+2\eta)U .
```

The surviving starts of the single period in [O, (8)] give scales $T^0$, numbering $\gg_K\log b$, with $2U\le\log T^0\le NB-2U$. None uses a prime indexed above J. For each start use **all** the translates

```math
T_h=\Pi_h T^0,\qquad M/N-2^K\le h<M/N.                       \tag{4}
```

Every $T_h$ is at least $b^{.9999}$, by the lower bound $(M-2^K N)U$ on its log. The translations keep the spacing and can only shorten inter-period distances compared with the artificial period $NB+\eta U$ in [O]. Since no search back by $.97\log b$ reaches a negative period, [O, (8)] is valid at all these starts. Any earlier period ends more than $3U$ before the current start.

Modify the available bits of $U_T$ slightly: take all divisors up to $T/(1000t^2)$ instead of $T/(1000t)$, together as before with all the small-seed copies beginning at chain starts $\le\log T-s_*-10$, where $\exp s_*$ is the sum of the small seed's divisors. Use the union. This retains all estimates of [O, §2]. Indeed the cutoff still exceeds $b^{.96}$, [O, (5)] still gives at least $\beta\log b/\delta$ bits below the cutoff since only $O(\log t)$ is subtracted from the argument, and the real estimate [O, (4)] uses just the chain copies. These sets also have the following coupling:

```math
\max_{h,h'}\left|
          \frac{U_{T_h}}{T_h}-\frac{U_{T_{h'}}}{T_{h'}}\right|
                 \ll 1/t+e^{-2U}.                                 \tag{5}
```

In fact the copies at eligible earlier starts **within the current period** are identical after dividing by $T_h$; use the very same bits there. All copies in earlier periods cost $O(e^{-2U})$ after normalization by the gap, fixed size of the seed and spacing. The remaining small divisors have normalized sum $\le1/(1000t)$. Use arbitrary independent bits on the remaining positions in each marginal.

Choose four low scales and translate them all by the same $\Pi_h$. Then $P_h=\Pi_h P^0$ while $Y_i,V$ stay unchanged. For each h let $Z_h$ use the corresponding bit laws as in §2. Choose a smooth $w:\mathbb R^4\to[0,1]$ supported inside $\prod I_i$, equal to one on
$[.95,1.05]\times[1.002,1.008]^3$. The first inequality of (3) holds even on this smaller box, with $P_h,Z_h$. In the real integral of [O, §5] or [Q, §3] the forced first normalized coordinate is between $1.002$ and $1.008\cdot1.01/.99$ when the others lie in the last three trimmed intervals; the minor and major arc estimates there are unaffected by these fixed interval trims. The second bound of (3) holds on the whole box since the three core estimates are unchanged.

We prove the following comparison, writing $q/Y=(q_i/Y_i)_{i=1}^4$:

```math
\frac{(\log b)^4}{V}\sum_{q\ {\rm prime\ tuple}}w(q/Y)
                     |P_h Z_h(q)-P_{h'} Z_{h'}(q)|^2=o(1),           \tag{6}
```

uniformly over the allowed b, scales and pair of translates. The comparison is not an assertion that a given representation can be scaled into a second one; such a scaling would clash with minimality.

### 4. Two independent rows

For a mixed moment take independent rows x and $x'$ from periods h and $h'$, writing $T_i=T_{i,h}$, $T'_i=T_{i,h'}$, $P=P_h,\ P'=P_{h'}$. We allow $h=h'$. Interchange the rows so $T'_i/T_i=P'/P\le1$. Let C be the integral two-by-four matrix with rows $(-x_1,x_2,x_3,x_4)$ and its primed version, and let $c=(x_0,x'_0)^{\rm t}$. Write

```math
D_{ij}=x_i x'_j-x_jx'_i,\qquad
 \rho=\max_{1\le i<j\le4}|D_{ij}|/(T_iT'_j).
```

The variable minors agree with these determinants up to sign. When $\rho>0$, write g for their gcd, G for the gcd of all two-row minors of the augmented matrix $[C\ c]$, and F for the product of the absolute values of the nonzero variable minors.

Here are the uniform estimates needed below:

```math
\mathbb E[(G/\rho)^{1.01};\rho>0]\ll1,\qquad
 \mathbb E[(F/\varphi F)^s;\rho>0]\ll_s1\quad(s>0).                 \tag{7}
```

The calculations of [O, §6] apply to different periods. To detail the angle issue, conditional on x and $x'_1$, the event $\rho\le v$ restricts $x'_i$, $i=2,3,4$, to intervals of length $O(vT'_i)$. This gives cost $O(v^{1.02})$ for $v\ge b^{-.965}$. For $d/v\le b^{.965}$, low bits through $\max(b^{.02},d^{.98})$ have total $o(v b^{.9999})$ so that the angle can be enlarged to $2v$ and the low bits then used for the congruences. With d dividing every augmented minor the additional cost is $O(\tau(d)d^{1-5\cdot.76})$, as seen by conditioning on $\gcd(d,x_0,\ldots,x_4)$ and testing scalar multiples modulo the quotient. For the alternative bound, the four variable pairs lie in a slab of height $O(vb)$ about a line of slope $x'_1/x_1=O(1)$, by the ordering of the two rows. Thus the same $O(1/v)$ slope bins and determinant lattice count as in [O, (13)] give cost $O(b^{1.86}\tau(d)d^{-4}v^3)$ on $0<\rho\le v$. This recovers both ranges of that estimate, hence the first bound of (7). The proof of the second in [O, §6] uses only independence and residue bounds; in particular for a variable minor
$\Pr(p\mid D_{ij})\ll p^{-.08}$ for primes $p\le b^3$, and its chance of vanishing is $O(b^{-\beta})$.

For $\rho>0$, normalize the real system as

```math
B_* u+d_*=0,\quad
 B_*=\operatorname{diag}(P^{-1},P'^{-1}) C\operatorname{diag}(Y_i),
 \qquad d_*=\operatorname{diag}(P^{-1},P'^{-1}) c .
```

Write $\mathcal J$ for its real section integral: solve two coordinates with largest absolute minor of $B_*$, integrate $w(u)$ in the two remaining coordinates on that graph, and divide by the absolute solved minor. This is independent of the chosen nonsingular pair by change of variables. It is $O(1/\rho)$ since the largest absolute normalized minor is between $\rho$ and $3\rho$. It is uniformly continuous on our bounded parameter set away from $\rho=0$, using each nonsingular minor locally. Put $\mathcal J=0$ at rank below two.

It follows that the values $\mathbb E\mathcal J$ for **all four** choices of two independent rows from h and $h'$ differ by $o(1)$. Indeed couple each row separately by (5), and note $d_*=o(1)$ deterministically. The small-angle tail $\mathbb E[\mathcal J;0<\rho<\epsilon]\ll\epsilon^{.01}$ is uniform by (7); using a continuous cutoff in $\rho$ proves the claim.

### 5. A mixed rough moment

For a large fixed integer R (a sieve parameter, not the core block length in [O]), put

```math
S=4R+6,\qquad z=b^{1/(4S)},\qquad M_z=\prod_{p\le z}(1-1/p)^4 .
```

A rough tuple is an integer tuple with no prime up to z dividing its coordinate product. We claim

```math
\frac1{V M_z}\sum_{q\ {\rm rough}} w(q/Y)PZ_h(q)P'Z_{h'}(q)
          =\mathbb E\mathcal J+O(e^{-R})+o_R(1).                   \tag{8}
```

The coefficient of $e^{-R}$ is independent of R. In particular we first let b grow with R fixed.

Expand the left side using independent rows. If $\rho=0$, compatibility requires the entire second row to be a rational multiple of the first, at ratio in $(0,2]$ with denominator dividing $h_0=\gcd(x_1,\ldots,x_4)$. Hence the conditional cost is $O(h_0 b^{-5\beta})$. The unsieved one-row grid has $O(Vh_0/P)$ solutions, and $\mathbb E h_0^2\ll1$ by [O, (12)]. Thus the normalized contribution is $O(M_z^{-1}P'b^{-5\beta})=o_R(1)$. When rank is two the analogous unsieved bound is $O(VG/(PP'\rho))$ by [Q, (16)] or the projection below. Pairs with a vanishing variable minor contribute $o_R(1)$ by (7), Hölder and their $O(b^{-\beta})$ probability, since $M_z^{-1}\ll_R(\log b)^4$.

Consider now rows with all six variable minors nonzero. If $Cq+c=0$ has no integral solution, set $\mathfrak S_z=0$. Otherwise $g=G$ and the integral solutions form an affine translate of the saturated rank-two kernel $\Lambda$. Let $\delta_p$ be the fraction in that translate modulo $p\Lambda$ having all four coordinates nonzero modulo p. Set

```math
\mathfrak S_z=G\prod_{p\le z}
                               \frac{\delta_p}{(1-1/p)^4}.          \tag{9}
```

Set this factor to zero also on the previously discarded rows. For $p\nmid F$, any two coordinates of the solution modulo p are independent uniform: the complementary minor is a unit and the integral affine plane fills the reduced one by saturation and rank. Thus $\delta_p=1-4/p+O(1/p^2)$. For all p either a coordinate vanishes identically, or $1-\delta_p\le4/p$, by the linear projection from the affine plane. Therefore

```math
0\le\mathfrak S_z\ll G(F/\varphi F)^4,\qquad
                   \mathbb E(\mathcal J\mathfrak S_z)^{1.004}\ll1   \tag{10}
```

by (7) and Hölder. The same moment bound holds with $\mathcal J$ replaced by $1/\rho$ on the retained rows.

Here are the grid and sieve details giving (8) with $\mathbb E(\mathcal J\mathfrak S_z)$ in place of $\mathbb E\mathcal J$. On solvable rows solve for the chosen columns i,j of §4, with unnormalized absolute determinant $\Delta=|D_{ij}|\ll b^2$. The projected grid is an affine lattice of index $\Delta/G$ with difference lattice containing $\Delta\mathbb Z^2$, by the index of the solved columns in the full column lattice. For a squarefree $d\le b^{1/4}$, imposing $d\mid\prod q_i$ selects the fraction $\prod_{p\mid d}(1-\delta_p)$ of its residue classes modulo the projected $d\Lambda$, by the Chinese remainder theorem. These classes lift to unions of grid classes of step $d\Delta$. The resulting weighted count, multiplied by $PP'/V$, is

```math
G\mathcal J\prod_{p\mid d}(1-\delta_p)
            +O\left(\frac{G}{\rho}\frac{d\Delta}{b^{3.06}}\right).
                                                                    \tag{11}
```

Indeed $w$ on the normalized graph has bounded support in the two free variables and bounded first derivatives since the solved **normalized** minor was maximal, so every slope is bounded by one. The Riemann sum error per grid class in normalized area units is $O(d\Delta/b^{3.06})$ by [O, (9)]. The density $G/\Delta$ and free-variable area factor $V/(Y_iY_j)$, after rescaling by $PP'/V$, give G divided by the absolute normalized solved minor, as required. This argument also gives the unsieved grid bound, without assuming all minors are nonzero.

If any local factor up to z is zero, there are no rough solutions. Otherwise use [V, §5] on the events in (11). In blocks $z^{2^{-j-1}}<p\le z^{2^{-j}}$ the sums of $1-\delta_p$ are bounded and the products of $\delta_p$ bounded away from zero, by Mertens, the union bound and $\delta_p\ge p^{-2}$ at the finitely many small primes. Truncate inclusion-exclusion at $2(R+j)$ in each block, subtracting the first omitted count in one block at a time for the lower bound. In the independent model the sum of the relative first omitted expectations is at most

```math
C\sum_{j\ge0}\frac{C^{2(R+j)+1}}{(2(R+j)+1)!}
                           \ll e^{-R}.
```

The upper and lower model bounds thus have relative errors $O(e^{-R})$. Every sieve coefficient has absolute value at most one, and $d\le z^{4R+6}=b^{1/4}$. The total error in (11) is $O((G/\rho)b^{-.56})$. After averaging and dividing by $M_z$, use (7), (10) to obtain

```math
\frac1{V M_z}\sum_{q\ {\rm rough}}w(q/Y)PZ_h(q)P'Z_{h'}(q)
         =\mathbb E(\mathcal J\mathfrak S_z)+O(e^{-R})+o_R(1).
                                                                    \tag{12}
```

### 6. Removing the local factors in the mean

The intercept column is essential here. Its two entries are independent of each other and of all four variable columns. For $L_0=\prod_{p\le A_0}p^e$ fixed, introduce

```math
\mathfrak S[A_0,e]
     =\prod_{p\le A_0}p^{2e}\Pr_{u\in((\mathbb Z/p^e)^\times)^4}
                                    (Cu+c\equiv0\bmod p^e)
```

with uniform u. For this paragraph set the product to zero on rows with a zero variable minor, an exclusion depending only on C.

**Bounds and stabilization.** At a prime p let the Smith exponents of C be $v_1\le v_2$, so $v_1+v_2=v_p(g)$. If the congruence is soluble, the analogous factor before restricting the coordinates to units is
$p^{\min(v_1,e)+\min(v_2,e)}$. This is at most $p^{v_p(G)}$: the intercept is a column combination modulo $p^e$, hence its minors are divisible by $p^{\min(v_1+v_2,v_1+e)}$. The unit restriction loses at most the factor $(1-1/p)^{-4}$. If $e>v_2$, solubility modulo $p^e$ is equivalent to solubility over the p-adic integers. In the soluble case reduction of the congruence solutions to level one is uniform on the reduction of the p-adic affine plane, by the same Smith form: the two constrained coordinates in Smith coordinates are already fixed modulo p, the two free ones uniform. If there is an integral solution this reduction agrees with the one in (9) by the integral Smith form. Outside F all Smith exponents vanish and the same good-prime estimate applies even without a global solution. Consequently (10) holds uniformly also for $\mathfrak S[A_0,e]$.

We show that, in the order $b\to\infty$, $e\to\infty$, $A_0\to\infty$, the expected absolute difference of these two factors weighted by $\mathcal J$ tends to zero. It suffices by (10) to discard events of probability tending to zero in this order.

* For each fixed $p\le A_0$ the chance of $p^e\mid g$ tends to zero. Indeed in the equation $p^e\mid D_{12}$ either $p^{\lceil e/2\rceil}\mid x_1$ or $x'_2$ is prescribed modulo at least $p^{\lfloor e/2\rfloor}$, giving the assertion by [O, (12)].
* Except with vanishing probability, for **every** $p>A_0$, C has rank two modulo p even after any one of its columns is deleted. To see this, fix any three columns. For $p\le b^{.97}$ the probability of rank at most one is $O(p^{-1.52})$: if a pivot vector is nonzero modulo p, each remaining vector has one coordinate prescribed given the other, by collinearity. The all-zero case is smaller. Use independence and [O, (12)], then sum. For $p>b^{.97}$, if a nonzero pivot exists, it and a second column determine a nonzero integer minor, hence $O(1)$ possible such prime divisors. Condition on those two columns and use the third: one coordinate has residue probability $O((1+b/p)b^{-\beta})=o(1)$. Take a union over pivot choices. If all three vanish, a positive entry in the first column supplies $O(1)$ candidate primes and one independent entry suffices to finish. These tests bound the probability on the retained rows by using independence **before** imposing the nonzero-minor conditions.

Outside the discarded events all prime divisors of g occur in $L_0$ to strictly more than their multiplicities. Thus integral solubility is detected by the fixed congruences, since the column-lattice quotient has order g. For $z>A_0$ the factors with small primes in (9), including their part of G on soluble rows, are exactly those of $\mathfrak S[A_0,e]$. For $p>A_0>8$ each coordinate on the reduced plane is nonconstant by the rank-after-deletion property. The log of the remaining product therefore has absolute value at most

```math
C\sum_{p>A_0}p^{-2}
                 + C\sum_{\substack{p>A_0\\p\mid F}}p^{-1}.
```

This tends to zero in probability by the single-minor bound in §4, since each nonzero minor is $< b^3$. The argument also covers zero products at a small prime, when both factors vanish. Uniform integrability now proves the required comparison.

Finally replace $\mathcal J$ by the section integral with $d_*=0$, at cost $o(1)$ by continuity, (7) and (10). For fixed $L_0$, the independent intercepts are asymptotically uniform modulo $L_0$, uniformly in b in the allowed family: there are at least $2^{k-O_{L_0}(1)}$ bits at divisors coprime to $L_0$, so all nontrivial Fourier coefficients vanish in the limit. Conditional on C with no zero minor, the mean of $\mathfrak S[A_0,e]$ is therefore $1+o_{L_0}(1)$: for each fixed unit tuple exactly one intercept vector is required modulo $L_0$. The modified section integral depends only on C and the deterministic scales. Removing the zero-minor exclusion costs $o(1)$ in its expectation by (7). Taking the indicated limits proves
$\mathbb E(\mathcal J\mathfrak S_z)=\mathbb E\mathcal J+o(1)$, so (12) gives (8).

### 7. Transferring the comparison and counting the cubes

Apply (8) to the two diagonal moments and to the mixed moment. The three real expectations differ by $o(1)$ by §4. Thus the weighted sum of the squared difference in (6) **over rough tuples**, divided by $VM_z$, is $O(e^{-R})+o_R(1)$. It dominates the corresponding prime sum since $w\ge0$ and all primes in the box exceed z. Mertens gives $(\log b)^4 M_z\ll S^4$. For each sufficiently large fixed R the limit superior in (6) is at most $C(4R+6)^4e^{-R}$, with C independent of R. Sending R to infinity gives (6).

Fix one period in (4). As in §2, using the trimmed box, $\gg V/(\log b)^4$ prime tuples there satisfy $P_hZ_h\ge c$. All but $o_K(V/(\log b)^4)$ of these have $P_{h'}Z_{h'}\ge c/2$ simultaneously in **every** period of (4), by (6) since w equals one there. Discard repeats and proper-divisor obstructions by the very same deletion count of §2. The tuples left have rich targets

```math
q_1 T_1^0\Pi_h \qquad(M/N-2^K\le h<M/N).
```

These form one K-cube on $\pi_{J+1},\ldots,\pi_{J+K}$, since the high $L-J-K$ bits are all one and the lower K bits run freely. Different $T_1^0$'s for an ordered tuple produce disjoint cubes: none contains any of those tail primes in its low part. There are $\gg_K\log b$ choices for each of the four low scales. For each first low scale the ordered boxes are disjoint, and the tuple upper bound over all choices in §2 still holds. Thus the incidence argument gives $\gg_K V/\log b$ tuples each with $\gg_K\log b$ disjoint cubes. This is $\gg_K\tau(m)$ cubes since $\tau(m)=16t$ and $\log b\asymp t$. It proves the lower bound in (2).

For the lower bounds in (1) use [O, §7]. For clarity, put $(\log X)/t=A+4\lambda$. Each of the four large primes has log within $.0002t$ of $\lambda t$, and every core prime has log below $.851t$. Any fixed subinterval of positive length of $[2.604,2.606]$ for $\lambda$ gives $\gg_K H(\exp t)$ reciprocal weight by using successive X's of ratio two, since the intervals in (2) are disjoint at that spacing. To work up to a given bound choose the largest dyadic t with $(A+4\cdot2.606)t$ at most the log of that bound. To work in the prime window take $\log y\le 2.605t<2\log y$; use $[2.6043,2.6046]$ if $\log y\le2.604t$, and $[2.6054,2.6057]$ otherwise. Then exactly those four primes are in the window and there are none larger. Prescribing the part up to $y^2$ to be each of these m costs probability comparable to $1/(m\log y)$ in either density, by [O, (14)]. All matching upper bounds follow by containment in [O] and the unrestricted upper bounds [U, (1)].

[O]: odd-squarefree-cores.md
[Q]: four-primes-and-pointwise-counting-for-one-divisor.md
[V]: one-divisor-against-a-sum-of-other-divisors.md
[U, (1)]: the-last-logarithm-for-one-divisor.md
