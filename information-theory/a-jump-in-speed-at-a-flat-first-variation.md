# A jump in speed at a flat first variation
## The exceptional half-integer resonance of two grids

*Research draft. This is an interval minimization problem; it does not give an additional finite-code expansion. No external review or formal verification.*

> **导读**　相邻两格看到的势能恰好互补时，一阶平均完全平坦。要看见锁相，伸缩比必须偏得更远，与格距比误差同阶。这次两把尺都能靠格内振荡获益。消去这些自由度，新的有效势能在最低点有尖角。
>
> 这个尖角改变了解锁的方式。先取连续极限，再从滑移侧靠近锁相区，平均转速不降到零，而是趋于严格正的大小。临界处每一个中间转速都能由近优构形实现。这里的结论限于这个极限次序，不声称任意给定误差下的最优构形不连续。

### 1. The second scale

We continue [A, Alternating strains at a half-integer grid resonance](alternating-strains-at-a-half-integer-grid-resonance.md). We use its definitions and estimates, particularly [A, §§3–4], and its inputs [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md), §§2,4–6, and [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), Theorems 1–2. Throughout take

```math
      k=2\delta+1\ge3,\qquad M=j+1/2,\qquad
      \delta,j\ \text{integers},\quad j\ge0,\qquad N=2M .
```

Fix $`c,b>0,\ p=c/(c+b)=k/(2k-1),\ q=1-p`$. Thus $`a=kq/(k-p)=1/2`$, precisely the case of vanishing first potential in [A, (3)]. We vary the two parameters

```math
        B=k+d,\qquad l=M+r,\qquad
         d=t\sigma,\quad r=t\tau,\qquad t\downarrow0 .             \tag{1}
```

In particular d is now of order t, not restricted to order $`t^2`$. Put

```math
      \beta=(B-p)/q,\quad w=b\beta^2(1+p)/12,\quad
                       c_0=6(l^3w-c(2-p)/12)>0.
```

Grids are jointly stationary, locally finite and unbounded in both directions, with total intensity $`1+1/l`$. Write $`e_i(s)=(s-u)(v-s)`$ on a cell $`[u,v]`$ of grid i, calling grid zero the root and grid one the leaf. The normalized gain over the independent optimum is

```math
 G(r,d)=l^3+l^2-\frac1w\inf E f(0),\qquad
 f(s)=c_0 e_0(s)+\min_v\{c[v^2+e_0(s+v)]
                      +b[v^2+\beta^2e_1(s+v/\beta)]\}.
```

As in [A], by [P] we may restrict to fixed compact positive gap bounds for lower estimates, and the value for n total cells on length $`n/(1+1/l)`$, with both grids containing the endpoints and both shifted arguments restricted to the interval, has an additional $`O(1/n)`$ error.

Use the one-periodic even function

```math
 P_1(x)=\begin{cases}
          x^2,&0\le x\le1/4,\\
          1/8-(1/2-x)^2,&1/4\le x\le1/2 .
        \end{cases}
```

In particular $`P_1(x)+P_1(x+1/2)=1/8`$. The following constants and functions specify the answer. Bars denote means over a period. Unless stated otherwise the period is $`1/2`$.

```math
 \begin{gathered}
 C=\frac{12}{k(k-1)(3k-1)},\qquad
       \alpha=\frac{Mk}{k^2-1},\quad D_0=\frac C{4k(k-1)},\\
 S=(P_1')^2,\quad L=-\frac{C(k^2-1)}{2M}P_1',\qquad
   \lambda=\frac{C^2(k^2-1)^2}{48M^2},\qquad L^2/12=\lambda S,\\
 K_0=\frac{3M}{M+1},\qquad K=K_0-\lambda S,\quad
       b_*=\alpha\lambda/12,\\
 U=U_0-U_1 S,\qquad
 U_0=\frac{D_0}{24}-\frac{C^2 j}{384 M^3},\qquad
 U_1=\frac{D_0}{2}+\alpha^2\lambda+\frac{C^2j}{48M^2}.
 \end{gathered}                                                    \tag{2}
```

Here L changes sign under the half-step. We have $`\overline S=1/12`$. In fact for a uniform phase S has the law of $`x^2/4`$ with x uniform on $`[0,1]`$. Also $`K\ge.9K_0`$ by [A, (3)] and $`K_0\ge1`$. The potential U has a unique minimum on the half-circle at $`1/4`$, with

```math
 U_*=\min U<0,\qquad
                   U(1/4+x)-U_*=U_1(2|x|-4x^2)\quad (|x|\le1/4).
                                                                    \tag{3}
```

Set

```math
    W=\sigma^2 U,\qquad J=K_0\tau+\sigma b_*,
              \qquad \Theta=\overline{\sqrt{K(U-U_*)}}>0 .
```

If $`|J|\le|\sigma|\Theta`$, called lock, set $`z=\sigma^2 U_*`$. Otherwise take the unique $`z<\sigma^2 U_*`$ such that

```math
                      \overline{\sqrt{K(W-z)}}=|J|.                \tag{4}
```

**Theorem 1.** Uniformly for bounded $`\sigma,\tau`$,

```math
             \boxed{\quad G(t\tau,t\sigma)
                         =-t^2(K_0\tau^2+z)+O(t^{5/2}).\quad}      \tag{5}
```

One has $`G(r,d)\asymp r^2+d^2`$ near the origin. In particular
$`G(0,d)=-U_*d^2+O(|d|^{5/2})`$.

For instance $`k=3,\ M=1/2`$ gives $`K_0=1,\ \lambda=1/3,\ b_*=1/192,\ U_0=1/2304,\ U_1=13/768`$. At exact spacing the gain is $`35d^2/9216+O(|d|^{5/2})`$.

**Corollary 2.** For all sufficiently small fixed $`d_0>0`$ and $`r\ne0`$, every minimizing d for G on $`[-d_0,d_0]`$ satisfies as $`r\to0`$

```math
               d=-s_*r+O(|r|^{5/4}),\qquad
                         0<s_*< K_0/(\Theta+b_*).
```

Here $`s_*`$ is the unique maximizer of $`z`$ for $`\tau=1,\ \sigma=-s`$ over real s. Thus the least gain is displaced linearly, not quadratically as for the other half-integer resonances in [A].

### 2. The speed at the boundary

Let $`F_i`$ take integer values at knots and increase linearly by one on every gap. Integer origins are immaterial. Write

```math
     \phi=F_0-MF_1-\delta M\pmod{1/2},\qquad v_t=M\phi'/t.
```

Use the spatial law, e.g. at the origin, not a law sampled at knots.

**Theorem 3.** Fix $`\sigma\ne0,\tau`$. For near-minimizing stationary grids with common gap bounds and normalized cost within $`o(t^2)`$ of optimal, in strict lock $`\phi`$ tends to the point mass at $`1/4`$ and $`Ev_t\to0`$. Outside lock the limiting phase law and mean speed are

```math
 \frac{\sqrt{K/(W-z)}}{\overline{\sqrt{K/(W-z)}}}
     \ \text{times uniform probability},\qquad
            \lim Ev_t=\frac{\operatorname{sgn}J}
                             {\overline{\sqrt{K/(W-z)}}} .         \tag{6}
```

In particular the magnitude of this speed, on approaching either endpoint of lock from outside, tends to

```math
                     |\sigma|/\overline{\sqrt{K/(U-U_*)}}>0 .
```

At either endpoint all possible limiting pairs of law and mean speed are exactly the closed segment between the stopped answer and (6) evaluated at the boundary. The coefficient on the right of (5) has unequal one-sided derivatives in $`\tau`$ there.

This differs from the reciprocal-logarithmic onset for a quadratic minimum. The reason is the integrability of the inverse speed in (6) even at the boundary. To see why the minimum has a corner at all we need the hidden adjustment over N consecutive root cells in addition to the alternating leaf adjustment of [A].

### 3. The root force

Write x,y for the root and leaf lengths, $`\xi=x-1,\ \zeta=y-M`$. Use $`\langle\sum\rangle`$ for expected counts or sums over gaps per unit length, marked at the starts. All local calculations allow any sufficiently large fixed enlargement of the interval in use. Write D for the maximum of $`|\xi|,|\zeta|`$ in such a neighborhood; with the fixed gap bounds its second moment in spatial means and either type of marked sum is at most a constant times

```math
      Q=\left\langle\sum_x(x+2)\xi^2\right\rangle+
                           \left\langle\sum_y(y+2M)\zeta^2\right\rangle.
```

Use $`w_i,z_h`$ for the respective root and leaf starts and set

```math
        \theta_h=F_0(z_h)-\delta M\pmod1,\qquad
        u_i=M F_1(w_i)+\delta M\pmod M .
```

Each period-one function evaluated at $`\theta_h`$ gives a spatial field constant on the leaf gap, denoted by square brackets as in $`L[\theta]`$. Write $`H[u]`$ analogously for a function of period M on the root gaps. Locally $`\phi`$ has oscillation $`O(D)`$,
$`\theta_{h+1}=\theta_h+1/2+O(D)`$ and $`u_{i+1}=u_i+1+O(D)`$, always modulo the corresponding periods. At the marks, $`\phi(z_h)=\theta_h,\ \phi(w_i)=-u_i`$ modulo one half.

Define a Lipschitz function of period M by

```math
 H(u)=2M\!\!\sum_{\substack{z\in M\mathbb Z-u\\ 0\le z<1}}\!\! P_1(z)
             -1/8+\frac M2\int_0^1
                   P_1'\big(M\lfloor(s+u)/M\rfloor-u\big)\,ds.
                                                                    \tag{7}
```

The sum is Lipschitz because $`P_1`$ vanishes at the boundaries; in the integral only a set of length $`O(|\Delta u|)`$ changes its floor. Over the N-step orbit we have

```math
   \frac1N\sum_{i=0}^{N-1} H(i-\phi)=0,\qquad
   {\cal R}(\phi)=\frac1N\sum_{i=0}^{N-1}H(i-\phi)^2
                             =j/32+(jM/4) S(\phi).                 \tag{8}
```

For verification first take $`0<\phi<1/4`$. In the interval of length N with unit root cells the two shifted leaf knots are at $`\phi,\phi+M`$. The integral in (7) uses $`2\phi`$ between these knots and $`-2\phi`$ outside. For $`j\ge1`$, on root cells indexed $`0,\ldots,j-1`$ one obtains $`M\phi-1/8`$, on cell j the value is $`M/4-1/8=j/4`$, and on the remaining j cells it is $`-M\phi-1/8`$. On the two cells with knots the quadratic terms in (7) cancel. For $`j=0`$ both knots are in the single cell, and H is identically zero. This proves (8) in the open quarter. Translation by a half permutes the orbit, reflection of the N-cell interval reflects the two knots with their roles exchanged and preserves the list of values (both the sign of $`P_1'`$ and the orientation of the adjacent half-period change). Equivalently reflect each integration cell by $`s\mapsto1-s`$; the new left marker is the reflection of the old right marker, and $`P_1'(1-z-M)=P_1'(z)`$. Continuity completes (8).

For $`Q=O(t^2)`$, a bounded Hölder function of exponent $`1/2`$ on either set of phases may be averaged in unweighted spatial means over the corresponding orbit up to $`O(\sqrt t)`$. Indeed replace the gap weight by its nominal length at cost $`O(t)`$, average the marked sum over consecutive shifts (two or N, respectively), then compare at the spatial phase using the local estimates. For Lipschitz tests the error is $`O(t)`$. This averaging will be used only on explicitly slow products or terms already carrying a factor $`t^2`$, never to drop a correlation with an arbitrary strain.

For the mixed cost write $`P_a^{\rm var}(x)`$ for the unit profile [A, (2)] at variable a, and use the notation

```math
  U_a(s)=x^2 P_a^{\rm var}(F_0(s)),\qquad
  {\cal T}_\rho(F)=\left\langle\sum_h
        \left\{\int_{z_h-(\rho-1)y_h/2}^{z_h+(\rho+1)y_h/2}F
                            -\rho\int_{z_h}^{z_h+y_h} F\right\}\right\rangle .
```

In particular $`P_{1/2}^{\rm var}=P_1`$ in the notation of this paper. We retain $`U`$ without a subscript for the slow potential in (2). By [A, (9)] the normalized excess over the independent benchmark for a given configuration is

```math
  l^3\left\langle\sum_x(x+2)\xi^2\right\rangle+
  \left\langle\sum_y(y+2l)(\zeta-t\tau)^2\right\rangle+
                    C(B){\cal T}_B(U_{a(B)}),                     \tag{9}
```

where $`a(B)=Bq/(B-p)`$ and $`C(B)=24pq/[B(B-1)(B-p)(1+p)]`$.

We claim the following expansion, valid for $`Q=O(t^2)`$:

```math
 \begin{split}
 C(B){\cal T}_B(U_{a(B)})={}& C{\cal T}_k(U_{1/2})\\
  &+t\sigma C E[H[u]\xi-(k/2)P_1'[\theta]\zeta]\\
  &+t^2\sigma^2 E[D_0(1/24-S(\phi)/2)]+O(t^3).
 \end{split}                                                       \tag{10}
```

Here is a derivation. At integer k, $`{\cal T}_k(U_a)=O(Q)`$, also after one a derivative. Indeed each profile under either operation is uniformly Lipschitz in spatial location and gap length for a in a compact neighborhood of $`1/2`$. This follows from [A, (2)], whose a derivatives from the two pieces agree at the switch. In [A, (13)] the remainder is bounded by a constant times $`\zeta^2`$; the difference with coefficients summing to zero separately on odd and even offsets is $`O(D)`$ by local comparison to a unit grid. This proves the estimate.

For the first dilation derivative at $`k,a=1/2`$, let $`s_h=z_h-\delta M`$. The derivative is

```math
       \left\langle\sum_h\frac{y_h}2
         [U_{1/2}(s_h-\delta\zeta_h)+U_{1/2}(s_h+kM+m\zeta_h)]
                                              \right\rangle-EU_{1/2},
       \qquad m=1+\delta .
```

The two derivative contributions from moving the evaluation locations give
$`-(k/2)E[P_1'[\theta]\zeta]+O(Q)`$, since
$`P_1'(\theta_h+1/2)=-P_1'(\theta_h)`$. For the rest let $`\mu=1/16`$. With $`F_0'=1-\xi+O(D^2)`$, the half sum at the unmoved locations is

```math
 \begin{split}
 \mu&+\tfrac12P_1'(\theta_h)\int_{s_h}^{s_h+kM}\xi(s)\,ds\\
    &+\xi(s_h)P_1(\theta_h)+\xi(s_h+kM)P_1(\theta_h+1/2)+O(D^2).
 \end{split}                                                       \tag{11}
```

Indeed the half-sum of the two unit profiles is constant under a common phase shift, and $`F_0(s_h)=\theta_h+O(D)`$ modulo one. The error field $`U_{1/2}-P_1(F_0)`$ is continuous with local Lipschitz constant $`O(D)`$, so replacing its evaluation at $`s_h+kM`$ by that at $`s_{h+k}`$ costs $`O(D^2)`$, even near a root knot. Equivalently use $`2\xi P_1(F_0)`$ for that error to first order. Also $`EU_{1/2}=\mu+2\mu E\xi+O(Q)`$.

Now keep the constant $`\mu`$ with the full length weight and replace the other weights $`y_h`$ in (11) by M. In the integral replace its right endpoint by $`s_{h+k}`$, at cost $`O(D^2)`$. Each segment $`[s_h,s_{h+1})`$ is covered by k consecutive intervals, so the sum of the derivative factors on it is $`P_1'(\theta_h)+O(D)`$ by oddness of k and the alternating signs. After reindexing the two marks, the root terms are therefore

```math
    2M\left\langle\sum_h \xi(s_h)P_1(F_0(s_h))\right\rangle
    -2\mu E\xi+\frac M2 E[\xi\,R],\qquad
    R(s)=P_1'(\theta_h)\quad(s_h\le s<s_{h+1}),
```

up to $`O(Q)`$. In coordinates about $`w_i`$ the shifted knots are at $`M\mathbb Z-u_i`$ to $`O(D)`$ error on a bounded neighborhood. Replace the current root gap by the unit gap and the shifted knots by this list. Changes of the integral and the point weights cost $`O(D)`$ in their coefficients: at a boundary the unit profile vanishes and the integral loses only length $`O(D)`$. After multiplying by $`\xi`$ this gives $`E[H[u]\xi]+O(Q)`$, as claimed for the first derivative. In particular this entire derivative is $`O(\sqrt Q)`$ for any Q under the gap bounds.

At general nearby a, the mixed derivative in a and dilation at k is, up to $`O(\sqrt Q)`$,

```math
       E\big[\big(\partial_a P_a^{\rm var}\big)_+(\phi)-1/24\big].
```

Here the plus sign means the average of the two half-translates, by the endpoint formula and $`\int_0^1 P_a^{\rm var}=(1+a)/24`$. At $`a=1/2`$ the averaged derivative is $`S/2`$ by the two pieces of the profile; its change is $`O(|a-1/2|)`$. The second dilation derivative at $`k,a=1/2`$ is

```math
     \left\langle\sum_h\frac{y_h^2}{4}
       [U_{1/2}'(s_h+kM+m\zeta_h)-U_{1/2}'(s_h-\delta\zeta_h)]
                                                        \right\rangle .
```

This is $`O(\sqrt Q)`$, by the same alternating signs in consecutive marks and the common weight to first order. Varying a and the dilation changes it by $`O(t)`$ by joint Lipschitz continuity of the spatial derivative. These estimates, $`Ca'(k)=-D_0`$, and $`C(B)=C+O(t)`$ prove (10).

There is no prior assumption on Q in applying the expansion to near optimizers. At $`r=d=0`$ the three terms of (9) control a positive multiple of Q by [R, (24),(25)], even without imposing a specific intensity in this inequality. By the estimates just proved, their change is $`O(t Q+t\sqrt Q+t^2)`$ under the fixed gap bounds. Thus excess at most $`O(t^2)`$ already implies $`Q=O(t^2)`$.

### 4. Recentring with a periodic root correction

The comparison in [A, §§3–4] needs two adjustments. First the target strains will be only Hölder of exponent $`1/2`$ at the boundary of lock. Second the root shift is no longer constant across one period of N cells. Here are the details. Use trial functions

```math
     A=A_0(\phi)+A_1[u],\qquad Z=Z_+[\theta]+Z_-[\theta],
```

with the arguments at the respective gap starts. Here $`A_0`$ has period one half and $`Z_\pm`$ are the even and odd parts under a half-shift of the one-periodic Z. Take them uniformly bounded and Hölder of exponent $`1/2`$. Take $`A_1`$ Lipschitz of period M with
$`\sum_{i=0}^{N-1}A_1(i-\phi)=0`$. Put

```math
 \mathcal X_A=\left\langle\sum_x(x+2)(\xi-tA)^2\right\rangle,
 \qquad
 \mathcal Y_Z=\left\langle\sum_y(y+2M)(\zeta-tZ)^2\right\rangle.
```

In the following display $`A_0,Z_\pm`$ and half-period products are evaluated at $`\phi`$ unless brackets specify a mark. Then, for $`Q=O(t^2)`$,

```math
 \begin{split}
 C{\cal T}_k(U_{1/2})+M^3{\cal X}_A+{\cal Y}_Z
 \ \ge{}&
   tE[-M L Z_-\,\xi+ L[\theta](Z[\theta]-MA_0)\zeta]\\
 &-t^2 E[L Z_-(Z_+-MA_0)]\\
 &+d_*({\cal X}_A+{\cal Y}_Z)-O(t^{5/2})
 \end{split}                                                       \tag{12}
```

for some fixed $`d_*>0`$. For configurations with uniformly $`O(t)`$ deviations and $`{\cal X}_A+{\cal Y}_Z=O(t^3)`$, the difference between the two sides without the error term is $`O(t^{5/2})`$ in absolute value.

To establish this, follow the proof of [A, (12)–(18)] with $`A_0`$ used for translating the comparison steps. We spell out which cancellations and norm estimates are needed. The clipped profile P equals $`U_{1/2}`$ through root length $`6/5`$; on longer gaps insert a central plateau in the profile of length $`6/5`$. Its Lipschitz constant in the two endpoint distances in maximum norm is $`L_0=.6`$, and its range is in $`[0,.18]`$. In a lower bound this clipping costs $`Ck{\cal X}_A/12+O(t^3)`$ by [R, (16)] and bounded shifts on clipped cells.

Let

```math
 Q_M P(s)=\delta(P(s)+P(s+kM))-\sum_{i=1}^{k-1}P(s+iM),\qquad
 H_h^0=\int_0^1 Q_M P(s_h+\eta\zeta_h)\,d\eta .
```

The superscript zero distinguishes this quantity from (7). In $`H_h^a`$ replace each translation $`iM`$ by $`iM d_h`$ with $`d_h=1+tA_0(\phi(z_h))`$; the superscript a here indicates adjusted steps. Exactly as in [A, (12)–(16)], with $`D_1=ML/C`$, we have

```math
 \begin{split}
 \left\langle\sum_h Z(\theta_h) H_h^0\right\rangle
      &=-E[Z_-D_1\xi]+O(t^{3/2}),\\
 H_h^0&=H_h^a-Mt A_0(\phi(z_h)) D_1(\theta_h)+O(t(D+t)),\\
 {\cal T}_k(P)&=\left\langle\sum_h
                 \{\zeta_h H_h^0+R_h(\zeta_h)\}\right\rangle,\\
 |R_h(u)|&\le L_0m\delta u^2,\qquad
 R_h'(u)=D_1(\theta_h)u+O(|u|(D+|u|)).
 \end{split}                                                       \tag{13}
```

Indeed in the first identity pair the even offsets with 0 and the odd ones with k. In differences of separation $`2iM`$ reindex the error $`P-P_1(F_0)`$ by $`2i`$ leaf positions, and integrate $`\xi`$ against the derivative of the unit profile for the main term. The $`2i`$ consecutive indices have i of each phase up to $`O(D)`$. Replacing the Z weights there or after reindexing now costs $`O(D^{1/2})`$ times $`O(D)`$, giving the claimed change in error. The other identities are local in the weights at one mark, hence unchanged. In particular the odd sum of the offset indices times their coefficients is $`m\delta`$, not zero.

Set $`\widehat\zeta_h=\zeta_h-tZ(\theta_h)`$. Extract $`tZ H_h^0`$ before changing the comparison steps. Use (13) on the remaining factor $`\widehat\zeta_h`$ and expand $`R_h`$ about $`\widehat\zeta_h`$, giving the increment
$`tD_1(\theta_h)Z(\theta_h)(\zeta_h-tZ(\theta_h)/2)+O(t(D+t)^2)`$.
Passing from marks to space in these increments costs $`O(t^{5/2})`$: the weight replacement costs at most $`O(t(D+t)\sqrt D)`$ locally. In terms already multiplied by $`t^2`$, average over the two phases at cost $`O(\sqrt t)`$ before multiplication. The result is the first two lines on the right of (12) plus the residual

```math
                   C\left\langle\sum_h\{
                       \widehat\zeta_h H_h^a+R_h(\widehat\zeta_h)\}
                                                \right\rangle.    \tag{14}
```

We bound (14) against the quadratic terms. For $`y_h<3M/4`$ use
$`|H_h^a|\le .18(k-1)`$ and $`|\widehat\zeta_h|\ge M-y_h-O(t)`$.
The strict inequality [R, (24)] applies without change. For $`y_h\ge3M/4`$ use the square norm of the marked sum, that is, the square root of the expected sum of squares per unit length. We claim, with $`A_k=M(k^2-1)/2`$,

```math
       \|H_h^a\|_2\le
       \begin{cases}
       (.9+O(t))A_k\sqrt{{\cal X}_A}+O(t^{3/2}),&M=1/2,\\
        1.2 A_k\sqrt{{\cal X}_A}+O(t^{3/2}),&M\ge3/2 .
       \end{cases}                                                 \tag{15}
```

For $`M=1/2`$ the orbit condition forces $`A_1=0`$. Thus [A, (18)] applies: the only change is the cost of replacing $`A_0`$ at neighboring arguments, now $`O(t\sqrt D)`$ in the step lengths and $`O(t^{3/2})`$ in norm.

Suppose $`M\ge3/2`$. As above pair offsets of like parity. Telescope each pair into displacements $`Nd_h`$; there are $`A_k/N`$ of them. For a fixed displacement number and fixed $`\eta`$, the corresponding starts s have separation at least $`3M/4-O(t)`$: the original points interpolate the leaf start and end lists on retained indices, up to common translations, and each adjusted translation differs from a constant by $`O(t)`$.

On starts where D is at most a small fixed constant, let their root cell have index i. Compare that cell translated by $`Nd_h`$ with cell $`i+N`$. The left and right endpoint errors, up to $`O(t\sqrt D)`$, are the sums of $`\xi-tA`$ over N consecutive root cells starting at i and at $`i+1`$, respectively. Indeed $`A_1`$ sums to zero on an exact orbit, and the phases follow that orbit to within $`O(D)`$. The difference $`|P(s+Nd_h)-P(s)|`$ is at most $`L_0`$ times the larger absolute endpoint error. For points in corresponding cells this uses the two distances; if the translated point is outside the second cell, its distance to a knot and the original distance to the corresponding end are both at most that error. Cauchy–Schwarz bounds the squared main part by $`L_0^2 N`$ times the sum of squared residuals over cells i through $`i+N`$. A fixed cell occurs for at most five such starts: the possible starts lie in $`N+1`$ consecutive cells, of total length at most $`(N+1)(1+\sup D)`$ when any such start occurs, with the supremum here replaced by the chosen small cutoff by taking a sufficiently large fixed neighborhood. The ratio of $`N+1`$ to $`3M/4`$ is at most $`32/9`$, so this gives the claimed count. Thus this part has norm at most
$`L_0\sqrt{5N/2}\sqrt{{\cal X}_A}+O(t^{3/2})`$.

The remaining starts have marked mass $`O(t^2)`$. Split their displacement into N steps of length $`d_h`$. For each, use the capped unit-step argument [A, (17)–(18)] in the proof of its norm bound: on $`[s',s'+d_h]`$ the difference is at most

```math
              L_0\max_{x\ {\rm meeting\ the\ step}}
                                      \min\{|x-d_h|,.3\}.
```

Change $`x-d_h`$ to $`\xi-tA`$ at cost $`O(t)`$ per such test and $`O(t^2)`$ in norm, now using only boundedness. The step starts are still separated by $`3/8-O(t)`$, so a root gap x is counted at most $`1+(x+1+O(t))/(3/8-O(t))`$ times. Dividing by $`x+2`$ and using the cap as in [R, (19)] gives at most $`9/4+O(t)`$. Hence these N steps together cost at most $`(1.5+O(t))N L_0\sqrt{{\cal X}_A}+O(t^2)`$ in norm. Combine the two disjoint sets of starts by squares; $`5/(2N)+1.5^2<4`$. Summing over the $`A_k/N`$ displacements and integrating in $`\eta`$ proves (15).

The needed comparison for the mixed term with constant .9 when $`M=1/2`$ is exactly the strict one in [R, (25)]. When $`M\ge3/2`$ the same inequality holds with 1.2 in place of .9:

```math
        (1.2 C A_k)^2<
                 4(M^3-Ck/12)(11M/4-C L_0m\delta).
```

Indeed $`C A_k\le1.072M,\ Ck/12\le.08,\ C L_0 m\delta\le .322`$.
Using Cauchy–Schwarz in (14) leaves a fixed positive fraction of both charges. The norm error in (15) multiplies a norm $`O(t)`$, proving (12). If all deviations are uniformly $`O(t)`$, no clipping or small-gap charge is used, and (13)–(15) give the stated two-sided accuracy whenever the residuals have squared norm $`O(t^3)`$.

### 5. The scalar reduction

Define, with $`v=0`$ if the denominator vanishes,

```math
 \begin{split}
 v&=\frac{J}{\overline{\sqrt{K(W-z)}}}\sqrt{\frac{W-z}{K}},
       \qquad h=2Kv-2(K_0\tau+\sigma\alpha\lambda S),\\
 A_0&=-\frac{v-\tau}{M(M+1)},\qquad
  A_1=-\frac{\sigma C}{6M^3} H,\qquad
 Z_+=\tau+\frac{M(v-\tau)}{M+1},\qquad
 Z_-=-\frac{L}{6}(v+\sigma\alpha).
 \end{split}                                                       \tag{16}
```

These functions meet all the regularity requirements of §4 uniformly for bounded parameters: the prefactor in v is at most one in absolute value, K is bounded away from zero, and the square root of a uniformly Lipschitz nonnegative function is uniformly Hölder of exponent $`1/2`$. Also $`Z_+-MA_0=v,\ \overline h=0`$.

Subtract the residual charges $`M^3{\cal X}_A+{\cal Y}_Z`$ in (9), apply (10),(12), and pass to spatial means. As in [A, §5], changing l to M in outer coefficients costs $`O(t^3)`$; the factors $`(x+2)/x,(y+2M)/y`$ can be replaced by three on differences of squares at the same cost. Move the slow factors to the spatial phase with error $`O(t(D+t)\sqrt D)`$ locally. The two coefficients of $`t\xi,t\zeta`$ are now

```math
 \begin{split}
     6M^3(A_0+A_1[u])-M LZ_-+\sigma C H[u]&=-M h,\\
     6(Z-\tau)+L(Z-MA_0)-\sigma C(k/2)P_1'&=h .
 \end{split}                                                       \tag{17}
```

In the second line the full leaf functions use $`\theta_h`$ (with h now also used for a function); the identity follows since
$`-C(k/2)P_1'=\alpha L`$ and $`6 Z_-+L(v+\sigma\alpha)=0`$. The first line uses $`6M^3A_1=-\sigma C H`$. Neither oscillatory strain is being averaged against an unknown field.

In the constant term multiplied by $`t^2`$, use the orbit averages of §3. The result, up to the allowed error, is

```math
 \begin{split}
 &3\tau^2-3M^3 A_0^2-3Z_+^2-3Z_-^2-LZ_-v\\
 &\hspace{14mm}
      +\sigma^2\left\{D_0(1/24-S/2)-C^2{\cal R}/(12M^3)\right\}\\
 &=K_0\tau^2-Kv^2+\sigma^2 U .
 \end{split}
```

Indeed $`-3 Z_-^2-LZ_-v=\lambda S(v^2-\sigma^2\alpha^2)`$; the root square uses (8). Since $`M\phi'=\zeta-M\xi+O(D^2)`$, the total linear term is $`t^2 E[h v_t]+O(t^3)`$; $`E[h v_t]=0`$ by stationarity applied to a periodic primitive of h. Thus the lower estimate for the excess is

```math
   t^2(K_0\tau^2+z)+ t^2 E[W-z-Kv^2]
              +d_*({\cal X}_A+{\cal Y}_Z)-O(t^{5/2}).             \tag{18}
```

The two extra terms are nonnegative.

We give the construction, including its root correction. Run
$`\psi'=tv(\psi)/M`$ on the circle of period one, stopping at a minimum of W (with a fair half-translate) in lock, or using the invariant law proportional to $`d\psi/|v|`$ otherwise. In the latter case the invariant law means the time parametrization of a full traversal. If both parameters vanish simply use regular grids. On the trajectory $`W-z-Kv^2=0`$. As in [A, §5], take generating lifts with

```math
 (F_0^*)'-M(F_1^*)'=\psi',\qquad
               (F_0^*)'+(F_1^*)'=1+1/l ,
```

starting with $`F_1^*(0)`$ independently uniform modulo two and $`F_0^*(0)=\psi(0)+MF_1^*(0)+\delta M`$ modulo one. The law of the grids of integer crossings is stationary since $`2M`$ is integral and time shifts preserve the phase flow and translate the independent uniform variable. The total intensity is prescribed by the second equation. Both derivatives are positive for small t and equal $`1-t A_0+O(t^2)`$ and $`1/M-tZ_+/M^2+O(t^2)`$, respectively. The local variation of each derivative is $`O(t^{3/2})`$, enough to give preliminary gaps $`1+tA_0+O(t^{3/2})`$, $`M+tZ_++O(t^{3/2})`$ at the preliminary marks.

For provisional marks $`w_i^*,z_h^*`$ set

```math
 \begin{split}
 R_1(u)&=\frac1N\sum_{i=0}^{N-1} i A_1(u+i),\\
 w_i&=w_i^*+t R_1(MF_1^*(w_i^*)+\delta M),\\
 z_h&=z_h^*-\tfrac t2 Z_-(F_0^*(z_h^*)-\delta M).
 \end{split}                                                       \tag{19}
```

These equivariant displacements preserve order for small t and preserve intensity. Since the orbit sum of $`A_1`$ is zero, $`R_1(u+1)-R_1(u)=A_1(u)`$. Consecutive arguments in the two corrections advance by $`1+O(t)`$ and $`1/2+O(t)`$, respectively. The final piecewise linear lifts agree with the generating lifts to $`O(t)`$ locally and uniformly, hence

```math
                \xi=tA+O(t^{3/2}),\qquad
                         \zeta=tZ+O(t^{3/2})                       \tag{20}
```

at the observed marks. The continuous nonnegative slack $`W-z-Kv^2`$ is uniformly Lipschitz, by (16), and has mean $`O(t)`$ in the observed phase. This proves recovery by the two-sided estimate after (12), completing (5).

### 6. Boundary laws

For near-minimizers (18) gives $`\xi=tA+o_{L^2}(t),\ \zeta=tZ+o_{L^2}(t)`$, first in marked sums, hence in spatial means by the gap bounds. The slow functions can be taken at the spatial phase by the local estimates. Consequently

```math
      v_t=v(\phi)+Z_-[\theta]-M A_1[u]+o_{L^2}(1).
```

Here the quadratic errors in the expansion of the reciprocals, divided by t, vanish in square norm: each deviation is bounded and within $`o(t)`$ in square norm of a uniformly $`O(t)`$ field. Against a continuous test of $`\phi`$, the two oscillating terms vanish in the limit by (8), (16) and orbit averaging, first using Lipschitz tests and then uniform approximation. Thus any subsequential limit $`\mu`$ of the phase law satisfies $`\int f' v\,d\mu=0`$ for all smooth periodic f, and $`\lim E v_t=\int v\,d\mu`$ on that subsequence. In particular $`v\mu`$ is a constant times uniform probability.

In strict lock the slack $`W-z-Kv^2`$ is a positive multiple of $`W-\min W`$; hence only the atom at $`1/4`$ is possible by (18). Outside lock the preceding stationary identity proves (6). At equality the inverse velocity away from its sole zero is integrable by (3). Thus the identity forces the claimed mixture, allowing mass at the zero. Conversely both endpoint laws can be attained: use the stationary point or traverse the circle in time coordinates, taking no additional time at the zero. In the latter case integrate $`M/(t|v|)`$ around the circle and invert the strictly increasing continuous clock with the appropriate orientation. The resulting path is continuously differentiable even at the zero, since the ratio of distance to traversal time tends to zero there. Its time-uniform phase is invariant. Applying (19) gives (20) and the desired limiting law in either case. Mixing the two stationary grid laws preserves total intensity and achieves every intermediate pair.

As the boundary is approached from outside, (4) and monotone convergence of the reciprocal square root give the nonzero speed in Theorem 3. Differentiation outside lock yields

```math
             \partial_\tau z=-2K_0\operatorname{sgn}J/
                                   \overline{\sqrt{K/(W-z)}} .
```

The limiting derivative is nonzero, whereas z is constant in $`\tau`$ inside lock. This proves the corner assertion.

### 7. Strict gain and its least displacement

For the positivity in (5), the dual function h in (16) satisfies the pointwise bound, for every real u,

```math
        K u^2-2(K_0\tau+\sigma\alpha\lambda S)u+K_0\tau^2+W
                         \ \ge\ h u+K_0\tau^2+z.                  \tag{21}
```

The difference is $`K(u-v)^2+W-z-Kv^2`$. At $`u=\tau`$ the mean of the left side is

```math
        -\frac{\lambda}{12}(\tau+\sigma\alpha)^2
                         -\frac{\sigma^2 C^2}{12M^3}\overline{\cal R}.
```

The mean of the right side is $`K_0\tau^2+z`$. The first of these means is strictly negative for a nonzero parameter pair except possibly at $`M=1/2,\ \tau=-\sigma\alpha`$. There equality in (21) on average would force $`v=\tau`$ identically by continuity, hence $`h\equiv0`$. The left side at $`u=\tau`$ would then be constant, contrary to $`\sigma^2D_0(1/24-S/2)`$ being nonconstant. This proves strict gain. Continuity in the parameters of z follows from its definition, so compactness on $`\sigma^2+\tau^2=1`$ proves the order in Theorem 1.

We give the inequalities needed to distinguish the minimum from the endpoints of lock. From (2)

```math
         \frac{\alpha^2\lambda}{D_0}=\frac{k^2}{3k-1}>1,\qquad
       \frac{U_0}{U_1}\le\frac1{36},\qquad
       b_* \le \frac{\sqrt{\lambda U_1}}{12}
                           < .06\sqrt{K_0 U_1}.
```

Here $`\lambda\le .4 K_0`$ from the bound on K. Using the uniform variable x with $`S=x^2/4`$ gives

```math
 \begin{split}
   \overline{U\sqrt K}&<0,\qquad
     \Theta\ge\sqrt{.9 K_0 U_1}\,\pi/8>b_* ,\\
   \overline{\frac{-U\sqrt K}{\sqrt{U-U_*}}}
       &\ge\sqrt{K_0 U_1}\left(\sqrt{.9}\,\pi/8-\pi/36\right)>b_* .
 \end{split}                                                       \tag{22}
```

Indeed in the first mean the positive constant contribution is at most $`U_1\sqrt{K_0}/36`$ and the subtracted one at least $`U_1\sqrt{.9K_0}/12`$. For the last inequality integrate
$`(\sqrt{.9}\,x^2/2-1/18)/\sqrt{1-x^2}`$. This proves also that $`\tau=0`$ lies strictly in lock for $`\sigma\ne0`$, establishing the last assertion of Theorem 1.

By [P] the gain is continuous, using locally uniform finite approximation and compactness of the finite grid simplices. By the order already proved, comparing with d zero reduces minimization to $`|d|=O(|r|)`$. We can take $`\tau=1,\sigma=-s`$ for the leading term at $`d=-sr`$, since reversing both signs leaves z unchanged. Put $`s_c=K_0/(\Theta+b_*)`$. Starting at $`s=0`$ and increasing s, first lock occurs at $`s_c`$ and lasts forever by (22); after that z decreases strictly as $`s^2U_*`$. Negative s cannot improve on positive s of the same magnitude, by the larger $`|J|`$ in (4), and the comparison is strict if the positive s is in the open unlocked interval.

For $`0\le s<s_c`$ write $`F(s,z)=\overline{\sqrt{K(s^2U-z)}}`$. Along the solution $`F=K_0-b_*s`$, one has $`F_z<0`$, so $`z'`$ has the sign of $`b_*+F_s`$. This is positive at zero and negative just before $`s_c`$, since $`F_s`$ tends to $`\overline{U\sqrt{K/(U-U_*)}}`$ by dominated convergence. The domination uses $`s^2 U-z\ge s^2(U-U_*)`$ and the integrable singularity in (22). At any stationary point,

```math
           F_{ss}=(-z)\overline{\frac{U\sqrt K}{(s^2U-z)^{3/2}}}<0 .
```

Indeed z is negative by strict gain, and the new weight multiplying $`\sqrt K`$ is decreasing in U; use the first inequality of (22) and the covariance sign for oppositely ordered functions under the probability proportional to $`\sqrt K`$. Thus $`z''=-F_{ss}/F_z<0`$ at every stationary point, giving exactly one and proving the asserted strict maximum. Finally, (5) divided by $`r^2`$ has uniform error $`O(\sqrt{|r|})`$ on the compact parameter interval now in use. Strict curvature at the unique maximum gives the error in Corollary 2. $`\square`$
