# A reciprocal phase in the fourth-order cost of two grids
## A discrete action survives even after optimizing the weights

*Research draft. The gain studied here is for a local interval problem. No further term in the asymptotics of a finite code is claimed. Not externally reviewed or formally verified.*

> **导读**　两把尺的格距比接近半格。调好另外两个参数，就能把协同微调带来的二阶收益抵掉。剩下的收益究竟是几阶？
>
> 把它除以格距误差的四次方，会得到一个有正下界、但不收敛的数。控制这个数的，是每漂过半格所需步数除以二的余数。关键是每次经过曲率跳点，只有几个格子真的看到它。两次经过之间的间距趋于无穷，然而经过时是第几个格子，不能用连续平均代替。
>
> 即使每次都重新挑最有利的两个参数，使收益尽可能小，这层振荡仍在。下面给出带一致误差的公式。

### 1. The reciprocal parameter

Take an odd integer $`k=2\delta+1\ge3`$, $`m=\delta+1`$, and throughout this paper

```math
 M=1/2,\quad l=M+r,\quad B=k+d,\quad a=1/2+\eta,\qquad
 p=\frac{B(1-a)}{B-a},\quad q=1-p,\qquad \beta=\frac{B-p}q .
```

All offsets are small. For two jointly stationary grids of knots on the line, locally finite and unbounded both ways, put $`e_i(s)=(s-u)(v-s)`$ on a cell $`[u,v]`$ of grid i. Grid zero is the root and grid one the leaf. Put $`w=q\beta^2(1+p)/12,\ c_0=6(l^3w-p(2-p)/12)`$. The normalized gain is

```math
 \begin{split}
 f(s)&=c_0e_0(s)+\min_x\{p[x^2+e_0(s+x)]
                          +q[x^2+\beta^2 e_1(s+x/\beta)]\},\\
 G(r,d,\eta)&=l^3+l^2-\inf E f(0)/w ,
 \end{split}
```

at total intensity $`1+1/l`$. The comparison is with independent grids. We use [P, A phase gain for shared score grids](a-phase-gain-for-shared-score-grids.md), Theorems 1–2, [A, Alternating strains at a half-integer grid resonance](alternating-strains-at-a-half-integer-grid-resonance.md), §§3–5 (including its input [R, When independent grid phases are optimal](when-independent-grid-phases-are-optimal.md), §§4–6), and [T, A three-parameter transition in the locking of two grids](a-three-parameter-transition-in-the-locking-of-two-grids.md), (4)–(5) and Corollary 3. We will only use [T] to locate the least gain and for the comparison off the exceptional directions.

Let

```math
 \begin{gathered}
  \rho=|r|>0,\qquad \varepsilon=\operatorname{sgn}r,\qquad
  \alpha=\frac{Mk}{k^2-1},\qquad
  D_*=r+\frac{MBd}{B^2-1},\\
  \omega=\frac M\rho-1\pmod 2,\qquad
      A=D_*/\rho^2,\quad H=\eta/\rho^2 .                            \tag{1}
 \end{gathered}
```

Thus $`D_*=r+\alpha d+O(d^2)`$; the choice of the second-order part matters. The law below has one coefficient for each pair of values of $`A,H`$, and one periodic argument $`\omega`$. Write

```math
 \begin{gathered}
 C=\frac{12}{k(k-1)(3k-1)},\quad
 \lambda=\frac{C^2(k^2-1)^2}{48M^2},\quad
 S(x)=4\operatorname{dist}(x,M\mathbb Z)^2,\quad F=S/2-1/24,\\
 K=1-\lambda S,\qquad K_h=\big(\overline{1/K}\big)^{-1},\\
 U=\lambda A S-\frac C{2\alpha} H F,\quad
      b(A,H)=M\overline{U/K},\qquad
      {\cal P}(A,H)=M^2\overline{\,U^2/K+\lambda A^2 S\,}.
 \end{gathered}                                                     \tag{2}
```

Bars are averages over a period M, so $`\overline F=0,\ K\ge.9`$. The positive definite form $`{\cal P}`$ includes the part of the optimal strain that changes sign from one leaf gap to the next.

On the circle of length two take the potential

```math
 b_k=\frac{k^2-1}{2k},\qquad
 V(x)=16\sum_{\substack{n\ge1\\ n\ {\rm odd}}}
           \frac{\sin(\pi n b_k)\sin(\pi n x)}{(\pi n)^4}.
```

Write $`d_2`$ for distance to $`2\mathbb Z`$. Define the continuous periodic function

```math
 \Lambda(\theta)=
 \inf_{\substack{L\ge1,\ L\ {\rm integral}\\ x_L=x_0}}
 \frac1L\sum_{i=0}^{L-1}
    \{K_h d_2(x_{i+1}-x_i-\theta)^2+C V(x_{i+1})\}.                 \tag{3}
```

There is no constraint fixing a winding number. Approximating the infimum by one length L introduces at most $`O(1/L)`$ error; see §7.

**Theorem 1.** Uniformly for bounded $`A,H`$, as $`\rho\downarrow0`$,

```math
 \boxed{\quad
   G(r,d,\eta)=4\rho^4
       \{{\cal P}(A,H)-\Lambda(\omega-\varepsilon b(A,H))\}
                     +O(\rho^{9/2}) .\quad}                       \tag{4}
```

In particular, even along the analytic curve $`D_*=\eta=0`$, the normalized quotient $`G/r^4`$ has no limit. Its limit points form a compact interval of strictly positive length contained in $`(0,\infty)`$.

**Theorem 2.** For a sufficiently small fixed $`c_1>0`$,

```math
 \begin{split}
 \min_{|d|,|\eta|\le c_1}G(r,d,\eta)
     &=4\rho^4\,{\cal M}(\omega)+O(\rho^{9/2}),\\
 {\cal M}(\omega)&=\min_{A,H\in\mathbb R}
                   \{{\cal P}(A,H)-\Lambda(\omega-b(A,H))\}.
 \end{split}                                                       \tag{5}
```

Every minimizing pair has $`D_*,\eta=O(\rho^2)`$. The function $`{\cal M}`$ is continuous, bounded away from zero, and has a strict global maximum modulo two at zero, equal to $`-C\min V`$. In a full neighborhood of $`r=d=\eta=0`$,

```math
              G(r,d,\eta)\asymp D_*^2+r^4+
                             \min\{\eta^2,|d\eta|\}                \tag{6}
```

with constants depending only on k (including $`r=0`$ by continuity).

The gain on the corresponding finite interval with n total gaps, length $`n/(1+1/l)`$ and common endpoint knots, with the shifted arguments restricted to the interval, has an additional $`O(1/n)`$ error by [P]. Thus in (4) the additional error is negligible at the quartic scale if $`n\rho^4\to\infty`$.

### 2. Shifting the starts, not the lengths of the comparison steps

We develop the main estimates on a slightly wider range:

```math
       D_*,\eta=O(t),\qquad \rho^2\le t=o(\rho).
```

In the proof use $`A=D_*/t,\ H=\eta/t`$ and (2) for these values; in (4) we take $`t=\rho^2`$. In particular $`d/r=-1/\alpha+O(t/\rho)`$. All estimates permit fixed compact positive gap bounds, sufficient by [P]. Marks at gap starts are summed in expectation per unit length, denoted by $`\langle\sum\rangle`$. All index shifts of stationary sums are over bounded distances; end terms vanish in averages over growing intervals. Letters x,y also denote gap lengths and their spatial fields. Write

```math
 \xi=x-1,\qquad e=y-l,\qquad
 D_2^2={\cal X}+{\cal Y}=
 \left\langle\sum_x(x+2)\xi^2\right\rangle+
 \left\langle\sum_y(y+2l)e^2\right\rangle .
```

Use D for the local maximum of $`|\xi|,|e|`$ within a sufficiently large fixed distance. It is bounded, with square mean $`O(D_2^2)`$ in space and in either kind of marked sum, and we may enlarge the neighborhood by any fixed amount needed.

Let $`F_i`$ be continuous lifts increasing by one, affinely, on each gap of grid i, with integer values at the knots. For leaf gap j with start $`z_j`$ define

```math
 \begin{gathered}
 s_j=z_j-\delta l,\qquad
 \theta_j=F_0(s_j),\qquad
 \Delta_j=\theta_{j+1}-\theta_j-l
          =e_j-\int_{s_j}^{s_{j+1}}\xi+O(D^2),\\
 \phi(s)=F_0(s)-M F_1(s+\delta l)\pmod M .
 \end{gathered}                                                     \tag{7}
```

In particular $`|\Delta_j|\le cD`$ and $`\phi(s_j)=\theta_j\bmod M`$. We evaluate fields indexed by j on $`[s_j,s_{j+1})`$, translating the leaf length field accordingly. On every fixed neighborhood the oscillation of $`\phi`$ is $`O(\rho+D)`$. Also

```math
 M\phi'=Mr/l+e-M\xi+O(\rho D+D^2),\qquad
 \|\operatorname{law}(\phi)-{\rm Unif}\|_{\rm TV}\le c D_2/\rho .    \tag{8}
```

Indeed $`E g(\phi)\phi'=0`$ for every continuous zero-mean periodic g by stationarity of its primitive; use continuous tests first. In local estimates we write $`{\bf b}`$ for the indicator of being within $`c'\rho`$ of 0 or $`1/4`$ in phase modulo M, or of $`D>c'\rho`$. The two constants in these tests can be enlarged separately, the first large enough for any indicated fixed window when the second test fails. In either kind of marks, or in space, even after enlarging by a fixed spatial neighborhood,

```math
                         E{\bf b}=O(\rho+D_2/\rho).
```

This follows from (8), the local oscillation bound and the fixed gap bounds. In expressions with $`E{\bf b}`$ we include the corresponding interpretation for marked sums.

The root profile is $`U_a(s)=x^2P_a(F_0(s))`$, with the periodic even extension of

```math
 P_a(v)=
 \begin{cases}
 v^2/(2(1-a)),&0\le v\le(1-a)/2,\\
 1/8-(1/2-v)^2/(2a),&(1-a)/2\le v\le1/2 .
 \end{cases}
```

Set $`P=P_{1/2}`$, $`\mu=1/16`$, so

```math
      P(v+M)=2\mu-P(v),\qquad S=(P')^2,\qquad
           P(1/4+v)=\mu+v/2-v|v|\quad (|v|\le1/4).
```

Use $`P''`$ away from its finitely many jumps per period and assign any bounded one-sided values there. For a field R put

```math
 {\cal T}_b(R)=\left\langle\sum_j\left\{
 \int_{z_j-(b-1)y_j/2}^{z_j+(b+1)y_j/2}R-b\int_{z_j}^{z_j+y_j}R
                                            \right\}\right\rangle .
```

By [A, (9)] the excess in units w, with infimum $`-G`$, is

```math
 {\cal E}=l^3{\cal X}+{\cal Y}+C(B,p){\cal T}_B(U_a),\qquad
                  C(B,p)=\frac{24pq}{B(B-1)(B-p)(1+p)} .           \tag{9}
```

At shape one half let R be the clipped profile of [A, §3]: on root gaps through length $`6/5`$ keep $`U_{1/2}`$, on longer ones insert the central plateau in the length $`6/5`$ profile. Its range is $`[0,.18]`$, its Lipschitz constant in its two endpoint distances in maximum norm is .6, and its first spatial derivative is Lipschitz with a uniform constant. The field $`R-P(F_0)`$ is continuous and locally $`O(D)`$-Lipschitz. Clipping in $`{\cal T}_B`$ costs at most $`B{\cal X}/12`$ in a lower bound by [R, (16)], keeping only the subtracted integrals of the discarded portion. We will use this with $`C(B,p)=C+O(\rho)`$.

For v equal to l or M use

```math
 \begin{split}
 Q_vR(s)&=\delta(R(s)+R(s+kv))-\sum_{i=1}^{k-1}R(s+iv),\\
 H_j^v&=\int_0^1Q_vR(s_j+u e_j)\,du,\\
 (R_j^v)'(u)&=m[R(s_j+kv+mu)-R(s_j+kv+u)]\\
             &\qquad+\delta[R(s_j-\delta u)-R(s_j+u)],\qquad R_j^v(0)=0.
 \end{split}
```

Replacing the k subtracted copies in $`{\cal T}_k`$ by copies shifted through $`(i-\delta)l,\ 0\le i<k`$, gives exactly the marked summand $`e_jH_j^l+R_j^l(e_j)`$, by differentiation in the length and equality at $`e_j=0`$. This argument also gives $`|{\cal T}_k(D')|\le cD_2\|D'\|_\infty`$ for every bounded field $`D'`$. Our **reference sum** is

```math
        {\cal B}=\left\langle\sum_j(e_jH_j^M+R_j^M(e_j))\right\rangle .
```

It uses the shifted $`s_j`$ with l, but the comparison steps with M. In particular $`H_j^M=O(D)`$ by separate even and odd cancellation of Q, and

```math
       |R_j^v(u)|\le .6m\delta u^2,\qquad
       (R_j^M)'(u)=-2m\delta P'(\theta_j)u+O(|u|(D+|u|)).
```

Consequently $`{\cal B}=O(D_2^2)`$, and [A, (17)–(18)] gives

```math
         (M^3-C k/12){\cal X}+{\cal Y}+C{\cal B}\ge c_2D_2^2        \tag{10}
```

for a fixed $`c_2>0`$ and small $`\rho`$. To spell out the application: the test points $`s_j+u e_j`$ interpolate $`s_j,s_{j+1}-l`$ for $`0\le u\le1`$, so the spacing $`3M/4`$ on the retained indices $`y_j\ge3M/4`$ is unchanged. The omitted indices use $`|H_j^M|\le.18(k-1)`$ and $`|e_j|\ge M-y_j-O(\rho)`$. The strict inequalities in [A, §4] have fixed margins; replacing $`y+2M`$ by $`y+2l`$ preserves them.

### 3. A cancellation to one order beyond the vanished square

Let

```math
 h=dl/2,\qquad a_0=-h(h+kr),\qquad
 f_0(\theta)=\int_{-h}^0(P-\mu)(\theta+u)\,du
              -\int_0^h(P-\mu)(\theta+kr+u)\,du .
```

All intervals here and below use oriented integrals. Define

```math
 g_0(\theta)=a_0 P'(\theta+\delta r)/2,\qquad
 \rho^3 B_r(\theta)=f_0(\theta)-g_0(\theta)+g_0(\theta+l).
```

In these formulas $`h/r=-b_k+O(t/\rho)`$. The function $`B_r`$ is uniformly bounded, changes sign under a half-shift, and vanishes except within $`O(\rho)`$ of $`1/4`$ modulo M. In fact Taylor expansion through first order gives the bound before division, and on a quadratic piece the expression for $`f_0`$ is exactly $`a_0(P'+krP''/2)`$, canceled by the two translates.

We claim

```math
 \begin{split}
 {\cal T}_B(R)={}&{\cal B}
   -\frac{k^2-1}{2} D_* \left\langle\sum_j e_j P'(\theta_j)\right\rangle
     +\rho^3\left\langle\sum_j B_r(\theta_j)\right\rangle\\
  &+O\left(\rho D_2^2+\rho tD_2+
              \rho^2\left\langle\sum_j D{\bf b}\right\rangle\right).
 \end{split}                                                       \tag{11}
```

In the error one may enlarge the exceptional windows and include root or spatial averages of the same form. Its special feature is the absence of an unrestricted $`O(\rho^2 D_2)`$ term. We give the calculation in detail.

**Integer term.** The difference $`R_j^l(e_j)-R_j^M(e_j)`$ is $`O(\rho e_j^2)`$ by Lipschitz continuity of the first derivative. Writing $`P',P''`$ at $`\theta_j`$, we have

```math
 H_j^l-H_j^M=-2m\delta rP'-k m\delta r^2P''
                                +O(\rho D+\rho^2{\bf b}).
```

Indeed the coefficients of $`Q_M`$, denoted by $`Q_i`$, satisfy
$`\sum i(-1)^i Q_i=-2m\delta,\ \sum i^2(-1)^iQ_i=-2km\delta`$.
On replacing the translated differences of R by the same differences on the unit grid, the errors in spatial derivative are $`O(D)`$. The $`O(D)`$ change of phase includes the integration shift $`u e_j`$. Off the exceptional window the unit profile is quadratic on the short segments; elsewhere its first derivative is Lipschitz.

**End strips.** In $`{\cal T}_B-{\cal T}_k`$, subtract a constant $`\mu`$ from the field. In addition to $`-d E(R-\mu)=-2d\mu E\xi+O(\rho D_2^2)`$, the summands are

```math
 {\cal F}_j(e)=\int_{-\delta e-d(l+e)/2}^{-\delta e}
                         (R-\mu)(s_j+u)\,du
       +\int_{me}^{me+d(l+e)/2}
                         (R-\mu)(s_j+kl+u)\,du .
```

Their second e derivatives are $`O(\rho)`$ for all bounded e: the two endpoints within each strip have distance $`O(\rho)`$, their speeds differ by $`O(\rho)`$, and $`R'`$ is Lipschitz. At zero the derivative is

```math
 {\cal F}_j'(0)
 =[-k h-d(kr+2h)/2]P'
      +[-h^2/2-mkr h]P''+O(\rho D+\rho^3+\rho^2{\bf b}).
```

For example the first strip gives
$`(\delta+d/2)(R-\mu)(s_j-h)-\delta(R-\mu)(s_j)`$, and the second uses the corresponding right differences with m. Thus in taking first derivatives we only make unit-profile replacements on differences of length $`O(\rho)`$, or on terms with prefactor d. The right unit profile is minus the left one after centering and shifting by $`kr`$.

**Unmoved strips.** First ignore the root strains, giving $`f_0(\theta_j)`$. Its coboundary part sums to the marks of

```math
 g_0(\theta_{j+1})-g_0(\theta_j+l)
       =-\tfrac12a_0 P''\left(e_j-\int_{s_j}^{s_{j+1}}\xi\right)
                      +O(\rho^2 D^2+\rho^2 D{\bf b}).
```

The jump of the second derivative is harmless inside the exception by the Lipschitz bound on $`P'`$. Now all coefficients of $`e_jP'`$ add to

```math
        -2m\delta r-k h-d(kr+2h)/2
             =-\tfrac12[(B^2-1)r+MBd]
             =-(k^2-1)D_*/2+O(\rho t).
```

Those of $`e_jP''`$ add to $`-kr(m\delta r+k h/2)=O(\rho t)`$.

**Linear terms in root strain.** Put $`I_j=\int_{s_j}^{s_j+kl}\xi`$. The first strip at zero contributes to $`{\cal F}_j(0)-f_0(\theta_j)`$ the amount

```math
 \xi(s_j)\{2hP(\theta_j)-h^2P'/2\}.
```

The second contributes

```math
 \xi(s_j+kl)\{2hP(\theta_j+M+kr)-h^2P'/2\}
           +[hP'+(kr h+h^2/2)P''] I_j .
```

Both expressions allow errors $`O(\rho D^2+\rho^3D+\rho^2D{\bf b})`$. To see this away from the exceptional windows, use
$`R=P(F_0)+2\xi P(F_0)+O(D^2)`$ and on the first strip $`F_0(s_j+u)=\theta_j+u-u\xi(s_j)+O(\rho D^2)`$. On the second strip take the initial phase $`\theta_j+k l-I_j+O(D^2)`$ and local correction $`-u\xi(s_j+kl)`$. On exceptional windows the zeroth-order contributions $`2h\xi P`$ and the phase translation $`hP'I_j`$ still hold to $`O(\rho D^2+\rho^2D)`$ by the local $`O(D)`$ Lipschitz bound for $`R-P(F_0)`$, by $`F_0'=1+O(D)`$, and by Lipschitz continuity of $`P'`$. This argument includes clipped gaps since an $`O(1)`$ error there is $`O(D^2)`$.

Replace $`s_j+kl`$ by $`s_{j+k}`$ and reindex in the two point marks. The products $`\xi P(F_0)`$ and $`\xi P'(F_0)`$ vanish continuously at knots with local Lipschitz constants $`O(D)`$. Thus the first marks combine to $`4h\xi(s_j)P(\theta_j)`$; the $`h^2`$ marks cancel by the half-shift sign of $`P'`$, up to the stated errors. The same endpoint replacement in $`I_j`$ costs $`O(D^2)`$. On $`[s_j,s_{j+1})`$ sum the k overlapping integral coefficients and include the coboundary contribution $`a_0P''/2`$ there. The total multiplier of $`\xi`$ is

```math
        hP'(\theta_j)+(r h/2)P''(\theta_j)
```

to $`O(\rho D+\rho^3+\rho^2{\bf b})`$, since
$`\sum_{i=0}^{k-1}(-1)^i=1,\ \sum_{i=0}^{k-1} i(-1)^i=\delta`$.
In particular its second coefficient is
$`-\delta rh+krh+h^2/2+a_0/2=rh/2`$.

It remains to see a cancellation in **each root cell**, not just on averaging independent phases. In a gap I the root coefficient, after factoring out $`h\xi_I`$, is

```math
 4\sum_{s_j\in I}P(\theta_j)-4\mu |I|/l+
              \int_I[P'(\theta_j)+rP''(\theta_j)/2]\,ds,           \tag{12}
```

where in the integral j is the index of the shifted leaf interval. For the test take a root gap $`[0,1)`$ and shifted leaf points at uniform separation l. Outside the exceptional windows let the first point be x. Then exactly two points occur, at $`x,x+l`$ with $`0<x<M`$, and x is separated from $`1/4`$ by more than a fixed large multiple of $`\rho`$. The three terms of (12), through order r, are

```math
     8\mu-4rP'(x),\quad -8\mu+16\mu r,\quad
                     2rP'(x)+r(2x-1/2)P''(x).
```

The integral uses lengths $`x,l,1-l-x`$ and left markers $`x-l,x,x+l`$. Their sum vanishes to this order because
$`16\mu-2P'(x)+(2x-1/2)P''(x)=0`$ on both pieces.

For actual cells off the exceptional set this calculation costs $`O(D+\rho^2)`$ in (12): the marks, integration limits and local phases change by $`O(D)`$. On the exceptional set retain only the zeroth-order comparison with l replaced by M. That expression vanishes for every starting phase, by continuity or direct pairing; changing the finite list of marks and the integration limits now costs $`O(\rho+D)`$, since P vanishes at the outer ends and $`P'`$ is Lipschitz. The bounded $`P''`$ term already has a factor r. This proves (11) after multiplying back and summing.

### 4. Shape and coercivity

For bounded $`A,H`$ as above, without a prior smallness assumption on $`D_2`$,

```math
 {\cal T}_B(U_a)-{\cal T}_B(U_{1/2})
        =d\eta E F(\phi)+
             O\big(|\eta|\{D_2^2+\rho D_2+\rho^2\}
                                  +\eta^2(\rho+D_2)\big).          \tag{13}
```

When $`D_2=O(t)`$ we may replace the term $`\rho^2`$ inside braces by $`O(\rho^3+\rho D_2)`$. Here and below a multiplier $`E`$ on a product takes the mean of the entire product.

To prove (13), the derivative of the profile at shape one half is $`x^2 S(F_0)/2`$. The pointwise remainder is $`O(\eta^2)`$, by the two quadratic pieces, and the translated-copy estimate in §2 bounds its contribution. For the integer part on the derivative use the same translation identity: the field is Lipschitz, the comparison with the nominal steps cancels separately by parity, and moving to the actual steps costs $`O(\rho+D)`$ in the first difference. The remainder is $`O(e^2)`$. The integer part therefore costs $`O(D_2^2+\rho D_2)`$ before multiplication by $`\eta`$.

For the end strips put $`J=S/2`$, of period M. The subtracted integral for the derivative is $`-d/24+O(\rho D_2)`$. Replacing the strips by ideal profiles at positions $`\theta_j+u,\theta_j+kr+u`$ costs $`O(\rho D)`$. Their sum through first order is $`dl J(\theta_j)+O(\rho^2)`$, giving (13). For the improvement, off the exceptional windows the sum is
$`dl J(\theta_j+kr/2)+O(\rho^3)`$, since the two strip centers have this average shift. Compare with $`d\int_{s_j}^{s_{j+1}}J(\phi)`$, equal there to
$`dl J(\theta_j+r/2)+O(\rho^3+\rho D)`$ by (7)–(8). The difference to the indicated accuracy is $`dl\delta r J'(\theta_j)`$; on exceptional windows we incur an additional $`O(\rho^2{\bf b})`$. The marked mean of $`J'(\theta_j)`$ is $`O(\rho+D_2/\rho)`$, by passing to spatial means, the exceptional-window estimate for its jumps, and (8) applied to this bounded zero-mean derivative. This proves the improved estimate.

We now prove that for competitors with excess at most $`O(t^2)`$,

```math
                          D_2=O(t).                               \tag{14}
```

In (11) the bump is supported on the exception, so its marked total costs $`O(\rho^4+\rho^2D_2)`$. Bound the marked first moment of D in the last error term there simply by $`O(D_2)`$. The leading term in (13) costs $`O(|\eta|D_2)`$ by (8). Apply (9)–(10), absorbing changes of the outer constants and of $`l^3`$ into a small multiple of $`D_2^2`$. We obtain
$`c_2D_2^2/2\le O(t^2+tD_2)`$, proving (14).

Now set

```math
                      \epsilon_t=\sqrt{\rho+t/\rho}.
```

All errors in (11) are $`O(t^2\epsilon_t)`$ by Cauchy–Schwarz on the exception. By (8), or the primitive identity used there,

```math
   d\eta E F(\phi)
     =\frac{\eta}{\alpha}E[F(\phi)(e-M\xi)]+O(t^2(\rho+t/\rho)).
```

The improved error in (13) is $`O(t^2\epsilon_t)`$. Thus, up to an additive $`O(t^2\epsilon_t)`$, we have the lower bound

```math
 \begin{split}
 {\cal E}\ \ge{}&
    (M^3-Ck/12){\cal X}+{\cal Y}+C{\cal B}\\
   &+tE\{A L[\theta] e+(C/\alpha)H F(\phi)(e-M\xi)\}\\
   &+C\rho^3\left\langle\sum_j B_r(\theta_j)\right\rangle ,
 \qquad L(x)=-\frac{C(k^2-1)}{2M}P'(x).
 \end{split}                                                       \tag{15}
```

Brackets on a function of $`\theta_j`$ indicate the field on the shifted leaf gaps. When no clipping occurs this is an equality to the stated accuracy **without** the subtraction $`Ck/12`$ from the first coefficient. We have used $`C(B,p)=C+O(\rho)`$ only after estimating the combined terms; we do not perturb the prefactor separately on the uncanceled pieces of the end strips.

### 5. A local comparison with a moving test

Here is the version of the alternating comparison that we need. Suppose $`D_2=O(t)`$. For a bounded test h given at shifted leaf starts and extended to their intervals, assume that in square norm its oscillation in each fixed spatial neighborhood is $`O(\epsilon_t)`$. More precisely take the supremum of differences of all its nearby values and its current value. One can equivalently use each fixed bounded range of indices, by the gap bounds. Use for the moment $`S,K,F,U`$ at $`\theta_j`$ and write

```math
 v=\frac{h+2U}{2K},\qquad
    X=-\frac{v}{M(M+1)},\quad Z_+=\frac{Mv}{M+1},\quad
    Z_-=-L[\theta](v+A)/6,\qquad Z=Z_++Z_- .
```

Here and below X as a root mark is evaluated at the start of that gap. The functions without L are slow in precisely the same square-norm sense, since $`K\ge.9`$ and phase varies locally by $`O(\rho+D)`$ modulo M. We claim

```math
 {\cal E}\ge
   tM\left\langle\sum_j h_j\Delta_j\right\rangle
        -t^2 E\left\{\frac{(h+2U)^2}{4K}+\lambda A^2 S\right\}
        +C\rho^3\left\langle\sum_j B_r(\theta_j)\right\rangle
        -O(t^2\epsilon_t).                                        \tag{16}
```

Equality to that accuracy holds if the gaps have uniformly $`O(t)`$ strains, with square norms of $`\xi-tX`$ and $`e-tZ`$ both $`O(t\epsilon_t)`$.

We give the details of adapting [A, (12)–(18)]; the test will track a **second** phase which need not be Lipschitz at the scale of the first one. Write $`{\cal X}_X,{\cal Y}_Z`$ for the charges with the centered strains in the squares. Let $`D_1=ML/C=-2m\delta P'`$. The signed cancellation is

```math
 \left\langle\sum_j Z_j H_j^M\right\rangle
                  =-E[Z_-D_1[\theta]\xi]+O(t\epsilon_t).          \tag{17}
```

Indeed $`Q_M R`$ has spatial derivative $`O(D)`$ by the nominal cancellation, so first drop the interpolation in $`H_j^M`$ at cost $`O(D^2)`$. Pair translations of like parity to obtain the sums of

```math
 R(s_j)-R(s_j+2iM)
       +R(s_j+kM)-R(s_j+(k-2i)M),\qquad 1\le i\le\delta .
```

For the continuous error $`R-P(F_0)`$, compare an argument shifted by $`2iM`$ to the same argument on mark $`j+2i`$. This costs $`O((\rho+D)D)`$ by the Lipschitz bound of §2. The weights at these two indices differ by $`O(\epsilon_t)`$ in square norm, including the alternating part since there are an even number of steps. Reindexing thus costs $`O(t\epsilon_t)`$ in total. For the main profile integrate $`\xi`$ across the two intervals of length $`2iM`$, with coefficients $`P'(\theta_j)`$, $`-P'(\theta_j+M)`$, respectively, by the expansion of $`F_0'`$ in (7) and integrality of $`2iM`$. The local error here is $`O(D^2)`$. Replace each length by $`s_{j+2i}-s_j`$, costing $`O((\rho+D)D)`$. For each of the two offsets each location belongs to $`2i`$ consecutive intervals. In these coefficients and in Z there are i of each phase up to $`O(\epsilon_t)`$ in square norm. The alternating part of the product $`ZP'`$ therefore cancels, leaving $`4i Z_-P'`$ on combining both lists, to the stated accuracy. This proves (17).

Replace the step M of $`H_j^M`$ by $`M(1+tX_j)`$ with $`X_j`$ the leaf value; call the result $`\widehat H_j`$. Locally

```math
     H_j^M=\widehat H_j-Mt X_j D_1(\theta_j)+O(t(D+t)).
```

This follows by summing $`iQ_i`$ separately over odd and even i; the sums are $`m\delta,-m\delta`$. Extract $`tZ_j H_j^M`$ before making this change. On $`e-tZ`$ use the new step, and expand $`R_j^M(e)`$ about $`e-tZ`$, adding
$`tD_1(\theta_j)Z_j(e-tZ_j/2)+O(t(D+t)^2)`$. By (17) and the marked-to-spatial conversion, this yields

```math
 \begin{split}
 C{\cal B}={}&C\left\langle\sum_j
                \{(e_j-tZ_j)\widehat H_j+R_j^M(e_j-tZ_j)\}\right\rangle\\
     &+tE\{-M L[\theta] Z_- \xi + L[\theta](Z-MX)e\}\\
     &-t^2 E\{L[\theta]Z_-(Z_+-MX)\}+O(t^2\epsilon_t).
 \end{split}                                                       \tag{18}
```

Changing lengths to nominal in the conversion costs $`O(tE[(\rho+D)(D+t)])`$. For the terms with factor $`t^2`$, one may average over two consecutive leaf phases with $`O(\epsilon_t)`$ error before multiplication. This uses only the square-norm bounds on local oscillation, not their independence of the unknown strains.

As in (10), the residual first line of (18) can be paid by
$`(M^3-Ck/12){\cal X}_X+{\cal Y}_Z`$, up to $`O(t^2\epsilon_t)`$. In fact for $`y_j<3M/4`$ use $`|e_j-tZ_j|\ge M-y_j-O(\rho+t)`$. On the remaining indices the norm of $`\widehat H_j`$ is bounded by

```math
      (.9+O(t))\, M(k^2-1)\sqrt{{\cal X}_X}/2+O(t\epsilon_t).
```

To verify the use of [A, (18)], the test locations have separation $`3/8-O(t)`$ as in §2, with bounded $`O(t)`$ translations added. In the capped estimate for a step of length $`1+tX_j`$ the replacement of the strain by its value centered using the root mark costs t times the local oscillation of X, of norm $`O(t\epsilon_t)`$. The count factor at most $`9/4+O(t)`$, multiplied under the square root by the squared Lipschitz constant $`.6^2`$, is unchanged. Thus the strict margins used in (10) apply to these residuals. When no clipping occurs and residual norms are $`O(t\epsilon_t)`$, the residual line is itself $`O(t^2\epsilon_t^2)`$ if strains are uniformly $`O(t)`$.

Subtract the centered charges in (15), retaining the linear and constant differences from (18). The loss of $`Ck{\cal X}/12`$ from clipping here may be charged instead to $`Ck{\cal X}_X/12`$ up to $`O(t^3)`$: the actual loss uses only the clipped root cells of marked mass $`O(t^2)`$. In the linear terms, the coefficients of $`t\xi,te`$ become

```math
 6M^3 X-M L[\theta]Z_- -M(C/\alpha)HF=-M h,\qquad
 6 Z+L[\theta](Z-MX+A)+(C/\alpha)HF=h .
```

The constant coefficient after averaging the alternating terms is

```math
     -3M^3X^2-3 Z_+^2-3 Z_-^2-L[\theta]Z_- v
                   =-K v^2-\lambda A^2 S .
```

These identities use $`Z_+-MX=v,\ L^2/12=\lambda S`$ and $`3M/(M+1)=1`$. For the linear term use

```math
 E h(e-M\xi)=M\left\langle\sum_j h_j\Delta_j\right\rangle
                                        +O(t(\rho+t)),
```

by (7). All substitutions of neighboring slow tests cost at most $`O(t^2\epsilon_t)`$ by Cauchy–Schwarz. This proves (16), in both directions under the recovery assumptions.

### 6. Summing the knot defect at crossings

From here through §8 take $`t=\rho^2`$. Then $`\epsilon_t=O(\sqrt\rho)`$. The half-period changes the sign of the bump $`B_r`$, and its shape on the shrinking window is explicit. For bounded X and any integer n,

```math
 \begin{split}
 B_r(1/4+Mn+\varepsilon\rho X)&=(-1)^n\{\mathfrak b(X)+O(\rho)\},\\
 \mathfrak b(X)&=\int_0^{b_k} H_0(X+u)\,du-
            \int_{k-b_k}^{k} H_0(X+u)\,du\\
 &\hspace{7mm}+b_k(k-b_k)(|X+\delta|+|X+m|),\qquad H_0(v)=v|v|.
 \end{split}                                                       \tag{19}
```

Indeed insert the local formula of §2 into §3 with $`-h/r=b_k+O(\rho)`$. The affine part cancels; the sign of r occurs twice in the integral of the quadratic part. The function $`\mathfrak b`$ is compactly supported and Lipschitz, since the right side vanishes outside $`[-k,0]`$. We have

```math
                 V(x)=\sum_{i\in\mathbb Z}(-1)^i\mathfrak b(i-x).  \tag{20}
```

For verification, the even Fourier coefficients vanish. At frequency $`\pi n`$ for odd n, the coefficient is $`\int \mathfrak b(X)e^{i\pi nX}\,dX`$. Take three distributional derivatives, using $`H_0'''=4\delta_0`$. The two absolute-value translates cancel at odd n, and the two integration ranges give
$`2\sin(\pi n b_k)/(\pi n)`$ with the sign from the negative translation in the exponential. Dividing by $`(-i\pi n)^3`$ gives $`-8i\sin(\pi n b_k)/(\pi n)^4`$, as in §1.

Use the following coordinates at the shifted leaf starts:

```math
 \begin{gathered}
  \varepsilon(\theta_j-1/4)=Mn_j+t_j,\qquad
          n_j\in\mathbb Z,\quad 0\le t_j<M,\quad
       \psi_j=-t_j/\rho-n_j\pmod2,\\
 w_j=n_{j+1}-n_j-\varepsilon,\quad
 t_{j+1}=t_j+\rho+\varepsilon\Delta_j-Mw_j,\quad
 \psi_{j+1}=\psi_j+\omega w_j-\varepsilon\Delta_j/\rho\pmod2 .
 \end{gathered}                                                     \tag{21}
```

These coordinates are invariant under changing integer origins of $`F_0`$. The $`-1`$ in (1) is essential: both the spatial half-step and the parity of the leaf index must be counted. The bounded integers $`w_j`$ are 0 or 1 except on marks of mass $`O(\rho^2)`$, since $`|\Delta_j|>\rho`$ has that bound. Endpoints are assigned by the half-open convention. By stationarity and the leaf intensity $`1/M+O(\rho)`$,

```math
        \left\langle\sum_j w_j\right\rangle=\rho/M^2+O(\rho^2),
         \qquad \left\langle\sum_j |w_j|\right\rangle=O(\rho).
```

For (16) any uniformly bounded test of $`(t_j,\psi_j)`$, Lipschitz with constant $`O(\rho^{-1/2})`$ on the closed cylinder $`[0,M]\times(\mathbb R/2\mathbb Z)`$, is admissible. Indeed jumps at the two ends only affect a set of mass $`O(\rho)`$; away from those jumps each step of (21) costs $`O(\rho+\|\Delta\|_2/\rho)=O(\rho)`$ in square norm before applying the Lipschitz constant.

We claim

```math
      \left\langle\sum_j B_r(\theta_j)\right\rangle
       =\left\langle\sum_j w_j V(\psi_j+\omega)\right\rangle
                                             +O(\rho^{3/2}).        \tag{22}
```

This must accommodate atoms exactly on a crossing. In a signed neighborhood write $`\varepsilon(\theta_j-1/4)=Mn+\rho X`$ with X bounded, and $`\Psi=-X-n`$ modulo two. Use the correction

```math
 {\cal L}(X,n)=\sum_{i\ge0}(-1)^{n+i}\mathfrak b(X+i)
                         -{\bf1}_{X<0}V(\Psi).
```

By (20) it vanishes outside a fixed compact interval, so defines an unambiguous field on the disjoint neighborhoods, zero elsewhere. Under the ideal step $`(X,n)\mapsto(X+1,n+\varepsilon)`$, $`\Psi`$ is unchanged modulo two, and the first sum telescopes. In an actual step with $`|\Delta_j|\le\rho`$, the endpoint X is changed from $`X+1`$ by $`\varepsilon\Delta_j/\rho`$. The continuous pieces accordingly cost $`O(|\Delta_j|/\rho)`$ only within $`O(\rho)`$ of a crossing. The indicator difference is taken **exactly**, contributing $`w_jV(\Psi)`$ to the bump after subtracting $`{\cal L}_j-{\cal L}_{j+1}`$; on a crossing $`X<0`$ at the old mark, so $`\Psi=\psi_j+\omega`$. Larger errors cost $`O(\rho^2)`$ in mean even using boundedness alone. By Cauchy–Schwarz the continuous errors cost $`O(\rho^{3/2})`$, and (19) costs $`O(\rho^2)`$. The stationary correction sums to zero, proving (22).

### 7. Lower bound via a periodic time-one equation

We record two elementary facts about (3). With $`\vartheta=\omega-\varepsilon b(A,H)`$, there is a uniformly bounded Lipschitz function Q on the two-circle, normalized by $`Q(0)=0`$, such that

```math
 \Lambda(\vartheta)+Q(y)
   =\min_x\{Q(x)+K_h d_2(y-x-\vartheta)^2+C V(y)\}.                \tag{23}
```

To see this, put a discount $`0<\gamma<1`$ on Q in the minimum, removing the additive eigenvalue. The map on the right is a contraction of the continuous functions, and its fixed point has uniformly bounded Lipschitz constant by the cost. Subtract its value at zero; along $`\gamma\uparrow1`$ extract a uniform limit and a limit of one minus the discount times this value, which is bounded. The limit constant equals (3): the equation gives a lower bound on every cycle by summation, and one can follow minimizing predecessors for $`L-1`$ steps and close by one extra step, with total error bounded independently of L and $`\vartheta`$. This also proves the stated finite-length approximation. The infimum (3) is Lipschitz in $`\vartheta`$ by a common bound on the Lipschitz constants.

Use the notation $`K_t(v)=K(1/4+v), U_t(v)=U(1/4+v), S_t(v)=S(1/4+v)`$ in this section and the next; subscript t here denotes the running coordinate on the interval of length M, not a derivative. They are the same for either sign by symmetry. Define

```math
 \begin{gathered}
    a(s)=\int_0^s\frac{dv}{M K_t(v)},\qquad
    b(s)=\int_0^s U_t(v)/K_t(v)\,dv,\qquad
    p(s)=M\int_0^s (U_t^2/K_t+\lambda A^2 S_t)(v)\,dv,\\
    g(s,y)=\min_x\{Q(x)+d_2(y-x+\varepsilon b(s))^2/a(s)\}-p(s),
       \qquad g(0,y)=Q(y).
 \end{gathered}
```

In particular $`a(M)=1/K_h`$, $`b(M)=b(A,H)`$, $`p(M)={\cal P}(A,H)`$. By (23),

```math
          g(0,y+\omega)-g(M,y)
                        =CV(y+\omega)-\Lambda(\vartheta)+{\cal P}(A,H).
                                                                    \tag{24}
```

At differentiability points with $`s>0`$,

```math
  g_s+\frac{(g_y-2\varepsilon M U_t)^2}{4M K_t}
                        +M\lambda A^2 S_t=0 .                    \tag{25}
```

For detail, a minimizer has distance at most $`{\rm Lip}(Q)\,a(s)`$ from the translated argument, by comparing with zero displacement. Allow all real lifts when differentiating the quadratic. On positive compact time intervals the minimum is Lipschitz, and at differentiability its derivatives equal those of any minimizing branch. This gives (25) and uniform bounds also near zero, hence Lipschitz continuity on the full cylinder by continuity at zero.

For use in (16), extend the formula a little in s beyond M and convolve in both variables at radius $`\sqrt\rho`$ after translating time forward by $`2\sqrt\rho`$. The result, still denoted by g, has bounded first derivatives and second derivatives $`O(\rho^{-1/2})`$, incurs $`O(\sqrt\rho)`$ errors in (24), and satisfies (25) with the left side **at most** $`O(\sqrt\rho)`$. This follows from the a.e. identity, convexity in $`g_y`$, and Lipschitz continuity of the coefficients.

Take stationary differences in $`g(t_j,\psi_j)`$, multiply by $`\rho^3`$, and use (21). At $`w_j=0`$ the Taylor error before multiplication is bounded by
$`O(\rho^{-1/2}(\rho^2+|\Delta_j/\rho|^2))`$ and the time increment $`\varepsilon\Delta_j`$ beyond $`\rho`$ contributes only $`O(\rho^2)`$ in mean. At $`w_j=1,\ |\Delta_j|\le\rho`$ use the boundary values from (24) with $`O(\rho+|\Delta_j|/\rho+\sqrt\rho)`$ error. Extending the linear terms over this same set costs $`O(\rho^{3/2})`$ before multiplication by Cauchy–Schwarz. The remaining exceptional steps of mass $`O(\rho^2)`$ cost $`O(\rho^2)`$ in mean, using the bounded fields and the square norm of $`\Delta_j`$ for the linear terms. Thus

```math
 \begin{split}
 0={}&\frac{\rho^4}{M} E g_s
    -\varepsilon\rho^2\left\langle\sum_j g_y(t_j,\psi_j)\Delta_j\right\rangle\\
 &+\rho^3\left\langle\sum_j w_j
       [C V(\psi_j+\omega)-\Lambda(\vartheta)+{\cal P}(A,H)]\right\rangle
         +O(\rho^{9/2}).
 \end{split}
```

The expectation uses the shifted gaps; replacing their lengths by M here costs $`O(\rho^5)`$.

In (16) choose $`h_j=-\varepsilon g_y(t_j,\psi_j)/M`$, justified by the test bound after (21). Replace the bump by (22) and subtract the last identity. The terms linear in $`\Delta_j`$ vanish, as does the potential. What remains beyond the constant, divided by $`\rho^4`$, is at least minus $`1/M`$ times the mean of the left side of (25), up to $`O(\sqrt\rho)`$. We have proved

```math
            {\cal E}\ge \rho^4 M^{-2}\{\Lambda(\vartheta)-{\cal P}(A,H)\}
                                     -O(\rho^{9/2}).               \tag{26}
```

It suffices to apply the estimate to minimizing laws from [P], since $`{\cal E}\le0`$ for them and (14) applies.

### 8. Recovery with exact intensity and parity

For any finite cycle $`(x_i)_{0\le i\le L}`$ in (3), pick representatives $`d_i\in[-1,1]`$ of $`x_i+\omega-x_{i+1}-\varepsilon b(A,H)`$ modulo two. On the ith interval of the running coordinate $`0\le s\le M`$ use

```math
 v_i(s)=\frac{U_t(s)}{K_t(s)}
          +\frac{\varepsilon K_h d_i}{M K_t(s)} .
```

They are uniformly bounded Lipschitz on each closed interval. On concatenation and periodic extension write v for this field on the real line, allowing jumps. Then

```math
 \begin{split}
    \int_0^M v_i &= b(A,H)+\varepsilon d_i,\\
 M\int_0^M\{K_t v_i^2-2U_t v_i-\lambda A^2 S_t\}
                 &=K_h d_i^2-{\cal P}(A,H).
 \end{split}                                                       \tag{27}
```

Here $`\int K_t^{-1}=M/K_h`$.

To prescribe a real leaf index z as a function of a real running coordinate u, take

```math
      z'(u)=1/\rho-\varepsilon v(u),\qquad z(0)=x_0\pmod2,
                 \qquad w(z)=Mz+1/4+\varepsilon u(z).
```

These maps are increasing for small $`\rho`$. Equation (27) gives $`z(iM)-i=x_i\bmod 2`$, so

```math
 J=z(LM)-z(0)=LM/\rho-\varepsilon\int_0^{LM}v
                         \quad\text{is integral},\quad J-L\ \text{even}.
```

The w period is $`R=M(J+\varepsilon L)`$, an integer. This identity is why a cycle on the circle of length **two** is used.

Put $`X=-v/[M(M+1)]`$. Use a physical coordinate s satisfying

```math
                 \frac{ds}{dw}=1+\rho^2 X(u(z(w))).
```

Take root knots at integer w and provisional shifted leaf starts at integer z. Normalize physical lengths to period $`(R+J)/(1+1/l)`$. This multiplies lengths by $`1+O(\rho^3)`$, uniformly in L. Indeed the current period is
$`R-\rho\int_0^{LM}v/(M+1)+O(L\rho^2)`$, and the desired one is
$`R-\rho\int_0^{LM}v/(1+l)`$, by $`R-lJ=\rho\int v`$. The period is of order $`L/\rho`$.
To the normalized provisional shifted starts at $`z=j`$ add the displacements

```math
               -\rho^2 Z_{-,j}/2,\qquad
       Z_{-,j}=-L_0(w(j))\{v(u(j))+A\}/6,\quad
                         L_0(x)=-C(k^2-1)P'(x)/(2M).
```

Here $`L_0`$ denotes the function called L in §4, distinguished from the cycle length. Finally add $`\delta l`$ to obtain the actual leaf knots and impose a uniform random origin on the period. Both counts are exact; no small intensity error needs to be paid out of a fourth-order budget.

For verification, every strain is uniformly $`O(\rho^2)`$. At integer leaf indices

```math
       \theta_j=w(j)+O(\rho^2)
```

using an appropriate integer origin: interpolation of the root knots on each single cell costs $`O(\rho^2)`$, as does the leaf displacement. Away from a bounded number of cells per crossing, $`du/dz=\rho+\varepsilon\rho^2 v+O(\rho^3)`$; the root lengths are $`1+\rho^2 X+O(\rho^3)`$, and the normalized provisional shifted gap is $`l+\rho^2(v+M X)+O(\rho^3)`$. The displacement adds $`\rho^2 Z_{-,j}+O(\rho^3)`$ because $`L_0`$ changes sign on a half-step. Use as test
$`h_j=2K_t(u(j))v(u(j))-2U_t(u(j))`$
in (16) with periodic coefficients. This is a stationary marked field by retaining the random shift as a mark. Its local variation is $`O(\rho)`$ except for marked mass $`O(\rho)`$, and its strains are centered to square norms $`O(\rho^{5/2})`$ by the estimates just given, since $`v+MX=Mv/(M+1)`$. Thus the equality clause applies.

In the linear term of (16), $`\Delta_j/\rho^2=v(u(j))+Z_{-,j}+O(\rho)`$ away from the indicated crossings, also by subtracting consecutive w positions with the small displacement. More explicitly, (7) subtracts $`M X`$ from the leaf strain coefficient $`v+MX+Z_-`$. The alternating part $`h_j Z_{-,j}`$ cancels to $`O(\rho)`$ in mean by pairing neighbors. Hence the terms before the bump, divided by $`\rho^4`$, equal

```math
  \frac{1}{LM}\sum_{i=0}^{L-1}
       \int_0^M\{K_t v_i^2-2U_t v_i-\lambda A^2S_t\}\,ds
                                 +O(\sqrt\rho).
```

The uniform measure in this integral follows by $`dz/du=1/\rho+O(1)`$, the uniform Lipschitz bound within each arc and the $`O(L)`$ endpoint cells. This argument and the error are uniform in cycle length.

For the bump, integer j near crossing $`u=iM`$ have

```math
  \varepsilon(\theta_j-1/4)=M(\varepsilon j+i)
                 +\rho\{j-z(iM)\}+O(\rho^2)
                       \qquad (|j-z(iM)|\le c).
```

For sufficiently large fixed c these windows include all nonzero contributions, and are disjoint. By (19)–(20) their individual sums equal $`V(x_i)+O(\rho)`$, since $`(-1)^{\varepsilon j+i}=(-1)^{j+i}`$ and $`z(iM)-i=x_i\bmod2`$. This includes an integer lying exactly at a crossing. Dividing by the physical period $`LM^2/\rho+O(L)`$ gives the bump term, in the same units, as $`C\sum_iV(x_i)/(LM^2)+O(\rho)`$. By (27) the resulting excess matches (26) to the stated order on taking cycles approaching (3). All constants are uniform, so (4) follows.

### 9. The exterior estimate and the least gain

We first treat any approach with $`D_*,\eta=o(\rho)`$ but

```math
              t=|D_*|+|\eta|\gg \rho^2,\qquad t/\rho^2\to\infty .
```

Use $`A=D_*/t,\ H=\eta/t`$ as before. We claim

```math
      G(r,d,\eta)/t^2=\overline{U^2/K+\lambda A^2 S}+o(1).         \tag{28}
```

Indeed (14)–(16) apply. The entire bump term divided by $`t^2`$ is $`O(\rho^4/t^2+\rho^2/t)=o(1)`$. Take h zero. The expectation in (16) is the uniform average to $`o(1)`$ by (8), the local phase bound and the uniform Lipschitz bounds on (2). This proves the upper bound on G.

For the reverse choose $`v=U/K,\ X=-v/[M(M+1)]`$, as functions of the phase, and take an invariant trajectory on the circle of length one for

```math
       M\phi'=Mr/l+t v(\phi).
```

The velocity never vanishes since $`t=o(\rho)`$; take the time-uniform initial law. Use generating lifts for the root and **shifted** leaf grids with derivatives $`1-t X(\phi),\ 1/l+t X(\phi)`$ respectively. Their difference with multiplier M is $`\phi`$ upon choosing the initial values so, the shifted leaf lift starting independently uniform modulo two. The resulting law of integer crossings is stationary since translations preserve the joint phase law (and $`2M`$ is integral), with exact total intensity. Add $`-t Z_-/2`$ to the shifted leaf positions using the provisional root phase there, with $`Z_-=-L(v+A)/6`$, then add $`\delta l`$ to make the final leaf grid. These displacements preserve intensity. In each bounded neighborhood v and X change by $`O(\rho)`$, so the root and shifted leaf strains are $`tX`$ and $`t(Mv/(M+1)+Z_-)`$ to $`O(t\rho)`$, respectively. Here $`-l^2 X=Mv/(M+1)+O(\rho)`$, the two consecutive values of $`Z_-`$ are opposite to $`O(\rho)`$, and replacing the lift phases by the actual ones at marks costs $`O(t)`$ in the coefficients. This proves recovery in (16) and hence (28). The coefficient in (28) has a positive minimum on $`|A|+|H|=1`$.

We next check that (3) is strictly negative, uniformly in its argument. For X uniform on the two-circle, take the sequence

```math
 y_i=X+i\theta,\qquad x_i=y_i-a V'(y_i)
```

with small $`a>0`$. On each edge its mean kinetic cost is $`O(a^2)`$ and its mean potential cost is $`-a C E V'(X)^2+O(a^2)`$, by the zero mean of V and its bounded second derivative. Close the sequence by one edge, take the expectation and then let its length tend to infinity. This proves the assertion since the first harmonic is nonzero.

Moreover V has a unique minimum modulo two. In its derivative the first term dominates in absolute value except at the half-odd-integers: for odd n use

```math
 |\cos(\pi n x)|\le n|\cos(\pi x)|,\qquad
 \sum_{n\ge3,\ n\ {\rm odd}}n^{-2}=\pi^2/8-1
                         <|\sin(\pi b_k)|=\cos(\pi/(2k)).
```

Thus

```math
        \Lambda(0)=C\min V,\qquad
        \Lambda(\theta)>\Lambda(0)\quad(\theta\ne0\bmod2).
```

Indeed equality would force a sequence of cycle edge laws concentrating both endpoints on that unique point while their distance cost tends to zero, impossible. This proves the nonconvergence assertion of Theorem 1 by taking $`\rho=M/(2n+1+\theta)`$ for fixed $`\theta`$, large integers n, and solving $`D_*=0`$ near d zero. The range is the whole stated interval by continuity.

We can now verify the global comparison (6). On the normalized coordinate surface of [T, (12)] put $`t_0^2=r^2+d^2+|d\eta|`$. Away from the two exceptional directions of [T], $`G\asymp t_0^2`$. The same is true of the right side of (6): if it were little-oh of $`t_0^2`$ on a subsequence then $`D_*/t_0\to0`$, and either $`|d\eta|/t_0^2\to0`$ or $`|\eta|/t_0\to0`$, by a further subsequence. Both imply the exceptional relations. Near either exceptional direction, in the sense of convergence to it, $`d/r\to-1/\alpha,\ D_*,\eta=o(\rho)`$. If $`(|D_*|+|\eta|)/\rho^2`$ remains bounded then (4) and uniform strict negativity of (3) give the comparison. If the ratio tends to infinity then (28) gives it. This subsequence argument proves (6) with fixed constants on a neighborhood; the formula extends also to $`r=0`$ by continuity from [P].

Finally, minimizing in a sufficiently small fixed box is legitimate by continuity. The trial $`D_*=\eta=0`$ gives $`O(\rho^4)`$, so (6) forces $`D_*=O(\rho^2)`$, hence $`d/r\to-1/\alpha`$ and then $`\eta=O(\rho^2)`$. Thus (4) applies uniformly at all minimizers. Conversely one can prescribe any bounded pair $`A,H`$ by (1), since the d derivative of $`D_*`$ at the origin is $`\alpha>0`$. The positive definite form $`{\cal P}`$ bounds the optimizers in (5) uniformly, and replacing $`A,H`$ simultaneously by their negatives absorbs $`\varepsilon`$. This proves (5) with its error and gives continuity and uniform positivity.

To see why the oscillation cannot be removed by the two adjustments, observe that

```math
          \Lambda(-b)\le C\min V+K_h b^2,\qquad
                     {\cal P}(A,H)\ge K_h b(A,H)^2 .
```

The first bound uses the constant cycle, and equality in the second requires both $`A=0`$ and U constant, hence also $`H=0`$, by Cauchy–Schwarz in (2). It follows that $`{\cal M}(0)=-C\min V`$ with sole optimizer $`(0,0)`$, whereas for $`\omega\ne0\bmod2`$ the zero trial already gives a strictly smaller value. This proves the claimed strict maximum and completes the proof. $`\square`$

### 10. Two exact subsequence constants

One need not run a long dynamic program to distinguish the odd and even integer values of $`M/\rho`$. Write $`a_1=b_k-\delta=(k-1)/(2k)`$, and let $`D(v)=(-1)^\delta V(v)`$ in this section only. Then

```math
 \begin{split}
 \Lambda(0)&=-C\{a_1/2-2a_1^3/3\},\\
 \Lambda(1)&=K_h y^2-C\{a_1(1-a_1)y-y^3/12\},\\
 2K_h y&=C\{a_1(1-a_1)-y^2/4\},\qquad 0<y<1 .
 \end{split}                                                       \tag{29}
```

In particular for $`k=3`$ the limit of $`G/r^4`$ along the tuned curve at odd integer $`M/\rho`$ is $`23/162`$.

To see this, twice differentiate the Fourier series and use
$`\sum_{n\ge1,\ n\ {\rm odd}}\cos(\pi n z)/(\pi n)^2=1/8-d_2(z)/4`$, obtained by integrating the triangular function against the cosines. Thus

```math
        D''(z)=-4\min(z,a_1,1-z),\qquad 0\le z\le1 .
```

By symmetry $`D'(1/2)=0`$, so $`D'(0)=2a_1(1-a_1)`$ and
$`D(1/2)=\int_0^{1/2}4z\min(z,a_1)\,dz=a_1/2-2a_1^3/3`$.
This proves the first formula.

At $`\vartheta=1`$, share the potential equally between the two ends of each edge in (3). The resulting edge cost is symmetric, so the minimum of one edge is a lower bound and is attained by repeating that edge in both directions. For a residual separation $`y=d_2(x'-x-1)\in[0,1]`$, the minimum sum $`V(x)+V(x')`$ is $`-2D(y/2)`$. Indeed the shift by one negates V, reducing the question to the maximal increment of D over a length y. The derivative of D is even and decreasing on $`[0,1]`$, so its integral is largest on the interval centered at zero, as also follows by integrating its concentric superlevel sets after adding a constant. We minimize $`K_h y^2-C D(y/2)`$. This is strictly convex and its minimizer satisfies $`0<y\le C a_1(1-a_1)/(2K_h)<2a_1`$, using $`C\le1/4,\ K_h\ge.9`$. In this range $`D(y/2)=a_1(1-a_1)y-y^3/12`$, proving (29). These are subsequence values, not an assertion that $`\Lambda(1)`$ is a global maximum.
