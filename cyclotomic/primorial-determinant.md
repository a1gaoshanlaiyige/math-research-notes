# The primorial determinant at the first obstructed temperature

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

This is a Nicolas-type calculation for a different multiplicative function. It uses only the determinant, not upper estimates for the theta function. It gives criteria equivalent to the Riemann hypothesis, not a proof of it.

**中文导读。** 把小素数依次相乘，可得到一列圆分整数格。本文研究这些格的行列式如何偏离主项，给出与黎曼猜想等价的判据，并无条件排除一个临界温度上的高斯质量估计。排除这条估计不等于证明黎曼猜想。

## 1. Two distinct thresholds

For a cyclotomic field $K$ put $w=|\mu(K)|,\ L=\log w$. Thus $w$ runs through the even natural numbers. Use the trace metric with squared norm $Q(x)=[K:\mathbb Q]^{-1}\sum_\sigma|\sigma x|^2$. The inverse squared covolume per dimension of its integer lattice is

$$
 G(w)=\prod_{p\mid w} g_p,\qquad g_p=(1-1/p)p^{1/(p-1)} .
$$

Indeed $G(w)=\varphi(w)/|\operatorname{disc}K|^{1/\varphi(w)}$ by the embedding determinant and the cyclotomic discriminant formula $|\operatorname{disc}K|^{1/\varphi(w)}=w/\prod_{p\mid w}p^{1/(p-1)}$. The factor at 2 is one.

Write

$$
 C_*=\pi e^{-2\gamma},\qquad B=2+\gamma-\log(4\pi)=0.0461914\ldots,
 \quad D(w)=\log\!\left(e^{2\gamma}G(w)\frac{\log L}{L}\right)
 \quad(L>1).
$$

Let $P_k$ be the product of the first $k$ primes.

**Theorem.** The following statements are equivalent:

* The Riemann hypothesis.
* $D(P_k)>0$ for every $k\ge2$.
* $D(P_k)>0$ for all sufficiently large $k$.
* $\sqrt L\,D(w)$ is bounded **above** as $w$ ranges through even integers tending to infinity.

More precisely,

$$
 \boxed{\ \limsup_{w\to\infty,\ 2\mid w}\sqrt L\,D(w)
    =\limsup_{k\to\infty}\sqrt{\log P_k}\,D(P_k)
    =\begin{cases}2+B&\mathrm{RH},\\+\infty&\mathrm{otherwise}.\end{cases}\ } \tag{1}
$$

Under RH, $\sqrt L\,D(w)<2+B$ for every sufficiently large even $w$. Without RH there is $b\in(0,1/2)$ such that $(\log P_k)^bD(P_k)$ is unbounded in both signs.

**Mass consequence.** Let $a<2+B$ be fixed and let

$$
             t_a=C_*\frac L{\log L}(1+a/\sqrt L).
$$

Then **unconditionally**, along a subsequence of primorials,

$$
             \frac{\log\Theta_K(t_a)}{w e^{-t_a}}\longrightarrow+\infty ,
 \qquad \Theta_K(t)=\sum_{x\in\mathcal O_K}e^{-tQ(x)}.                    \tag{2}
$$

In particular $C_*$ itself fails, not just constants below $C_*$. Conversely, a uniform first-term upper estimate $\log\Theta_K(t_a)=O(w e^{-t_a})$ for even a single fixed real $a$, restricted just to all sufficiently large primorials, would imply RH. These conclusions are unchanged on replacing $\log L$ in $t_a$ by $\log(e^{10}+L)$.

Indeed the zero term after Poisson summation gives

$$
     \log\Theta_K(t_a)\ge \tfrac12\varphi(w)
             [D(w)-\log(1+a/\sqrt L)].
$$

On the subsequences in question the difference is $\gg L^{-1/2}$ by (1), and $\varphi(w)\asymp w/\log L$ there. The right side is much larger than $w e^{-t_a}$. The argument also works for every fixed $a$ if RH fails. The adjustment of the denominator changes its logarithm by $O(1/(L\log L))$.

This is an obstruction, **not** a sufficiency result. In particular, a volume inequality in the opposite direction need not give an upper estimate for the lattice mass. The separate question of a sufficiently large constant times $L/\log L$ does not require working inside the narrow window (2).

**Precedent.** Compare J.-L. Nicolas, [*Small values of the Euler function and the Riemann hypothesis*](https://arxiv.org/pdf/1202.0729), especially (1.3), (1.9)–(1.12), (1.18), Corollary 1.1 and Lemma 2.4. His discrepancy concerns $P_k/\varphi(P_k)$, not $G$, but the same zero sum and $2+B$ arise. We give the transform and the oscillation argument for the present weight; multiplying an old oscillating quantity by $\log x$ would not alone justify the conclusion.

## 2. A one-sided remainder and the moving endpoint

Let $w=w(x)=\prod_{p\le x}p,\ L=\vartheta(x)$, and put $S(t)=\vartheta(t)-t$. Set

$$
 H(t)=\log(t/\log t),\quad H'(t)=\frac{1-1/\log t}{t},\quad
 v(t)=1-\frac1{\log t}-\frac1{\log^2t},\quad -H''(t)=\frac{v(t)}{t^2}.
$$

For $x\ge 6$ define the continuous tail $I(x)=-\int_x^\infty S(t)v(t)t^{-2}\,dt$.
The classical prime number theorem with its zero-free region error gives absolute convergence. For $p\ge3$,

$$
 d_p=\log g_p-H'(p)\log p
     =\frac{\log p}{p(p-1)}+\log(1-1/p)+1/p,
 \qquad 0<d_p\le\frac{\log p}{p(p-1)}
$$

by the power series of the logarithm. The standard normalization is
$\log G(w(x))=H(x)-2\gamma+o(1)$, by Mertens' product and
$\sum_{p\le x}\log p/(p-1)=\log x-\gamma+o(1)$. For the latter, replacing by $\sum_{n\le x}\Lambda(n)/n$ costs $o(1)$ by summing the prime-power tails; partial summation and the expansion of $-\zeta'/\zeta$ at 1 identify the constant. Integrating $H'\,dS$ over $(x,\infty)$ now gives the identity

$$
 D(w(x))=I(x)-\sum_{p>x}d_p+
        H(x)+H'(x)S(x)-H(x+S(x)).                                     \tag{3}
$$

The moving endpoint is important. The last three terms on the right, taken together, are $O(S(x)^2/x^2)$ as $x\to\infty$, and nonnegative when $x,\vartheta(x)\ge6$ by concavity. For integral $x\ge6$,

$$
           0<\sum_{p>x}d_p\le\frac{\log x+1}{x-1}
$$

by comparing $\log n/n^2$ with its integral. At real $x$ the same argument gives $O(\log x/x)$, entirely sufficient below.

## 3. On the critical line

For clarity we record the integrated explicit formula (with all nontrivial zeros counted by multiplicity):

$$
 \int_x^\infty\frac{\psi(t)-t}{t^2}\,dt
 =-\frac{\log(2\pi)}{x}
   -\sum_{\rho}\frac{x^{\rho-1}}{\rho(1-\rho)}
   +\sum_{j\ge1}\frac{x^{-2j-1}}{2j(1+2j)}.                            \tag{4}
$$

This identity for $x>1$ does not require RH. To justify it without termwise integration of a conditionally convergent zero series, put

$$
 B_0(s)=-\frac{\zeta'(s)}{s\zeta(s)}-\frac1{s-1}
          =\int_1^\infty(\psi(t)-t)t^{-s-1}\,dt
          \quad(\Re s>1).
$$

The apparent pole at 1 is removable. The genus-one product for $(s-1)\zeta(s)$ gives

$$
 B_0(s)=-\frac{\log(2\pi)}s-\sum_{\nu}\frac1{\nu(s-\nu)}
$$

with $\nu$ all zeros, including the negative even integers. This is also immediate from the completed product [H. Iwaniec, *Lectures on the Riemann Zeta Function*, Ch. 8, (8.2)](https://doi.org/10.1090/ulect/062/08) and the Gamma product. The coefficient at zero follows from $\zeta'(0)/\zeta(0)=\log(2\pi)$. Integrate both sides of (4) against $x^{-s}\,dx$ on $[1,\infty)$: both transforms equal $(B_0(s)-B_0(1))/(1-s)$. The prime number theorem and $\sum_\nu|\nu|^{-2}<\infty$ justify the exchanges. Uniqueness and continuity prove (4).

Assume RH and set

$$
 W(x)=\sum_\rho \frac{x^{i\Im\rho}}{\rho(1-\rho)},\qquad
 J(x)=-\int_x^\infty S(t)t^{-2}\,dt .
$$

The coefficients are nonnegative and sum to $B$, by the classical completed product or Nicolas (1.3). Thus $|W(x)|\le B$. By (4) and
$\psi(t)-\vartheta(t)=\sqrt t+O(t^{1/3})$ under RH,

$$
                 J(x)=\frac{2+W(x)}{\sqrt x}+O(x^{-2/3}).
$$

The stated prime-power estimate follows from the RH prime number theorem at $\sqrt t$ and the contributions of higher powers; explicitly, [Nicolas, Lemma 2.4](https://arxiv.org/pdf/1202.0729#page=6) gives
$0\le\psi(t)-\vartheta(t)-\sqrt t\le(4/3)t^{1/3}$ for $t>121$.
As $v$ increases above 6,

$$
 I(x)=v(x)J(x)+\int_x^\infty v'(t)J(t)\,dt
   =\frac{(1-1/\log x)(2+W(x))+O(1/\log^2 x)}{\sqrt x}.
$$

The last integral is $O(1/(\sqrt x\log^2 x))$. By (3) and
$S(x)=O(\sqrt x\log^2x)$, we obtain

$$
       \sqrt L\,D(w(x))
          =(1-1/\log x)(2+W(x))+O(1/\log^2 x).                          \tag{5}
$$

The limsup of $W(x)$ is $B$: simultaneously approximate any fixed finite set of the frequencies $\Im\rho/(2\pi)$ by phases tending to integers along unbounded values of $\log x$, then use absolute convergence. No linear independence of ordinates is needed. This proves the primorial upper result and the strict eventual inequality.

To obtain the strict **lower** sign at every primorial rather than just eventually, (4) and the one-sided prime-power estimate give $J(x)\ge(2-B)/\sqrt x$ for $x>121$; the trivial-zero sum is smaller than the $\log(2\pi)/x$ term. Also $\vartheta(x)\ge .8x$ there (Nicolas (1.14)). Thus for prime $x>121$

$$
             D(w(x))\ge v(x)(2-B)/\sqrt x-(\log x+1)/(x-1)>0.
$$

For example $v(121)>.74,\ B<.047$, and
$(\log x+1)\sqrt x/(x-1)$ is decreasing there and less than .54.

For the remaining primes, $e^{2\gamma}>3.1$, $G(w(x))$ increases, and $L/\log L$ takes its maximum at an endpoint of any compact interval in $L>1$. Here are outward bounds for each range, from the first and endpoint primes only:

$$
\begin{array}{c|rrrrrrr}
 x&3\!:\!7&11\!:\!19&23\!:\!37&41\!:\!53&59\!:\!73&79\!:\!97&101\!:\!113\\\hline
 3.1\,G\ > &3.57&5.86&9.26&12.60&16.00&20.26&23.65\\
 L/\log L\ < &3.20&5.80&8.75&11.82&15.74&18.92&22.92
\end{array}
$$

For a rational check of the first row, replace $g_p$ by $\lfloor10^4g_p\rfloor/10^4$, determining the floor by taking $(p-1)$-st powers. For the second, reduce logarithms to $[1,2]$ by powers of two and use
$\log y=2\sum_{j=0}^{19}z^{2j+1}/(2j+1)+E,\ z=(y-1)/(y+1),\ 0\le E\le 2z^{41}/(41(1-z^2))$, with lower and upper rational endpoints for the nested logarithm. The simple bound for $\gamma$ follows already from $\sum_{j\le100}1/j-\log101>.57$.

## 4. Off the critical line

Assume RH is false. Choose a zero $\rho$ of real part $>1/2$, and fix $1-\Re\rho<b<1/2$. We show that $x^b I(x)$ is unbounded in both directions. The argument uses the ordinary Landau singularity principle.

For $\Re z<0$ put

$$
 F(z)=\int_6^\infty I(x)x^{z-1}\,dx,\quad
 U(z)=\int_6^\infty S(t)t^{z-2}\,dt,\quad
 T(z)=\int_6^\infty S(t)v(t)t^{z-2}\,dt .
$$

Then

$$
              zF(z)=-T(z)+6^zT(0),\qquad T''(z)=U''(z)-U'(z)-U(z).      \tag{6}
$$

In the half-plane $\Re z<1/2$, $U(z)$ differs from $B_0(1-z)$ by a holomorphic function, since $\psi(t)-\vartheta(t)=O(\sqrt t)$ unconditionally. Consequently the right side of the second equation in (6) has a genuine third-order pole at $z=1-\rho$, with no singularity along the real interval $(-\infty,1/2)$. The first equation therefore continues $F$ holomorphically along the entire real interval (the apparent singularity at 0 cancels by continuity of $T$). But it cannot continue to a holomorphic function on any entire half-plane $\Re z<b$ containing $1-\rho$: such a continuation in (6) would remove the pole.

If either signed inequality $\pm I(x)\le C x^{-b}$ held eventually, the eventually nonnegative function $C x^{-b}\mp I(x)$ would have a Mellin transform analytic along the real axis up to but not including $b$. Its integral would thus converge on $\Re z<b$, contradicting the pole argument. To recall why, subtract a bounded initial interval. At any finite real abscissa of convergence below $b$, take a Taylor center just to its left. Analyticity across the abscissa gives a series reaching past it; the terms from integrating powers of $\log x$ at real positive increments are nonnegative, so monotone convergence forces actual convergence beyond the abscissa.

There is a subtlety in transferring **both** signs to $D$. One cannot simply discard $S(x)^2/x^2$ at an arbitrary oscillation point when no fixed zero-free strip is known. Instead take local maxima and minima of $x^b I(x)$ with values tending to $+\infty$ and $-\infty$, respectively. They exist by the two-sided excursions and continuity. At such a point $x$ the one-sided derivatives bracket zero. Hence

$$
        |S(x)|\le b x |I(x)|/v(x)+\log x ,
$$

because the jump of $\vartheta$ is at most $\log x$. By (3)
$D(w(x))=I(x)+O(I(x)^2+\log x/x)$. Since $I(x)\to0$, the relative error on these sequences tends to zero. Finally $L\sim x$. This proves the claimed signed oscillations.

## 5. Passing from primorials to all even orders

For fixed $\omega(w)=k$ sufficiently large, $G(w)\le G(P_k)$. Indeed $g_t=(1-1/t)t^{1/(t-1)}$ decreases for real $t\ge5$, tends to 1, and $g_3>1$, while 2 is mandatory. Also $L\ge\log P_k$. For bounded $k$, $G(w)$ is bounded and $\sqrt L\,D(w)\to-\infty$. Otherwise, for $y\ge\log P_k$, the function

$$
 y\longmapsto\sqrt y\,\big(\log G(P_k)+2\gamma-H(y)\big)
$$

is decreasing once $k$ is large: the bracket at its starting point is $o(1)$, and the derivative multiplied by $\sqrt y$ is half the bracket minus $1-1/\log y$. This proves (1) and the strict eventual upper bound. All conclusions in §1 follow.
