# 临界点两侧的 Fredholm Pfaffian

**单篇私阅件 · 2026 年 12 月 13 日**　研究候选；两次独立内部审读，未经外部同行评议。

## 决定能否穿过临界点的是尾部

FitzGerald、Tribe 和 Zaboronski（FTZ）考察平移不变的导出核。他们在高斯和双曲正割两个例子里发现，尽管渐近公式在 $p=1/2$ 两侧写法不同，首项系数 $\kappa_1(p)$ 在整个 $(0,1)$ 仍然解析。他们在 [Remark 1，第 10 页](https://arxiv.org/pdf/2107.14504#page=10) 追问这种现象是否更一般，例如密度本身解析时是否成立。

**单侧的充要条件。** 设 $X$ 有有界、偶、连续可微的概率密度，且方差正而有限。令 $M(t)=\mathbb E e^{tX}$。本文的定理 1 给出

```math
\kappa_1\big|_{(0,1/2)}\text{ 可实解析地延拓穿过 }1/2
\quad\Longleftrightarrow\quad M(t)<\infty\text{ 对某个 }t>0.
```

**为什么密度是整函数还不够？** 先以概率 $2^{-n}$ 选正整数 $n$，再取标准差为 $n$ 的中心高斯变量。这个混合密度延拓为整函数，在实轴上还是 Schwartz 函数。但 $M(t)=\sum_{n\ge1}2^{-n}e^{n^2t^2/2}$ 在任一 $t>0$ 发散。它排除的是无额外尾条件的单侧延拓；它没有 FTZ 的超临界根，所以不能用来否定已满足超临界假设的情形。

**何时能说整个区间？** [FTZ 定理 1，第 9–10 页](https://arxiv.org/pdf/2107.14504#page=9) 的 (iii) 对固定 $p>1/2$ 要求正根 $\phi_p$ 满足 $4p(1-p)M(\phi_p)=1$，并要求 $\mathbb E |X| e^{\phi_p X}<\infty$。本文定理 2 在该点还要求根位于收敛域内部。若**每一个** $1/2<p<1$ 都存在正根，任取 $p'>p$ 即有 $\phi_{p'}>\phi_p$，故每个根自动是内点。此时 $\kappa_1$ 与常数项 $\kappa_2$ 都在 $(0,1)$ 解析，并且有复邻域上一致的指数小余项。单独落在收敛边界的根和 $p=1$ 均不在该断言内。

**证明与应用。** §3 从泊松核边值反推特征函数在原点解析；§§2、4–5 分开偶、奇两个行列式，消去临界处相撞的零点。§§6–7 在傅里叶变换非负时求单点系数。对于双曲正割协方差的高斯过程，若区间长度为 $h$、零点数 $j$ 满足 $j/\sqrt h\to u$，实际概率与固定 $j$ 公式的比值趋于 $e^{-u^2}$。

## 原文定位与审读范围

- [FTZ 定理 1 与 Remark 1](https://arxiv.org/pdf/2107.14504#page=9) 给出按参数分段的假设及问题。[命题 10](https://arxiv.org/pdf/2107.14504#page=26) 与 [引理 12](https://arxiv.org/pdf/2107.14504#page=31) 用于有限区间等式；[推论 6](https://arxiv.org/pdf/2107.14504#page=15) 用于核对双曲正割例子的尺度。
- Dornic 和 Conte 的 [式 (1.7)](https://arxiv.org/pdf/2603.28632#page=6) 和 [式 (2.22)](https://arxiv.org/pdf/2603.28632#page=11) 已使用偶奇分解。本文不把这一分解作为首创。
- 两次独立的 AI 内部审读均覆盖正文 §§1–7，并对定稿逐字核差。两次均复查 FTZ 原问题及根的量词、§3 必要性、§§4–5 充分性和 §§6–7 的鞍点及尺度。没有重证引用论文的全部结论，也没有作优先权裁定、形式化验证或外部评审。
- 审读底稿 SHA-256：`2efd7c5d2d7bd1e2b92d29ff5fb616032db0a02f5a899397b56184f646d3bcdc`。
- 以下正文 Markdown（含导读）SHA-256：`58fe83c5732d8697bbeefd678b209ebf595c4e91a6dbf17fd5fcd99bceda1d1d`。

---

# Analyticity through the critical Fredholm Pfaffian
## The tail criterion, two parity determinants and a uniform saddle down to zero density

> **导读**　本稿针对 FitzGerald、Tribe 和 Zaboronski 定理 1 的平移不变核，区分从亚临界一侧延拓和超临界分支的存在。对有界偶 C¹ 概率密度、方差有限且正，κ₁ 从 p＜1/2 解析穿过 1/2 当且仅当有正指数矩。整函数型 Schwartz 高斯混合反例没有超临界根，故不反驳有根时的解析性。若原定理 (iii) 的根在每个 1/2＜p＜1 都存在，则每根自动在矩收敛域内部，本稿给出两系数的全区间解析性。还给出双曲正割过程零点数的局部渐近。本文为研究稿，未经同行评议。

### 1. Results

Let $\rho$ be a bounded even $C^1$ probability density on the real line, of positive finite variance $\sigma^2$. Put

```math
f(\xi)=\int_{\mathbb R}e^{i\xi x}\rho(x)\,dx,\quad
 M(t)=\int_{\mathbb R}e^{tx}\rho(x)\,dx,\quad
 z=1-2p,\qquad \beta=1-z^2.
```

We use $p$ and $\rho$ as in FitzGerald, Tribe and Zaboronski [FTZ, (8)–(9), Theorem 1]. In their notation consider

```math
F_h(z)=\operatorname{Pf}_{[0,h]}(J-p\mathbf K),\qquad
 K(x,y)=-2\int_0^{y-x}\rho(u)\,du.
```

Here $\mathbf K$ has upper row
$(\operatorname{sgn}(y-x)+K,-\partial_y K)$
and lower row $(-\partial_x K,\partial_x\partial_y K)$. In point-process applications with Pfaffian correlation kernel $\mathbf K/2$, $F_h$ is the probability generating function of the count in $[0,h]$. The analytic results need not assume that such a process exists.

Write the real asymptotic in [FTZ] as

```math
\log F_h(z)=-h\kappa_1(p)+\kappa_2(p)+o(1).
```

Their Remark 1 asks about analyticity of $\kappa_1$, for instance for analytic densities. There are two different issues: a continuation of the **one-sided** subcritical expression, and its agreement with a supercritical asymptotic where one is available.

**Theorem 1 (criterion).** The function $\kappa_1(p)$ on $0<p<1/2$ has a real-analytic continuation across $1/2$ **if and only if** $M(t)<\infty$ for some $t>0$. Thus even an entire Schwartz density is not enough for one-sided continuation. In contrast, no spatial analyticity of the density is needed when such a moment is available.

**Theorem 2 (uniform continuation).** Assume $M(t)<\infty$ for some $t>0$. Take any real point $p_0\in[0,1)$, with this additional condition when $p_0>1/2$: the equation

```math
4p_0(1-p_0)M(\lambda)=1                         \tag{1}
```

has a positive solution **interior** to the domain of finiteness. On a complex neighborhood of $z_0=1-2p_0$ there are holomorphic functions $\Phi,C$, real and respectively real positive on its real part, such that uniformly there, for some $\epsilon>0$,

```math
F_h(z)=e^{h\Phi(z)}(C(z)+O(e^{-\epsilon h})).
                                                                        \tag{2}
```

These functions coincide with $-\kappa_1((1-z)/2)$ and $\exp(\kappa_2((1-z)/2))$ in the real range of [FTZ]; in particular **both** coefficients are analytic through $p=1/2$. Formula (2) there controls a full disk, not just compact sets bounded away from zero on one side. If M diverges at the right edge of its domain (including an infinite edge), the result applies for every $0\le p_0<1$. No conclusion at $p=1$ or at a finite edge of convergence in (1) is needed.

For distributions such as the Gaussian and the hyperbolic secant the following also gives individual probabilities. For formal coefficients we use $[z^j]$ at 0.

**Theorem 3 (local formula).** Under the moment condition of Theorem 2 suppose also $f\ge0$. Then (2) holds near **every** real $z\ge0$, with

```math
\Phi(z)=\frac1{4\pi}\int_{\mathbb R}\log(1+(z^2-1)f(\xi))\,d\xi .
                                                                        \tag{3}
```

Use (3) on the nonnegative ray; continuation across zero is **not** by the same real integral on the negative ray. Write

```math
a=\Phi'(0)=1/(\sigma\sqrt2),\quad
 m(r)=r\Phi'(r),\qquad v(r)=r m'(r),\qquad r>0.
```

Then $m$ increases from zero to infinity with $v>0$. For $j\to\infty,\ j\le K h$, K any fixed finite constant, let $r>0$ solve $m(r)=j/h$. Uniformly,

```math
[z^j] F_h(z)=
 \frac{C(r)\exp(h\Phi(r))}{r^j\sqrt{2\pi h\,v(r)}}
                      \big(1+O_K(1/j)\big).                           \tag{4}
```

For fixed $j\ge0$ the answer is

```math
C(0)e^{h\Phi(0)}\frac{(ah)^j}{j!}(1+O_j(h^{-1})).         \tag{5}
```

We give the all-orders version of (4) below.

For example, let $N_h$ count zeros on $[0,h]$ of a centered stationary Gaussian process of covariance $\operatorname{sech}((s-t)/2)$. Here

```math
\rho(x)=\frac1{2\pi}\operatorname{sech}(x/2),\qquad
 \Phi(z)=\frac1{16}-\frac{\arccos^2(z/\sqrt2)}{\pi^2},
 \qquad a=\frac1{\sqrt2\pi}
```

using real continuation of the square at $z=\sqrt2$. For $0\le j=o(h^{3/4})$, (4)–(5) give

```math
\Pr(N_h=j)\ \sim\ C(0)e^{-3h/16}
    \frac{(ah)^j}{j!}\exp\left(-\frac{j^2}{h}
                      -\left(2-\frac{\pi^2}6\right)\frac{j^3}{h^2}\right).
                                                                         \tag{6}
```

In particular the fixed-count equivalent without the exponential correction does not persist at $j\asymp\sqrt h$.

**Scope.** [FTZ] supply the fixed-real asymptotics under more permissive moment hypotheses in a number of regimes, including their separate critical result and explicit Corollaries 6–7. We use their exact finite-interval formula; our analysis of (2) does not take derivatives of their pointwise asymptotic. The even/odd decomposition underlying the proof is not a novelty claim: see also Dornic and Conte [DC, (1.7), (2.22), Appendix A] with Ising weights, and their discussion of the single critical symbol in Appendix D. Our emphasis is on a tail criterion, a holomorphic estimate **through** the collision and resulting coefficient asymptotics, not on priority for parity splitting, a real persistence exponent or its limiting constant.

### 2. Two scalar determinants

Let $T_h$ have kernel $\rho(x-y)$ on $[0,h]$. Write $D_\pm$ for the determinants of $I-\beta T_h$ on the even and odd subspaces for reflection about $h/2$. In this normalization

```math
(1+z)F_h(z)=D_+ + zD_- .                             \tag{7}
```

For example if $f\ge0$, $(1+z)F_h/2$ has the following probability law. Choose one of the two spectra with equal probabilities; take twice a sum of independent Bernoulli variables with the chosen eigenvalues of $T_h$ as success probabilities; add one in the odd case. The eigenvalues lie in $[0,1)$ by Plancherel and $f<1$ except at zero. Thus for the actual count law the left side describes addition of an independent fair bit. It does **not** say that the count alone is a Bernoulli sum.

We detail (7) in order to fix the factors at the endpoints. Write $B_h=I+K_h$ for a truncated convolution with even continuous kernel k for its nonidentity part and write $R_h=B_h^{-1}-I$, also for its kernel. All kernels used here are locally Lipschitz, hence the nonidentity parts are trace class on compact intervals: the integral operator to the first Sobolev space is Hilbert–Schmidt by the bounds on the kernel and its weak derivative, as is the inclusion of that space in $L^2$ by the cosine basis. The resolvent kernel is continuous, for instance by the integral equation. When invertible we have

```math
\partial_h\log\det_\pm B_h
       =-\tfrac12(R_h(0,0)\pm R_h(0,h)),\qquad
   \frac{\det_- B_h}{\det_+ B_h}=(B_h^{-1}1)(0).                    \tag{8}
```

The first is the usual endpoint derivative; identify the two spaces with functions on $[0,h/2]$ with kernels $k(x-y)\pm k(x+y)$. The log determinant series for a small scalar multiplying k gives the derivative by evaluation of each cyclic trace at the upper endpoint; the $h/2$ gives the half. These identities extend in the scalar by the Fredholm series, differentiable in the interval endpoint by its multiple integrals with continuous kernels and locally uniform Hadamard bounds (for trace class here the continuous-kernel Fredholm series follows also by interval step projections and trace norm convergence). For the second formula, start again with a small scalar. For $w=B_h^{-1}1$, differentiating the equation at fixed $x$ gives $\partial_h w(x)=R_h(x,h)w(h)$ and $w(0)=w(h)$. Equivalently differentiate the absolutely convergent Neumann series. Thus $w(0)$ and the determinant ratio have the same first-order equation and initial value 1; continue meromorphically in the scalar.

Now take $0<z<1,\ B_h=I-\beta T_h$, $s=(B_h^{-1}1)(0)>0$. By [FTZ, Proposition 10 and Lemma 12],
$F_h^2=D_+D_-$ times two factors. If $\tau$ is first exit after a positive number of steps of a $\rho$-walk from $(0,h)$ started at zero, the first factor is

```math
1+\frac{2p}{2p-1}\mathbb E(\beta^{\tau-1}-1)
                     =\frac{1+zs}{1+z},
```

since $\mathbb E\beta^\tau=1-z^2s$ by summing the survival series. The second is
$1+w(0)/(1+z)$, with

```math
w(x)=\mathbb E_x[\beta^\tau
                   (\mathbf1_{\text{right exit}}-\mathbf1_{\text{left exit}})] .
```

The first-step equation has kernel $\beta\rho$ and right side the difference of the two one-step exit probabilities times $\beta$. Differentiating gives $\partial_h w(x)=R_h(x,h)(w(h)-1)$: the derivative of the right side contributes $-\beta\rho(x-h)$ before inversion. Since $w(h)=-w(0)$, (8) gives $1+w(0)=1/s$, with initial value 1. In both first-step equations the differentiation can be made in the Neumann series as $\beta<1$ and $\rho$ is bounded.

Consequently $F_h^2=D_+D_-(1+zs)^2/(s(1+z)^2)$, giving (7) by (8) and the sign at 1. All functions in (7) are entire: for the Pfaffian use the defining series and the square root of Hadamard's determinant bound on a bounded interval. This proves the identity everywhere. In particular the Fredholm Pfaffian at $\mathbf K/2$ has the stated count interpretation whenever the process exists: the factorial moment series is absolutely summable for every complex argument by the same estimate.

### 3. What one-sided analyticity forces

For $0<z<1$, the series of [FTZ, Theorem 1(i)] gives

```math
\Phi_+(z):=-\kappa_1((1-z)/2)
   =-\frac{\beta\rho(0)}2+
       \frac1{4\pi}\int_{\mathbb R}
         \{\log(1-\beta f(\xi))+\beta f(\xi)\}\,d\xi .
```

Indeed $f\in L^2$ by boundedness of $\rho$; terms of order at least two are absolutely integrable. On a small interval $[0,\eta]$,

```math
u=(1/f(\xi)-1)^{1/2}
```

is strictly increasing, with a $C^1$ inverse $\xi=X(u)$ up to 0 and $X'(0)=\sqrt2/\sigma$. This follows by differentiating f twice using the variance. Off $(-\eta,\eta)$, f is bounded away from 1, by strictness for a density and decay at infinity. Differentiating the preceding formula gives for small positive z

```math
\Phi_+'(z)=z B(z^2)+\frac1{2\pi}\int_0^{u(\eta)}
        \left(\frac1{z-iu}+\frac1{z+iu}\right) X'(u)\,du,             \tag{9}
```

where B is analytic near zero and real on the real axis. Indeed in the small interval the derivative from the log uses $f/(1-\beta f)=(z^2+u^2)^{-1}$; outside it the combined integrand after differentiation and division by z is bounded by a constant times $f^2$.

If $\Phi_+$ extends analytically through zero, (9) holds also for complex z near zero with positive real part. Approach $it$ for $0<t$ small from the right. The first term has zero limiting real part and the real part in the integral is the Poisson kernel against the even extension of $X'$. Thus

```math
X'(t)=2\operatorname{Re}\Phi_+'(it).
```

Indeed the kernel with numerator $\operatorname{Re}z$ centered at t has integral tending to $\pi$ on any fixed neighborhood of t and mass tending to zero away from it. This identifies $X'$ near zero with an even convergent power series, hence X with an odd one. Its inverse is analytic and odd, so f is real analytic near 0.

This implies a positive exponential moment. For clarity, integrate
$(2-2\cos(sx))^j/s^{2j}$ against $\rho(x)\,dx$. Its expression by integer translates $f(ms)$ is the signed central difference of order $2j$, tending to $(-1)^j f^{(2j)}(0)$ by Taylor expansion (or apply the difference to an exponential). Fatou bounds the $2j$-th moment by this number. Cauchy bounds of size $C(2j)!R^{-2j}$ now allow summation of the series for $\cosh(tx)$ for $|t|<R$. This proves necessity; Theorem 2 will prove sufficiency.

In particular, take the mixture of centered normal densities of standard deviations $n=1,2,\ldots$ with weights $2^{-n}$. It is entire by locally uniform convergence and Schwartz on the real axis by scaling the Schwartz seminorms, but $M(t)=\sum 2^{-n}\exp(n^2t^2/2)$ diverges at every $t>0$. This is a counterexample for **extension from below**, not an assertion of existence of the supercritical branch of [FTZ] without its hypotheses.

### 4. A nonsingular convolution and its boundaries

We give the needed elementary exponential estimate. For $d>0$, let $L^1_d$ denote the integrable kernels with norm $\int |k(x)|e^{d|x|}\,dx$; adjoin the convolution identity $\delta_0$. Use a symbol $g=1+\widehat k$ with k even, locally Lipschitz, bounded and in $L^1_{d'}$ for some $d'>d$. Suppose g is positive on the real line and has no zeros in $|\operatorname{Im}\xi|\le d$. We allow a sufficiently small holomorphic perturbation in the indicated bounded and weighted norms, preserving evenness and local regularity. Its real part on the real axis stays bounded below by a positive constant, and the zero-free strip persists. The latter follows also from uniform decay of $\widehat k$ at infinity on the strip by compactness in $L^1$ of the exponentially tilted family. All estimates below are locally uniform, shrinking the parameter disk where necessary.

Write $B_h=W_h(g)$ for the compression to $[0,h]$ of convolution by $\delta_0+k$. There is an even bounded continuous $\chi\in L^1_d$ with
$\widehat\chi=\log g$ on the real axis (ordinary real branch before perturbation). Define

```math
\ell(s)=\exp\left(\int_0^\infty e^{-sx}\chi(x)\,dx\right)
                                        \quad(\operatorname{Re}s\ge-d).
```

Then for nonvanishing holomorphic constants $C_\pm(g)$

```math
\det_\pm B_h=e^{h\chi(0)/2} C_\pm(g)(1+O(e^{-dh})),\qquad
                C_-(g)/C_+(g)=1/\ell(0)=g(0)^{-1/2}.                 \tag{10}
```

No bound on a spatial derivative at infinity is assumed.

**Factorization details.** In the unital weighted convolution algebra a kernel is invertible if its symbol is nonzero on the closed strip and its constant term is nonzero. Here is a reminder of the argument. Any noninvertible element lies in a maximal ideal, which is closed since the units are open. The quotient is a complex Banach division algebra, hence the scalars: if the resolvent of an element were entire, it would vanish at infinity by its geometric series, contradicting Liouville after applying continuous linear functionals. The corresponding continuous character either kills the integrable part or takes a nonzero value on some b in it. In the latter case the ratio of its values on $b(\cdot-t)$ and b is a continuous multiplicative character of the additive line, acting by the same ratio on every translate of every integrable kernel, by commuting convolutions. Its growth is $O(e^{d|t|})$, so it is $e^{i\xi t}$ for some $|\operatorname{Im}\xi|\le d$. Integrating translates of b gives precisely evaluation of the symbol. This proves the assertion, including for $d=0$.

First obtain $\chi$ in unweighted $L^1$ by integrating
$k*(\delta_0+t k)^{-1}$ from $t=0$ to 1, using the preceding argument and positivity of the real parts of $1+t\widehat k$. It is continuous and bounded, since the integrand is k plus the convolution of k with an $L^1$ kernel. Moreover, by differentiating the symbol, in distributions

```math
x\chi=(x k)*(\delta_0+k)^{-1}\in L^1_d .
```

Here $xk\in L^1_d$ and the inverse is in the unital weighted algebra. This proves the claimed bound on $\chi$. The construction depends holomorphically on the parameters: inversion is locally a geometric series, and one can use the last identity away from $[-1,1]$. All logarithms and square roots in (10) agree with the positive choices at the unperturbed parameter.

Let L and U be the convolution exponentials of the restrictions of $\chi$ to the positive and negative half-lines, respectively. In this section they denote convolution operators, without any large-parameter meaning. Thus $UL$ has symbol g. The factors and their inverses are identity plus kernels supported on the corresponding half-lines in $L^1_d$, by the exponential series. Write $\delta_0+w$ for the kernel of $L^{-1}$. On $x>0$,

```math
w(x)+k(x)+\int_0^\infty k(x-y)w(y)\,dy=0,\quad
        w(0+)=-\chi(0),\qquad 1+\int_0^\infty w=1/\ell(0).
```

The equation follows by multiplication by $UL$. The boundary value follows from the exponential series, since the higher convolutions vanish at $0+$, with uniform convergence by the bounded and integrable norms. Use this right limit at zero.

**Endpoint calculation.** Plancherel and the lower bound on $\operatorname{Re}g$ give a uniform $L^2$ inverse bound on every interval and on the half-line: the operator and its adjoint are both bounded below. For $R_h=B_h^{-1}-I$ we have uniformly

```math
R_h(x,0)=w(x)+O(e^{-dh})\qquad(0\le x\le h).
```

Indeed applying $B_h$ to the difference gives the restriction of k convolved with $w\mathbf1_{(h,\infty)}$, of both $L^2$ and sup norms $O(e^{-dh})$ by Young's inequality. Use the inverse bound for $L^2$, then the equation and Cauchy–Schwarz for the sup norm. Consequently (8) integrates to (10): after subtracting $h\chi(0)/2$, the tail of the integral defining each log constant is bounded by

```math
C e^{-dh}+C\int_h^\infty |w(t)|\,dt=O(e^{-dh}).
```

The ratio follows by taking the limit in the second part of (8), using symmetry of the kernel in the two arguments, not complex conjugation. This also proves local holomorphicity of the constants by local uniform convergence. For real positive symbols they are positive. Whenever $\log g$ is integrable we have $\chi(0)=(2\pi)^{-1}\int\log g$ by Fourier inversion.

### 5. Removing a pair of symbol zeros

Write $\sigma_z=1-\beta f$ for the symbol (not the standard deviation). At a real $z_0\in(0,1]$ it is positive and has a zero-free strip by continuity, exponential integrability and uniform decay of f there. The same holds for any $z_0>0$ if $f\ge0$. By (7) and (10),

```math
\begin{split}
 F_h(z)&=e^{h\Phi(z)}\left(\frac{2C_+(\sigma_z)}{1+z}
                                     +O(e^{-\epsilon h})\right),\\
 (1-z)F_h(-z)&=O(\exp(h\operatorname{Re}\Phi(z)-\epsilon h)),\qquad
               \Phi(z)=\tfrac12(\log\sigma_z)^\vee(0).               \tag{11}
 \end{split}
```

The inverse transform notation uses the continuous representative of §4. Indeed $\sigma_z(0)=z^2$ so the ratio of the constants is $1/z$. A slightly smaller $\epsilon>0$ absorbs division by $1-z$ near 1 as well: apply the maximum principle on a small fixed circle to $F_h(-z)\exp(-h\Phi(z))$. If $f\ge0$ then $f\in L^1$ since its integral against $e^{-\eta\xi^2}$ tends to $2\pi\rho(0)$ by Gaussian approximation. Thus (3) holds on the positive ray.

Now let $z_0\in(-1,0]$ satisfy the hypotheses of Theorem 2. In a small complex neighborhood choose $\lambda=\lambda(z)$ by

```math
(1-z^2)M(\lambda)=1,\qquad
       \lambda(z_0)<0\ (z_0<0),\qquad
       \lambda(z)=\sqrt2\,z/\sigma+O(z^3)\ (z_0=0).
```

This is holomorphic by strict monotonicity with positive derivative on the positive branch of M, and at zero by inverting the odd analytic square root of $1-1/M(\lambda)$. Thus our signed $\lambda$ is the **negative** of the positive solution in (1) on the supercritical side.

Take a constant $c>|\lambda(z_0)|$ and a strip of width $d>|\lambda(z_0)|$, with $d<c$, small enough in excess of $|\lambda(z_0)|$ to have

```math
g(\xi)=\sigma_z(\xi)\frac{\xi^2+c^2}{\xi^2+\lambda^2}
```

nonzero on its closure. At the central real parameter the only zeros of $\sigma_z$ up to height $|\lambda|$ are at $\pm i\lambda$, by
$|f(\xi)|\le M(\operatorname{Im}\xi)$, with strict inequality off the imaginary axis. They are simple if distinct, and form a double zero when $\lambda=0$. After cancellation there is room by uniform decay at infinity and compactness. The symbol g is positive on the real axis at the central parameter; the cancellation at zero is understood by continuity.

For precision about uniformity and the real-space hypotheses, put $b=(c^2-\lambda^2)/(2c)$. Then g has kernel $\delta_0+k$ with

```math
k(x)=-\beta\rho(x)+(c^2-\lambda^2)
    \beta\int_{|x|}^\infty \rho(u)\,\frac{\sinh(\lambda(u-|x|))}{\lambda}\,du.
```

Indeed the second term without $c^2-\lambda^2$ is mapped by
$-\partial_x^2+\lambda^2$ to $\delta_0-\beta\rho$, using the derivative jump $-1$. This formula gives §4's bounds and holomorphic dependence in bounded and $L^1_{d'}$ norms for some $d'>d$, since $M$ is finite slightly beyond that new width. In particular the same zero-free strip works on shrinking the neighborhood, and $d>|\operatorname{Re}\lambda|$ by a fixed margin.

Put $l(x)=e^{-cx}$ for $x\ge0$, $L=h/2$ in the rest of this section, and use a superscript r to reflect about L on the interval. Factor

```math
A_h=W_h\left(\frac{\xi^2+\lambda^2}{\xi^2+c^2}\right)
       =I-b\{e^{-c|x-y|}\}_{[0,h]},\qquad B_h=W_h(g).
```

In the product of the two convolutions only the two outer half-lines are missed. Thus, with $u\otimes v$ denoting $u(x)v(y)$,

```math
\begin{split}
   W_h(\sigma_z)&=B_h\left(A_h-b(v_h\otimes l+v_h^r\otimes l^r)\right),\\
   v_h&=B_h^{-1}\varphi,\qquad
   \varphi(x)=\int_{-\infty}^0 k(x-y)e^{cy}\,dy,\qquad x\ge0.           \tag{12}
 \end{split}
```

For $A_h$ the even and odd determinants are respectively

```math
e^{-cL}\big(\cosh(\lambda L)+(\lambda/c)\sinh(\lambda L)\big),
 \qquad
 e^{-cL}\big(\cosh(\lambda L)+(c/\lambda)\sinh(\lambda L)\big).
```

To verify them, use (8) first at real $0<|\lambda|<c$, where the inverse exists by strict positivity of the symbol. In (8) the combinations $R_h(0,0)\pm R_h(0,h)$ for this operator are b times the values at zero of $A_h^{-1}(l\pm l^r)$. These functions are respectively

```math
\frac{2c\cosh(\lambda(x-L))}{c\cosh(\lambda L)+\lambda\sinh(\lambda L)},
 \qquad
 \frac{-2c\sinh(\lambda(x-L))}{\lambda\cosh(\lambda L)+c\sinh(\lambda L)}.
```

Indeed if w is either function, the equation requires $w''=\lambda^2w$, the indicated parity, and $w'(0)-cw(0)=-2c$, by differentiating the exponential convolution. These determine the solution. Substitution verifies the two derivatives of log determinants, with initial values one.

In each parity sector the correction in (12) has rank at most one. Its determinant multiplier is
$1-b\int_0^h v_h(x)(A_h^{-1}(l\pm l^r))(x)\,dx$.
Hence, with

```math
a_h(s)=\frac{c+s}{2c}-b\int_0^h v_h(x)e^{-sx}\,dx
                     \qquad(s=\lambda,-\lambda),
```

one obtains exactly

```math
\begin{split}
 D_+&=e^{-cL}\det_+B_h
          \{a_h(\lambda)e^{\lambda L}+a_h(-\lambda)e^{-\lambda L}\},\\
 D_-&=e^{-cL}\det_-B_h\frac{c}{\lambda}
          \{a_h(\lambda)e^{\lambda L}-a_h(-\lambda)e^{-\lambda L}\}.
                                                                        \tag{13}
 \end{split}
```

The formulas extend holomorphically, without assuming invertibility of $A_h$ off the real axis. In particular in their use in (7) the potential denominator in $z D_-$ is canceled directly by z.

Let $P$ denote restriction by the positive half-line, also identifying restricted functions with their extensions by zero. Use the full-line factors of §4, denoting them now by $\mathcal U,\mathcal L$. The half-line inverse gives $v_\infty=W_\infty(g)^{-1}\varphi\in L^1_d(0,\infty)$ with

```math
v_\infty=P\mathcal L^{-1}P\mathcal L f_-,\qquad
                      f_-(y)=e^{cy}\mathbf1_{y<0}.
```

Indeed $P\mathcal U=P\mathcal U P,\ \mathcal L P=P\mathcal L P$, and the inverse factors have the same support properties. Thus $W_\infty(g)=P\mathcal U P\mathcal L P$ on that space, while $\varphi=P\mathcal U P\mathcal L f_-$. The weighted integrability follows from $c>d$ and the factor bounds; the expression is also bounded by convolution. For $|\operatorname{Re}s|<d$, the Laplace transform on the positive half-line of $P\mathcal L f_-$ is $(\ell(s)-\ell(c))/(c-s)$, by integrating first over $0<x<u$ at each positive displacement u. Hence

```math
a_\infty(s)=\frac{c+s}{2c}
             -b\frac{\ell(s)-\ell(c)}{(c-s)\ell(s)}
            =\frac{c+s}{2c}\frac{\ell(c)}{\ell(s)}
                                   \quad(s=\lambda,-\lambda).          \tag{14}
```

In particular this limit does not vanish.

As for the boundary column in §4, truncating $v_\infty$ makes an error $O(e^{-dh})$ in $L^2(0,h)$ for $v_h$. Thus

```math
a_h(s)-a_\infty(s)=
         O\big((1+\sqrt h)\exp(-dh+h\max(0,-\operatorname{Re}s))\big).
```

Finally $g(0)=c^2 z^2/\lambda^2$ with the limiting convention. Both z and $\lambda$ are negative at a negative real central point, so (10) gives

```math
\frac{z c}{\lambda}\,\frac{C_-(g)}{C_+(g)}=1 .
```

In (7),(13) this cancels the entire reflected main term, which would be the **larger** one on the negative ray. The error after division by the retained exponential is
$O((1+\sqrt h)e^{-(d-|\operatorname{Re}\lambda|)h})$:
for the reflected coefficient with $\operatorname{Re}\lambda<0$, the integral error for $s=-\lambda$ costs no additional exponential. We obtain (2) with

```math
\Phi(z)=\{\chi(0)-c+\lambda\}/2,\qquad
       C(z)=\frac{2 C_+(g)a_\infty(\lambda)}{1+z}.                   \tag{15}
```

Every factor specifying the constant is positive on the real interval under consideration. On overlapping neighborhoods the indicated real exponents and constants are unique, so the continuations agree by holomorphicity. The formulas coincide with [FTZ, Theorem 1] by that same real uniqueness. This finishes Theorems 1 and 2. At zero, $g,\chi$ are even in z; (15) gives $\Phi'(0)=1/(\sigma\sqrt2)$. When $f\ge0$, (3) at zero follows by monotone convergence from positive z.

### 6. The saddle need not stay away from zero

Assume $f\ge0$ and the exponential moment. Differentiating (3) at $r>0$ gives

```math
m(r)=\frac1{2\pi}\int_{\mathbb R} b_r(\xi)\,d\xi,\qquad
 v(r)=\frac1\pi\int_{\mathbb R} b_r(\xi)(1-b_r(\xi))\,d\xi,\qquad
 b_r=\frac{r^2 f}{1-f+r^2 f}.
```

These are finite on compact subintervals of $r>0$ by integrability of f. The second is strictly positive. As $r\to\infty$, the first tends to infinity by monotone convergence, since the zeros of f on the real line are isolated. As $r\downarrow0$, both are asymptotic to $ar$. Formula (5) follows at once from Cauchy extraction on a small fixed disk in (2) after multiplication by $e^{-h\Phi(z)}$, then expanding $e^{h(\Phi(z)-\Phi(0))}$ at zero.

For (4) use the circle $z=r e^{it}$, $-\pi\le t\le\pi$, with $j=h m(r)$ and $r\le R$ fixed as an upper bound. Two estimates are useful.

* For all sufficiently small r, (2) holds on the whole circle, and

```math
\operatorname{Re}(\Phi(r e^{it})-\Phi(r))
                          \le-\tfrac12 ar(1-\cos t).
```

Indeed the Taylor coefficients are real, the first derivative is a, and $1-\cos(nt)\le n^2(1-\cos t)$.
* With r in a fixed compact subinterval of $(0,\infty)$, away from fixed small arcs at $0,\pi$ one has

```math
|F_h(r e^{it})|\le C_R\exp(h\Phi(r)-c_R h).
```

To see this, each eigenvalue u in either determinant of (7) gives the factor $1-u+uz^2$. Relative to its value at r the modulus is bounded by
$\exp(-2b(1-b)\sin^2 t)$, $b=r^2u/(1-u+r^2u)$. Here $b(1-b)\gg u(1-u)$ and in each parity sector

```math
\sum u(1-u)=\tfrac h2\{\rho(0)-\|\rho\|_2^2\}+O(1)\gg h .
```

Indeed the traces of $T_h,T_h^2$ are $h\rho(0)$ and $h\|\rho\|_2^2+O(1)$ by the exponential moment and boundedness. Inserting reflection into either trace gives $O(1)$, since $\int_0^h\rho(h-2x)dx\le1/2$ and the analogous integral with two kernels is bounded by extending the intermediate integration to the whole line and using $\rho*\rho$. Strictness follows by integrating $f(1-f)$. At r itself (7) bounds both determinants by fixed multiples of $F_h(r)$ since both are positive. Finally the arc at $\pi$ has the same exponential saving by the second bound in (11), after choosing its width sufficiently small by compactness. Near zero angle,
$\operatorname{Re}(\Phi(r e^{it})-\Phi(r))\le-c_R v(r)t^2$
by strict positivity of v and Taylor expansion.

For completeness set $D=r\,d/dr$. Define polynomials $P_n(y;r)$ by the formal expansion in w

```math
\sum_{n\ge0}P_n(y;r)w^n=
 \frac{C(r e^{iwy})}{C(r)}
 \exp\left(\sum_{s\ge3}\frac{D^s\Phi(r)}{s!\,v(r)}
                                  (iy)^s w^{s-2}\right).
```

All their coefficients are bounded for $0<r\le R$ at each fixed order, by analyticity at zero, $v(r)\sim ar$ and compactness. The factor $1+O_K(1/j)$ in (4) can be replaced, for each fixed $J\ge1$, by

```math
\sum_{n=0}^{J-1}\frac{\mathbb E P_{2n}(Y;r)}{(h v(r))^n}
                  +O_{K,J}(j^{-J}),\qquad Y\sim\mathcal N(0,1).       \tag{16}
```

Indeed $h v(r)\asymp_K j$. Put $w=(h v(r))^{-1/2}$, $t=w y$; the Fourier multiplier $e^{-ijt}$ cancels the linear term. On $|y|\le w^{-1/6}$ expand through order $2J-1$ with the Gaussian factor $e^{-y^2/2}$ separated. The derivatives in w through order $2J$ on the segment from 0 to w, multiplied by that Gaussian, are bounded by a fixed polynomial in $|y|$ times $e^{-y^2/4}$: Cauchy estimates on a uniform small disk in log radius bound the displayed series in the exponent by $O_R(w|y|^3)$, and its fixed derivatives by polynomials. Use analyticity at r near zero for uniformity of those estimates after division by v. This gives integrated error $O(w^{2J})$; odd terms integrate to zero. The remaining arc estimates above save every inverse power of j, as does the exponentially small remainder in (2). This proves (16) and Theorem 3.

### 7. The hyperbolic-secant count

The stationary process in §1 is realized by normalizing the Gaussian power series with independent real standard Gaussian coefficients at $x=\tanh(t/2)$. The Pfaffian identification and Fourier transform here are as in [FTZ, pp. 13–16], under the doubling of their spatial coordinate, so $f(\xi)=\operatorname{sech}(\pi\xi)$. In particular $\sigma=\pi$, and Corollary 6 there gives $\Phi$ and $C$ on $0\le z\le1$. One can equally calculate (3) by differentiating and using $u=\tanh(\pi\xi/2)$ in the resulting integral. The continuation in §1 reads
$\Phi(z)=1/16+\operatorname{arcosh}^2(z/\sqrt2)/\pi^2$
for $z>\sqrt2$; the square makes the join analytic by inversion of the power series in the squared angle.

At $x=j/h\downarrow0$ write $r=r(x)$ for the saddle. Then

```math
\begin{split}
 \Phi(z)&=-3/16+a z-a^2z^2+a z^3/12+O(z^4),\\
 \log r(x)&=\log(x/a)+2x+(6-\pi^2/2)x^2+O(x^3),\\
 \Phi(r(x))-x\log r(x)&=-3/16+x(1+\log(a/x))
                -x^2-(2-\pi^2/6)x^3+O(x^4).
 \end{split}
```

For the last line differentiate in x to obtain $-\log r(x)$, then integrate. Use (4), $C(r)=C(0)(1+O(x))$, $v(r)=x(1+O(x))$, and Stirling for $j\to\infty$. The remaining exponential error is $O(j^4/h^3)$ in its logarithm. Together with (5) this proves (6). For example the ratio to the uncorrected fixed-j formula tends to $e^{-u^2}$ if $j/\sqrt h\to u<\infty$. This coefficient effect is separate from any discretization of a sign process. $\square$

[FTZ]: https://arxiv.org/pdf/2107.14504#page=9
[DC]: https://arxiv.org/pdf/2603.28632#page=6
