# Contraction of logarithmic prime averages
## A logarithmic power saving for the size of a Pratt tree and the length of the totient iteration

> **导读**　在素数上按子素数的对数权取平均。若一个有界实函数与这个平均值之间的偏差，在每个二进区间内平均至多为单对数的倒数，那么它集中到同一个常数，并有单对数幂的高矩节省。应用给出含重复顶点的 Pratt 树大小和欧拉函数迭代次数的定量正常阶。主项结论与已有预印本重叠；这里另给一条不借助其素数分布输入的证明路线，不主张优先权。本文为研究稿，未经同行评议。

### 1. The averaging operator

For a prime $p$ use the **distinct** primes $q\mid p-1$, and put

```math
\theta_q=\frac{\log q}{\log p},\qquad
 Pf(p)=\sum_{q\mid p-1}\theta_q f(q).
```

Write $\mathbb E_X$ for the average on primes $X<p\le 2X$.
The following is a proposed unconditional result; there is no distribution hypothesis on primes in arithmetic progressions.

**Theorem 1.** There are absolute $k>2$ and $0<\delta<1$ with this property. Let $f$ be any bounded real function of the primes such that

```math
\mathbb E_X |f-Pf|\ll_f(\log X)^{-1}
                \quad (X=2^n,\ n\to\infty).
                                                        \tag{1}
```

Then for some real $c_f$,

```math
\mathbb E_X |f-c_f|^k\ll_f(\log X)^{-\delta}
                 \qquad (X\to\infty).
                                                        \tag{2}
```

In (2) arbitrary real $X$ are allowed.

Here are two applications. Let $B(p)$ be the number of chains of primes ending at $p$, including the singleton, with consecutive primes $q,p'$ satisfying $q\mid p'-1$. This counts vertices with repetitions in the Pratt tree, not its height. Write $I(n)=\min\{j\ge0:\varphi^{\circ j}(n)=1\}$.

**Corollary 2.** For absolute $c\ge .378,\ 1/\log 3\le \alpha\le1/\log 2$ and some absolute $\eta>0$,

```math
\begin{split}
 \sum_{p\le x} B(p)&=cx+O\big(x(\log x)^{-\eta}\big),\\
 \mathbb E_X\bigg[\left|\frac{B(p)}{\log p}-c\right|^2+
                \left|\frac{I(p)}{\log p}-\alpha\right|^2\bigg]
            &\ll (\log X)^{-\eta},\\
 \sum_{n\le x}(I(n)-\alpha\log n)^2&\ll x(\log x)^{2-\eta}.
 \end{split}                                            \tag{3}
```

We do not evaluate the constants in the normal orders.

For the first problem see [Ford, Konyagin and Luca, (1.4), (1.5), Theorem 2 and Theorem A][F]. Their Theorem A obtains the normal order and the asymptotic for the sum under a distribution hypothesis close to level one. The additive analogue of the argument for chains goes back to Erdős, Granville, Pomerance and Spiro. For the second problem [Plasma AI, Theorem 1.1 and §1][P] **already gives** the normal order and a variance bound with saving $(\log\log x)^5$, using quantitative weighted prime-predecessor estimates. In fact [Bansemer and Breyer, companion abstract][B] explicitly note the deduction for the number of prime chains without a rate from a proposition of Plasma AI, and give rates under a bilinear hypothesis. Our point is the power of **one** logarithm in (3), and a different route for the general (1). We use neither those prime-predecessor estimates nor a replacement asymptotic for any weighted slots. No priority claim is intended.

The obstacle to a proof just by bounding $P$ on moments is that a sieve upper bound costs a constant larger than one, and may even be singular as $q$ approaches $p$. We first remove this singularity away from a short exceptional set by centering the large primes of a square sieve. A second upper bound penalizes two simultaneous rare values with a superlinear power of their density. Together these pay for the part of a high moment above a cutoff. Below it we need only hit **some** convenient smaller prime with high probability. The convenient sign can change; we move the center once per long epoch, keeping different budgets for the two signs.

### 2. Sieve conventions and old factors

Below $X=2^n,\ L=\log X$. Implicit constants in the estimates preceding the induction are absolute unless otherwise indicated. We use the prime number theorem, including its classical error in the first line of (3), and the usual [Mertens estimates][M]. We give some sieve details to specify the uniformity.

For a list of primes $\ell$, each with $\nu_\ell$ forbidden residues, $0<\nu_\ell<\ell$, let $I_\ell$ be the hit indicator,

```math
Y_\ell=\frac{\nu_\ell/\ell-I_\ell}{1-\nu_\ell/\ell},\qquad
 G=\sum_{a\le Z}^*\prod_{\ell\mid a}\frac{\nu_\ell}{\ell-\nu_\ell},
 \qquad
 \mathcal S=G^{-2}\bigg(\sum_{a\le Z}^*\prod_{\ell\mid a}Y_\ell\bigg)^2.
                                                        \tag{4}
```

Stars mean squarefree and supported on the list, including 1. The square is one on avoidance and has mean $1/G$ on independent uniform residues. With $\nu_\ell\le 3$, products in the inner sum are absolutely bounded: only primes at most 5 can contribute factors larger than 1. The sum of the square on any interval of length $H$ differs from $H/G$ by $O(Z^4)$, by expanding the square and paying the period for each term.

For later reference, on a variable interval of length $H$, the number with $t\le3$ non-proportional integral linear forms of nonzero slope all prime and above $H^{.01}$ is at most

```math
\ll \frac{H}{(\log H)^t}
             \left(\frac{|\Delta|}{\varphi(|\Delta|)}\right)^t,
                                                        \tag{5}
```

where $\Delta\ne0$ is the product of the slopes and pairwise determinants. Indeed take $Z=H^{.1}$ and primes up to $H^{.01}$ not dividing $\Delta$, omitting primes at most 3. In the unrestricted product defining $G$, the weighted mean of $\log a$ is at most $.03\log H+O(1)$; hence the truncation retains at least half for large $H$. Mertens gives (5), with constants enlarged on bounded ranges. The same proof with the forbidden residue 0 and, on a set of primes $\mathcal A\subset (2,X^{.01}]$, also the residue 1, gives

```math
\mathbb P_X\{p-1\text{ has no divisor in }\mathcal A\}
                   \ll\exp\bigg(-\sum_{q\in\mathcal A}1/q\bigg).
                                                        \tag{6}
```

In particular no lower bound on shifted primes in an individual progression is being used.

Set $\beta=.9$, $u_q=(\log q)/L$. Take $R$ large and $b\ge1$ with $b e^{-.7R}\le 10^{-8}$. Put

```math
W(m)=\prod_{\substack{q\mid m\\u_q\le 4e^{-R}}}
                  \exp(bu_q^\beta),\qquad
 Y=\sum_{q\mid p-1}\theta_q^\beta .
```

Uniformly,

```math
\mathbb E_X W(p-1)^{20}(1+Y^2)\ll1,\qquad
  \sum_{m\le 2M}W(m)^2\ll M\quad (1\le M\le X).
                                                        \tag{7}
```

In fact majorize the first integrand by a constant times
$W(p-1)^{20}\exp(c_0\sum_{q\mid p-1}u_q^\beta)$, with an absolute sufficiently small $c_0>0$. Write this product at an integer $v\le2X$ as $\sum_{d\mid v}h(d)$, supported on squarefree $d$, with nonnegative multiplicative coefficients. Then $h(q)\le .01$ and $\sum_{q\le2X}h(q)/q\ll1$ by partial summation; the contribution involving $b$ is $O(b e^{-\beta R})$. The same bounds hold for the coefficients of $W$ and $W^2$. Under these weights on divisors of $v$, the mean of $\log d$ is at most $.01\log v$, so reducing to $d\le v^{.1}$ costs a factor at most two. For $v=p-1$ sum by (5) applied to $dn+1$, giving a constant times $\prod_{q\le2X}(1+h(q)/(q-1))$. For the integer estimate just count multiples. This proves (7).

### 3. One large label: centering the square

Let $X^{.2}/2\le Q<X,\ M=X/Q,\ L^{10^7}\le M$.
We claim that with at most $O(QL^{-10})$ exceptions among the **integers** $Q<q\le2Q$, for $q$ prime we have

```math
\sum_{\substack{M/4\le m\le 2M\\mq+1\ \mathrm{prime}}}
                            W(m)\ll M/L.                 \tag{8}
```

The distinction between the test set and the set to which the conclusion will be applied is useful. A direct upper sieve in $m$ would give a denominator $\log M$.

Put $z=M^{.0001}, Z=X^{.001}$. Use a low square $U_m(q)$ as in (4) of level $z$ with all primes $\ell\le z$. The forbidden $m$ at $\ell$ is $-q^{-1}$ for $q$ invertible and **1** otherwise. Thus, for every fixed residue of $q$, there is exactly one forbidden $m$, nonzero. For each prime $q$ in our range the artificial alternative never occurs. The low denominator is $\gg\log z$ by the product argument restricted, for example, to $\ell\le z^{.1}$.

For every setting of the low residues,

```math
\sum_m W(m) U_m(q)\ll M/\log M,     \tag{9}
```

where in this section $m$ runs in the displayed interval of (8). To check this, expand $W$ as in §2 and restrict to $d\le(2M)^{.1}$. For $d\mid m$, the low primes dividing $d$ are forced misses. In the inner sum of (4), group each index as $a=a_1a_2$, all primes of $a_1$ dividing $d$ and none of $a_2$ doing so. For fixed $a_2$ the coefficient is at most $d/\varphi(d)$ before normalization. Orthogonality in the other primes now gives a conditional mean at most $(d/\varphi(d))^2/G$; the interval error in units of $m/d$ is $O(z^4)$. Consequently (9) follows from
$\sum_{d\le2M} h(d)(d/\varphi(d))^2/d\ll1$ and $h(d)\le1$.

For $z<\ell\le Z$ use a second square $H_m(q)$ at level $Z$, now in the variable $q$ with forbidden residue $-m^{-1}$ if $\ell\nmid m$. If $\ell\mid m$, set $Y_\ell=0$ in the numerator, leaving the denominator unchanged. Write $G_+$ for this common denominator with each $\nu_\ell=1$. As $z<Z^{.1}$, restriction to $\ell\le Z^{.1}$, Markov's inequality for $\log a$ as before and Mertens give
$G_+\gg L/\log M$.
On an actual prime value $mq+1$, terms omitted in the inner sum have total normalized size at most $\sum_{\ell\mid m,\,\ell>z}1/(\ell-1)=o(1)$, by removing that prime in the index. Thus $H_m(q)\ge1/2$ there. Its mean $C_m$ over the high residues is at most $1/G_+$.

With the low residues fixed, the centered sum

```math
V(q)=M^{-1}\sum_m W(m) U_m(q)(H_m(q)-C_m)
```

has second moment $\ll L^{100}/z$ on independent uniform high residues. Here are details of the saving. A product of two index terms in $H_m$ is expanded into components on subsets of primes, using

```math
Y_\ell^2=\frac1{\ell-1}
                               -\frac{\ell-2}{\ell-1}Y_\ell
                  \quad(\ell\nmid m).
```

Terms zero by definition are simply dropped. Subtraction deletes the empty component. In a covariance for $m,m'$, nonempty supports must match, and on a matched prime the local expectation in absolute value is at most

```math
(\ell-1)^{-2}+{\bf1}_{\ell\mid m-m'}(\ell-1)^{-1}.
```

After absolute values one may forget all size restrictions on the four indices. Inactive choices cost at most $(1+1/(\ell-1))^2$ per prime, active ones at most nine times the displayed bound. Therefore by Mertens the covariance is $O(L^{30})$ on the diagonal and $O(L^{32}/z)$ off it: in the latter case mark one active prime, using $\sum_{\ell>z}1/(\ell-1)^2\ll1/z$ and $O(L)$ possible divisors of $m-m'$. The remaining Euler factors are $\le1+11/\ell+O(1/\ell^2)$. Use (9) off the diagonal, and $U_m\le z^2$ and (7) on it, costing $O(L^{30}z^4/M)$.

To return to integer $q$, first average the complete estimate over low residues. In each pair of summands of $V^2$, the uncentered expansions and constant terms have $O(z^4 Z^4)$ terms of absolute size $O(1)$, each of period at most $z^4 Z^4$. So the error in the normalized mean is $O(z^8Z^8/Q)$, using (7). This is a negative power of $X$, while $z\ge L^{1000}$. Except for the indicated set, $|V(q)|\le1/L$. Equation (9) pays for the means $C_m$, and each prime value counted for prime $q$ has $U_m=1,\ H_m\ge1/2$. This proves (8).

We record the resulting one-column estimate. Partition the primes up to $X$ into dyads $2^j<q\le2^{j+1}$, $0\le j<n$. Let $z_q\ge0$ have mean at most one on every dyad and maximum $O_*(L^{1/8})$, with a fixed implied constant. For each fixed $K\ge1$,

```math
\mathbb E_X W(p-1)\sum_{q\mid p-1}
       \theta_q^\beta e^{-K(1-\theta_q)/50} z_q
                 \ll K^{-1}+o(1).                       \tag{10}
```

The leading constant is absolute; the decay in $o(1)$ can depend on $K$ and the maximum constant.

Indeed for $q\le X^{.2}$, putting $p=qm+1$, we have $W(qm)\le2W(m)$. Expand $W(m)$ on $d\le (2X/q)^{.1}$ and apply (5) to $qdn+1$. This gives $O(X/(qL))$ for the sum before division by the number of primes. For larger $q$ use (8) on each dyad with $M\ge L^{10^7}$, and the trivial $O(M)$ by (7) on exceptions. These exceptions contribute $o(1)$ even after summing over $O(L)$ dyads. For $M<L^{10^7}$ use (5) for $q,mq+1$, summing $m\le 2 L^{10^7}$. The resulting proportion counted with multiplicity is
$\ll L^{-1}\sum_{m\le 2L^{10^7}}(m/\varphi(m))^2/m\ll (\log L)/L$.
Here and below $(m/\varphi(m))^s$ has bounded mean for fixed positive $s$, by expansion over squarefree divisors with local coefficient $O_s(1/\ell)$. The log weight is harmless by (7) and Cauchy since there are at most five primes above $X^{.2}$ dividing $p-1$ for large $X$. Finally sum the main dyads: up to constants the bound is

```math
\sum_{j=0}^{n-1}\frac{1}{j+1}
             \left(\frac{j+1}n\right)^\beta
                 e^{-K(1-(j+1)/n)/50}
      \ \longrightarrow\
         \int_0^1 u^{\beta-1}e^{-K(1-u)/50}\,du\ll 1/K .
```

### 4. Two rare labels

Suppose $\mathcal B$ contains a fraction at most $d\in[0,1]$ of the primes on **each** dyad. We need

```math
\mathbb E_X W(p-1)
   \sum_{\substack{q\ne r,\ q,r\mid p-1\\ q,r\in\mathcal B}}
             \theta_q^\beta\theta_r^\beta
             \ll d^{1.2}+L^{-.5}.                     \tag{11}
```

Call the pair sum $Z_2$. First omit $W$. For $q,r\le X^{.2}$ use (5) with modulus $qr$ and sum over dyads to get $O(d^2)$. Otherwise take $q>X^{.2}$, up to symmetry. If $r$ lies in a dyad whose lower endpoint is below $L^{10^7}$, its contribution is $O((\log L/L)^\beta)$ by the one-variable progression sieve on $r$, since there are at most five choices of $q$ per $p$.

In the remaining dyads $q\asymp Q,\ r\asymp R'$, with the convention $(Q,2Q],(R',2R']$, fix $t\le2X/(QR')$, and count $p=tqr+1$. Let $A_q$ count the permitted $r$ giving a prime. The square of the number of pairs is

```math
\ll \frac{dQ}{\log Q}\sum_{\substack{q\asymp Q\\q\ \mathrm{prime}}} A_q^2 .
```

The diagonal in the last sum costs at most $O(QR')$. For distinct $r,r'$ use (5) on the forms $q,trq+1,tr'q+1$. Since $r,r'$ are primes the resulting off-diagonal bound is

```math
\ll\frac{Q}{(\log Q)^3}
       \left(\frac{t}{\varphi(t)}\right)^3
       d^{1.9}\left(\frac{R'}{\log R'}\right)^2.          \tag{12}
```

For clarity, the extra factor $(|r-r'|/\varphi(|r-r'|))^3$ has bounded twentieth moment over **all** distinct prime pairs in the dyad. Expand its twentieth power over squarefree $u\mid r-r'$ with coefficient $O(1)^{\omega(u)}/u$. For $u\le\sqrt{R'}$ use (5) for $r'\equiv r\bmod u$ after fixing $r$; if $u$ shares a factor with $r$, there are no distinct prime solutions. Larger $u$ cost negligibly even counting integer pairs, by the bound $O((R')^2/u)$ per $u$ and $O(1)^{\omega(u)}\ll u^{1/4}$. Hölder on the restricted pairs gives (12).

Take square roots and sum on $t$ by the bounded mean of $(t/\varphi(t))^{3/2}$. After normalization the diagonal cost per pair of dyads is $\ll L/\sqrt{R'}$, and the other cost is
$\ll d^{1.45}L/((\log Q)^2\log R')$.
With the weights $u_q^\beta u_r^\beta$, summing these gives
$\mathbb E_X Z_2\ll d^{1.45}+L^{-.7}$. Finally

```math
\mathbb E_X W Z_2
      \le (\mathbb E_X Z_2)^{19/20}
               (\mathbb E_X W^{20} Y^2)^{1/20}
```

with $W=W(p-1)$; (7) proves (11).

### 5. The part above the cap

Suppose $k$ is a large integer. On the earlier dyads let $x_q\ge0$ with

```math
\mathbb E_{2^j}x_q^k\le1,\qquad
             \max x_q^k\ll_*L^{1/8}.
```

We allow multipliers $\gamma_q\ge1$, satisfying pointwise for $q\mid p-1$

```math
\theta_q\gamma_q\le2\theta_q^\beta,\qquad
   \theta_q\gamma_q\le1/2\ \text{if }\gamma_q>1,\qquad
   \Lambda^k\le W(p-1),\quad
   \Lambda=\max\left(1,\sum_{q\mid p-1}\theta_q\gamma_q\right).
                                                        \tag{13}
```

Use the truncated average $G_t=\sum_{q\mid p-1}\theta_q\gamma_q\min(x_q,t)$.
For fixed $K\ge1,\ k\ge 10K,\ U=\exp(K/k)$, we have

```math
\mathbb E_X (G_\infty^k-G_U^k)
                              \ll 1/K+o(1),              \tag{14}
```

with absolute leading constant, uniformly in such labels. The limit is taken with the chosen parameters fixed.

Put $\rho=e^{-K/(10k)}$ and $v_q=\theta_q\gamma_q/\Lambda$. When $x_q>t$,

```math
\frac{G_t}{t\Lambda}
 \le \rho+(1-\rho)v_q+
      (1-\rho)\sum_{\substack{r\ne q,\ r\mid p-1\\x_r>\rho t}} v_r.
```

The right side is at most one. Raising it to $k-1$ costs at most

```math
e^{-K(1-\theta_q)/50}
       +C K\sum_{\substack{r\ne q,\ r\mid p-1\\x_r>\rho t}}\theta_r^\beta .
```

Indeed $1-v_q\ge(1-\theta_q)/2$, and on $[0,1]$ the power is $(k-1)$-Lipschitz. Now differentiate $G_t^k$ away from the breakpoints and integrate from $U$ to the largest label, with no cost if that is below $U$. The first term is bounded by (10) with $z_q=x_q^k$. For the second, both primes lie in the same exceptional set with dyadic densities at most $d=(\rho t)^{-k}$. By (11) the cost is

```math
\ll K\int_U^\infty kt^{k-1}(\rho t)^{-1.2k}\,dt
                +O_*(K L^{1/8-.5})
       \ll K e^{-.08K}+o(1).
```

This proves (14). One further observation will matter for changing the center: for $a\ge0,\ b'>0$,

```math
(b' G_\infty-a)_+^k-(b'G_U-a)_+^k
                     \le (b')^k(G_\infty^k-G_U^k) .       \tag{15}
```

This follows by comparing derivatives. A shift cannot in general be subtracted directly from a positive-part norm.

### 6. Two budgets in an epoch

First,

```math
\mathbb E_X(1-P1)\ll 1/L.              \tag{16}
```

Indeed the missing log mass is at most $O(1)+\sum_{q^a\mid p-1,\,a\ge2}\log q$ before normalization. Up to $q^a\le\sqrt X$, (5) gives a convergent majorant $\sum\log q/\varphi(q^a)$ for its mean. Above that use the integer count $O(X/q^a)$, absorbing the extra factor $L$ by convergence of $\sum_{q,a\ge2}(\log q)/(q^a)^{3/4}$, with $q$ prime. In particular for bounded centers $c_i$ the error

```math
\xi_p=f(p)-Pf(p)-c_i(1-P1)
```

is bounded and has mean absolute value $O(1/L)$, with dependence on the bounds for $f,c_i$ and (1).

Fix the following absolute parameters **in order**. All small constants below may be secured with strict slack. By (7), (14), there is an absolute $C_0\ge100$ bounding $(\mathbb E_X W^2)^{1/2}$ and the leading constant in (14). Take $K_1$ so large that $C_0/K_1<10^{-3}$.
Choose $0<a_w<.0001$ so small that a subset of

```math
X^{a_w}<q\le X^{.001}
```

with at least half its reciprocal prime mass is missed, in (6), with probability $\pi_w$ so small that $C_0 e^{K_1}\sqrt{\pi_w}<10^{-3}$. This choice uses Mertens and is valid for all large $X$. Take $D$ large enough that
$C_0e^{K_1-D a_w/100}<10^{-3}$.
Choose $R\ge100+2|\log a_w|$ sufficiently large for §2 with $b=10^4D$, and put

```math
A=D(R+3),\qquad S=4(A+2).
```

Next choose $K_2>K_1$ with $C_0/K_2<e^{-5S}$. Choose $a_s\in(0,.0001)$ so small that, for all large integers $N$ and $N\le n\le 2e^R N$, every subset of

```math
2^{a_sN}<q\le 2^{.001N}
```

carrying half its reciprocal mass is missed at $X=2^n$ with probability $\pi_s$ satisfying $C_0e^{K_2}\sqrt{\pi_s}<e^{-5S}$. Again (6) applies, since the primes are at most $X^{.01}$. Finally take $k$ a sufficiently large fixed integer depending on all these parameters. In particular $k\ge10 K_2,\ k\ge10^5D$; increasing it further below has no effect on the preceding choices.

Let $N_0$ be sufficiently large, $N_{i+1}=\lceil e^R N_i\rceil$. Epoch $i$ consists of the dyads with $N_i\le n<N_{i+1}$. Start with $c_0=0,\ r_0=1+\sup|f|$, and prescribe $r_{i+1}=r_i(1-1/k)$. At the start of epoch $i$ we have bounds by $r_i$ for the two $L^k$ positive-part norms of $\pm(f-c_i)$ on every dyad in the **preceding** epoch, with all earlier dyads treated as that preceding epoch if $i=0$. Choose a sign $\sigma$ such that
$\sigma(f(q)-c_i)\le0$ on at least half the strong interval's reciprocal mass (the interval with $a_s,N_i$). This concerns only older primes. We will prove, on each dyad of epoch $i$,

```math
\begin{split}
     \|(\sigma(f-c_i))_+\|_k
                       &\le r_i(1-(S+2)/k),\\
     \|(-\sigma(f-c_i))_+\|_k
                       &\le r_i b_n,\quad
         b_n=1+D(1+\log(n/N_i))/k\le1+A/k . 
 \end{split}                                             \tag{17}
```

In addition we prove the required bound on the opposite side **after** the shift to $c_{i+1}=c_i-\sigma S r_i/k$. In particular every center has absolute value at most $S r_0$.

Induct on the dyads of the epoch. For a child prime on dyad $j<n$ put $\gamma_q=1$ in the current and preceding epochs, and on still older dyads put

```math
\gamma_q=(n/\max(1,j))^{100D/k}.
```

For the anchored side take $x_q=(\sigma(f(q)-c_i))_+/(r_i\gamma_q)$. For the opposite side take $x_q=(-\sigma(f(q)-c_i))_+/(r_i b_n\gamma_q)$. Each satisfies the moment assumptions of §5. Indeed for the preceding and current epochs use their known bounds and monotonicity of $b_n$. If a dyad was last covered as preceding with center $c_{i-h}$, $h\ge1$, then
$\log(n/\max(1,j))\ge hR$ and the positive-part norm relative to $r_i$ costs at most

```math
(1-1/k)^{-h}(1+hS/k)\le e^{(2+S)h/k}.
```

This is covered by the multiplier. The same computation works for all dyads before $N_0$, using $c_0$. The pointwise bound to the $k$-th power is $O_*(e^{2i})\ll_* L^{2/R}$ by boundedness.

Conditions (13) hold. Where $\gamma_q>1$, $u_q\le 2e^{-R}$ and $n/\max(1,j)\le2/u_q$. Hence $\theta_q\gamma_q\le 2\theta_q^\beta$ and is at most $1/2$; moreover

```math
k\theta_q(\gamma_q-1)
        \le100D\,u_q\log(2/u_q)(2/u_q)^{.01}
        \le b u_q^\beta.
```

Use $\sum\theta_q\le1$ and $1+x\le e^x$ for the last part of (13). On recent dyads (13) needs no multiplier estimate.

On either side the positive part for the new prime, divided by $r_i$ on the anchored side and $r_i b_n$ on the opposite side, is at most $G_\infty+|\xi_p|/r_i$. By (16) and (1) the last term has $k$-th moment $O_*(L^{-1+2/R})$. It will be absorbed by strict slack in the norms, using Minkowski. All decay estimates are uniform after $N_0$ is chosen large.

On the anchored side use $K=K_2$. The cost of missing all the chosen strong primes in $\mathbb E_X G_U^k$ is at most $C_0e^{K_2}\sqrt{\pi_s}$ by (7), (13); on $\Lambda>2$ it is at most $C_0^2 e^{K_2}2^{-k}$. On a hit and $\Lambda\le2$ one label is zero at weight $\theta_q\gamma_q\ge a_s e^{-R}/3$. Thus $G_U^k\le e^{K_2}W\exp(-k a_s e^{-R}/6)$. Both latter costs are below $e^{-5S}$ for $k$ sufficiently large. Applying (14) gives $\mathbb E_X G_\infty^k\le e^{-4S}$, proving the first line of (17) with slack.

On the opposite side first take $K=K_1$. Every full dyad in the weak interval lies in this epoch or the preceding one. There the normalized $L^k$ norm of $x_q$ is at most $1-D/(2k)$, by $1/b_n$ on a preceding dyad, and by $b_j/b_n$ and $\log(n/j)>1$ on a current one. Thus primes with $x_q\le1-D/(4k)$ carry at least half the reciprocal mass of that interval: by Markov the other proportion in each full dyad is $O(e^{-D/4})$, with the same estimate up to a factor two for reciprocal mass, and the two boundary dyads have negligible mass. A hit therefore saves a proportion at least $D a_w/(100k)$ in $G_U/(U\Lambda)$ if $\Lambda\le2$. The same three estimates (miss, high $\Lambda$, hit) and (14) give $\mathbb E_X G_\infty^k\le1/20$, proving the second line with slack.

For the shifted opposite side, retain the same labels but apply (15) with $K=K_2,\ b'=b_n,\ a=S/k$. The tail cost is at most $e^A(e^{-5S}+o(1))$. If $b_nG_U\le2$, then

```math
(b_nG_U-S/k)_+^k\le e^{-S/2+A}G_U^k.
```

Here $G_U\le G_\infty$, so the bound $\mathbb E_X G_\infty^k\le1/20$ already proved using $K_1$ applies. On the other set $\Lambda>3/2$ for all sufficiently large $k$, and the expectation costs at most $C_0^2 e^{A+K_2}(3/2)^{-k}$. In total the shifted $k$-th moment before the error is below $1/20$ in units of $r_i$, so its norm including the error is below $r_i(1-1/k)$. The anchored side after shifting is bounded by adding $Sr_i/k$ in (17). This completes the two inductions.

The centers have a limit $c_f$ with $|c_f-c_i|\le Sr_i$. The $k$-th moment about it is $O_*(r_i^k)\ll_* e^{-i}\ll_* n^{-1/(R+1)}$ since $N_{i+1}\le e^{R+1}N_i$. Two adjacent dyads suffice for arbitrary $X$, proving (2).

### 7. The two recursions

We have $B(2)=1,\ B(p)=1+\sum_{q\mid p-1}B(q)$. In particular $B(p)\le 2\log p/\log 2-1$: when there are at least two children this follows by induction, and the only one-child case for odd $p$ has sole child 2. For $f(p)=B(p)/\log p$, (1) is immediate. Theorem 1 gives the second moment with saving exponent $2\delta/k$ and a first absolute moment with exponent $\delta/k$. The lower bound on $c$ follows from [Ford, Konyagin and Luca, Theorem 2(i)][F]. Summing the absolute errors with weight $\log p$ on dyads and using $\sum_{p\le x}\log p=x+O(x/\log x)$ proves the assertion about the sum; see [Fiori, Kadiri and Swidinsky, p. 1][T] for more than the needed prime number theorem error.

Define $F$ completely additively by $F(2)=1$ and $F(p)=F(p-1)$ for odd primes. Then $F(n)-F(\varphi(n))={\bf1}_{2\mid n}$, and $I(n)=F(n)+{\bf1}_{n>1,\ n\ {\rm odd}}$. The inequalities

```math
(\log n)/\log 3\le F(n)\le(\log n)/\log 2
```

follow by induction and additivity: the factor 2 in $p-1$ supplies the slack $\log(3/2)\ge\log(p/(p-1))$ for the lower bound in units of $\log 3$. For $f(p)=F(p)/\log p$ the defect is bounded by $(1-P1)/\log 2$ in absolute value. Thus (16) applies, giving the second prime estimate and the claimed range of $\alpha$. Finally

```math
\sum_{n\le x}|F(n)-\alpha\log n|
          \le x\sum_{p\le x}\frac{|F(p)-\alpha\log p|}{p-1}
          \ll x(\log x)^{1-\delta/k}
```

by the dyadic first moment just proved. Multiply the absolute errors by their trivial maximum $O(\log x)$, and restore the odd correction. This proves (3), with $\eta=\delta/k$.

[F]: https://arxiv.org/pdf/0904.0473#page=3
[P]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L20-L75
[B]: https://aixiv.online/abs/2612.03111
[M]: https://arxiv.org/pdf/math/0504289#page=4
[T]: https://arxiv.org/pdf/2206.12557#page=1
