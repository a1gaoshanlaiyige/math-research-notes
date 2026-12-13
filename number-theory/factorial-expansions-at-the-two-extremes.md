# Factorial expansions at the two extremes
## Powers, a logarithm and a conjugate pair from counting primitive weird numbers

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　上一稿定位了两个极端相位。现在把整数上限按八倍分块，考察每块里真正达到的最大值和最小值，不把跳点强行取作极值。两数都有任意阶倒对数展开，但级数的收敛半径都是零。提取主阶乘后再往下看，两端先后出现同样位置的极点与对数分支，只有上端多出一对复极点。这对极点来自八进制展开中 $1/3$ 与 $2/3$ 的交替。全文只数指定余数带中的两奇素原始怪数。

### 1. Block extrema

Let $W(N)$ count primitive weird numbers of the form
$$
 n=2^kpq\le N,\quad k\ge1,\quad p<q\text{ odd primes},\qquad
 M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta,\quad M=2^{k+1}-1.
$$
Here primitive weird means that the proper divisors sum to more than n but no subset sums to n, and no proper divisor is itself weird. As in [A dense staircase][S], fix $2/3-\eta<\alpha<\beta<32/45$ with $\eta$ as there, and write $d_0=\beta-\alpha$. Consider the upper and lower extrema $V_J^+,V_J^-$, respectively, of
$$
             V_N=\frac{(\log N)W(N)}{d_0N^{1/3}},\qquad
                     N\in[8^J,8^{J+1})\cap\mathbb Z.
$$
It is essential that the count is cumulative up to N. All logs except those with an indicated base are natural. Put $D=\log 2$, $L=JD$,
$$
         x=2N/8^J\in[2,16),\qquad s(x)=\tfrac13\log(x/2).
$$

For each of the two signs use the following x and endpoint convention throughout the formulas defining its coefficients:
$$
       x_-=4\quad\text{strict }(<),\qquad
       x_+=16/3\quad\text{inclusive }(\le).
$$
For a variable x write the convention as $\triangleleft$. For positive integer i put
$$
 \begin{gathered}
  \lambda_i=i+2+1/i,\qquad w_1=1/2,\qquad w_i=2/(i(i+1))\quad(i\ge2),\\
  A_i=\log(1+1/i),\qquad B_i=\log(i+1),\\
  R_{ih}(u)=
     \frac{1-hDu}{(1+(A_i-hD)u)(1+(B_i-hD)u)},\\
  a_n(x)=\frac32 e^{-s(x)}
     \sum_{h\ge0}2^{-h}\sum_{\lambda_i\,\triangleleft\, 8^h x}
                  w_i [u^n]R_{ih}(u).                               \tag{1}
 \end{gathered}
$$
These sums converge absolutely. Use $a_n^\pm=a_n(x_\pm)$ and $s_\pm=s(x_\pm)$.

**Theorem 1.** For every fixed positive integer K, as $J\to\infty$,
$$
     V_J^\pm=(1+s_\pm/L)\sum_{n=0}^{K-1}\frac{a_n^\pm}{L^n}
                                     +O_K(L^{-K}).                    \tag{2}
$$
The implied constants may depend on the fixed band. No uniformity for growing K is claimed. In particular $a_0^\pm=v_\pm$ of [The two extreme phases][E].

**Theorem 2.** For $x=x_\pm,\ s=s_\pm$, define
$$
 H_i(z)=
  \begin{cases}
   (B_i e^{-B_i z}-A_i e^{-A_i z})/(B_i-A_i),&i\ge2,\\
   e^{-Dz}(1-Dz),&i=1.
  \end{cases}
$$
For any $2<r<7/2$,
$$
 \begin{split}
 \frac{a_n^\pm}{n!}
    &=\frac{3e^{-s}}{2D}\sum_{i\ge1}w_i H_i(1)
             +\frac{3e^{-s}x}{4D}(-1/2)^n+O_r(r^{-n}).               \tag{3}
 \end{split}
$$
Both displayed amplitudes are positive. The ordinary formal series in (2) diverge at every nonzero argument; they are eventually of one sign, not alternating. The factorial terms with base $-1/2$ dominate in the difference $e^{s_+}a_n^+-e^{s_-}a_n^-$.

In §5 we describe the next singularities after removing the geometric summation factor from the exponential generating functions: at $-7/2$ a pole and a logarithm for each endpoint, and at $-7/2\pm i\pi/(2D)$ a pair of simple poles for the upper endpoint alone. The arithmetic input is [S, (5)][S] with its arbitrary fixed log saving. We will not need stronger error terms for primes.

### 2. From shells to a completed graph, at any fixed precision

For fixed K set
$$
              P_K(x,L)=(1+s(x)/L)\sum_{n<K}a_n(x)L^{-n}.
$$
At any step point allow the entire interval between the strict and inclusive definitions of $P_K$. Elsewhere they agree. For (1) to make sense on a slightly larger neighborhood we can work on $[1.9,16.1]$; no negative h belongs to either phase sum there. For all large J we claim:

* For every N in this block there is a $y=x+O(2^{-J/10})$ and a completed value at y such that
$$
                             V_N=P_K(y,L)+O_K(L^{-K}).                \tag{4}
$$
* Both prescribed endpoint values $P_K(x_\pm,L)$ are realized up to this error by some integer N in the block.

Here and below a completed value in a formula means a **single** convex interpolation applied to every order simultaneously.

To prove this, write $M=2^{J-h}-1$ so $h\le J-2$. Since $p>M$ and $n>M^3/2$, only $h\ge-1$ can occur for large J. The first discarded tail, $h>H=\lceil (K+5)\log_2 L\rceil$, is negligible by [S, (10)][S], even after summation and normalization. Indeed for $h\le J/2$ the bound in $V_N$ is $O(2^{-h})$, and the remaining portion is exponentially small.

On the retained layers use the shell formula [S, (5)][S], splitting the band into $O(L)$ dyadic shells and shortening the last. As in its proof restrict to
$$
                               i\le I=L^{K+6}.
$$
The discarded integer side costs $O_K(L^{-K})$ after all normalizations: the exceptional zero-quotient count is $O(U\log M)$ per shell of scale U, and the other counts are $O(M/i^2)$ each. Equivalently one can use the bounded branch tests in [S, (5)][S] for the tail and divide by the lower log weights. The surviving primes are within $O(U)$ of $(1+1/i)M,(i+1)M$, respectively. Thus to remove their log weights one can use the exact constant
$$
           \frac{1}{(\log M+A_i)(\log M+B_i)}
$$
with relative error bounded by a negative power of M. This step is the reason for going back to [S, (5)][S] rather than using just [S, (8)][S].

For an entire branch in one layer without cutoff, the two-dimensional triangle in that formula has area $1/2$, and the radial integral is $d_0\log M$. Including the one or two allowable signs and multiplying by the normalization of $V_N$, its main term is
$$
 \begin{split}
   &\frac{\log N}{N^{1/3}}
          \frac{w_i M\log M}{2(\log M+A_i)(\log M+B_i)}\\
   &\hspace{15mm}=
     \frac32 e^{-s(x)} 2^{-h}w_i(1+s(x)/L)\,R_{ih}(1/L)
                       +O_K(2^{-J/2}).
 \end{split}                                                         \tag{5}
$$
We used $\log N=3(L+s(x))$ and may replace M by $2^{J-h}$ at exponentially small cost. With cutoff the main term is multiplied by a fraction in $[0,1]$ obtained from the shell integrals. The summed normalized error with cutoff is $O_K(L^{-K})$ by using, for example, saving exponent $3K+30$ in [S, (5)][S]. No error is introduced by treating the fractional branch as a whole after summing the shells.

On the x axis the transition occurs within $O(2^{-J/5})$ of $8^{-h}\lambda_i$. In fact the centre in N is $2^{J-h-1}(\lambda_i M^2+(i+1)M)$, and the transition width in N is bounded by a constant times
$$
              2^{J-h}\max(M^{1+\beta},M^{2\beta},M^{2-\alpha})
$$
by [S, (4)][S]. Polylogarithmic factors are harmless. In particular the negative h term never enters. All these centres in x with $0\le h\le H,\ i\le I$ are distinct by [S, §4][S], and their rational denominators are at most $I8^H$, a fixed power of L. Thus at most one centre can be within twice the transition bound. Move x to that centre if necessary, using the actual main-term fraction there. Smooth factors outside the phase indicators change by an exponentially small amount. This is not an assertion that all partial layers may be rounded independently in a dense set of phases.

On the retained range expand (5) in $1/L$: the remainder in R is
$$
                    O_K\big(L^{-K}(1+h+\log(i+1))^K\big).
$$
Its weighted double sum is $O_K(L^{-K})$. Extending each coefficient to the full sums in (1) costs $O_K(L^{-K})$ since the weights are $2^{-h}w_i$ and the n-th Taylor coefficient is $O_n((1+h+\log(i+1))^n)$. This proves (4). Finally take x within $O(8^{-J})$ of $x_--2^{-J/8}$ or $x_++2^{-J/8}$ by rounding N. Both are inside the block and beyond the transition widths. Every retained branch then has exactly the specified endpoint choice, proving the second claim.

### 3. Why the extrema keep their positions

The leading term $a_0$ is f in [E, (1)][E], by the reciprocal sum formula there. Its completed graph is compact on any positive compact interval: both one-sided limits exist, and all nearby vertical intervals on a given side shrink towards the corresponding limit. On $[1.9,16.1]$ the unique extremes are still $x_-,x_+$ on their prescribed sides by multiplicative periodicity of the leading term. Thus away from fixed small neighborhoods of those points the relevant gaps have a positive lower bound. This also holds on the wrong side close to each point, by its nonzero jump.

At either endpoint, for every fixed n, $a_n$ differs from its chosen limit by $O_n(\delta)$ on the correct side at distance $\delta>0$, including all intermediate values at the shifted point. Indeed in (1), besides the smooth factor, only steps with $8^h\gg1/\delta$ occur between the two values, by the one-sided spacing used for [E, (7)][E]. At scale h there are $O(1+8^h\delta)$ steps, each of size $O_n((1+h)^n8^{-7h/3})$. This even gives $O_n(\delta^{7/3}(1+|\log\delta|)^n)$ for the step contribution. On the other hand $a_0$ leaves its endpoint by at least a constant times $\delta$, by [E, §2][E]. All other terms of $P_K$ together change by $O_K(\delta/L)$. At the endpoint itself the jump retains its direction for large L. Thus for any fixed K and large enough L the completed values of $P_K$ have their extrema at exactly these same endpoints. Combining the two claims of §2 proves Theorem 1.

A consequence, stronger than convergence of the extremizing phases, is that if an integer N attains the minimum (respectively maximum) in its block then
$$
                   |2N/8^J-x_\pm|\ll_A L^{-A}
                        \qquad\text{for every fixed }A>0.            \tag{6}
$$
Indeed apply (4) for sufficiently large fixed K and use the linear departure just proved, including the exponentially small phase displacement in (4). We do not assert that the rational centre itself attains an extremum.

### 4. Two factorial scales

From now on fix one sign and put $x=x_\pm,\ s=s_\pm$. Use the convention assigned to it in §1. Write
$$
 \begin{split}
 h_i&=\min\{h\ge0:\lambda_i\,\triangleleft\,8^h x\},\\
 \mathcal A(z)&=\sum_{n\ge0}a_n^\pm z^n/n!,\\
 \mathcal H(z)&=\sum_{i\ge1}w_i H_i(z)2^{h_i(z-1)} .
 \end{split}
$$
We have near zero
$$
              \mathcal A(z)=\frac32 e^{-s}
                               \frac{\mathcal H(z)}{1-2^{z-1}}.       \tag{7}
$$
In fact partial fractions in (1) give the exponential generating function $e^{hDz}H_i(z)$ for R's Taylor coefficients; the repeated pole at $i=1$ gives the special case in §1. Absolute convergence in a neighborhood of zero allows summation starting at $h_i$ for each i.

The numerator series is normally convergent on $-2<\Re z<7$: indeed
$$
  h_i=\log_8 i+O(1),\qquad H_i(z)=O(i^{-\Re z}+i^{-1})
$$
uniformly on compact subsets. At $z=1$ the simple pole gives the first amplitude in (3), since $H_i(1)>0$ for every i. For $i>1$ this positivity says $\log(i+1)>i\log(1+1/i)$, which follows from $i\log(1+1/i)<1<\log(i+1)$.

To see the next pole, group $\mathcal H$ by h. Put $Y_h=8^h x$ and let $J_h$ be the largest included i by this level, zero if none. Then
$$
       \mathcal H(z)=\sum_{h\ge0}2^{h(z-1)}
                        \sum_{J_{h-1}<i\le J_h} w_i H_i(z),
                      \qquad J_{-1}=0.
$$
For sufficiently large h, $J_h=Y_h+O(1)$. For $i\ge2$ one has the exact identity
$$
 H_i(z)=(i+1)^{-z}
     +\frac{\log(1+1/i)}{\log i}
                \left((i+1)^{-z}-(1+1/i)^{-z}\right).
$$
Therefore the inner sum for large h is
$$
 \begin{split}
 C_0(z)8^{-h(1+z)}
       +O\big(8^{-h(2+\Re z)}+8^{-2h}\big),\qquad
 C_0(z)=2x^{-1-z}\frac{8^{1+z}-1}{1+z}.                             \tag{8}
 \end{split}
$$
Indeed the first term integrates $2t^{-2-z}$ from $Y_{h-1}$ to $Y_h$; endpoint shifts and the sum-integral error cost at most the displayed error. All estimates of analytic terms are uniform on compact sets; apparent removable singularities are filled in.

After multiplication by $2^{h(z-1)}$ the main term in (8) sums with ratio $2^{-2(z+2)}$. The remainders converge normally on $-7/2<\Re z<7$. In $|z|<7/2$, the only pole of $\mathcal H$ is at $-2$, of residue $C_0(-2)/(2D)=7x/(8D)$. Thus (7) has principal part
$$
                      \frac{3 e^{-s}x}{4D}\frac1{1+z/2}
$$
there. Together with the pole at 1 these are all poles in this disk. Cauchy's estimate after subtraction proves (3) and Theorem 2.

### 5. Where the endpoints first differ in type

For clarity we describe a further continuation of the **numerator** in (7), not an ordinary generating function in the inverse log. Define
$$
 \begin{gathered}
 z_0=-7/2,\qquad z_\pm^*=-7/2\pm\mathrm i\pi/(2D),\\
 J_h=Y_h-\Delta_h,\qquad \Delta_h=\bar\Delta+(-1)^h d,\qquad
 (\bar\Delta,d)=
  \begin{cases}
     (3,0),&x=4\ \text{strict},\\
     (5/2,-1/6),&x=16/3\ \text{inclusive}.
  \end{cases}
 \end{gathered}                                                      \tag{9}
$$
The formulas for $J_h$ apply for all sufficiently large h by [E, §3][E]. Write
$$
 \begin{split}
 C_1(z)&=2 x^{-2-z}\frac{8^{2+z}-1}{2+z},\\
 P(z)&=-(1+z)C_1(z)
         +2x^{-2-z}(1/2-\bar\Delta)(1-8^{2+z}),\\
 Q(z)&=-2d x^{-2-z}(1+8^{2+z}).
 \end{split}                                                        \tag{10}
$$

**Theorem 3.** Subtract the following expression from the germ $\mathcal H(z)$:
$$
 \frac{7x}{8D(z+2)}
  +\frac{P(z_0)}{2D(z-z_0)}
  -\frac{C_1((z+2z_0)/3)}{3D}\log(1-z/z_0)
  +\sum_{\zeta=z_\pm^*}\frac{Q(\zeta)}{2D(z-\zeta)} .                 \tag{11}
$$
The remaining germ extends holomorphically to $|z|<9/2$. The first three displayed contributions are nonzero for both signs. The last pair vanishes at the lower endpoint and is genuine at the upper.

**Proof.** Put $\sigma=\Re z$. A further expansion gives
$$
 w_i H_i(z)=2 i^{-2-z}-2(1+z)i^{-3-z}
       +\frac{2 i^{-3-z}}{\log i}
       +O\big(i^{-4-\sigma}+i^{-3}\big)\qquad(i\ge2).
$$
In the large h inner sum of §4 replace the first term by its integral over $[Y_{h-1},Y_h]$ with endpoint correction
$$
      2(1/2-\Delta_h)Y_h^{-2-z}
               -2(1/2-\Delta_{h-1})Y_{h-1}^{-2-z}.
$$
This is the trapezoidal formula at integer endpoints followed by a bounded shift. Its error is $O(8^{-h(3+\sigma)})$ by bounding the second derivative in the unit intervals and the first derivative during the endpoint shifts. For the second term use just the integral. For the third use
$$
      \frac{1}{\log i}=\int_0^1 i^{-t}\,dt+\frac{i^{-1}}{\log i}
$$
and the same integral replacement, uniformly for $0\le t\le1$. Thus in addition to the main term of (8) the inner sum now has terms
$$
    (P(z)+(-1)^h Q(z))8^{-h(2+z)}
            +\int_0^1 C_1(z+t)8^{-h(2+z+t)}\,dt,                    \tag{12}
$$
with error $O(8^{-h(3+\sigma)}+8^{-2h})$. The error series, after multiplication by the original weights $2^{h(z-1)}$, is holomorphic throughout the desired disk.

Up to entire functions from finitely many layers the first terms of (12) give
$$
                  \frac{P(z)}{1-2^{-2(z-z_0)}}+
                  \frac{Q(z)}{1+2^{-2(z-z_0)}} .
$$
Their only possible singularities in the disk are as in (11), since the imaginary spacing within each family is $\pi/D$. The nonreal poles of the earlier (8) have modulus at least $\sqrt{4+\pi^2/D^2}>9/2$. For the integral in (12) we must continue
$$
   \int_0^1 \frac{C_1(z+t)}{1-2^{-2(z-z_0)-3t}}\,dt
     =\frac23\int_z^{z+3/2}\frac{C_1((z+2w)/3)}{1-2^{-2(w-z_0)}}\,dw .
$$
The coefficient of t in the exponent is $-3$, since t affects the factor $8^{-ht}$ but not $2^{h(z-1)}$. The change of variable is $w=z+3t/2$. For fixed z the right integrand, including $2/3$, minus $C_1((z+2z_0)/3)/(3D(w-z_0))$ is holomorphic whenever $|\Im w|<9/2$, since $\pi/D>9/2$. The difference is jointly holomorphic in z and w there by removal of the pole. Integrate the subtracted pole explicitly. The other endpoint $z=z_0-3/2=-5$ is outside the disk, leaving the logarithmic germ with the **variable** amplitude in (11).

Finally
$$
     P(z_0)=x^{3/2}(1-8^{-3/2})(13/3-2\bar\Delta)\ne0,\qquad
     C_1(z_0)>0 .
$$
At a proposed nonreal pole $|8^{2+\zeta}|=8^{-3/2}$, so Q vanishes there precisely when $d=0$. This proves Theorem 3. $\square$

In particular, putting $B(z)=C_1((z+2z_0)/3)/(3D)=\sum_{j\ge0}b_jz^j$, the logarithmic term contributes to the n-th coefficient of $\mathcal H$ exactly
$$
                   z_0^{-n}\sum_{j<n}\frac{b_j z_0^j}{n-j}
                 = z_0^{-n}\left(\frac{C_1(z_0)}{3Dn}+O(n^{-2})\right).
$$
Here B is entire, so one can split the sum at $n/2$ and bound the upper tail geometrically to obtain the estimate. After subtracting the two real poles and this **entire convolution**, not just its leading asymptotic, the coefficients have an oscillatory pair only at the maximum, with the rest bounded by $O_r(r^{-n})$ for every fixed $|z_+^*|<r<9/2$. This distinction is about coefficients of an asymptotic expansion. We have not used the formal series to extrapolate a prime-counting error beyond every fixed log power.

[S]: a-dense-staircase-for-primitive-weird-pairs.md
[E]: the-two-extreme-phases-of-primitive-weird-pairs.md
