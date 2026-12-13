# One large-prime band for every fixed pair
## Short multiplicative averages, a variational bound and a certified gain

> **导读**　只在一段大素数上采用相关删类，其余素数仍独立处理。对任意固定正偶数间距，所得 BFT 模型最大空隙常数严格超过平均预测的 1.00865 倍，文末附整数量化证书。这不是关于真实素数对的断言。本文为研究稿，未经同行评议。

### 1. A one-dimensional variational bound

Fix a positive even integer h. Write $A=\{0,h\}$, $\nu(p)=|A\bmod p|$,

```math
V_A(w)=\prod_{p\le w}(1-\nu(p)/p),\qquad
   \mathfrak S(A)=\prod_p\frac{1-\nu(p)/p}{(1-1/p)^2}.
```

Delete one residue class at each prime through w. Let $W(A;y,w)$ be the minimum possible number of $i\in[0,y]\cap\mathbb Z$ for which both i and $i+h$ escape all deletions. Uniform independent deletions give expected count $(y+1)V_A(w)$ for y integral.

Let $0<a<1$, let $\rho:[a,1]\to[0,1]$ be Riemann integrable, and put

```math
\begin{split}
 b&=\int_a^1\rho(v)\,\frac{dv}{v},\\
 F_\rho(u)&=\sum_{j\ge0}\frac{(-1)^j}{j!}
       \int_{\substack{a\le v_i\le 1\\ v_1+\cdots+v_j\le u}}
                      \prod_{i=1}^j\frac{\rho(v_i)\,dv_i}{v_i}
                            \qquad(u\ge0).
 \end{split}                                                        \tag{1}
```

The empty term is one, and the sum is finite. We set $\rho=0$ outside the given interval.

**Theorem 1.** If $y,w\to\infty$ with $\limsup \log y/\log w\le u$ for some fixed $u>0$, then

```math
\limsup\frac{W(A;y,w)}{(y+1)V_A(w)}
                         \ \le\ \big(e^b F_\rho(u)\big)^2 .          \tag{2}
```

Bounds of this kind **multiply** for finitely many profiles with disjoint supports, each using its own admissible u. Shared endpoints can be assigned arbitrarily to one of the profiles.

Take now $w=(y/\log y)^{1/3},\ u=3$, and use simply $\rho=1$ on $[1/2,1]$. With $G_A(x)$ the largest empty interval length up to x for starts of A in the [Banks–Ford–Tao random set][B], almost surely

```math
\liminf_{x\to\infty}\frac{G_A(x)}{(\log x)^3}
             \ \ge\ \frac{1}{4F_\rho(3)^2\mathfrak S(A)}
             \ >\ \frac{1.00865}{\mathfrak S(A)}.                   \tag{3}
```

Use [Twin gaps, Theorem 2][T] for the model and the transfer from (2); the same factor applies with $1-\alpha$ added multiplicatively for the $x^{\alpha+o(1)}$-th largest complete gap, $0\le\alpha<1$. This strengthens the numerical bounds from [the elementary moment method][E] and [the full affine method for twins][D]. It makes no assertion about the actual primes and no claim of optimality or priority.

The point is to leave all small primes to independent random deletions. What remains is a positive-scale bounded multiplicative-function problem, not a sparse almost-prime estimate. We can consequently take the affine step very short, tending to infinity as slowly as desired, and we can handle every fixed spacing h.

### 2. The scalar mean and long twists

Suppose $\log X/\log w\to u>0$. Define the multiplicative function

```math
f(n)=\prod_{p\mid n}(1-\rho(\log p/\log w)).
```

All statements below hold with any fixed positive rescaling of X. We shall use, for fixed modulus q and character $\chi\bmod q$,

```math
\begin{split}
 \frac1X\sum_{X<n\le 2X}f(n)\chi_0(n)
                  &\ \longrightarrow\ F_\rho(u)\varphi(q)/q,\\
 \sup_{|t|\le X^C}\left|\frac1X\sum_{X<n\le2X} f(n)\chi(n)n^{it}\right|
                  &\ \longrightarrow\ 0
                          \qquad (\chi\ne\chi_0,\ C>0\text{ fixed}).
 \end{split}                                                        \tag{4}
```

Here $\chi_0$ is the principal character, including $q=1$.

Expand f over squarefree divisors d, with signs and prime weights $\rho$. Only primes in $[w^a,w]$ occur; d has a bounded number of prime factors when $d\le 2X$. The sum of reciprocal d in each fixed length is bounded. More precisely [Mertens' theorem][M] gives weak convergence of the measures

```math
\sum_{w^a\le p\le w}p^{-1}\delta_{\log p/\log w}
                         \ \longrightarrow\ dv/v\quad\text{on }[a,1].
```

For j factors, repeated primes have negligible mass, and a product cutoff $d\le X^{1-\delta}$ with fixed $0<\delta<1/2$ becomes the simplex in (1) at $(1-\delta)u$. The boundary has measure zero, and Riemann integrability suffices for these weighted limits. In particular the contribution from $X^{1-\delta}<d\le2X$ to either average in (4) is $O_{a,u}(\delta)+o(1)$ in absolute value, by the bound $2X/d$ for the number of multiples and the bounded density of every nonempty convolution.

For the remaining d, set $m=n/d,\ M=X/d\ge X^\delta$. The coprimality count in $M<m\le2M$ is $(\varphi(q)/q)M+O_q(1)$. This proves the first assertion by letting $\delta\downarrow0$. In the second assertion the corresponding sum of $\chi(m)m^{it}$ is $o(M)$ uniformly. Indeed bounded t is handled by partial summation and periodicity. Along any sequence with $|t|\to\infty$, split into progressions modulo q and use the derivative test of any fixed integer order $r>\max(2,C/\delta)$: the r-th derivative of the phase $t\log(qv+c)/(2\pi)$ has absolute size comparable to $\lambda=|t|M^{-r}$, where $\lambda\to0$ and $M^r\lambda\to\infty$. This proves (4).

For completeness, here is the qualitative derivative test used above. For order two, where the second derivative has absolute size comparable to $\lambda$, partition according to distance of the first derivative from integers. Regions of distance below $\sqrt\lambda$ contain in total $O((M\lambda+1)(1+\lambda^{-1/2}))$ integers, by monotonicity and the lower derivative bound. On each remaining region the first derivative bound $O(\lambda^{-1/2})$ for the exponential sum follows by telescoping with $1/(e(\theta)-1)$ on the monotone sequence of consecutive phase differences $\theta$, where $e(t)=e^{2\pi it}$. This costs $o(M)$ overall. For higher r choose an integer J with

```math
1+1/(\lambda M^{r-1})=o(J),\qquad
                      J=o(\min(M,1/\lambda)).
```

Such a choice is possible by the two limits. For any fixed $c>0$ the difference phases of shifts $cJ\le j\le J$ have derivative of order $r-1$ of absolute size comparable to $j\lambda$, so induction applies uniformly. The square of the normalized original sum is $O(1/J+c)+o(1)$ by averaging the J shifts and applying Cauchy–Schwarz, using a trivial bound on shifts below $cJ$. Let $c\downarrow0$.

### 3. Local means on a fixed progression

For each fixed positive integer h, each residue r modulo h, and any integral $H\to\infty,\ H\le X^{1/3}$, we have

```math
\frac1X\sum_{X\le x\le 2X}
       \left|\frac1H\sum_{\substack{x<n\le x+H\\n\equiv r\bmod h}} f(n)
                              -\frac{F_\rho(u)}h\right|^2=o(1).     \tag{5}
```

Here x runs over integers. Set $g=(r,h), q=h/g$. Write $n=gm$; for X large $f(gm)=f(m)$ exactly. Thus it suffices by characters to average $f\chi$ on intervals of length $H/g$ at scale $X/g$, with $\chi\bmod q$. Rounding the endpoints costs $O_h(1/H)$, and each rounded start occurs at most g times.

Apply [Matomäki–Radziwiłł, Multiplicative functions in short intervals II, Theorem 1.7, (11)][MR] on this scale. The theorem is uniform for 1-bounded multiplicative functions, with the interval length between 2 and the square root of the scale. For a real-valued function it permits the main term to be the ordinary long average. For a complex function the main term is a normalized integral of $v^{it_*}$ times the long average twisted by $m^{-it_*}$, with $|t_*|$ at most the scale. In particular the first line of (4) handles $f\chi_0$, and the second line handles every nonprincipal character. For any small fixed error tolerance their exceptional fraction tends to zero; letting the tolerance decrease and using boundedness gives the mean squares. After division by $g\varphi(q)$ the principal term is $F_\rho(u)/h$, which proves (5). This argument avoids a density estimate for zeros in progressions.

### 4. Choosing the classes

Let $D=\lceil\log w\rceil$ and $X=\max(w^u,y)D^3$. Then
$\log X/\log w\to u$ and $yD=o(X)$. Sample $1\le d<D$ with probability proportional to $K(d)=1-d/D$; the normalizer is $(D-1)/2$. Independently choose an integer m uniformly in $(X,2X]$.

For primes in the band, with probability $\rho_p=\rho(\log p/\log w)$ delete $-m/d\bmod p$, and otherwise delete a uniform class. The choices of which rule to use and the uniform classes are independent across primes. This is well-defined since the band begins above $hD$. Use uniform independent classes at all remaining primes.

At start i write $n=m+id$. Conditional on d and m the contribution of a band prime p to the survival probability is

```math
\begin{split}
   &\rho_p 1_{p\nmid n(n+hd)}+(1-\rho_p)(1-2/p)\\
   &\qquad=c_p\,(1-\rho_p/c_p)^{1_{p\mid n}}\,
                  (1-\rho_p/c_p)^{1_{p\mid n+hd}},\qquad
              c_p=1-2(1-\rho_p)/p .
 \end{split}
```

A site not divisible by p contributes one to the product after $c_p$, including when $\rho_p=1$. The identity uses $p\nmid hd$. Dividing by the baseline $1-2/p$ at each band prime, the product is

```math
(e^{2b}+o(1)) f(n)f(n+hd)+o(1).                 \tag{6}
```

Indeed $\prod c_p/(1-2/p)\to e^{2b}$ by Mertens' theorem. Each argument is $O(X)$ and has only a bounded number of band primes as factors, so replacing $\rho_p/c_p$ by $\rho_p$ in those factors costs $o(1)$ absolutely. The errors are uniform in all three integers.

Write $H=hD$. With x integral, for each i,

```math
\begin{split}
 &\sum_{1\le d<D} K(d)
       \sum_{X<m\le2X} f(m+id)f(m+(i+h)d)\\
 &\quad\le\frac1{2H}
       \sum_{X-H\le x\le 2X+yD+1}
        \sum_{r\bmod h}
       \left(\sum_{\substack{x<n\le x+H\\n\equiv r\bmod h}} f(n)\right)^2\\
 &\quad\le\frac{XD}{2}\big(F_\rho(u)^2+o(1)\big).                    \tag{7}
 \end{split}
```

The pair of distance hd occurs twice in each of $H-hd$ windows in the appropriate class, and the rest contributes nonnegatively. The second inequality follows from (5), using the trivial bound on the $o(X)$ extra windows. Dividing by the normalizers gives at most $F_\rho(u)^2+o(1)$ for the average of $f(n)f(n+hd)$. Thus (6) proves the desired bound uniformly at every start. For a finite collection of disjoint bands of activity use independent pairs $(d,m)$ for the profiles. The estimate still multiplies at each start before summation. The uniform expectation bound and the inequality between minimum and average prove (2).

### 5. Numerical certificate for (3)

For the half-band $b=\log 2$ the first three nonempty simplices are full, and the sixth and later have zero volume. Thus, writing $I_j$ for the j-th integral with its factorial divisor,

```math
F_\rho(3)=1-b+b^2/2-b^3/6+I_4-I_5 .
```

To bound $I_4$ from above and $I_5$ from below take $M=100000$ equal grid units per unit length. Integrate on the cells in $[1/2,1]$, using left endpoints for the upper sum and right endpoints for the lower. Both the integrand and simplex indicator are nonincreasing in each variable. For either choice take integers

```math
l=M/2+t,\qquad r=M-1+t,\qquad t=0\ \text{or}\ 1.
```

For the j-fold sum over grid indices in $[l,r]$ with total at most n let $U_j(n)$ be the total reciprocal-product weight divided by $j!$. Use $U_0(n)=1_{n\ge0}$, with all values zero at negative n. Then

```math
U_j(n)-U_j(n-1)
        =\frac{U_{j-1}(n-l)-U_{j-1}(n-r-1)}n,\qquad n\ge1.            \tag{8}
```

Indeed on the exact-sum layer multiply by n and distribute this factor over the j coordinates. The factors M from taking reciprocals have already canceled the cell widths.

Here is a reproducible integer check of $P U_4(3M)$ for $t=0$ and $P U_5(3M)$ for $t=1$, where $P=10^{18}$. Each increment is rounded down. The maximum absolute error $E_j$ in the scaled entries satisfies $E_0=0,\ E_j\le 3M+4E_{j-1}$ since $\sum_{n=l}^{3M}1/n<2$. Thus $E_j<10^9$ for $j\le5$.

```javascript
const M=100000, P=10n**18n;
function simplex(k,t) {
  let f=Array(3*M+1).fill(P), l=M/2+t, r=M-1+t;
  for(let j=1;j<=k;j++){
    const g=Array(3*M+1).fill(0n);
    for(let n=j*l;n<=3*M;n++) {
      const delta=f[n-l]-(n>r?f[n-r-1]:0n);
      g[n]=g[n-1]+delta/BigInt(n);
    }
    f=g;
  }
  return f[3*M].toString();
}
console.log(simplex(4,0),simplex(5,1));
// 6309211822813557 33464014032549
```

For $b$ use the lower bound $2\sum_{j=0}^{19}(1/3)^{2j+1}/(2j+1)$; the cubic is decreasing. Adding $10^9$ to the first integer and subtracting it from the second before dividing by P gives

```math
F_\rho(3)<0.497851,\qquad
                     4(0.497851)^2(1.00865)<1.
```

The scalar mean in (4) is nonnegative, and here positive even by the union bound $1-b>0$. This proves (3). $\square$

### 6. A test for other profiles

One need not search only among upper intervals. For any bounded perturbation $\eta$ supported on $[a,1]$, with $\rho+t\eta$ admissible for small positive t, the directional derivative of the **unsquared** bound is

```math
\left.\frac{d}{dt}\right|_{t=0+}
           e^{\int(\rho+t\eta)(v)\,dv/v} F_{\rho+t\eta}(u)
         =e^b\int_a^1 \eta(v)
                  \big(F_\rho(u)-F_\rho(u-v)\big)\frac{dv}{v},
```

where $F_\rho(v)=0$ for negative v. This follows by choosing the distinguished factor in each term of the finite expansion (1). In particular a local minimum under such perturbations must have $\rho=1$ almost everywhere where $F_\rho(u-v)>F_\rho(u)$ and $\rho=0$ almost everywhere where the opposite strict inequality holds. Use multiplicative perturbations of $1-\rho$ or $\rho$ on subintervals of the indicated regions, which are open apart from a possible single endpoint. We have not assumed that the half-band is optimal for this variational problem.

[B]: https://arxiv.org/pdf/1908.08613v3#page=8
[T]: twin-gaps-in-the-banks-ford-tao-model.md
[E]: the-averaging-constant-is-never-sharp-for-a-pattern-sieve.md
[D]: the-buchstab-dip-in-a-random-twin-gap.md
[MR]: https://arxiv.org/pdf/2007.04290#page=7
[M]: https://arxiv.org/pdf/math/0504289#page=4
