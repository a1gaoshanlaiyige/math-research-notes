# The two extreme phases of primitive weird pairs

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　只数已知余数幂带内的两奇素原始怪数。虽然累计计数的主项有稠密跳跃，最低处却唯一在第一支起跳前，最高处唯一在第三支起跳后。下文给出两个常数的有理区间证书。对数极限分布的两条尾部扣去各自的单一大跳，剩下的概率都恰为半径的 $7/3$ 次阶；除以这个幂仍会振荡。原因是小跳近似一串八进格点，但在二进有理相位的右侧，格点的微小偏移反而支配主项。

### 1. Results and normalization

In the notation of [A dense staircase][S], let $W(N)$ count the primitive weird integers
$$
  2^kpq\le N,\qquad k\ge1,\quad p<q\text{ odd primes},\qquad
  M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta,\quad M=2^{k+1}-1 .
$$
An integer is weird if its proper divisors have sum greater than the integer but no subset sums to it, and primitive weird if in addition none of its proper divisors is weird. Fix $2/3-\eta<\alpha<\beta<32/45$ with $\eta$ as in [S, §1][S]. Put
$$
         V_N=\frac{(\log N)W(N)}{(\beta-\alpha)N^{1/3}}.
$$
Here and below $\log$ is natural except when a base is shown.

Use a positive phase coordinate x, read modulo multiplication by 8:
$$
 \begin{gathered}
 x=2\cdot 8^t,\qquad t=\log_8 N\bmod 1,\qquad
 \lambda_i=i+2+1/i,\quad m_1=1,\quad m_i=2\ (i>1),\\
 w_i=\frac{m_i}{i(i+1)},\qquad
 f(x)=\frac32\sum_{i\ge1} w_i (2/\lambda_i)^{1/3}
                 2^{1-\{\log_8(x/\lambda_i)\}},\qquad
 G(x)=(x/2)^{1/3}f(x).                                               \tag{1}
 \end{gathered}
$$
Thus f is F from [S] divided by the band width. By the cutoff theorem there, at limiting phase x the possible limits of $V_N$ are precisely the completed value $[f(x-),f(x)]$, including for integer N. With logarithmic averaging the limiting law $\mu$ has density
$$
  \frac{1}{v\log 2}\sum_{i\ge1}1_{(f(\lambda_i-),f(\lambda_i))}(v).   \tag{2}
$$
This is our only number-theoretic input about the counts. All the assertions on (1) and (2) can be read independently of it.

**Extreme phases.** The exact lower and upper limits of $V_N$ are
$$
 \begin{split}
 v_-&=f(4-)\in(1.743642390434,1.743642390435),\\
 v_+&=f(16/3)\in(2.676138919421,2.676138919422).                     \tag{3}
 \end{split}
$$
The indicated phase and side are unique on the completed graph. Moreover $2^{1/3}v_-$ is irrational. We do not infer the irrationality of $v_-$ itself.

**Edge law.** For sufficiently small $r>0$,
$$
 \begin{split}
 E_-(r)&=\mu([v_-,v_-+r])-\log(1+r/v_-)/\log 2,\\
 E_+(r)&=\mu([v_+-r,v_+])+\log(1-r/v_+)/\log 2
 \end{split}
 \qquad\Longrightarrow\qquad
                E_-(r),E_+(r)\asymp r^{7/3}.                         \tag{4}
$$
Neither ratio to $r^{7/3}$ converges. Section 5 gives the limiting profiles at geometric scales. Here the count limit defining $\mu$ is taken **before** shrinking r.

Section 4 gives the local jump laws at every rational x. In particular at a dyadic rational the left and right powers are different, $7/3$ and $7/6$, even after removing the possible jump at the point itself. Section 6 computes the entire Hausdorff spectrum of the local mass exponent of $dG$.

### 2. A staircase of reciprocal integers

Let
$$
 \begin{split}
 J(y)&=\left\lfloor\frac{y-2+\sqrt{y(y-4)}}{2}\right\rfloor
                                      &&(y\ge4),\\
 B(y)&=\sum_{\lambda_i\le y}w_i
       =\frac32-\frac{2}{J(y)+1}       &&(y\ge4),\qquad B(y)=0\quad(y<4).
 \end{split}
$$
Summing the geometric series for each i gives
$$
      G(x)=3\sum_{i\ge1}w_i 2^{\lfloor\log_8(x/\lambda_i)\rfloor}
          =\frac32\sum_{h\in\mathbb Z}2^{-h} B(8^h x).                \tag{5}
$$
It is pure jump and $G(8x)=2G(x)$. Jumps coming from different i do not coincide even modulo scaling, by [S, §4][S] (equivalently compare the odd parts of the reduced numerator and denominator of $\lambda_i$).

For $4\le x<32$ the terms $h<0$ vanish. Set $T(x)=\sum_{h\ge1}2^{-h}B(8^h x)$. On the ith interval $[a,b)$, with $a=\lambda_i,\ b=\min(\lambda_{i+1},32)$, $1\le i\le29$, we have
$$
 \frac32(2/b)^{1/3}\left(3-\frac{2}{i+1}-\frac{2}{15(a-3/8)}\right)
 \ \le f(x)\le\
 \frac32(2/a)^{1/3}\left(3-\frac{2}{i+1}-\frac{2}{15 b}\right).       \tag{6}
$$
Indeed $y-3<J(y)+1<y$ for $y\ge32$, and $\sum_{h\ge1}16^{-h}=1/15$. The bounds include the one-sided values from within each interval.

Except for $i=29$ the lower bound exceeds $7/4$; except for $i=3$ the upper bound is below $53/20$. Exact arithmetic for these inequalities and (3) is given in §3. For the two remaining comparisons we need one-sided bounds all the way up to the putative extremes.

* On the last interval set $\delta=32-x$. For $h\ge1$ the last step below $32\cdot8^h$ is more than $9/10$ away from it. By spacing, the number of steps on the scaled interval from x to $32-$ is at most $3\cdot8^h\delta$. Each has size at most $2/(8^h x-3)^2$ in B. Hence
$$
                  T(32-)-T(x)\le\frac{6\delta}{15(x-3/8)^2}
                                      <\delta/2000 .
$$
By concavity $1-(x/32)^{1/3}\ge\delta/96$, and $B(x)+T(32-)>2$. This gives $f(x)-f(32-)\gg\delta$.
* On the third interval put $x_*=16/3$, $\delta=x-x_*$. For $h\ge1$, the fractional parts of $8^h x_*$ are $1/3,2/3$ in alternation. The next step is at least $1/3$ away. The same argument bounds the number of steps by $5\cdot8^h\delta$ and
$$
                 T(x)-T(x_*)\le\frac{10\delta}{15(x_*-3/8)^2}
                                   <0.028\delta .
$$
Here $(x/x_*)^{1/3}-1\ge\delta/(3b)$ and $B(x_*)+T(x_*)>2$, so $f(x_*)-f(x)\gg\delta$.

This proves uniqueness in (3), with a linear lower bound on departure, also for the other completed values at nearby points on these sides. In either calculation the summation for the T difference starts at $8^h\gg1/\delta$, so the same bounds with the shortened geometric tail give $O(\delta^{7/3})$. In particular at $x_-=32,\ x_+=16/3$ the two one-sided formulas, with $\epsilon_-=-1,\ \epsilon_+=1$, are
$$
  f(x_\pm+\epsilon_\pm\delta)
      =v_\pm(1+\epsilon_\pm\delta/x_\pm)^{-1/3}+O(\delta^{7/3})
                        \qquad(\delta\downarrow0).                   \tag{7}
$$
The whole vertical interval at the shifted point satisfies (7).

### 3. Arithmetic and certificate

The code below uses $N/D$ for a running rational unrelated to the cutoff. In (5) the integers $J(8^h\cdot 4-)+1$ for $h\ge1$ are $4\cdot8^h-2$, and $J(8^h x_*)+1=(16\cdot8^h-4-(h\bmod2))/3$ for $h\ge0$. The latter includes equality at $h=0$. Thus
$$
 \begin{split}
 G(4-)&=\frac32\left(\frac32-\sum_{h\ge1}\frac{2^{-h}}{2\cdot8^h-1}\right),\\
 G(x_*)&=\frac32\left(3-\sum_{j\ge0}4^{-j}
          \left(\frac{3/2}{4\cdot64^j-1}+\frac{3}{128\cdot64^j-5}\right)\right).
 \end{split}                                                        \tag{8}
$$
Truncating the subtracted series at $h=12$ before pairing even and odd h leaves a tail below $16^{-12}$ in the parentheses in either case. The following JavaScript with integer arithmetic verifies (6)'s numerical comparisons and (3), by cubing positive quantities.

```javascript
const check = flag => { if (!flag) throw Error("bound") }
for(let i=1n;i<=29n;i++){
  const u=i+1n, A=u*u, B=i===29n?32n*u:(u+1n)**2n
  // a=A/i and b=B/u.  L,R are the brackets, b/a the cube factors.
  const p=15n*(8n*A-3n*i), q=15n*B
  const L=(3n*u-2n)*p-16n*i*u, R=(3n*u-2n)*q-2n*u*u
  if(i!==29n) check(2n*u*(6n*L)**3n>B*(7n*u*p)**3n)
  if(i!==3n)  check(2n*i*(30n*R)**3n<A*(53n*u*q)**3n)
}
for(let lo of [true,false]){
  const a=lo?4n:16n,b=lo?1n:3n
  let N=lo?3n:6n,D=2n
  for(let h=lo?1n:0n;h<=12n;h++){
    const J=(a*8n**h-(lo?2n:4n+h%2n))/b
    const E=J*2n**h
    N=N*E-2n*D; D*=E
  }
  const v=lo?1743642390434n:2676138919421n
  const C=16n**12n, z=1500000000000n
  check(2n*b*(z*(N*C-D))**3n>a*(v*D*C)**3n)
  check(2n*b*(z*N)**3n<a*((v+1n)*D)**3n)
}
```

By [Zudilin, Theorem 1][Z], for integer $p>1$, positive rational $a,z$ with $a,z<1$,
$$
                       \ell_p(a,z)=a\sum_{h\ge1}\frac{z^h}{p^h-a}
$$
is irrational. The series subtracted in $G(4-)$ is $\ell_8(1/2,1/2)$, proving our claim about $2^{1/3}v_-$. More generally for positive rational x both $G(x)$ and $G(x-)$ are rational linear combinations of 1 and such values. Indeed the fractional parts $\{8^h x\}$ are eventually periodic. On a fixed residue class of this eventual period,
$$
                    J(8^h x)+1=8^h x-\sigma
$$
for all large h, where $\sigma=2$ for zero fractional part and $1+\{8^h x\}$ otherwise. This follows from $\lambda_i=i+2+1/i$. Splitting into progressions of period m, starting the tails sufficiently late, gives $p=8^m,\ z=2^{-m}$ with $a=\sigma/(8^{h_0}x)$ for a progression $h=h_0+jm,\ j\ge1$. If the reduced denominator of x divides $7\cdot2^j$ for some j, only one such progression is needed with nonzero coefficient; both G values are then irrational. We use no linear independence result for the two progressions in $G(x_*)$.

### 4. The two grids seen under magnification

Write $\nu=dG$; its individual atoms on the positive axis are
$$
           x_{hi}=8^{-h}(i+2+1/i),\qquad
           a_{hi}=\tfrac32\,2^{-h}w_i\qquad(h\in\mathbb Z,\ i\ge1).
$$
On a compact subinterval of $(0,\infty)$ only finitely many negative h occur. Uniformly as $h\to\infty$ within such an interval,
$$
             a_{hi}=(3/x_{hi}^2+o(1))\,8^{-7h/3}.                     \tag{9}
$$
All local limits below discard the atom at the base point x and use the open positive or negative half-line in the **displacement** coordinate. In fact the convergence of measures holds against bounded continuous functions of bounded support on either closed half-line, after this deletion, with no mass added at 0.

Take a rational $x>0$. Extend the eventual period of $\{8^h x\}$ backwards to a periodic sequence $(\tau_h)_{h\in\mathbb Z}$. If x is not dyadic, for n tending to infinity along any residue class of this period we have on both sides
$$
   8^{7n/3}\sum_{x_{hi}\ne x} a_{hi}\delta_{8^n(x_{hi}-x)}
   \ \longrightarrow\
       \frac3{x^2}\sum_{m\in\mathbb Z} 8^{-7m/3}
               \sum_{j\in\mathbb Z}\delta_{8^{-m}(j-\tau_{n+m})}.     \tag{10}
$$
Here and in what follows the right hand side is restricted to the indicated side; the n in it merely specifies the residue class.

If x is dyadic, (10) holds on the **negative** side with $\tau_h=0$ and $j<0$. On the **positive** side the correct formula is instead
$$
   8^{7n/3}\sum_{x_{hi}> x} a_{hi}\delta_{8^{2n}(x_{hi}-x)}
    \ \longrightarrow\ \frac3{x^2}\sum_{m\in\mathbb Z}8^{-7m/3}
                                             \delta_{8^{-2m}/x}.      \tag{11}
$$

For (10), at a fixed offset $m=h-n$ use $j=i+2-\lfloor 8^h x\rfloor$ in (9). The perturbation in the scaled location is $8^{-m}/i=o(1)$. Only offsets bounded below can contribute on bounded displacement intervals: for large h the scaled distance $|i+2+1/i-8^h x|$ on the side under consideration is bounded below. The finitely many relevant atoms from bounded h are eventually outside, except for the deleted centre. At offset $m\ge0$ there are $O(1+8^m)$ atoms in each bounded interval, giving summable tails. This proves the claimed convergence, including tightness at zero.

For (11), the noncentral grid terms $j\ne0$ have mass $O(8^{-14n/3})$ in the original measure in a window of radius $O(8^{-2n})$, by the same spacing argument. But the grid labels $i=8^h x-2$ have positive displacement exactly $8^{-h}/i$. Keeping $h=n+m$ gives (11); on compact intervals the offsets are again bounded below and have summable upper tails.

By comparison between consecutive scales, these limits give mass comparable to $r^{7/3}$ in each one-sided interval of length r, except on the right of a dyadic x where the answer is $r^{7/6}$. In this statement endpoints at x itself are excluded. The results concern the jump part after removing the continuous drift in (1).

### 5. From atoms to the two tails

For either sign use $x=x_\pm$, $v=v_\pm$, $\epsilon=\epsilon_\pm$ as in §2, and the corresponding periodic sequence in §4. For n of a fixed parity, and $s>0$ such that the upper cutoff in the sum below is not one of its atom locations, we claim
$$
 \begin{split}
 \lim_{n\to\infty}8^{7n/3} E_\pm(8^{-n}s)
    &=\frac{3(2/x)^{1/3}}{x^2 v\log2}
     \sum_{m\in\mathbb Z}8^{-7m/3}
     \#\big\{j\in\mathbb Z:
     0<\epsilon 8^{-m}(j-\tau_{n+m})<3xs/v\big\}.
 \end{split}                                                        \tag{12}
$$
In particular the formula for the lower endpoint needs no parity restriction.

Indeed the logarithm subtracted at either edge in (4) pays exactly for the jump with index 1 or 3 in (2), for small r. For the remaining terms, by §2 any contributing jump has a representative $y=x+\epsilon\delta$ with $0<\delta\ll r$. There is exactly one representative in this small phase neighborhood. Its jump length in (2) is $(2/y)^{1/3}\nu(\{y\})$. By (7) the distance to v, for either end of the jump, is
$$
                       v\delta/(3x)+O(\delta^2).
$$
All jumps with scaled displacement $8^n\delta$ below $3xs/v$ by a fixed margin therefore contribute their full length weighted by $(1+o(1))/(v\log2)$, those above by a fixed margin contribute nothing. Bounding the intervening terms by their full contributions and then letting the margin tend to zero proves (12) by (10). This argument handles clipping at the edge of the counting interval without differentiating a discontinuous distributional approximation.

At every positive continuity argument the profile is positive and finite. Monotonicity of each E near 0 follows from (2) after removing the one large jump. Comparing with successive scales of a fixed parity gives (4) for all small r. A convergent ratio to $r^{7/3}$ would make the profile a constant times $s^{7/3}$ at all continuity arguments. This is impossible because its underlying measure has positive atoms.

### 6. A dimension law for all phases

For arbitrary $x>0$ put
$$
 D_h(x)=\min_{i:\,x_{hi}\ne x}|x-x_{hi}|,\qquad
 \omega(x)=\limsup_{h\to\infty}\frac{-\log_8 D_h(x)}h,\qquad
 u(x)=\liminf_{r\downarrow0}
       \frac{\log\nu((x-r,x+r)\setminus\{x\})}{\log r}.
$$
Thus u measures local mass after deleting the jump at x, not the ordinary Hölder exponent of f. On each nonempty bounded open interval bounded away from zero we have
$$
 \begin{gathered}
    u(x)=\frac{7}{3\omega(x)},\qquad
    \dim_{\rm H}\{x:u(x)=a\}=\frac{3a}{7}\quad(0\le a\le7/3).
                                                                         \tag{13}
 \end{gathered}
$$
The right endpoint is almost everywhere; the left endpoint is residual. For intermediate values the Hausdorff measure in the stated dimension is infinite.

By spacing $\omega(x)\ge1$. Single nearby atoms in (9) give the upper bound for u by taking $r=2D_h(x)$ along a subsequence. This suffices if $\omega=\infty$, since local mass tends to zero. Otherwise for any $b>\omega$, a contributing h for small r must satisfy $h\ge (\log_8(1/r))/b$. At most $O(1+r8^h)$ atoms occur per h, so (9) gives total mass $O_b(r^{7/(3b)})$ by summation. This proves the formula for u.

For $b>1$, the set $\omega\ge b$ has Hausdorff dimension at most $1/b$: use $O(8^h)$ intervals of radius $8^{-b'h}$ at each h for every $1<b'<b$. In particular $\omega=1$ almost everywhere. Conversely, the limsup of intervals of radius $8^{-bh}$ has infinite Hausdorff measure in dimension $1/b$ on every open subinterval, by the [Beresnevich–Velani mass transference principle, Theorem 2][BV]. Indeed for gauge $C r^{1/b}$ the enlarged intervals have radius $C8^{-h}$, giving full cover by spacing. One can work inside a slightly larger compact interval and, for the whole-line version, supplement the systems by shrinking intervals outside the interval of interest, as in [S, §6][S]. The possible equality excluded in $D_h$ occurs for at most one h per x. Removing $\{\omega>b\}$, a countable union of sets of dimension strictly below $1/b$, does not affect this infinite measure. Finally $\omega=\infty$ contains the intersection over positive integers b and H of the open dense unions of punctured intervals of radius $8^{-bh}$ for $h\ge H$. Its dimension is zero by the upper bound. This proves (13).

[S]: a-dense-staircase-for-primitive-weird-pairs.md
[Z]: https://arxiv.org/pdf/1601.02688#page=3
[BV]: https://arxiv.org/pdf/math/0412141#page=7
