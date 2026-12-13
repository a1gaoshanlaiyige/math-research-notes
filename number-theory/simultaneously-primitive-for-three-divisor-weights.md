# Simultaneously primitive for three divisor weights
## A common odd squarefree obstruction and a common first prime

> **导读**　对约数本身、欧拉函数和约数和三种权，同一个奇无方整数可以同时是三者的极小碰撞见证。证明其倒数和与最大素因子窗口的精确阶，并得到三个首见素数相同的概率阶。这里三条等式可以不同，逐点计数下界只在正下对数密度的一组尺度上证明。本文为研究稿，未经同行评议。

### 1. The intersection

For each weight $f$ in

```math
\mathcal F=\{\operatorname{id},\varphi,\sigma\},
```

where $\varphi$ and $\sigma$ are Euler's totient and the divisor sum, call n **clean** for f if all sums of $f(d)$ over subsets of the positive divisors of n are distinct. Otherwise there is a collision, equivalently

```math
\sum_{d\mid n}\epsilon_d f(d)=0,\qquad
                  \epsilon_d\in\{0,1,-1\},\quad \epsilon\ne0 .
```

Let $\mathcal M_f$ consist of non-clean integers all of whose proper divisors are clean for f. Consider the actual intersection

```math
\mathcal I=\{n:\ n\text{ odd and squarefree}\}
                              \cap\bigcap_{f\in\mathcal F}\mathcal M_f .
```

This requires the **same integer** to be minimal for all three weights. Merely producing an integer with three possibly different minimal divisors would not suffice. We do not require the three signed relations to be identical.

The identity weight corresponds to the first primitive sequence on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4), not their second, one-divisor sequence. The [every-scale theorem][E] gives pointwise counts for each of the three weights separately. We make no priority claim.

All logs are natural. Put

```math
\delta=\log 2,\quad \alpha=\frac{1+\log\delta}{\delta},\qquad
 H(X)=\frac{(\log X)^\alpha}{(\log\log X)^{3/2}},\qquad
 D(X)=H(X)/\log X.
```

Let $P^+(n)$ be the largest prime factor, with $P^+(1)=1$, and $n_{\le z}$ the full part of n on primes at most z. Denote the first prime at which $n_{\le z}$ ceases to be clean for f by $R_f$, or set $R_f=\infty$ if there is none.

**Theorem.** For every sufficiently large X and y,

```math
\begin{aligned}
 \sum_{\substack{m\in\mathcal I,\ m\le X\\P^+(m)>X^{.16}}}\frac1m
   &\asymp H(X),\\
 \sum_{\substack{m\in\mathcal I\\y<P^+(m)\le y^2}}\frac1m
   &\asymp H(y),\\
 \mathbb P\{\exists\text{ prime }q\in(y,y^2]:\
                                  n_{\le q}\in\mathcal I\}
   &\asymp D(y).
 \end{aligned}                                                       \tag{1}
```

The probability is natural density among all integers, or relative natural density among the odd squarefree integers. In the event on the last line all three $R_f$ equal q. Hence the probability that all three first primes coincide in $(y,y^2]$ has this same order.

Also

```math
\#\{m\in\mathcal I:m\le X\}\ll XD(X),                 \tag{2}
```

with a matching lower bound on a set of X of positive lower logarithmic density. This latter statement concerns a set of scales, not yet every scale. The lower bounds in (1) can require divisibility by $465$, with the two largest primes in $(m^{.34},m^{.36})$.

All upper bounds follow for the identity alone from [the parking upper bound, (2)][P]. The first-prime events with fixed endpoints are finite-prime conditions and have densities in both conventions [P, §5]. We prove the lower bounds.

### 2. The eight divisors that make the inequalities fit

For a finite integer weight list W write

```math
\mathcal B(W)=\sum_{w\in W}\{-w,0,w\}
```

as a sum of sets. The common seed is $d=3\cdot5\cdot31=465$. Its divisors have the following three weight lists, in the same order:

```math
\begin{array}{c|c|c|c}
 f & W & \#\text{ distinct subset sums} & |\mathcal B(W)|\\\hline
 \operatorname{id}&1,3,5,15,31,93,155,465&256&1537\\
 \varphi&1,2,4,8,30,60,120,240&256&931\\
 \sigma&1,4,6,24,32,128,192,768&256&2193 .
\end{array}                                                        \tag{3}
```

Here is a complete check; it does not test only the full-set sum.
 
```js
for (const c of [0, -1, 1]) {
  const w = [1];
  for (const p of [3, 5, 31]) w.push(...w.map(x => x * (p+c)));
  const count = digits => w.reduce((S,x) => new Set(
    [...S].flatMap(y => digits.map(z => y + z*x))
  ), new Set([0])).size;
  console.log(w, count([0,1]), count([-1,0,1]));
}
```

For the least transparent row, the first four terms satisfy the strict successive sum test. A signed sum on them could obstruct adjoining their multiples by 32 only by being $\pm32$, since their sum is 35. But $32-24=8$ is not a signed sum of $1,4,6$.

Thus d is clean for all three functions. The essential numerical facts are

```math
\frac{\log2193}{8}<.962,\qquad
 \log3<1.101,\qquad .966+1.105<3\log2.                             \tag{4}
```

The first is used to keep a starting product clean, the last to force three collisions. The middle inequality uses the **uncompressed** signed count. This is why we will not have to keep the seed intact when ruling out collisions on a proper divisor.

### 3. A long clean prefix

For every sufficiently large integer n put $t=8\cdot2^n$. We construct distinct odd squarefree u, divisible by d and clean for every f, such that

```math
\tau(u)=t,\qquad .964t<\log u<.966t,\qquad
              \sum_u 1/u\gg(e\delta)^n/n^{3/2}.                     \tag{5}
```

Here $\tau$ counts positive divisors.

Start with k primes above a sufficiently large fixed $Z>31$. By the argument of [E, §3] there are squarefree products b of k such primes with

```math
db\ \text{clean for all three weights},\qquad
           \log(db)\le C2^k,\qquad
                     \sum_b1/b\gg(e\delta)^k/k^{3/2}.                \tag{6}
```

For clarity, the starting product in [E] can be replaced by our d because that step needs only a fixed clean integer for the three functions. Here are the details using the parking lemma of [Forced prime core, §3][F]. Place k primes, with reciprocal weights and replacement, into k consecutive bins of prime reciprocal mass $\delta$, starting above Z. A boundary prime's mass can be divided across bins. Use occupancy $a_j$ of bin j with total k and every prefix through j of size at most j; weight by $1/\prod a_j!$ on the ordered choices. The sum of these weights, including the reciprocal prime weights, is $\delta^k(k+1)^{k-1}/k!\asymp(e\delta)^k/k^{3/2}$. In the normalized measure the probability of containing s specified distinct primes of product w is at most $(s+1)\delta^{-s}/w$ by [F, (9)]. Repetitions have probability $o_Z(1)$, uniformly in k, and the expected log product is $O_Z(2^k)$ by that same deletion estimate with marked occurrences.

For squarefree b any minimal obstruction dividing db has form $a w$ with $a\mid d,\ 1<w\mid b$. Let $p=P^+(w)$ be in bin j. We have $\tau(aw)\le8\cdot2^j$, at most $(\log p)/20$ by taking Z large, since $\log p\gg 2^j\log Z$ by Mertens. On $T<p\le2T$, fix $a,w/p$. Each signed pattern gives

```math
B_0+ f(p)B_1=0,\qquad B_0B_1\ne0,                    \tag{7}
```

where the two coefficients are signed sums with weights on divisors of $a w/p$. Nonvanishing follows by minimality. There are at most $(2T)^{(\log3)/20}$ patterns, each determining at most one p because $f(p)=p,p-1,p+1$. The factor $(s+1)\delta^{-s}$ with $s=\omega(w)$ in the deletion estimate is $T^{o(1)}$ since $2^s\le\tau(aw)$. Summing reciprocals of $w/p$ costs $O(\log(2T))$ by Mertens. The probability loss is $O(T^{-4/5})$, summable on dyadic scales above Z, even taking the union over the fixed a and the three weights. After also bounding the log product by Markov, a positive fraction remains. Each squarefree product contributes weight at most $1/b$, since dividing the weight of an individual prime at a bin edge cannot increase its total weight. This proves (6).

Increase C if needed to have $C>16$, fix L sufficiently large with

```math
(L+1)C2^{-L}<.001\cdot 8,
```

and take $k=n-L$. Append one prime $p_i$ for each $k<i\le n$, in order, from

```math
C2^k+.964\cdot8\cdot2^{i-1}
            <\log p_i
           \le C2^k+.965\cdot8\cdot2^{i-1}.                         \tag{8}
```

The intervals are disjoint above the starting primes and each has reciprocal prime mass bounded below by a positive constant depending on C and L, by Mertens. Thus $u=db\prod_i p_i$ has the stated reciprocal weight before further exclusions, with no multiplicities because the sorted primes recover all the choices. The geometric sum and the choice of L give the size bounds in (5); the common shifts in (8) already exceed the missing bottom term $.964\cdot8\cdot2^k$.

If u is not clean for some f, take a minimal obstruction $m\mid u$. Its largest prime must be $z=p_i$ for some i in (8), by (6). Fix $v=m/z$, and count possible nonzero $B_0$ in (7) for z. The divisors of v can be grouped by their part e outside d; the contribution per group lies in $f(e)\mathcal B(W_f)$ from (3), **even if some factors of d are absent**. There are at most $2^{i-1}$ groups since outside d only the first $i-1$ primes are available. The number of possible $B_0$ is at most

```math
2193^{\,2^{i-1}}\le\exp(.962\cdot8\cdot 2^{i-1}).
```

For each such value, $f(z)\mid B_0$, so z has at most $\exp(o(t))$ choices: $|B_0|\le\exp(O(t))$ by $f(a)\le a(1+\log a)$ and we use the elementary divisor bound as in [F, §5]. The reciprocal weight $1/z$ in (8) therefore gives $\exp(-.002\cdot8\cdot2^k+o(t))$ as an upper bound for the total possible cost per fixed v and i. Since L is fixed this decays exponentially in t. Summing $1/v$ and $1/(u/m)$ independently up to $\exp(O(t))$ costs only $O(t^2)$. Summing over all three weights and the L choices of i is harmless. This proves (5).

### 4. Forcing a collision on the entire integer

For each u in (5) append two primes p and q from the disjoint intervals

```math
1.101t<\log p\le1.102t,\qquad
       1.103t<\log q\le1.105t .                                     \tag{9}
```

These primes exceed u, and $N=upq$ has

```math
3.168t<\log N<3.173t.
```

Both prime intervals have reciprocal mass bounded below independently of t, and once again there is no multiplicity. For each f look only at three blocks of divisors

```math
a,\quad pa,\quad qa \qquad (a\mid u).
```

They give $2^{3t}$ subsets. The number of possible sums of f is at most

```math
1+3t\,qu(1+\log N).
```

Its logarithm is at most $(.966+1.105)t+O(\log t)<3t\log2$, so N is not clean for **any** f.

Suppose now that some proper divisor already has a collision. Choose a minimal such $m\mid N,\ m<N$, for that weight. Its largest prime z is p or q since u is clean. Since N is squarefree and $\tau(N)=4t$,

```math
\tau(m/z)\le t.                                \tag{10}
```

In particular (10) holds if the only missing prime was 3, 5 or 31. For fixed $v=m/z$, the number of possible $B_0$ in (7) is at most $3^t$, without using the seed. Again each nonzero value permits at most $\exp(o(t))$ choices for z. Thus the total reciprocal weight of the N to discard is at most

```math
O\left(t^2\exp\big((\log3-1.101)t+o(t)\big)\right)
```

for the three functions combined. Indeed, sum $1/v$ and $1/(N/m)$ over **all integers** up to $\exp(3.173t)$ independently; the other appended prime is in one or the other of these two factors, not an additional unweighted choice. This cost is negligible by (4). Hence for each n we have distinct $N\in\mathcal I$ in the stated ranges with

```math
\sum_N\frac1N\gg(e\delta)^n/n^{3/2}
                             \asymp H(\exp(t)).                       \tag{11}
```

Both appended primes are between $N^{.34}$ and $N^{.36}$.

### 5. The two cutoffs

Given X take the largest $t=8\cdot2^n$ with $3.173t\le\log X$; then $t>(\log X)/6.346$. Thus $q>X^{.16}$, and (11) gives the first assertion of (1).

For the second, let $s=\log y$ and choose t so that $s\le1.104t<2s$. We may restrict (9) by

```math
s<\log q\le2s .
```

The intersection with $(1.103t,1.105t]$ has length at least $.001t$, so its prime reciprocal mass is still bounded below by Mertens. The exclusions of §4 still cost $o(1)$ in reciprocal weight. This proves the second assertion.

For each of these N prescribe $n_{\le y^2}=N$. The resulting events are disjoint. Their probabilities are $\asymp 1/(N\log y)$ under either density convention by the finite-prime laws in [P, §5] and Mertens. Each forces the same first prime q for the three weights, with $n_{\le q}=N$. Summing gives the last lower bound of (1).

Finally (11) and (2) give the claimed positive lower logarithmic density of scales. In fact, write $A(x)=\#\{m\le x:m\in\mathcal I\}$. On the interval $3.168t\le u\le3.173t$ we have $A(e^u)e^{-u}\ll D(e^t)$, whereas

```math
\int_{3.168t}^{3.173t} A(e^u)e^{-u}\,du
                          \gg H(e^t)
```

by partial summation, since the upper endpoint costs only $O(D(e^t))$. The integrand is therefore $\gg D(e^t)$ on a subset of length $\gg t$. These t are spaced by a factor two. In particular the last complete such interval below any sufficiently large $\log X$ contributes a good set of log lengths $\gg\log X$, which proves the claim.

[E]: every-scale.md
[F]: forced-prime-core.md
[P]: parking-upper-bound.md
