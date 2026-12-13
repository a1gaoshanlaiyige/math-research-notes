# The label law of a Pratt tree
## Total variation at the moving cutoff and an infinite-entropy limit

> **导读**　从按出现次数计的 Pratt 树均匀抽一个顶点。候选极限标签律每个素数都有正质量，2 占一半，熵无限。固定起点的链计数随之有首项，但不是 FKL 猜想的一致估计。总变差约为 $1/\log\log X$ 的量级；再接受 Plasma AI 的加权估计 P，才给出总变差及经验熵的精确首项。两部分均依赖配套收缩与去重稿。本文为研究稿，未经同行评议。

### 1. Statements

For a prime $p$, draw a vertex uniformly in its Pratt **tree**, using the distinct prime factors of $v-1$ as children at each $v$, and counting every occurrence separately. Let $\pi_p$ be the probability law of its label. Explicitly,

```math
\pi_p(q)=N_q(p)/B(p),
          \qquad B(p)=\sum_q N_q(p),
```

where $N_q(p)$ counts prime chains from $q$ to $p$, allowing the singleton, and the sum here and below is over primes. For instance at 43 the probabilities on $2,3,7,43$ are $4/8,2/8,1/8,1/8$. We use natural logarithms. For $p$ uniform on the primes in $(X,2X]$, write

```math
L=\log X,\qquad T=\log L,\qquad
 \operatorname{TV}(\mu,\nu)=\tfrac12\sum_q|\mu(q)-\nu(q)|,
 \qquad H(\mu)=\sum_q\mu(q)\log(1/\mu(q)).
```

A zero summand contributes zero. Write $c>0$ for the constant in the proposed normal order $c\log p$ of $B(p)$.

**Theorem 1 (no distribution hypothesis).** There is a probability law $\pi$ of full support on the primes with

```math
\pi(2)=\tfrac12,\qquad
 \pi\{\log q>t\}\asymp t^{-1},\qquad H(\pi)=\infty.              \tag{1}
```

For some absolute $\xi>0$, uniformly in the prime $q$,

```math
\mathbb E_X\left|\frac{N_q(p)}{\log p}-c\pi(q)\right|
                         \ll L^{-\xi}.
                                                                    \tag{2}
```

The following bounds hold with probability tending to one, and the same orders hold for the expectations:

```math
\operatorname{TV}(\pi_p,\pi)\asymp T^{-1},
              \qquad H(\pi_p)\asymp\log T.                         \tag{3}
```

The lower bound in total variation holds for **every** $p$ in the interval for large $X$.

In the notation of [Ford, Konyagin and Luca, pp. 2–3][FKL], (2) gives

```math
N(x;q)= c\,q\pi(q)\,x+O\big(qx(\log(qx))^{-\xi}\big)
                           \quad(x\ge2).                          \tag{4}
```

This is an asymptotic with a positive coefficient for each fixed initial prime. It is **not** their uniform $O(x)$ conjecture. The convergence of the label laws is also convergence of the empirical laws of fringe trees: the labelled descendant tree is a deterministic function of its root label and conversely.

**Theorem 2 (under P).** Assume in addition the weighted one- and two-prime estimates P specified below. Then as $t\to\infty$,

```math
\sum_{\log q>t}
                  \left|c\pi(q)-\frac{1}{q\log q}\right|=o(1/t).   \tag{5}
```

Moreover, in mean absolute deviation,

```math
T\,\operatorname{TV}(\pi_p,\pi)\longrightarrow 1/c,
             \qquad
            \frac{H(\pi_p)}{\log T}\longrightarrow 1/c.            \tag{6}
```

Thus the leading total variation error is precisely the limiting mass of labels past log size $T$, up to a relative $o(1)$. The statement (5) is a sum of absolute errors, not a pointwise equivalent.

**Dependencies.** Both results use the candidate arguments [Contraction of logarithmic prime averages][F] (F) and [Counting the distinct primes in a Pratt tree][D] (D). For Theorem 1 only the part of D not requiring a distribution hypothesis is used. In Theorem 2, P denotes D (15), from [Plasma AI, Proposition 3.2][P] with the cell transfers in [The prime mass of a long totient word, §§3 and 5][W] (W). We treat P as input and do not verify that preprint here. Nothing here requires a height bound. We make no priority claim.

### 2. Limiting weights and positivity

Put $n_q(p)=N_q(p)/\log p$ and $b_p=B(p)/\log p$, so $\pi_p=n(p)/b_p$. Each $n_q$ is bounded by $b_p\le 2/\log 2$ by F §7. With the averaging operator $P_0$ of D,

```math
n_q-P_0n_q=\mathbf1_{p=q}/\log p.
```

Consequently F Theorem 1 gives limits $d_q\ge0$ with

```math
\mathbb E_X|n_q(p)-d_q|+\mathbb E_X|b_p-c|\ll L^{-\xi}.    \tag{7}
```

The constants are uniform: the sup norms and the starting point and constant for F (1) are common, so the proof in F §6 uses one starting dyad and one set of parameters; take $\xi=\delta/k<1$ there.

Let $v_q=\log q$. On a random path in D we descend to each child with probability equal to its log size divided by the current log size, and die with the unused probability. Recall

```math
g_t(p)=t\sum_{v_q>t}n_q(p)=\mathbb E^p A_t,\qquad
        A_t=\sum_{v\ {\rm visited}:\,\log v>t}t/\log v ,
```

where $\mathbb E^p$ averages the path for a fixed root. By D (4), for $t$ sufficiently large, $\mathbb E_X\mathbb E^p A_t^2\ll1$, uniformly in $X$, and

```math
\mathbb E_X|g_t-c_t|^k\ll(t/L)^\delta\quad(L\ge2t).
```

For fixed $t$, let $X\to\infty$. Equation (7) and the uniform bound for $\mathbb E_X g_t$ give $\sum_q d_q=c$ on then sending $t\to\infty$, and

```math
c_t=t\sum_{v_q>t}d_q .                 \tag{8}
```

In particular $\pi(q)=d_q/c$ is a probability law. The identity $B(p)=2N_2(p)$ for odd $p$ follows by induction: the direct child 2 contributes 1 to each count, the root contributes 1 only to $B$, and all other children are odd. Thus $\pi(2)=1/2$. Summing (7) on dyads with weight $\log p$ and using the prime number theorem as in F §7 gives (4), since endpoints in $N(x;q)$ are at most $qx$.

Here are two consequences of D which we will use repeatedly. For an absolute $B_0>2$, a path visits the log band $(t,B_0t]$ with probability at least $2/3$ for large $t$ and $L/t$ sufficiently large. This follows from the first paragraph of D §6; probabilities here average both the path and the root. Thus $c_t\gg1$, by the contribution at this hit and (8).

Next, suppose a set $S_t$ of primes has log sizes in $(t,B_0t]$ and occupies a fraction $o(1)$ of the primes on **every** dyad $X=2^n$ meeting this band, uniformly as $t\to\infty$. Then

```math
\sum_{q\in S_t}d_q=o(1/t).                          \tag{9}
```

Indeed let $f_t(p)$ be the probability of visiting $S_t$, including the root. Then $0\le f_t\le1$, it vanishes through log size $t$, and $|f_t-P_0 f_t|\le\mathbf1_{S_t}$. Thus D (5) holds with any small fixed parameter for all sufficiently large $t$: in the relevant dyads $L/t$ is bounded. By D (6) the limsup over $X$ of the hit probability tends to zero, since the prescribed initial radius can be arbitrarily small. Cauchy–Schwarz with the second moment of $A_t$ gives (9). These arguments are uniform over families of sets subject to the same sparsity bound.

To see positivity for fixed $q$, take $S_t$ to consist of the primes in the band with no chain from $q$. This set has the required sparsity. In fact take finitely many primes $r\equiv1\bmod q$. The prime number theorem in fixed progressions and CRT give the fraction $\prod_r(1-1/(r-1))$ in the limit for primes avoiding 1 modulo each r. This product can be made arbitrarily small by the same prime number theorem and partial summation. See also the stronger range discussed just after Theorem A in [FKL][FKL]. Hence with probability at least $1/2$ for large fixed $t$ and then large $X$, the path first hits this band at a vertex having $q$ below it. From that vertex one specified path to $q$ has probability at least $v_q/(B_0t)$, by telescoping. Since the total hitting probability of $q$ is $v_q n_q(p)$, we get $d_q\ge1/(2B_0t)>0$.

### 3. Information in the labels

For every fixed $0<\epsilon<1$,

```math
\sup_{\#S\le e^{(1-\epsilon)t}}
          \sum_{\substack{q\in S\\v_q>t}}\pi(q)=o(1/t).          \tag{10}
```

For sizes in $(t,B_0t]$ apply (9): each dyad has at least a constant times $e^t/t$ primes. Repeat on the bands with endpoints $B_0^j t$, and sum the geometric majorant. In particular no sample on at most $O(L)$ labels can see significant limiting mass past $t=(1+\epsilon)T$. This proves the deterministic lower bound in (3) using (1), since $B(p)\ll L$.

The truncated information satisfies

```math
H_{\le z}(\pi):=\sum_{v_q\le z}\pi(q)\log(1/\pi(q))
       =(1+o(1))\sum_{v_q\le z}v_q\pi(q)
       =(1+o(1))\int_1^z\pi\{v_q>t\}\,dt .                       \tag{11}
```

For the second equality, the omitted boundary term is $O(1)$ by (1), and the integral grows like $\log z$ in order. For the upper bound in the first equality, the excess over $(1+\epsilon)v_q$ contributes at most $\sum_q q^{-1-\epsilon}/e$, by maximizing $x\log(a/x)$. For the lower bound the labels with $\log(1/\pi(q))<(1-\epsilon)v_q$ and $n<v_q\le n+1$ are at most $e^{(1-\epsilon)(n+1)}$ in number. To sum without a loss in the number of bands, instead use $t<v_q\le(1+\epsilon/4)t$. Their number there is at most $e^{(1-\epsilon/2)t}$, so by (10) their contribution to the log-size sum is $o(1)$ in each such band. Summing over geometrically spaced bands gives $o(\log z)$, and letting $\epsilon\downarrow0$ proves (11). In particular $H(\pi)=\infty$.

Fix $0<a<\min(1/2,\xi/2)$. In passing from $n$ to $\pi_p$, the entire $\ell^1$ error of replacing the denominator $b_p$ by $c$ is $|1-b_p/c|$. Consequently

```math
\mathbb E_X\sum_{v_q\le aT}|\pi_p(q)-\pi(q)|
                                \ll L^{-\xi/2}.                 \tag{12}
```

Above this cutoff the limiting mass is $O(1/T)$; the empirical mass differs from it by at most the sum in (12). This proves the upper total variation bound in (3) in mean and with probability tending to one. The corresponding empirical entropy above the cutoff is at most the empirical mass times $\log B(p)\le T+O(1)$, hence $O(1)$ in mean. Below the cutoff the entropy difference is $o(1)$ in mean. Indeed if the sum of absolute differences there is $m$, then the difference in entropy in absolute value is at most $m\log(e L^a/m)$ by the single-term modulus $h\log(e/h)$ and concavity. Hence

```math
\mathbb E_X|H(\pi_p)-H_{\le aT}(\pi)|=O(1).              \tag{13}
```

This proves the remaining assertions of Theorem 1.

### 4. An upper envelope with constant one

Assume P for the rest of this paper. The central estimate will be

```math
\sum_{v_q>t}\left|d_q-\frac1{qv_q}\right|
                         \ll\frac1{t\log t}                     \tag{14}
```

for large $t$. It is important to bound the **individual** terms after pruning. A coupling that compares only cells on a mass path does not by itself give a bound for an arbitrary set of names after fixing those cells.

First take a dyadic root interval and $t$ at a cell boundary (a multiple of $\log 2$), with $L>2t$. Retain only vertices above log size $t$. As in D §7 and W §5, impose the single and pair ranges of D (15), singly and pairwise among retained children. At a parent in a cell of lower log endpoint $M$, $u=\log M$, use the corresponding harmonic prime law of that cell, or the actual uniform law at the root. Keep a single child only for

```math
\Pr(q\mid p'-1)\le(1+u^{-3})/q,
```

where $p'$ denotes the potential parent. For a pair of distinct children $a',b'$ require

```math
\Pr(a'b'\mid p'-1)\le(1+u^{-3})/(a'b');
```

if the range or bound fails delete the smaller one. The tests concern the prescribed marginal laws, not conditioning on earlier events. Write $Z_q$ for the remaining counts.

We recall the cost with this choice of exponent. On a single path the local total loss from violations of the two probability bounds is $O(u^{-4})$ since it is at most $1+u^3$ times the summed absolute discrepancy in D (15), for each kind. The omissions from the ranges have local cost $O(u^{-6})$, as in D §7: the larger of two weights violating the sum cutoff is at least $1/3$, and the missing paired weight is bounded by subtracting the diagonal and the retained inner-range distinct weight from one. The same comparison of the path up to its **first** loss, W §3, sums the local costs by the ideal intensity $dM/M$, with also the original root cost. It gives $O((\log t)^{-3})$ overall, uniformly for arbitrarily large $L/t$: the integrated error is at most a constant times
$\int_{\log t}^\infty u^{-4}du$. For this uniformity one uses the stopped version of W (8): replace the path from the root down, so the parent at each replacement still has its ideal law. The ideal log locations below the root and above $t$ are a Poisson process of intensity $dM/M$. The comparison without pruning has local cost $O(u^{-6})$. These estimates are for the path of cells, retaining the first loss flag, not a coupling with every exact parent label exposed. The root cell and upper endpoints contribute only the errors included above.

The ideal reward has mean one and variance at most $1/2$, by D §7; rounding changes the reward by a relative $O(1/t)$. Thus by the second moment in D (4) and Cauchy–Schwarz, uniformly for $L>2t$,

```math
\begin{split}
    \mathbb E_X\sum_{v_q>t}\left(n_q(p)-Z_q/\log p\right)
                      &\ll 1/(t(\log t)^{3/2}),\\
    \mathbb E_X\sum_{v_q>t}Z_q/\log p
                      &=t^{-1}(1+O((\log t)^{-3/2})).
 \end{split}                                                       \tag{15}
```

In particular we have the same last estimate for $\sum_{v_q>t}d_q$ by (8). In using the local comparisons it suffices to work at finite depth and then let the depth tend to infinity: the ideal intensity bound applies at every truncation, with the root included, and the two paths stop almost surely.

Here is the needed sharp estimate for the sum $R_H(q)$ of reciprocal endpoint weights on upward arms, with $v_q>t$, from D (17). In this sum we impose only the single nonroot restrictions and include the length-zero term $1/q$. At a cell boundary $H\ge v_q$, for all sufficiently large $t$,

```math
R_H(q)\le\frac{H}{qv_q}\,
         \exp\!\left(\frac2{(\log v_q)^2}-\frac2{(\log H)^2}\right).
                                                                  \tag{16}
```

Indeed take $f(y)=\exp(2/(\log y)^2-2/(\log H)^2)$. In the descending induction of W (10), the cell above $M$ contributes at most

```math
\frac{\log 2}{q M^2}\, f(M)(1+(\log M)^{-3})(1+O(1/M))
```

before multiplying by $H$, by the harmonic prime mass of this cell and the one-child rule. This is at most $1/q$ times the integral over that cell of

```math
-\frac{d}{dy}\frac{f(y)}y
             =\frac{f(y)}{y^2}\left(1+\frac4{(\log y)^3}\right).
```

Every eligible cell has $M>v_q$ by the imposed range. Sum up to $H$; the $1/H$ at the upper endpoint pays for the length-zero term. This proves (16). If the endpoint cutoff is any real $s\ge v_q$, round it up by at most $\log 2$; the resulting bound is

```math
R_s(q)\le(1+O((\log t)^{-2}))\,s/(qv_q),                    \tag{17}
```

and for $0\le s<v_q$ the left hand side is zero.

For $v_q>t$ write $\mu_q=1/(qv_q)$, and $\varepsilon_t=(\log t)^{-2}$. Summing the arms at the root gives

```math
\mathbb E_X Z_q\le(1+O(\varepsilon_t)) L\mu_q
                               +\Pr(p=q).                       \tag{18}
```

Indeed use the actual single-child test at the root, then (17) up to $L+\log 2$. Also $\sum_{v_q>t}\mu_q=1/t+O(1/t^2)$ by the prime number theorem and partial summation. In (15) replace $1/\log p$ by $1/L$, at relative cost $O(1/L)$. The positive discrepancy of $\mathbb E_X(Z_q/L)$ above $\mu_q$ sums to $O(\varepsilon_t/t+1/L)$ by (18); hence (15) bounds the sum of absolute discrepancies by $O(1/(t(\log t)^{3/2})+1/L)$. The same holds with $n_q(p)$ in place of $Z_q/L$. Let $X\to\infty$ with $t$ fixed, use (7) and Fatou's lemma, and obtain (14), even with exponent $3/2$ in the logarithm. The bound for arbitrary $t$ follows by rounding down, since the sum is nonnegative. This proves (5).

### 5. The two half-triangles

Now set $t$ to $aT$ rounded down to a cell boundary, using $a$ from (12). We claim that for every $v_q>t$

```math
\mathbb E_X Z_q(Z_q-1)
                         \le (1+O(\varepsilon_t)) L^2\mu_q^2.      \tag{19}
```

Two different occurrences have a unique first fork and neither can be an ancestor of the other. The two children of the fork on the specified paths are distinct. In particular one may drop all subsequent compatibility conditions between the arms in an **upper** bound, without assuming that their actual trees are independent.

Consider first the root fork. Sum on the two arms from $q$ up to their respective top names $a',b'$, the children of the root. Each ordered pair has price at most $(1+(\log L)^{-3})/(a'b')$ by the pair test; we must retain the restriction $\log a'+\log b'\le L+\log 2$. Hence the total is at most

```math
(1+O(\varepsilon_t))\,\tfrac12 L^2\mu_q^2 .
```

To justify the factor, take the measure placing the arm weight at each top log size, with multiplicity. Its cumulative mass through $s$ is at most $C_t s$, where $C_t=(1+O(\varepsilon_t))\mu_q$ is an upper envelope by (17). The mass of the product measure in the triangle of sum at most $H$ is at most $C_t^2H^2/2$: integrate first $C_t(H-s)_+$, then use the cumulative bound once more. Dropping the distinctness of the children in this enlarged product sum poses no problem, **after** using the valid price for each original pair.

For a nonroot fork of label $p'$ in the cell starting at $M$, the expected number of trunks to this particular $p'$ is at most

```math
(1+O(\varepsilon_t))\,\frac{L}{p'M}
```

by the nonzero-length part of (18) for $p'$. Fixing the two top names of the arms, the pair test in the cell gives

```math
\sum_{\substack{p'\text{ in cell}\\\text{both edges retained}}}
               \frac1{p'}
        \le(1+O(\varepsilon_t))\,\frac{\log 2}{M a'b'}.
```

The same triangle calculation now uses $H=M+\log 2$; the upper bound per cell is therefore

```math
(1+O(\varepsilon_t))\,\tfrac12 L(\log 2)\mu_q^2 .
```

The number of cells is at most $L/\log 2+1$. Their sum gives the other half and proves (19). Keeping the sum constraint in both places is essential here; replacing either triangle by its containing square would leave a constant loss.

For $b=T-5\log T$, consider the range $\mathcal I=\{q:t<v_q\le b\}$. There $L\mu_q\ge T^4$, the diagonal cost is small, and the prime $q$ is never the root. Expanding the square, (18) and (19) give

```math
\mathbb E_X\big(Z_q/L-\mu_q\big)^2
    \le O((\varepsilon_t+T^{-4})\mu_q^2)
                 +2\mu_q\,|\mathbb E_X(Z_q/L)-\mu_q|.
```

Divide by $\mu_q$, sum over $\mathcal I$, and use the absolute discrepancy estimate following (18). Since $\sum_{\mathcal I}\mu_q\ll1/T$, Cauchy–Schwarz now implies

```math
\mathbb E_X\sum_{\mathcal I}|Z_q/L-\mu_q|=o(1/T).
```

By (15), (14) and (7) this gives the same bound for the mean sum of $|\pi_p(q)-\pi(q)|$ there. Combining with (12) yields

```math
\mathbb E_X\sum_{v_q\le b}|\pi_p(q)-\pi(q)|=o(1/T).       \tag{20}
```

### 6. Recovering the lost mass

Use the one-sided formula $\operatorname{TV}=\sum_q(\pi(q)-\pi_p(q))_+$. Up to (20), the upper bound is the mass of $\pi$ above $b$, which by (14) is $(1+o(1))/(cT)$. Conversely take $b'=T+5\log T$. Uniformly in the root, the mass of $\pi$ above $b'$ **on** the support of $\pi_p$ is at most

```math
c^{-1} O\big(L e^{-b'}/b'\big)+o(1/T)
                         =o(1/T)
```

by (14) and $B(p)\ll L$. Subtracting from the full tail above $b'$ proves the matching lower bound for every root. This argument for the positive part of the excess and the uniform lower bound give the first limit in (6) in mean absolute deviation. The second follows from (11), (13) and $\pi\{v_q>t\}\sim1/(ct)$ by (14). All arguments using a dyadic root interval give the same mean absolute convergence on real intervals by covering them with two dyads, since the extreme scales $L,T$ vary there by $O(1)$ and $O(1/L)$, respectively. This finishes the proof. $\square$

[F]: contraction-of-logarithmic-prime-averages.md
[D]: counting-the-distinct-primes-in-a-pratt-tree.md
[W]: the-prime-mass-of-a-long-totient-word.md
[P]: https://github.com/plasma-ai/erdos-408/blob/8ff35f2226e581306b082f30f383afe92e04b4a2/paper/totient_iterates.tex#L123-L233
[FKL]: https://arxiv.org/pdf/0904.0473#page=3
