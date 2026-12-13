# Universal profiles and differential independence at both boundaries
## Counting germs for primitive weird pairs

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　同一相位的两个自然边界，一边看函数、一边看导数。按合适尺度放大后，两幅局部图像竟然完全同步；沿子列，极限可以是右半平面上的任意全纯函数。不同相位则可以各自指定极限。这不只发生在几乎所有有限组上：一个维数为一的完美集内，随便挑多少个不同相位都可以。由此，即使把各相位的系数生成函数任意次求导，再作有理运算，也无法消去任何一边的障碍，除非表达式本来就与这些函数无关。

### 1. The statements

We work with [the counting germs][N]
$$
             \mathcal A_x(z)=\sum_{n\ge0}a_n(x)z^n/n!,
             \qquad 2<x<16,\quad D=\log 2,\quad s_x=\tfrac13\log(x/2).
$$
For orientation, let $W(B)$ count primitive weird numbers
$$
 2^kpq\le B,\quad k\ge1,\quad p<q\ \text{odd primes},\qquad
 M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta,\quad M=2^{k+1}-1
$$
in the fixed band $2/3-\eta<\alpha<\beta<32/45$ of [A sharp remainder][R]. For $B=\lfloor8^Jx/2\rfloor$ and $L=JD$ the coefficients are those of
$$
       \frac{(\log B)W(B)}{(\beta-\alpha)B^{1/3}}
           \ \sim\ (1+s_x/L)\sum_{n\ge0}a_n(x)L^{-n}.
$$
They are defined by [R, (5)–(6)][R], also for the exceptional phases where one may need a subsequence for the expansion. The results here concern these germs, not the generating function of the integers counted by W. The two boundary lines from [N] are at $-7/2$ and 10 in real part.

**Theorem 1.** The conclusions below hold

* for almost every m-tuple of phases in $(2,16)^m$ for each fixed m, and
* for **all** finite tuples of distinct elements of one compact perfect set of irrational phases of Hausdorff dimension 1, which can be placed in any prescribed nonempty open subinterval.

At either line and on **any** open boundary segment, the functions for the chosen phases are differentially algebraically independent over the field of meromorphic coefficients extending through the segment. More precisely, there is no nonzero polynomial in the formal symbols
$$
                        \mathcal A_x^{(j)},\qquad j\ge0,
$$
with coefficients meromorphic in a neighbourhood of a point of the line, that vanishes on the inside locally, on any determinations from the strip. The assertion is local, so one may shrink the neighbourhood and avoid the discrete exceptional heights of [N].

In particular every rational expression in finitely many of these symbols with coefficients in $\mathbb C(z)$ that genuinely depends on them has both lines as natural boundaries, even for meromorphic continuation. This last statement concerns crossing the lines, not absence of poles or branching at other locations inside the strip.

For the stronger approximation statement take a finite list of angles $\theta\in2\pi\mathbb Q$, distinct modulo sign and $2\pi$, none a multiple of $\pi$. Put
$$
\begin{split}
 \zeta&=e^{\mathrm i\theta},\quad
    z_-=-7/2-\mathrm i\theta/(2D),\qquad z_+=10+\mathrm i\theta/D,\\
 K_-&=-3e^{-s_x}x^{-2-z_-}\zeta/(8\zeta-1),\qquad
 K_+=e^{-s_x}x^{-3}\zeta/(8\zeta-1).
\end{split}                                                         \tag{1}
$$
The same $\theta$ labels a point on **each** line. On $\mathbb H=\{w:\Re w>0\}$ form the profiles
$$
  U_{x,\theta,N}(w)=\frac{\mathcal A_x(z_-+w/(2DN))}{K_-\sqrt N},
    \qquad
  V_{x,\theta,N}(w)=\frac{\mathcal A'_x(z_+-w/(DN))}{K_+\sqrt N}.
                                                                    \tag{2}
$$
They need only be defined on each given compact set for all sufficiently large N. Fix any local determinations on the inside.

**Theorem 2.** Under either quantifier of Theorem 1, simultaneously for all such angle lists,

1. $U_{x,\theta,N}-V_{x,\theta,N}\to0$ locally uniformly in $\mathbb H$.
2. For **any** prescribed holomorphic functions $G_{x,\theta}$ on $\mathbb H$, one for each phase and angle independently, there is a single sequence of positive integers $N\to\infty$ along which both profiles converge locally uniformly to the respective $G_{x,\theta}$.

Thus the finite joint cluster set is exactly diagonal between the two sides and unrestricted between the different phase-angle pairs. For comparison, [Which natural boundaries can cancel?][C] treats linear combinations for *every* finite tuple of distinct irrationals; there are genuine exceptions to left-hand noncancellation on that larger domain.

### 2. A common series on the two sides

Write the base-eight digits after the point as $\epsilon_1,\epsilon_2,\ldots$, and let
$$
 c_h=\epsilon_{h+1}-7/2,\qquad
                   f_x(q)=\sum_{h\ge0}c_h q^h .
$$
For now impose the condition
$$
          \sup_{\phi\in\mathbb R}
                  \left|\sum_{h<n}c_he^{\mathrm i h\phi}\right|
                      \le n^{2/3}\quad\text{eventually}.             \tag{3}
$$
This excludes periodic digit tails: some discrete Fourier coefficient of any such tail would give linear growth, since no $c_h$ is zero. It also excludes blocks of zeros starting at digit $h+1$ of length at least $h/2$ for all large h, by taking $\phi=0$ and subtracting two prefix estimates. Consequently $\{8^h x\}\gg 8^{-h/2}$ and
$$
 J_h=\max(\{0\}\cup\{i\ge1:i+2+1/i\le8^h x\})
              =\lfloor8^h x\rfloor-2
$$
eventually. The sequence $b_h=J_{h+1}-8J_h$ of [N] is then $14+\epsilon_{h+1}$ eventually.

For $d_h=1/2-8^h x+J_h$, set
$$
 \mathcal D_x(q)=\sum_{h\ge0}d_h q^h,\qquad
 \mathcal I_x(q)=\sum_{h\ge0}d_h q^h/(\log x+3Dh).
$$
By [N, (5)][N], near the unit circle away from 1 we have
$$
              \mathcal D_x(q)=-\frac{q}{8q-1}f_x(q)
                        +\text{a holomorphic term}.                 \tag{4}
$$
Also $\mathcal I_x$ extends continuously from inside to every such arc. Indeed the exponential sums of $d_h$ up to n are $O(n^{2/3})$ uniformly on closed arcs away from 1 by $8(8^hx-J_h)-(8^{h+1}x-J_{h+1})=b_h$, multiplying by $e^{\mathrm i h\phi}$ and summing with bounded end terms. Partial summation with the decreasing weights $|q|^h/(\log x+3Dh)$ gives uniform convergence there up to the circle.

The left and right expressions of [N, §4][N] for $\mathcal A_x$, modulo locally holomorphic functions across the respective lines, are
$$
      3e^{-s_x}x^{-2-z}\mathcal D_x(2^{-2z-7}),\qquad
             -3e^{-s_x}x^{-3}\mathcal I_x(2^{z-10}).
$$
In particular the right-hand germ itself has a continuous trace on the nonexceptional arcs. The z-derivative of the last $\mathcal I_x$ is $(\mathcal D_x-(\log x)\mathcal I_x)/3$ at the same argument. Substituting (1)–(2) in (4) now gives
$$
 U_{x,\theta,N}(w)=T_{x,\theta,N}(w)+o(1),\qquad
 V_{x,\theta,N}(w)=T_{x,\theta,N}(w)+o(1),\qquad
 T_{x,\theta,N}(w)=\frac{1}{\sqrt N}
                \sum_{h\ge0}c_h e^{\mathrm i h\theta-wh/N}.          \tag{5}
$$
All errors are locally uniform: changing a holomorphic multiplier by $O(1/N)$ suffices even with the trivial $O(N)$ bound for the unnormalized sum. This proves the synchronization, including for arbitrary fixed choices of the local determinations.

### 3. Positive probability of every profile

The random analytic function argument is included for precision. A related Gaussian limit under disk automorphisms for complex random coefficients appears in [Ledoan–Merkli–Starr, Lemma 2.1][LMS]. Our variables are real, the angles are tested simultaneously and we will need almost sure subsequences as well as a deterministic set of phases.

First use independent uniform digits, i.e. normalized Lebesgue measure on a unit interval with integer endpoints. The $c_h$ have variance $\sigma^2=21/4$. For a fixed finite angle list the functions $T_{x,\theta,N}$ converge jointly in distribution, for compact convergence, to independent centered complex Gaussian analytic functions with
$$
      \mathbb E T(w)\overline{T(v)}=\frac{\sigma^2}{w+\bar v},
          \qquad \mathbb E T(w)T(v)=0.                             \tag{6}
$$
Indeed for angles $\theta,\theta'$ the first covariance before the limit is
$$
          \frac{\sigma^2/N}
           {1-\exp(\mathrm i(\theta-\theta')-(w+\bar v)/N)}.
$$
The second uses the sum of the angles and $w+v$. Thus the covariance limits follow uniformly on compact sets by our exclusions.

For details put $w=(1+u)/(1-u)$ and transform the functions to
$$
              B_N(u)=\frac{\sqrt 2}{\sigma(1-u)}
                         T_{x,\theta,N}\left(\frac{1+u}{1-u}\right).
$$
The limiting first covariance within an angle becomes $(1-u\bar v)^{-1}$ in disk coordinates. By the Cauchy formula any fixed list of Taylor coefficients has limiting covariances those of independent standard complex Gaussians (mean zero, mean square modulus 1, zero second moment). For any real linear combination of these coefficients' real and imaginary parts the summands are independent, centered, and individually $O(N^{-1/2})$, by the same circle estimate with radius fixed below 1. Their total variance converges, and the sum of absolute third moments tends to zero. Expanding the characteristic functions through second order proves the joint Gaussian limit, also for the infinite sums by square summability.

On every circle of radius $\rho<1$ the second moments of $B_N$ are uniformly bounded. The expected absolute Taylor tail on $|u|\le r<\rho$, in supremum norm, is therefore $O_\rho(\sum_{j>k}(r/\rho)^j)$ after degree k, by Cauchy's estimate in mean. This proves compact convergence in law by polynomial approximation, with limiting disk series having independent standard complex Gaussian coefficients. Equivalently one can test bounded Lipschitz functions for the metric of uniform convergence on an exhaustion by closed disks, truncating that metric and then the Taylor series.

This law gives positive mass to every nonempty open set of holomorphic profiles. On any smaller closed disk approximate each desired function by a Taylor polynomial, require its finitely many coefficients to prescribed accuracy, and use independence and the preceding tail bound to make the remaining tail small with positive probability. Transform back to $\mathbb H$. In particular any fixed finite collection of strict approximation requirements to given profiles on compacta has positive lower limiting probability when they specify one target per angle. The same holds jointly for independent phases.

In all these assertions one can restrict the sum defining T to
$$
       \lceil N^{1/4}\rceil\le h\le\lfloor N(\log N)^2\rfloor .       \tag{7}
$$
The discarded terms on $\Re w\ge c>0$ are bounded deterministically by $O(N^{-1/4}+\sqrt N\exp(-c(\log N)^2))$.

### 4. Almost every tuple

For uniform independent digits the failure probability at n in (3) is
$$
                           O(\exp(-c n^{1/3}))                       \tag{8}
$$
with an absolute $c>0$. Indeed at each fixed angle the real and imaginary sums have this bound at threshold $n^{2/3}/3$, by exponential Markov with tilt a small multiple of $n^{-1/3}$: each centered bounded summand has exponential moment $\le\exp(Ct^2)$ for $|t|\le1$. Use a mesh of width at most $n^{-3}$, since the derivative has size $O(n^2)$, and absorb the polynomial factor. This proves (3) almost surely.

Fix a tuple size and take independent uniform phases, so the digit sequences are independent. Given any nonempty open approximation test as in §3, take positive integers N growing so fast that the digit blocks (7) are disjoint. For the sums on these blocks the tests have probability uniformly bounded below for large N and are independent across N. Hence each test succeeds infinitely often almost surely. Take a countable family of tests: the angle lists in §1 are countable, and one may use approximations on
$$
       K_j=\{w\in\mathbb H: |(w-1)/(w+1)|\le 1-1/(j+1)\}
$$
to polynomials with rational real and imaginary parts in $(w-1)/(w+1)$ with positive rational tolerances. These give a base by Taylor approximation in the disk. Now (5), the deterministic errors in (7), and a diagonal choice give Theorem 2 for almost every tuple. The first digit here is the first after the point; the uniform choice of integer part on $(2,16)$ has no effect.

### 5. A full-dimensional perfect set

It is important that the phases in the second assertion need not be sampled independently. We give a construction.

Work inside a closed octal cylinder contained in the desired interval, fixing an integer part and an initial digit word. We use the compact digit space with the product topology before mapping back to real numbers. A task consists of:

* an integer l at least the length of the fixed word, an angle list as in §1 and a compact $K_j$;
* for **each** length-l prefix allowed by the fixed word, one rational-complex disk polynomial per angle;
* a positive rational tolerance.

Schedule every task infinitely often. At stage i, for each possible prefix, apply §3 to the open test requiring the block sums (7) to approximate all the assigned polynomials on $K_j$ within that tolerance. Under independent uniform digits the probability is bounded below by some $\delta_i>0$ for all sufficiently large N, simultaneously for all the finitely many prescriptions at this stage. The bound can be tiny; it is chosen before fixing $N_i$.

Choose $N_i$ so large that the block begins after all previous blocks and after the prefix involved, the probability bound holds, and
$$
             \sum_{k\le i}\log(1/\delta_k)
                       \le \big(\lceil N_i^{1/4}\rceil\big)^{1/4}.
                                                                    \tag{9}
$$
Take all intervening digits independently uniform. Given the digits so far, sample the new block with its uniform product law conditioned on the test for the actual prefix. This defines a probability on infinite digit strings. All scheduled conditions hold on its support since they concern only finitely many digits at a time, hence define closed as well as open sets in digit space.

Relative to the uniform law after the fixed word each new conditional block density is bounded by $1/\delta_i$, also when only part of the block has been seen, by marginalization. Thus every cylinder of length n has mass at most
$$
                         C\,8^{-n}\exp(n^{1/4}),                    \tag{10}
$$
using (9) for the last block started. By (8) and this same bound on relative masses, failures of (3) remain summable. Restrict to a positive-mass closed set where (3) holds for all $n\ge n_0$ for some fixed $n_0$; such a set exists by increasing $n_0$. Renormalize and take its support. It is compact, has no isolated points by (10), and maps injectively to irrational phases by (3). Its image is therefore compact and perfect. An interval of length $8^{-n}$ meets at most three level n cylinders, so its mass is $O_\delta(8^{-n(1-\delta)})$ for every $\delta>0$. Covering the support by intervals proves dimension 1.

Finally any finite tuple of distinct elements in this set is distinguished by some finite prefix length l. We can assign different targets to precisely those prefixes in a common task. As the tests recur infinitely often, the same diagonal argument as in §4 gives Theorem 2 for every such tuple. No intersection over uncountably many full-measure events has been taken.

### 6. Testing differential polynomials

Fix a tuple as above. In any small nonexceptional boundary segment the heights of the form (1) with admissible single angles are dense. By holomorphic convergence the profiles of (2) approximate arbitrary finite jets at $w=1$: simply prescribe polynomials in $w-1$ with the desired jets and use the Cauchy formula. In particular on the left, along subsequences at each such height, the simultaneous finite arrays
$$
       \left(N^{-j-1/2}
             \mathcal A_x^{(j)}(z_-+1/(2DN))\right)_{x,\,j\ge0}
                                                                    \tag{11}
$$
truncated at any fixed order have all complex arrays as cluster values. The factors $K_-(2D)^j$ are nonzero. On the right, the corresponding assertion is for
$$
       \left(N^{-j+1/2}
             \mathcal A_x^{(j)}(z_+-1/(DN))\right)_{x,\,j\ge1},       \tag{12}
$$
with factors $K_+(-D)^{j-1}$. Here the zero-order functions have their fixed continuous boundary values.

Suppose there is a nonzero polynomial identity as in Theorem 1. Work locally on a segment avoiding the exceptional heights and with all coefficients holomorphic, by clearing poles or shrinking. On the left give $\mathcal A_x^{(j)}$ weight $j+1/2$. Divide the identity by N to the maximum monomial weight. By (11) its top weighted polynomial with coefficients evaluated at the boundary point vanishes at **every** complex array. Thus each top coefficient vanishes on a dense set of the segment and so identically, a contradiction.

On the right first rule out identities involving only the zero-order functions. Choose one of smallest total degree if such identities exist, say
$$
                P(z,(\mathcal A_x(z))_x)=0 .
$$
The degree is positive. Differentiate once and divide by $\sqrt N$ at the points used in (12). The partial z-derivative with the other arguments held fixed stays bounded. By (12) all the partials of P in its function variables, evaluated on the boundary values, vanish at these heights. They vanish on the segment by continuity. Each such expression is holomorphic on the inside and continuous up to the segment, and therefore vanishes identically: extend by zero and apply Morera's theorem. At least one formal partial is nonzero, contradicting minimality.

For the general right-hand identity treat the zero-order functions as part of the coefficients. Give the positive-order symbols weight $j-1/2$. Again (12) forces each top coefficient evaluated on the continuous traces to vanish on a dense set. The same extension argument now gives a polynomial relation of order zero, just excluded. This proves Theorem 1. Finally, if a formal rational expression in these jets were to continue meromorphically across any point, subtract that local continuation and clear the formal denominator. Independence forces the numerator to be exactly the denominator times the local coefficient, so the expression was independent of the symbols. $\square$

[N]: two-natural-boundaries-from-the-phase-of-a-counting-function.md
[C]: which-natural-boundaries-can-cancel.md
[R]: a-sharp-remainder-at-every-phase.md
[LMS]: https://arxiv.org/pdf/1003.1951#page=3
