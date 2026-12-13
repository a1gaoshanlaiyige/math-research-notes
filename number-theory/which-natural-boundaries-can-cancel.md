# Which natural boundaries can cancel?
## Phase combinations for the inverse-logarithm coefficients of primitive weird pairs

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　把几个不同无理相位的系数相减，能不能消去自然边界？右边这条永远消不掉，不过发散可以推迟到任意阶导数。左边有唯一的配对比例，较小相位还须落在一个维数恰为 $2/3$ 的集合中。即使所有项都这样配对，左边的障碍也只向外退一格。这里允许的系数是整个复多项式，不限于常数。

### 1. Two different notions of cancellation

We use the germ $\mathcal A_x(z)$ from [Two natural boundaries][N]. To recall its origin, for fixed $2/3-\eta<\alpha<\beta<32/45$ as in [A sharp remainder][R], count primitive weird numbers
$$
 2^kpq\le N,\quad k\ge1,\quad p<q\ \text{odd primes},\qquad
 M^\alpha\le\operatorname{dist}(q,p\mathbb Z)<M^\beta,\quad M=2^{k+1}-1.
$$
Write this count as $W(N)$. For $2<x<16$ put
$$
 N=\lfloor8^J x/2\rfloor,\qquad D=\log 2,\qquad L=JD,\qquad
 s_x=\tfrac13\log(x/2).
$$
The coefficients of
$$
 \frac{(\log N)W(N)}{(\beta-\alpha)N^{1/3}}
    \ \sim\ (1+s_x/L)\sum_{n\ge0}a_n(x)L^{-n},
 \qquad \mathcal A_x(z)=\sum_{n\ge0} a_n(x)\frac{z^n}{n!}
$$
are defined explicitly in [R, §2][R]. These are genuine expansions at every phase on a common subsequence for all orders at that phase, and along all J almost everywhere. We work with the indicated coefficients, **not** an assertion that all J work at every phase.

Take m distinct irrational phases in $(2,16)$ and nonzero complex polynomials $P_x$. Put
$$
           F(z)=\sum_x P_x(z)\mathcal A_x(z).
$$
The restrictions to irrational phases and polynomial weights are for convenience: rational phases have only locally discrete singularities by [N, §5][N], and rational function weights can be treated by clearing denominators.

Write
$$
\begin{split}
 J_h(x)&=\max(\{0\}\cup\{i\ge1:i+2+1/i\le x8^h\}),\\
 d_h(x)&=\tfrac12-x8^h+J_h(x),\qquad
 b_h(x)=J_{h+1}(x)-8J_h(x).
\end{split}                                                         \tag{1}
$$
The $b_h$ are bounded integers. The $d_h$ are bounded but in general not a finite alphabet.

**Theorem 1 (right).** The line $\Re z=10$ is always a natural boundary of F. More precisely, put $c_x(z)=e^{-s_x}x^{-3}P_x(z)$, and let k be the first nonnegative integer for which the sequence of polynomials
$$
              h\longmapsto\sum_x c_x(z)(\log x)^k b_h(x)
                                                                    \tag{2}
$$
is not eventually periodic. Then $0\le k\le m-1$. Away from a discrete set of heights, F and all derivatives through order k have local $L^2$ boundary values, but the derivative of order $k+1$ has unbounded local $L^1$ norms on every interval. The bound $m-1$ is attained for every m, even with constant weights.

In particular the irrational germs are linearly independent over $\mathbb C(z)$, even modulo germs admitting continuation with at most locally discrete singularities in the plane: no nonempty finite combination as above can have that property.

**Theorem 2 (left).** The line $\Re z=-7/2$ is a natural boundary of F except exactly when the terms can all be grouped into pairs
$$
  (x,4x),\quad 2<x<4,\qquad P_{4x}=-2^{-4/3}P_x,\qquad
           J_h(x)-2J_{h-1}(4x)\ \text{eventually periodic}.           \tag{3}
$$
In the exceptional case F continues across this line away from locally discrete singularities and has its next natural boundary at $\Re z=-5$. The set of eligible irrational smaller phases x in (3) has Hausdorff dimension $2/3$, also locally in every open subinterval of $(2,4)$.

Here the continuations are from the strip containing zero and along paths avoiding locally discrete singularities until the stated boundary is reached. All statements hold for every such determination. On the left the function itself has unbounded local $L^1$ norms at the asserted natural boundary. Local $L^2$ values mean convergence in that norm on compact intervals of heights not meeting the discrete exclusions. Unbounded local $L^1$ means that the limsup of the integral of the absolute value is infinite on every such nondegenerate interval as the line is approached horizontally from inside.

### 2. Several offsets and a finite alphabet

We give a useful variant of the finite-alphabet theorem. For one offset and scalar coefficients compare [Breuer–Simon, Theorem 5.1][BS].

**Lemma 3.** Let $\tau_j$ be finitely many distinct numbers in $[0,1)$ and take polynomials $a_{hj}$ in a fixed finite set. The function
$$
        G(w)=\sum_{h\ge0,j} a_{hj}(w)e^{-(h+\tau_j)w}
                 \quad(\Re w>0)
$$
is meromorphic across the imaginary axis if the sequence of polynomial vectors is eventually periodic. Otherwise on every bounded interval of positive length there,
$$
                  \limsup_{\epsilon\downarrow0}
                  \int_I|G(\epsilon+\mathrm i t)|\,dt=\infty .       \tag{4}
$$

*Proof.* The first assertion follows by geometric summation. Suppose there is a local bound contrary to (4). The boundary series with $w=\mathrm i t$ converges in distributions by repeated integrations by parts, and is the distributional limit from the right. We first check it is locally an $L^1$ function inside I.

Multiply by a smooth cutoff supported in an open subinterval of length less than $2\pi$ and periodize. This gives a finite measure by the assumed bound. In the Fourier convention with modes $e^{-\mathrm i n t}$, the negative-index coefficients decay faster than any power, again by integrations by parts summing the bounds in $1+|n|+h$. Subtract that smooth part. The remaining measure, having only nonnegative indices, is absolutely continuous. Here are details to recall this last fact. Its series f in the disk has uniformly bounded radial $L^1$ norms by the Poisson kernel. If not identically zero, take radii R tending to 1 avoiding zeros on the circle. Divide $f(Rz)$ by the finite Blaschke product of its zeros in the disk and take the analytic square root of the quotient. This root and its product with the Blaschke product both have bounded squared $H^2$ norms, by the $L^1$ bound. On a subsequence they converge on compacta to $H^2$ functions, by the coefficient bounds and diagonal extraction. Their product is f. Parseval gives radial $L^2$ convergence of each factor, hence radial $L^1$ convergence of f. Its limiting density has the desired Fourier coefficients. Varying the cutoff proves the claim.

If the sequence is not eventually periodic, for every large n there are indices $H_n,K_n\ge n$ with the preceding n vectors identical but the vectors at $H_n,K_n$ distinct. Otherwise the last n vectors would determine the next by a finite deterministic rule. Extract a common subsequence so that all vectors at each fixed displacement from these indices stabilize separately. On the interval the two modulations of the boundary distribution by $e^{\mathrm i H_nt}$ and $e^{\mathrm i K_nt}$ both tend weakly to zero on smooth compactly supported tests by the Riemann–Lebesgue lemma. Passing to the difference and using the summable integration-by-parts bounds at each displacement, we obtain a zero boundary distribution there for
$$
           \sum_{h\ge0,j} A_{hj}(w)e^{-(h+\tau_j)w},                 \tag{5}
$$
where the polynomial vectors are differences of the two limits. Negative displacements cancel, and the vector at 0 is nonzero.

For clarity, zero trace forces (5) to vanish. A twice primitive of each term of positive frequency $\gamma=h+\tau_j$ can be chosen as the same exponential times a polynomial with coefficients $O(\gamma^{-2})$ as $\gamma\to\infty$, by inverting $(\partial_w-\gamma)^2$ on bounded-degree polynomials. Integrate the possible frequency zero separately. The sum of these primitives is continuous up to the boundary on compact sets, with affine trace on our interval since the second distributional derivative there vanishes. Subtract that affine function of w and extend by zero across the interval, obtaining a holomorphic extension by Morera's theorem. It vanishes identically, so (5) is zero. This is impossible by taking real w tending to infinity and singling out the least frequency with nonzero polynomial. The frequencies are distinct. $\square$

The same obstruction persists in the presence of errors bounded in local $L^1$, and under multiplication by a holomorphic factor nonvanishing on the interval. In applications we may always take a smaller interval avoiding any prescribed locally finite set of points.

### 3. Derivative order at the right boundary

Set
$$
 \mathcal D_x(q)=\sum_{h\ge0}d_h(x)q^h,\qquad
 \mathcal I_x(q)=\sum_{h\ge0}\frac{d_h(x)q^h}{\log x+3Dh},\qquad
 \mathcal B_x(q)=\sum_{h\ge0}b_h(x)q^h .
$$
We will use [N, (5)][N]:
$$
 \mathcal D_x(q)=\frac{1}{2(1-q)}
             -\frac{q\mathcal B_x(q)-(x-J_0(x))}{8q-1}.              \tag{6}
$$
Recall that $x=J_0(x)+\mathcal B_x(1/8)/8$, so no $\mathcal B_x$ here has an eventually periodic coefficient sequence. If all sequences (2) for $k=0,\ldots,m-1$ were eventually periodic then taking a common period and inverting the Vandermonde matrix at the distinct $\log x$ would contradict this. Thus k exists as asserted.

Near the right line put $q=2^{z-10}$. Modulo terms holomorphic across every compact interval of heights avoiding $(2\pi/D)\mathbb Z$, [N, §§3–4][N] gives
$$
                 F(z)=-3\sum_x c_x(z)\mathcal I_x(q).
$$
In taking derivatives, write
$$
 T_x c=c'-\tfrac13(\log x)c,\qquad
      (c\mathcal I_x(q))'=(T_x c)\mathcal I_x(q)+\tfrac13 c\mathcal D_x(q).
$$
For each $0\le j<k$, the sequence $\sum_x (T_x^j c_x)b_h(x)$ is eventually periodic, by expanding the power and differentiating the polynomial coefficients in the periodic sequences. At $j=k$ it is nonperiodic, since the highest power of $\log x$ gives (2) times $(-1/3)^k$. Thus by (6), $\sum_x (T_x^j c_x)\mathcal D_x(q)$ extends across the line except at a discrete set for $j<k$. For $j=k$ it satisfies (4) in the variable $w=(10-z)D$, by (6) and Lemma 3 with offset zero. Consequently the derivatives through order k are, modulo locally holomorphic terms,
$$
                        -3\sum_x (T_x^j c_x)\mathcal I_x(q).
$$
These have local $L^2$ traces by Parseval. One more derivative gives the claimed $L^1$ obstruction.

To attain the upper bound choose m distinct dyadic translates of an irrational number with the same sufficiently far base-eight digits, all in $(2,16)$, those digits restricted to 1 and 3. The fractional parts of $8^h x$ are then uniformly away from zero for all large h, so $J_h(x)=\lfloor8^h x\rfloor-2$ and the sequences $b_h$ agree eventually. Choose nonzero constants $c_x$ annihilating the powers of $\log x$ through order $m-2$ but not $m-1$, for example
$$
                       c_x=\prod_{y\ne x}(\log x-\log y)^{-1}
$$
by polynomial interpolation. This proves Theorem 1.

### 4. The only possible pairs

Near the first left line $z_L=-7/2$ take $w=2D(z-z_L)$ and $q=e^{-w}$. By [N, §§3–4][N], up to terms holomorphic across the line away from the indicated discrete set, F equals
$$
    3\sum_x e^{-s_x}x^{-2-z_L}P_x(z)e^{-\tau_x w}\mathcal D_x(q),
                     \qquad \tau_x=\log_4 x.                         \tag{7}
$$
Take out the integer parts of $\tau_x$ as powers of q. Equation (6) replaces each $\mathcal D_x$ by $\mathcal B_x$ up to a common multiplier and terms with at most discrete singularities. By Lemma 3, continuation through any open arc requires, separately for each offset modulo one, that the resulting polynomial sequence be eventually periodic. This is also sufficient away from discrete points and provides continuation of (7) to the whole plane with at most discrete poles.

A singleton cannot qualify. With $2<x<16$ the only remaining groups are pairs $x,4x$ as in (3). Their condition, after removing a common power of q and nonzero constants, is eventual periodicity of
$$
               P_x(z)b_h(x)+2^{7/3}P_{4x}(z)b_{h-1}(4x).              \tag{8}
$$
The multiplier is $4^{-1/3}4^{-2-z_L}$. Subtract across an eventual period. Since $b_h(x)$ is not eventually periodic, there is a nonzero integer difference at some arbitrarily large h. Hence $2^{7/3}P_{4x}/P_x$ is a rational constant a. Evaluating the eventually periodic series $\mathcal B_x(q)+a q\mathcal B_{4x}(q)$ at $1/8$ gives the necessary condition
$$
                         (1+a/2)x\in\mathbb Q.
$$
Thus $a=-2$. By (1) the remaining condition is precisely that $H_h=J_h(x)-2J_{h-1}(4x)$ be eventually periodic: its forward difference $H_{h+1}-8H_h$ is the scalar sequence in (8) after division by $P_x$. Here $H_h$ is bounded, so a periodic difference implies a periodic tail by iterating the difference relation backwards. These are exactly (3).

For the dimension claim write $Y=8^h x$. Unless $\{Y\}\le C8^{-h}$ for a sufficiently large absolute constant C, both cutoffs at $Y,Y/2$ are the respective floors minus 2, for all large h. In this case
$$
                     H_h=2+(\lfloor Y\rfloor\bmod 2).
$$
The limsup of the exceptional sets has dimension at most $1/2$, by covering at level h with $O(8^h)$ intervals of length $O(8^{-2h})$. Elsewhere (3) requires eventual periodicity of the parity of the octal digits. There are countably many fixed parity tails, each giving dimension at most $\log 4/\log 8=2/3$ by cylinder counts. Conversely choose any finite prefix specifying an octal subinterval and allow the four odd digits thereafter. Both floor formulas then hold eventually. This set has dimension $2/3$: equal mass on the four choices gives any interval of length $8^{-n}$ mass $O(4^{-n})$ by intersection with at most three level n cylinders. Removing the countably many rationals does not affect the bound.

### 5. The second left line

We finish by proving that no further retreat of the left boundary is possible. Assume (3) throughout. The endpoint series in (7) have now been combined into functions meromorphic in the plane. To cross the next strip we need one more order of [N, (7)–(10)][N]. We give the calculation, since replacing a shifted endpoint by an unshifted one would change the answer.

Set $z_*=-5$, $w=2D(z-z_*)$, $q=e^{-w}=2^{-2z-10}$. Near this line, after summing and setting aside the already continued terms, the contribution of phase x without its weight $P_x$ is
$$
  3e^{-s_x}x^{-3-z}\left[
   -\frac{2+z}{2}\sum_{h\ge0}(d_h(x)^2-1/12)q^h
           -(1+z)\mathcal D_x(q)+\mathcal I_x(q)\right],             \tag{9}
$$
modulo terms continuing through the line off discrete points. In particular the continued sum is defined up to this boundary from inside.

To verify (9), for $i\ge2$ use the summand in [N, (9)][N]:
$$
 2i^{-2-z}M_z(1/i)
       +\frac{2(i^{-2-z}-i^{-2})}{\log i}B_z(1/i),
 \quad M_z(v)=(1+v)^{-1-z},\quad B_z(v)=M_z(v)\log(1+v).
$$
In the part depending on $i^{-z}$ keep the Taylor terms through degree two in both functions; $M_z=1-(1+z)v+O(v^2)$ and $B_z=v+O(v^2)$. The part without $i^{-z}$ already gives a normally convergent sum near both left lines. With $Y=8^h x$, the upper endpoint contributions in Euler–Maclaurin for the power $i^{-p}$ beyond the unshifted integral start with
$$
                  d_h Y^{-p}-\frac{p}{2}(d_h^2-1/12)Y^{-p-1}.
$$
Indeed the quadratic polynomial in the displacement $\Delta=Y-J_h$ is $\Delta^2-\Delta+1/6$. Subtract the same contributions at the lower endpoint $Y/8$ using $d_{h-1}$. With the weight $2^{h(z-1)}$ this subtraction contributes precisely the factor $1-2^{z-1}$ up to initial terms, canceling the denominator in [N, (4)][N].

The second contribution at $p=2+z$ and the first at $p=3+z$ give the first two terms of (9). In the logarithmic part write $1/\log i=\int_0^4 i^{-t}\,dt+i^{-4}/\log i$. The first endpoint contribution at $p=3+z+t$ gives $\mathcal I_x(q)$ after extending that endpoint integral to infinity, with holomorphic error near the line. The unshifted integrals have only locally discrete singularities by the integral argument of [N, §4][N]. All remaining errors depending on $i^{-z}$, before the weight, are $O(8^{-h(4+\Re z)})$ on compact parameter sets, summable after weighting for $\Re z>-13/2$. This establishes (9) and continuation from the previous strip.

Now compare the two members of a pair. The ratio of the prefactors including the two polynomial weights is
$$
                    -2^{-4/3}4^{-1/3}4^{-3-z}=-4q .
$$
Use
$$
           u_h=d_h(x)-2d_{h-1}(4x)=H_h-\tfrac12 .
$$
It is eventually periodic. Then, writing $d=d_h(x)$, the differences entering (9) are
$$
 d^2-4d_{h-1}(4x)^2=2u_hd-u_h^2,\qquad
 d-4d_{h-1}(4x)=-d+2u_h .
$$
The $\mathcal I$ terms have bounded local $L^2$ norms. Periodic terms give at most discrete poles. It remains, up to a nonzero scalar for each pair, to sum
$$
  e^{-\tau_x w}P_x(z)\sum_h
             [\,1+z-(2+z)u_h\,]\,d_h(x) q^h                        \tag{10}
$$
over the smaller phases. The bracket is a nonzero polynomial for **every** value of $u_h$.

Choose a common eventual period r for the finitely many $u_h$. Multiply the sum by $8^r q^r-1$. In (10) this replaces $d_h(x)$, apart from finitely many terms, by
$$
                8^r d_{h-r}(x)-d_h(x)
                      =(8^r-1)/2+8^r J_{h-r}(x)-J_h(x).
$$
This is a finite alphabet and is not eventually periodic, by the same bounded backward recurrence argument and (6), or directly since an eventually periodic $d_h$ would force x rational by (1). Multiplication by the nonzero periodic polynomial factors cannot make it periodic, as one can take a common multiple of the two putative periods and cancel. The smaller phases have pairwise distinct $\tau_x\in(1/2,1)$. Lemma 3 now gives the strong obstruction at $-5$ even with the bounded local $L^2$ errors. This proves Theorem 2. $\square$

[N]: two-natural-boundaries-from-the-phase-of-a-counting-function.md
[R]: a-sharp-remainder-at-every-phase.md
[BS]: https://web.ma.utexas.edu/mp_arc/c/10/10-29.pdf#page=12
