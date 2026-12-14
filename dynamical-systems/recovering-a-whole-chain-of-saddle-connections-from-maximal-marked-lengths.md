# Recovering a whole chain of saddle connections from maximal marked lengths
## Three sequences at one saddle, two at two saddles, one at three or more

*Research draft. Not externally reviewed or formally verified.*

> **导读**　一张凸台球桌上，最长的五角星附近可能有一条轨道，过去无限接近五角星，兜个圈子，未来又无限接近它。只测最长多边形的周长，能不能连那一圈怎样走都读出来？
>
> 在下述解析、唯一衔接、横截和非退化条件下，能读出整条轨道附近的动力学，精确到保面积的解析换坐标和一次整体反向。不是把桌子本身还原。单条最长周期轨时，测量只需三串标号，每串里甚至可以漏掉任意多项，只要剩下无穷多项。多条并列最长轨道之间的衔接也有对应结论，此时用不共振条件替换局部非线性条件。
>
> 真正的限制在“最长”两字。没法要求一条最优轨道先在原处等十圈，下一次只等五圈。它会尽量平分等待时间。我们用同一指数尺度上不同次数的多项式恢复第二个自变量，再从三次绕行的二阶响应，分出两次绕行完全看不见的反对称项。

### 1. Data and result

Let f be the collision map of a bounded planar strictly convex billiard with regular real analytic boundary. The data $`L_{P,Q}`$ are the **maximum** perimeters of Q-step inscribed polygons of winding P, with lifted parameter increments in $`[0,1]`$ in a positively oriented period-one boundary parameter. The maxima are interior. We fix a reduced $`v=p/q\in(0,1)`$, and set

```math
 0<b<q,\quad pb\equiv -1\pmod q,\quad h_*=(1+pb)/q,\qquad
 (P,Q)=(pA+dh_*,qA+db).
                                                                    \tag{1}
```

Thus $`qP-pQ=d`$. We use only the following three sequences, all with coprime markings:

```math
  d=1:\ A=n,\qquad d=2:\ A=2n+1,\qquad d=3:\ A=3n+1 .
                                                                    \tag{2}
```

Here n runs through sufficiently large positive integers.

Our assumptions at v are:

1. All maximizing orbits are hyperbolic. Let r be their number, counting cyclic permutations once. Write $`e^{\ell_j}`$ for the expanding eigenvalues of the q-step returns. The numbers $`1/\ell_j`$ are linearly independent over the rationals.
2. In each gap between adjacent maximizing sites there is just one increasing minimizing connection, modulo shift by q steps with the lift corrected. This connection is transverse. Section 2 specifies the minimization. Uniqueness is **not** asked of all intersections of the invariant manifolds.
3. Only if $`r=1`$: the local return in symplectic normal form (5) is not linear, i.e. $`\Phi`$ is not constant. We do not require the first nonlinear coefficient to be nonzero.

Write K for the compact invariant set consisting of the maximizing orbits and all these connecting orbits. This is a cyclic chain of r saddles (periodic orbits) with r connecting orbits, homoclinic for $`r=1`$. We keep every collision, not just those at a Poincaré section.

**Theorem 1.** Within this class the data (2) determine r, the cyclic order of the labeled multipliers up to reversal, and the real analytic symplectic dynamics **as a germ along K**, up to simultaneous reversal. Precisely, between two tables with the same data there is a real analytic diffeomorphism between neighborhoods taking one K onto the other, with one of the following relations as germs there:

```math
  \Psi f=\widetilde f\Psi,\quad\Psi^*\widetilde\omega=\omega,
  \qquad\text{or}\qquad
  \Psi f=\widetilde f^{-1}\Psi,\quad\Psi^*\widetilde\omega=-\omega .
                                                                    \tag{3}
```

Here $`\omega`$ is the canonical area form. Equivalently one can allow mirroring the second table and use only the first relation: combine velocity reversal with reflection of the table. This combination preserves the marking and takes the increasing connections to increasing connections after reversing their time and spatial orders.

The whole first sequence alone determines r. When comparing tables with the same r one needs only:

* $`r\ge3`$: the first sequence;
* $`r=2`$: the first two sequences;
* $`r=1`$: all three, but on **any unbounded set of n for each**, not necessarily the same sets.

In every case equality can be weakened to differences $`O_B(e^{-Bn})`$ for every $`B>0`$ on the samples in question. No lengths or linearized traces of prescribed nonmaximizing polygons are used.

**Theorem 2.** There is also a smooth version: for $`C^\infty`$ boundaries under the stated hypotheses, with a nonconstant **Taylor series** in assumption 3, the same samples determine the Taylor series of the normal forms and of the complete excursion maps, modulo the choices in §§2–3 and overall reversal. This gives a compatible conjugacy to infinite order along K, not necessarily an actual smooth conjugacy on open sets. For a fixed rational the single-saddle hypotheses with $`\Phi'(0)\ne0`$ hold on an open dense subset of smooth positively curved tables, also open dense among real analytic positively curved tables in the relative smooth topology. Nonresonant tied examples exist in the analytic class for every r.

**Related work and scope.** For analytic open dispersing billiards, see [De Simoi, Kaloshin and Leguil](https://arxiv.org/pdf/1905.00890#page=13) and especially [Osterman, Theorem A and the discussion on p. 4](https://arxiv.org/pdf/2208.12244#page=4) ([journal article](https://www.aimsciences.org/article/doi/10.3934/jmd.2023025), [addendum](https://www.aimsciences.org/article/doi/10.3934/jmd.2024014)). The method of recovering a gluing map as well as a normal form from long orbits is central there. In that symbolic setting two independent waiting times are available. Here the marking gives no such freedom. For the convex case, work of Kaloshin, Leguil and Zhang on analytic conjugacy near a hyperbolic set has been announced; see [Zhang's workshop abstract](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/) and [Fierobe, Kaloshin and Sorrentino, §1.3(iv)](https://link.springer.com/article/10.1007/s00039-026-00760-2). We have not compared the full arguments or exact hypotheses of that work. No priority claim is intended. Our statements specify the sparse markings, the treatment of ties and the ambiguities; they concern neither recovery of a general table up to isometry nor the Laplace spectrum.

We use the order and compactness results in
[P, *The prefactor in the marked length spectrum of a convex billiard*](the-prefactor-in-the-marked-length-spectrum-of-a-convex-billiard.md),
including its inputs from
[W, *The winding factor in the marked length spectrum of a convex billiard*](the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md).
For the one-saddle recovery of the local normal form alone, without the last two assumptions in the analytic case, see
[F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md).
These are companion arguments, not additional measurement hypotheses.

### 2. Which excursions occur?

Use a regular positive period-one parametrization $`\gamma`$ and the generating function $`S(s,t)=-|\gamma(t)-\gamma(s)|`$ on $`0\le t-s\le1`$. The initial and terminal momenta are $`-S_1,S_2`$, and $`\omega=ds\wedge d\xi`$ with momentum $`\xi`$. Let $`\beta(P/Q)=-L_{P,Q}/Q`$ and use its continuous convex extension. The first sequence, even on any unbounded subsequence, yields

```math
 \begin{split}
 \beta(v)&=\lim -L_{P,Q}/Q,\qquad c=\beta'_+(v)/q
                  =\lim(-L_{P,Q}-Q\beta(v)),\\
 D_d(A)&=-L_{P,Q}-Q\beta(v)-dc\longrightarrow0 .
 \end{split}                                                        \tag{4}
```

The last line is for fixed d by (1) and convexity. These centering constants agree under the comparison in Theorem 1.

We recall the needed input from [P, §§2,4]. The finitely many maximizing sites per turn are isolated with lifts $`a_i<a_{i+1}`$, $`a_{i+rq}=a_i+1`$. A billiard step advances their indices by $`rp`$; hence the index modulo r identifies the orbit. A connection in gap i is a path z minimizing the excess action with

```math
 z_{nq+t}-np\longrightarrow
 \begin{cases} a_{i+trp}&(n\to-\infty),\\
               a_{i+1+trp}&(n\to+\infty),\end{cases}
       \qquad 0\le t<q.
```

Sum the action minus $`q\beta(v)`$ per block of q steps. Equivalently subtract on each block the integral in [P, (7)], which makes every term nonnegative and telescopes to a fixed total for the specified ends. A minimizing connection reflects, and lies strictly between its two periodic endpoints at all times. The operation $`Tz=\tau^q z-p`$, with $`(\tau z)_t=z_{t+1}`$, strictly increases each parameter; translating by any integer in space and shifting in time carry connectors to connectors of the corresponding gaps. Transversality means the unstable manifold of the first periodic phase and the stable manifold of the second meet transversely along z.

Choose one representative $`z^j`$ in each gap $`0\le j<r`$. For a large fixed integer R follow it from time $`-Rq`$ to $`Rq`$, adding b steps at the final gap $`j=r-1`$. These r **excursions** will be used in precisely this order. In charts at the indicated base phases $`a_j`$, the j-th one has duration $`l_j=2Rq+b[ j=r-1]`$ and chart offset $`2Rp+h_*[j=r-1]`$ in the lift, since $`a_{r+brp}=a_0+h_*`$. In particular it maps a neighborhood at the outgoing tail of j to one at the incoming tail of $`j+1`$ modulo r.

Here and below brackets denote indicators. For fixed d every maximizing polygon in (1) for large A makes d circuits of these excursions, up to small changes of their starting states. Between excursions it spends $`k_i=N_i-2R`$ local **q-step returns** at site $`j=i\bmod r`$ before excursion i, where $`i=0,\ldots,dr-1`$ in cyclic order, $`N_i`$ are integers tending to infinity, and $`\sum_i N_i=A`$.

Here are details to verify the claim, including the phase of the last gap. Repeat the original polygon q times, again maximizing. The q-step sample, with p subtracted per block, is strictly increasing for every sampling offset. Over Q blocks the extra winding is d. By the lower-bound argument of [P, Lemma 5] with $`m=d`$, crossings of successive gap midpoints are separated by block distances tending to infinity, and on fixed windows around each crossing the limits are minimizing connections. This follows by extracting simultaneous limits, using the shrinking of every crossing at a maximizing site and the fact that the minimum total limiting excess is the sum of the gap minima. This assertion includes convergence of momenta by interiority. We may pass to subsequences throughout to check localization.

Fix a time origin with gap zero centered on $`z^0`$, adjusting by a bounded number of blocks to select that representative. For $`i=mr+j`$, a center of gap i at block index $`M_i`$, after moving forward by $`mb`$ individual steps and subtracting $`mh_*`$ in addition to $`pM_i`$, limits to a connector in gap j:

```math
                     i+mbrp-mh_*rq=j.
```

By uniqueness we may adjust $`M_i`$ by a bounded integer so the limit is precisely $`z^j`$. Equivalently choose a strict crossing threshold between the block entries $`-1,0`$ of each representative. At $`i=dr`$ the prescribed center has actual time $`Q=qA+db`$, with lift correction P, by periodicity. It represents the indicated gap: moving back by $`db`$ in the limit about this center gives a connector in gap $`dr`$ before correcting the seam. Thus take $`M_0=0,M_{dr}=A`$. Centers are at $`qM_i+mb`$. Subtracting excursion durations gives the stated count with $`N_i=M_i-M_{i-1}`$, using cyclic extension $`M_{i+dr}=M_i+A`$.

After the cuts, all q-step sites of a local segment, with successive p's removed, lie between the two ends by monotonicity. These ends are as close as desired to the specified site for R large, then A large. The minimizing q-step pieces with both ends near that site are close to the periodic pieces by compactness and uniqueness for the pinned periodic pair [P, §2]. This justifies using small phase-space boxes on entire local segments. Conversely, a closing orbit with the prescribed excursions and large local times has the correct marking: the total offset is $`2Rprd+dh_*+p\sum_i k_i=P`$, and steps are interior. We only need it to be a competitor, not necessarily a maximizer.

### 3. An exact stationary action

Choose symplectic normal coordinates separately at the base phases. For the analytic hyperbolic normal form of Moser see [De Simoi, Kaloshin and Leguil, p. 18](https://arxiv.org/pdf/1905.00890#page=18); for the smooth version see [Erchenko, Vinhage and Yang, Theorem 2.8](https://www.math.utah.edu/~vinhage/contact%20normal%20forms.pdf#page=7) and their [local formulation on p. 11](https://www.math.utah.edu/~vinhage/contact%20normal%20forms.pdf#page=11). As in [F, §3], the local q-return is

```math
 F_j(X,Y)=(X e^{-\Phi_j(I)},Y e^{\Phi_j(I)}),\qquad
 I=XY,\quad \Phi_j(0)=\ell_j,\quad H_j(I)=\int_0^I\Phi_j(s)\,ds .
                                                                    \tag{5}
```

Use $`dX\wedge dY`$. Both positive axes can point towards increasing boundary parameter. Indeed, for the generating function h of the local q-return at the periodic site, the stable and unstable eigenvectors with unit position have respective momentum components $`-h_{11}+B e^{-\ell_j}`$ and $`-h_{11}+B e^{\ell_j}`$, $`B=-h_{12}>0`$, by [P, (6)]. Their determinant is positive. Thus the outgoing limiting cut has $`X=0,Y=w_*>0`$; the incoming one at the next site has $`X=u_*<0,Y=0`$.

Denote the excursion map by $`G_j`$. On its graph use

```math
     (I/w,w)\ \longmapsto\ (u,J/u),\qquad
     R_j(I,J)=\log w,\qquad L_j(I,J)=\log(-u).
```

Here $`L_j`$ without a second index denotes a local logarithm, not a length. Indeed $`I,J`$ are coordinates: varying w at $`I=0`$ changes J to first order by $`u_*\partial_Y(G_j)_2(0,w_*)\ne0`$, by transversality. In these variables the area forms at the two ends are $`dI\wedge dR_j`$ and $`-dJ\wedge dL_j`$, respectively. Hence there is a generating function $`S_j`$, distinct from the chord function S, satisfying

```math
 (S_j)_1=R_j,\qquad (S_j)_2=L_j,\qquad S_j(0,0)=0,\qquad
                 (S_j)_{12}(0,0)\ne0 .                            \tag{6}
```

The nonvanishing is the inverse derivative with respect to J just computed. In particular $`S_j`$ recovers the entire graph germ, not just the displacement of an axis.

The change of normal coordinates

```math
        (X,Y)\longmapsto(Xe^{-g_j(I)},Ye^{g_j(I)})
```

commutes with (5) and preserves area. It adds

```math
                      B_j(I)-B_{j+1}(J),\qquad B_j'=g_j,\quad B_j(0)=0
                                                                    \tag{7}
```

to $`S_j`$. We call (7) a gauge. Increasing R by one subtracts $`H_j(I)+H_{j+1}(J)`$ from $`S_j`$, by one additional local return on each side.

Extend site and edge functions periodically with period r. For a word of length $`dr`$ as in §2 let

```math
 \begin{aligned}
 \mathcal S(I)&=\sum_i S_i(I_i,I_{i+1}),\qquad C_i(I)=\partial_{I_i}\mathcal S(I),\\
 \mathcal D(I;k)&=\sum_i\{I_i(\log(-I_i)-1)+k_i H_i(I_i)\}-\mathcal S(I).
 \end{aligned}                                                      \tag{8}
```

This includes a loop when $`dr=1`$, in which both endpoint derivatives count. Matching the local segments is exactly stationarity in the variables $`I_i<0`$:

```math
             \log(-I_i)+k_i\Phi_i(I_i)=C_i(I).
                                                                    \tag{9}
```

Indeed, if $`u_i<0`$ is the incoming X at that site and $`w_i>0`$ its outgoing Y, then $`C_i=\log(-u_iw_i)`$ and $`I_i=u_iw_i e^{-k_i\Phi_i(I_i)}`$. These equations put all the intermediate local iterates in the boxes, since absolute X decreases and absolute Y increases there.

**Action identity.** At a small solution of (9) the centered cost in (4) for the corresponding orbit is the stationary value of (8). In particular minimization over the admissible integer allocations uses these values, not minimization of (8) over I.

To prove it, correct all segment actions by endpoint coboundaries so that the one-form $`\xi\,ds`$ in a box becomes $`Y\,dX`$, which has the same differential. The action differential is terminal minus initial one-form by reflection. The corrected local return contributes $`q\beta(v)+H_i-I_i\Phi_i`$, as can be seen by differentiation and evaluation at zero. The excursion contributes, up to a constant,

```math
                    I R_j+J L_j-I-S_j :
```

the differential is $`I\,dR_j+J\,dL_j-dI`$, since the initial form is $`dI-I\,dR_j`$ and the terminal one $`J\,dL_j`$. Adding and using (9) gives (8) up to a constant per circuit, independent of the allocation. On maximizing polygons for $`d=1`$ the times tend to infinity. In boxes with $`\Phi_i>\ell_i/2`$, $`I_i=O(e^{-\ell_i k_i/2})`$, so (8) tends to zero there. By (4) the centering makes the constant zero.

For every integer allocation with all $`k_i`$ sufficiently large there really is a closing solution. More generally use variables

```math
   t_i=e^{-\ell_i k_i},\qquad z_i=k_it_i,\qquad I_i=t_i y_i,\qquad
   \psi_i(s)=\frac{\Phi_i(s)-\ell_i}{s}.
```

The divided difference has its removable value at zero. Equations (9) become

```math
 \log(-y_i)+z_i y_i\psi_i(t_i y_i)= C_i(t y),\qquad
                    y_i(0,0)=-a_i^*,\quad a_i^*=\exp C_i(0)>0,      \tag{10}
```

where $`ty`$ is coordinatewise multiplication and the starred constants depend only on the site type. The implicit function theorem at this diagonal nonsingular system gives a unique solution near these values in **independent** small t,z, analytic in the analytic case. It includes all the maximizing solutions, because the preceding exponential bound gives $`k_iI_i\to0`$ and then (9) gives the indicated limits for $`y_i`$.

At the solution the stationary value has the same regularity at zero: use

```math
 D(t,z)=\sum_i\left\{t_i y_i(\log(-y_i)-1)
                +z_i t_i y_i^2\,\chi_i(t_i y_i)\right\}-\mathcal S(ty),
 \qquad \chi_i(s)=\frac{H_i(s)-\ell_i s}{s^2}.
                                                                    \tag{11}
```

In particular for physical times,

```math
             D=\sum_i K_i e^{-\ell_i N_i}+o\left(\sum_i e^{-\ell_i N_i}\right),
                   \qquad K_i=e^{2R\ell_i}a_i^*.                   \tag{12}
```

The constants $`K_i`$ are independent of R, and repeated copies use the same constants. Changing the representative $`z^j`$ to $`T^{s_j}z^j`$ multiplies $`K_j`$ by $`e^{\ell_j(s_j-s_{j-1})}`$ under a simultaneous change at all sites: the outgoing w at j gains $`e^{s_j\ell_j}`$ and the incoming $`-u`$ gains $`e^{-s_{j-1}\ell_j}`$. One takes R large enough after any such change.

### 4. Decoding the waiting times

Write

```math
    \sigma=\sum_j 1/\ell_j,\qquad \omega_j=1/(\sigma\ell_j),\qquad
    B(n)=\min_{N\in\mathbb Z^r,\ \sum N_j=n}
                         \sum_j K_j e^{-\ell_j N_j}.                \tag{13}
```

Here $`\omega_j`$ denotes a weight, not the area form. For (2), rounding $`\omega_j n`$ in each circuit and adjusting at most a bounded number of units gives an $`O(e^{-n/\sigma})`$ trial. By positivity in (12) and the sum constraint, maximizing polygons necessarily use

```math
                         N_i=\omega_i n+O(1).
```

In particular $`D_1(n)\sim B(n)`$. The following detail matters since we sample only **integer** arguments in (13).

First $`B(n)\asymp e^{-n/\sigma}`$, so we know $`\sigma`$. On multiplying by $`e^{n/\sigma}`$, (13) is a continuous function on the torus of offsets, evaluated at $`\omega n\bmod\mathbb Z^r`$. Indeed, minimize $`\sum K_j e^{-\ell_j x_j}`$ over $`x=N-\omega n`$ with $`\sum x=0`$; on compact sets of lifts only finitely many translates need be tested. Two such normalized sequences agreeing to $`o(1)`$ agree exactly on **all** integers. Translate any fixed integer by unbounded positive integers tending to the identity on both tori, using differences of a convergent subsequence with growing gaps.

By the marginal argument of [P, §6], the multiset of $`-\log(B(n)-B(n+1))`$ is the union of

```math
                  -\log(K_j(1-e^{-\ell_j}))+\ell_j\mathbb Z .
```

In fact at each unit increment of the total take the largest available saving; the previous savings have been taken and all later savings are smaller or equal. The normalized Fourier means of this multiset, as in [P, (21)], have nonzero frequencies exactly $`\bigcup_j(\ell_j^{-1}\mathbb Z\setminus\{0\})`$, with no overlap. Group by rational proportionality to recover each positive generator and use its Fourier coefficient to recover the shift modulo $`\ell_j`$. This recovers r and matches the types, not yet their order. The $`K_j`$'s then agree up to integral shifts of argument of each cost, whose sum must be zero since B is strictly decreasing. Such shifts are differences $`s_j-s_{j-1}`$ on either cycle. Thus for comparison we can and do match all $`K_j`$ by the choice of representatives, and take R common.

For $`r\ge2`$ we now work on an open patch of offsets

```math
           x_j=N_j-\omega_j n,\qquad \sum_j x_j=0.
```

We require a strict optimum of (13), and a single prescribed type with largest next saving. In units of $`e^{-n/\sigma}`$ the next savings are $`s_j(x)=K_j(1-e^{-\ell_j})e^{-\ell_jx_j}`$ and the previous ones $`e^{\ell_j}s_j(x)`$. There is an x with all next savings equal (solve the linear equations in their logs); the previous ones are then all strictly larger. A small perturbation achieves the requirement for any chosen type. Choose the patch bounded, injective modulo the zero-sum integer lattice, with all the required strict inequalities on its closure. In the second sequence the optimal leading allocation then uses two copies of each $`N_j`$ with just **one** unit added at the prescribed type. This follows by the same threshold rule; interchanging the two circuits is cyclic, not a new stationary value. For $`r=1`$, the second and third sequences just give d copies of n with one unit added, again unique up to cycling. In all these cases (12) forces precisely the indicated allocations for the true maximizing polygons when n is large: among bounded offsets there is a uniform positive gap after rescaling, apart from these cyclic ties.

The offsets visit the patch densely and recurrently. In fact the closure of $`\omega n`$ modulo one is the torus $`\sum t_j=0\bmod1`$, by rational independence of $`1/\ell_j`$: an integer vector m with $`m\cdot\omega\in\mathbb Z`$ must be constant. One can also see density by averaging characters and approximating continuous functions by trigonometric polynomials. This is the use of **joint** nonresonance, not just pairwise irrationality.

### 5. The series that can be read independently

Consider first the $`d=1`$ stationary value (11), with variables indexed by the matched types. **All its Taylor coefficients in the independent variables $`t_j,z_j`$ are determined.** For $`r=2,d=2`$ the same holds **after** identifying the variables for the two copies of each type except for the extra return: at that occurrence substitute

```math
                (t_j,z_j)\mapsto
                   \big(\mu_j t_j,\mu_j(z_j+t_j)\big),\qquad
                        \mu_j=e^{-\ell_j}.                        \tag{14}
```

Here the base time for type j is $`k_j=N_j-2R`$.

Indeed on the patch $`k_j=\omega_j n+x_j-2R`$. A homogeneous term of total degree m, on the physical samples, gives

```math
 e^{-mn/\sigma}\sum_{|\alpha|=m}e^{-\sum_j\ell_j\alpha_j x_j}
                                    P_\alpha(k),
                                                                    \tag{15}
```

where the constant factors from R are incorporated in the polynomials. For a monomial $`t^{\alpha-\gamma}z^\gamma`$ the corresponding monomial in $`P_\alpha`$ is a known nonzero constant times $`k^\gamma`$. Terms of higher total degree have remainder $`O((1+n)^{m+1}e^{-(m+1)n/\sigma})`$ after expanding through degree m. Suppose the Taylor series differ first at m. After substitution of k the sum in (15) is a polynomial in n with continuous coefficients on the patch. Divide by its highest power of n and take subsequences to each x, using the comparison error and density. That coefficient vanishes throughout the patch. Continue downwards. Thus the sum vanishes for all real n and x in the patch.

The exponential linear forms on the offset hyperplane are distinct: if $`\ell_j(\alpha_j-\alpha'_j)`$ is constant, say equal to c, then summing the differences gives $`c\sigma=0`$. Hence $`c=0`$. Exponentials of distinct real linear forms are independent over polynomials on an open patch: restrict to lines in a generic direction, continue along each line and separate the growth rates at infinity. It follows that every $`P_\alpha`$ vanishes since $`(n,x)\mapsto k`$ has full rank. For $`r=1`$ there is one term at each degree and the same argument simply uses the impossibility of exponential decay of a nonzero polynomial on any unbounded set. This proves the assertion, including (14) by using the allocation of §4. The role of these polynomial coefficients is crucial: t and z have not been independently varied by any real polygon.

**Inversion at one circuit.** Stationarity in y in (11) gives two useful formal identities at $`z=0`$:

```math
 \begin{aligned}
 I_j(t)&=-t_j\,\partial_{t_j}D(t,0)=t_j y_j(t,0),\\
 t_j\,\partial_{z_j}D(t,0)&=H_j(I_j(t))-\ell_j I_j(t).
 \end{aligned}                                                      \tag{16}
```

Indeed the y derivative is $`t_j`$ times the residual in (10); the t derivative at fixed y and $`z=0`$ is $`-y_j`$ there. The map $`t\mapsto I(t)`$ has diagonal invertible linear part by (10). Consequently (16) determines every $`H_j`$ and (5). Moreover $`C_j(I(t))=\log(-y_j(t,0))`$, which determines the whole cyclic sum $`\mathcal S`$ at $`d=1`$ since its constant is zero.

If $`r\ge3`$, the mixed derivatives of this sum at zero identify the undirected cycle: precisely the adjacent pairs have nonzero entries, by (6). Each mixed monomial then belongs to a single edge. Having chosen a direction on that cycle we recover all $`S_j`$ modulo (7): the two pure parts in each variable have known sum, so their differences are opposite and can be transferred by a gauge. Reversing the cycle transposes each edge function, interchanging its arguments. This is the sole alternative. For $`r=2`$ we have so far recovered

```math
                     S_0(X,Y)+S_1(Y,X),
```

and for $`r=1`$ only $`S_0(X,X)`$. In the next two sections capital letters used as arguments of edge functions always denote scalar actions.

### 6. Creating a second variable at a single saddle

Let $`r=1`$, omit the type index and write

```math
              \Phi(s)=\ell+c_l s^l+O(s^{l+1}),\qquad c_l\ne0,\quad l\ge1.
```

Use base time $`k=n-2R`$. In the two remaining sequences the times are $`k+e_i`$, where the first $`e_i=1`$ and all others are zero. Put

```math
                       t=e^{-\ell k},\qquad \kappa=k t^l.
```

In (8) write $`I_i=t y_i`$. After the linear terms with k have canceled, the expression whose stationary value is needed is

```math
 \mathcal J=\sum_i\left\{ I_i(\log(-I_i/t)-1)+ e_i H(I_i)
               +\frac{\kappa}{t^l}\big(H(I_i)-\ell I_i\big)\right\}
                -\mathcal S(I).                                     \tag{17}
```

For the implicit solution, substitute $`I_i=t y_i`$ first. Then $`\mathcal J/t`$ extends regularly to $`t=0`$, and the stationarity equations there are

```math
 \log(-y_e)+e\ell+\kappa c_l y_e^l=C(0),
                    \qquad e=0,1 .                                \tag{18}
```

Here $`C(0)=\log a_0^*`$ is the derivative of the one-site diagonal sum at zero. The roots near $`-e^{C(0)-e\ell}`$ are simple for small $`\kappa`$. Thus the stationary value has a regular expansion at zero in independent $`t,\kappa`$. It is recovered by the polynomial argument of §5, now with weights $`1,l`$: monomials $`t^a\kappa^b`$ give $`t^{a+lb}k^b`$. This works even in the smooth case by taking an ordinary Taylor expansion to at least the desired weight before discarding higher weights. The coefficients in t at each fixed order are analytic functions of small $`\kappa`$ even for smooth input: differentiate the rescaled implicit equations at $`t=0`$, using only finite jets and the analytic solutions of (18). In particular the comparison of these coefficients at small fixed $`\kappa`$ is justified. No evaluation of the measured lengths at noninteger times is involved.

Crucially the ratio $`y_1/y_0`$ varies on an interval. Its logarithmic derivative at zero equals $`-c_l(y_1(0)^l-y_0(0)^l)\ne0`$.

**Two circuits.** These determine $`S(X,Y)+S(Y,X)`$ as a germ or jet. Indeed (17) for $`d=2`$ involves only this symmetric sum. If two proposed sums differ first in homogeneous degree m by P, then $`m\ge2`$ by the known diagonal. Interpolate linearly between the sums. For every interpolation parameter the two leading rescaled roots are $`y_1,y_0`$, by (18). Differentiating the stationary value in the parameter only differentiates the potential at the critical point. Up to an overall sign the difference of values is therefore

```math
                  t^m P(y_1(\kappa),y_0(\kappa))+O(t^{m+1}).
```

This cannot vanish to all orders, by the interval of ratios. The pure terms are included in this determination of the sum. The difference between S and half that sum is antisymmetric; its pure terms can be removed by (7).

If $`\Phi'(0)=0`$, the construction does not divide by that coefficient. It is the first **nonzero** higher coefficient that selects the weight l. No corresponding auxiliary variable is needed at two or more saddles.

### 7. Reading the missing sign up to reversal

Two cases remain. In each, write the unknown perturbation of the cyclic potential as a function $`U_\Delta`$ linear in an unknown two-variable germ $`\Delta`$ with no pure terms.

* **One saddle, three circuits.** Write $`S=S_{\rm sym}+\Delta`$ with $`\Delta`$ antisymmetric after the gauge above. Use the order $`X,Y,V`$ of the action variables, with X receiving the extra return. Relative to the known symmetric baseline in (17), the subtracted additional potential is

```math
          U_\Delta=\Delta(X,Y)+\Delta(Y,V)+\Delta(V,X).
                                                                    \tag{19}
```

The leading values divided by t are $`x=y_1(\kappa),\,y=v=y_0(\kappa)`$.
* **Two saddles, two circuits.** Write $`S_0(X,Y)=S_{\rm av}(X,Y)+\Delta(X,Y)`$ and $`S_1(Y,X)=S_{\rm av}(X,Y)-\Delta(X,Y)`$, with $`S_{\rm av}`$ half the known sum. The pure terms of $`\Delta`$ can be removed by (7), independently in each variable; no antisymmetry of $`\Delta`$ is required. For action variables $`X,Y,U,V`$ in order, type 0 occupying X and U, upgrade X by one return. Relative to the known averaged baseline the subtracted additional potential is

```math
         U_\Delta=\Delta(X,Y)-\Delta(U,Y)-\Delta(X,V)+\Delta(U,V).
                                                                    \tag{20}
```

Use the extension (14) at $`t_0=c_0t,t_1=c_1t`$ for arbitrary fixed $`c_0,c_1>0`$, $`z_0=z_1=0`$ before (14). Equivalently, for each variable I use $`I(\log(-I/t_j)-1)`$ in place of its waiting term in (8), adding $`H_0(X)`$ at X only. This follows directly from (11), retaining the one extra return in full. The leading values divided by t are

```math
              x=-\mu_0 c_0 a_0^*,\quad u=-c_0 a_0^*,\qquad
                         y=v=-c_1 a_1^* .
```

In both cases the known part is invariant under interchanging Y and V, while $`U_\Delta`$ changes sign. Its gradient at the leading rescaled arguments has at most two nonzero components, in the Y and V positions, opposite to one another. More precisely for a nonzero first homogeneous part P of $`\Delta`$, of degree $`m\ge2`$, the Y component of $`\nabla U_P`$ there is

```math
 g_P=
 \begin{cases}
       P_2(x,y)-P_2(y,y),&\text{in (19)},\\
       P_2(x,y)-P_2(u,y),&\text{in (20)} .
 \end{cases}                                                       \tag{21}
```

Neither expression can vanish identically in the free parameters. In (19) divide by $`y^{m-1}`$ and vary $`x/y`$, using that each monomial of P involves both variables. In (20) every positive exponent j of the first variable brings a factor $`\mu_0^j-1\ne0`$, and $`u/y`$ varies. This detects every mixed coefficient, including odd powers.

Here is a comparison that handles degeneracies of arbitrarily high order. If two candidate perturbations $`\Delta,\widetilde\Delta`$ are not the same up to one overall sign, then

```math
           A=(\Delta+\widetilde\Delta)/2,\qquad
           B=(\Delta-\widetilde\Delta)/2
```

both have nonzero series. Let their respective first forms be $`P_A,P_B`$ of degrees $`m_A,m_B`$. Use the free parameters so both values in (21) are nonzero; their zero sets have empty interior by the preceding polynomial test. Denote by $`J(a,b)`$ the stationary value with perturbation $`aA+bB`$, $`-1\le a,b\le1`$. This interpolation need not consist of actual billiards. The implicit solutions exist uniformly by the same rescaled diagonal test, and $`J(-a,-b)=J(a,b)`$ by the interchange.

Let $`\mathcal H`$ be the Hessian in the original action variables of the expression at its critical point. Then

```math
                J_{ab}=-(\nabla U_A)^{\mathsf T}
                                   \mathcal H^{-1}\nabla U_B .
```

This follows by differentiating stationarity once and the critical value twice, with both perturbations subtracted. Now $`t\mathcal H`$ tends to an invertible diagonal matrix. Its entries at Y and V are both

```math
             d_Y=1/y+\kappa l c_l y^{l-1}
                \quad\text{in (19)},\qquad
             d_Y=1/y\quad\text{in (20)} .
```

The remaining diagonal entries have the corresponding formulas with their own leading variables. Mixed entries are $`O(t)`$ after this scaling. Consequently, uniformly on the square,

```math
    J_{ab}= -\frac{2g_{P_A}g_{P_B}}{d_Y}\,
                       t^{m_A+m_B-1}+O(t^{m_A+m_B}).
                                                                    \tag{22}
```

But the integral of $`J_{ab}`$ over the square is exactly $`2(J(1,1)-J(1,-1))`$, whose Taylor series vanishes by the recovered data. This contradicts (22). Thus the two perturbations agree up to sign. In (19) that sign change transposes S; in (20) it interchanges the two transposed edge roles. Both are precisely global reversal. The comparison used no sign assumption on a first skew coefficient, or on its degree.

### 8. From the graph germs to the map

For clarity, the indeterminacies just encountered really do preserve the asserted dynamics. Reversing a normal-form segment uses the anti-symplectic identification

```math
                          (X,Y)\longmapsto(-Y,-X).
```

It interchanges the inverse of (5) with (5), and exchanges the positive outgoing and negative incoming axes. On the inverse excursion graph in the reversed coordinates the two logarithms exchange places; its generating function is exactly $`S_j(J,I)`$ with variables transposed. After this option and a cyclic choice of the first site, the normal forms agree and the graphs agree up to (7). Apply the coordinate changes in (7), analytic in the analytic case. These statements concern germs; R can be increased once more to put both sets of cuts inside the domains of the changes. This presents no problem even for large linear rescalings, since the same $`H_j+H_{j+1}`$ is subtracted on the two sides for each increase. Equal logarithms give equal limiting cut points as well as equal graphs.

There is a timing issue since one excursion carries the extra b steps. In the target system use the forward map or its inverse as just chosen. Let $`l'_j`$ be the assigned durations on its matched edges, $`l_j`$ the source durations. Their sums coincide. Choose integers $`\delta_j`$ with $`l_j=l'_j+\delta_{j+1}-\delta_j`$, and transport the target chart at j by $`\delta_j`$ iterates of its chosen map. The excursion map in these transported coordinates now has duration $`l_j`$ and unchanged coordinate formula. The same holds for the q-return. All statements are in the collision annulus; the bookkeeping of lifts in §2 was needed for the markings, not for this identification.

Compose charts at the base points and transport along the q phases. They are consistent since the q-returns agree. Along the sufficiently deep tails the identifications take corresponding points to one another: the cut points agree and all deeper iterates follow their axes. Transport also at the finitely many remaining points of the connecting orbits. The definitions at the two ends of each finite segment agree as germs by the excursion identity. These connecting pieces do not intersect as phase-space orbits unless they are the same by a time shift; distinct edge types have distinct asymptotic labels. This gives coherent analytic germs near the periodic points and at each isolated orbital point, with the tail germs equal to the restrictions of the periodic-point charts. Shrinking neighborhoods gives (3): indeed use disjoint small periodic chart neighborhoods, avoiding the finitely many exceptional points, and disjoint neighborhoods at those points and any further finitely many left out. The local identities hold on a neighborhood of the compact set by the germ identities; injectivity after shrinking follows likewise by compactness and injectivity on K. In the smooth case realize (7) by smooth functions with the given Taylor series (the pure terms themselves suffice). Graph agreement to all orders gives map agreement to all orders by (6) and the implicit function theorem. The identical transport then gives the asserted infinite-order version. This proves Theorem 1 and the recovery part of Theorem 2.

### 9. Occurrence of the hypotheses

We include details to avoid treating a generic property for smooth tables as a generic property for analytic ones by an unsupported topology change. All perturbations in this section are among positively curved tables.

**Stability of the selection.** At a finite family of hyperbolic maximizing orbits, restrict to nearby tables where precisely their continuations are maximizing. This is an open restriction for a single orbit by nondegeneracy and compactness. In this relative setting, uniqueness and transversality of the selected connections in every gap are together open. The compactness and closed-graph argument of [P, §7] applies to each gap: finite approximations give upper semicontinuity of its minimum, finite windows of normalized minimizing paths give the opposite bound at any limiting path, using uniform convergence of the block costs. This argument requires only continuous variation of the finitely many endpoint phases, also valid on this stratum of ties. Tail convergence is uniform along such a converging sequence by monotonicity, then pinned uniqueness. Transversality persists by [F, §7]: a normalized bounded Jacobi field cannot escape to a hyperbolic tail. To see persistence of uniqueness, normalize at a strict threshold missed by the unique limiting connector and its translates. If two normalized connectors on each approaching table are distinct, their respective limits must coincide. Divide the difference of their position sequences by its supremum. It solves the linearized reflection equations with coefficients averaged on the segments between the two positions at each step. At bounded indices these converge to the ordinary Jacobi coefficients; after translation to unbounded indices one obtains the periodic coefficients along a subsequence. Choosing indices within half the supremum gives either a nonzero bounded field on a periodic orbit or one on the limiting connection. The former contradicts hyperbolicity, the latter transversality. This proves the stability assertion.

**Single orbit.** A single hyperbolic maximizer is open dense by [W, §8]. We may arrange $`\Phi'(0)\ne0`$ by an arbitrarily small smooth perturbation fixing its two-jets. Take a small inward radial displacement, relative to an interior origin, supported near just one phase, vanishing there to fourth order with positive fourth-order coefficient. The orbit stays fixed and maximizing by openness and stationarity. In the local q-step generating function h based at this phase, using displacements s,t from it, the first change is

```math
                         c_1s^4+c_2t^4,\qquad c_1+c_2>0.
```

Only the two endpoint displacements enter in degree four since the interior phases miss the support and the pinned interior variables are stationary with nonsingular Hessian. The sum is positive by the outward derivative of perimeter at a reflecting vertex. In linear symplectic eigen-coordinates with position $`aX+bY`$, $`ab\ne0`$ by the twist, this change evaluated on the linearized graph has resonant coefficient $`6(c_1+c_2)(ab)^2`$ at $`X^2Y^2`$. By the generating-function calculation of [F, (20)] the pulled-back cubic map change has nonzero resonant part, so the cubic normal-form coefficient changes. Explicitly, a conjugating homogeneous change at cubic order contributes only $`L^{-1}C_3\circ L-C_3`$ for the linear return L; there are no quadratic resonances and the lower jets agree. The coefficient depends continuously on the finite jet. This proves the claimed open dense nonlinearity.

Now apply the smooth connector selection of [P, §7] and the transverse improvement of [F, §7]. They preserve the periodic jets: shrink radially by a nonnegative smooth factor flat at the periodic sites, with zeros exactly on the retained sites and quadratic vanishing at an isolated site of the retained connection. This gives a unique transverse minimizing connection modulo translations. Stability as just proved shows openness. Finally approximate in the smooth topology by real trigonometric polynomial parametrizations, possible by Fourier approximation of smooth functions. The open conditions persist. Thus every relatively open neighborhood of an analytic positively curved table in that topology contains analytic examples for this rational, proving the stated relative assertion.

**Ties.** Start with polar radius $`1+\varepsilon\cos(rq\vartheta)`$, $`\varepsilon>0`$ sufficiently small. At v there are exactly r maximizing regular stars by [F, (16)]: each vertex must be outermost and the turns equal. They are hyperbolic by [F, (18)]. Use [P, §7] to vary the r multipliers independently over small one-sided intervals by disjoint inward perturbations vanishing quadratically at one vertex of each star. This keeps exactly these polygons maximizing and permits avoiding every nontrivial rational linear relation among $`1/\ell_j`$. Select and make transverse a connection in each gap type as before, keeping those periodic jets. The same construction works simultaneously: the retained sites off the periodic set are isolated, and each gap contains sites only of its own selected connector and translates. In the Hessian argument of [F, §7] one adds a positive diagonal entry along each chosen connection, which excludes any nonzero bounded Jacobi field there.

Approximate the resulting curve by analytic trigonometric polynomials **with the same two-jets at all periodic sites**. To do so, first approximate freely and then correct the finitely many errors by fixed trigonometric interpolation functions. For example, to prescribe at one site while killing two-jets at all others, multiply a product of $`(1-\cos(\vartheta-\vartheta_i))^2`$ over the other sites by a linear combination of $`1,\sin(\vartheta-\vartheta_*),1-\cos(\vartheta-\vartheta_*)`$ at the chosen site. All corrections tend to zero. This keeps the maximizing polygons stationary, tied at the same value and with the same multipliers. Compactness and local nondegeneracy exclude any other maximizer for close approximations, so the relative stability result applies. This proves the existence assertion and finishes Theorem 2. $`\square`$

The hypotheses in the one- and many-saddle cases serve different purposes. In the former case the variation in (18) separates the directions that the integer waiting times cannot separate. In the latter case it is the relative motion of the waiting times on a torus that supplies the missing directions. The results make no assertion of a well-conditioned finite-data inversion.
