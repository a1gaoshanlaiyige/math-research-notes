# A double Farey test for analytic billiards, even at a linear saddle
## Area and the first nonzero response to an antisymmetric gluing term

*Research draft. Not externally reviewed or formally verified.*

> **导读**　最优台球多边形在一条双曲周期轨附近绕得很久，才离开、转一圈、再回来。我们想用周长读出这一圈的动力学。原来的办法需要周期轨附近有某个非线性系数不为零。要是那里的动力学恰好可以完全化成线性的呢？
>
> 这里换一种取数据的方法。先取两串近邻标号，再在每个选中的标号旁取一串更近的标号。只量第二层的最长周长，不测稳定性矩阵，也不要求原周期轨有任何高阶扭转。第一层的两种标号分别对应一次和两次远行。它们给出的信息之差，最终归结为在一个非退化方形上积分两个同号的幂次差。这个积分不为零，才排除了把不同阶的反对称项分别换号的可能。

### 1. The test

Use positively oriented boundary parameters of period one on bounded planar strictly convex billiards with regular **real analytic** boundary. Let $`L_{P,Q}`$ be the largest perimeter of an inscribed polygon making P turns in Q steps, with parameter increments in $`[0,1]`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$, extended continuously and convexly. All rotation numbers used here are in $`(0,1)`$.

Fix a reduced $`v=p/q`$. Take $`0<b<q`$ with $`pb\equiv-1\bmod q`$, and $`h=(pb+1)/q`$. Use the two families of centers

```math
 \begin{array}{c|c|c}
 d&A&(P,Q)\\ \hline
 1&n&(pn+h,qn+b)\\
 2&2n+1&(p(2n+1)+2h,q(2n+1)+2b).
 \end{array}                                                        \tag{1}
```

In particular $`qP-pQ=d`$ and $`\gcd(P,Q)=1`$. For each center let $`0<B<Q,\ PB\equiv-1\bmod Q,\ H=(1+PB)/Q`$.

**Data.** For each d take **any unbounded set of positive n**. For each retained center take **any unbounded set of positive m**, possibly depending on d and n. Use only

```math
                         L_{Pm+H,Qm+B}.                              \tag{2}
```

Finitely many initial n in either family can be dropped. For instance at $`v=1/2`$ the centers are $`(n+1,2n+1)`$ and $`(2n+3,4n+4)`$. Neither the diameter nor any of the central lengths are required as extra data.

**Theorem 1.** Suppose there is a unique maximizing orbit at v, up to cyclic shift, and it is hyperbolic. Suppose also that the increasing minimizing connection is unique modulo time and lift, and transverse, in the sense of §2. Within this class (2) determines the real analytic symplectic dynamics, as a germ along the union of the periodic and connecting orbits, up to overall reversal. There is **no assumption on any nonlinear normal-form coefficient**, including at the centers. For comparing two tables it suffices for their data to differ by

```math
            O_{d,n,C}(e^{-Cm})\quad\text{for every } C>0
```

along each retained inner sequence. There is no uniformity requirement as n increases.

The ambiguity allows either a symplectic conjugacy to the second collision map or an anti-symplectic conjugacy to its inverse, carrying the specified compact invariant sets onto one another. This is not a claim of global rigidity of the table. No assertion about the occurrence of an exactly linearizable saddle is needed. In particular we do not deduce linearizability from a single vanishing coefficient.

We use two companion arguments:
* [F, *A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1;
* [C, *Recovering a whole chain of saddle connections from maximal marked lengths*](recovering-a-whole-chain-of-saddle-connections-from-maximal-marked-lengths.md), §§2–4 and 8, which use [P, *The prefactor in the marked length spectrum of a convex billiard*](the-prefactor-in-the-marked-length-spectrum-of-a-convex-billiard.md).

In the one-saddle case [C] uses three single sequences when some nonlinear coefficient is nonzero. Here the extra level of sampling replaces that hypothesis, by giving the normal forms of the centers. We prove a different inversion of the gluing function from those forms. At no point can we prescribe arbitrarily different waiting times in one maximizing orbit.

For the related problem of recovering a gluing germ in dispersing billiards see [Osterman, Theorem A and p. 4](https://arxiv.org/pdf/2208.12244#page=4) and the [addendum to the journal article](https://www.aimsciences.org/article/doi/10.3934/jmd.2024014). On the analytic convex problem note the work of Kaloshin, Leguil and Zhang announced in [Zhang's workshop abstract](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/) and mentioned in [Fierobe, Kaloshin and Sorrentino, §1.3(iv)](https://link.springer.com/article/10.1007/s00039-026-00760-2). We have not compared proofs or exact assumptions with a full original manuscript of that work; no priority claim is intended.

### 2. The two central words

We record precisely the input from [C]. Enumerate the lifts of the maximizing sites in increasing order as $`a_j,\ a_{j+q}=a_j+1`$, so one billiard step advances by p indices. An increasing minimizing connection in gap zero is a path z minimizing the infinite action between successive phases, with limits

```math
 z_{iq+l}-ip\longrightarrow
 \begin{cases}
 a_{lp},&i\to-\infty,\\
 a_{1+lp},&i\to+\infty
 \end{cases}
 \qquad (0\le l<q).
```

The action sums negative chord lengths minus $`q\beta(v)`$ per q steps, or equivalently uses the telescoping correction of [P, (7)] to give nonnegative summands. The orbit reflects. Uniqueness is modulo advancing q steps and subtracting p from the lift. Every gap is equivalent by shifts. Transversality means that the connecting unstable and stable manifolds meet transversely along z; no conditions are imposed on nonminimizing connections.

At the base phase use analytic symplectic coordinates with area $`dX\wedge dY`$ in which the q-return is

```math
      (X,Y)\mapsto(X e^{-\Phi(I)},Y e^{\Phi(I)}),\qquad
        I=XY,\qquad \Phi(0)=\ell>0,\qquad \mu=e^{-\ell},
        \qquad H_0(I)=\int_0^I\Phi(s)\,ds .
                                                                    \tag{3}
```

This is the hyperbolic normal form of Moser, in the convention of [C, (5)]; see also [De Simoi, Kaloshin and Leguil, p. 18](https://arxiv.org/pdf/1905.00890#page=18). Select a representative of z and a sufficiently large fixed positive integer R. Its excursion from time $`-Rq`$ to time $`Rq+b`$ has a graph, near its two limiting cuts, of the form

```math
       (I/w,w)\longmapsto (u,J/u),\qquad
       \log w=S_1(I,J),\qquad \log(-u)=S_2(I,J),
       \quad S(0,0)=0,\quad \tau=S_{12}(0,0)\ne0 .                   \tag{4}
```

Subscripts on S mean partial derivatives. Here S is an **excursion** generating function, not the chord action. The two local graph coordinates are products at the two ends of the excursion. Indeed transversality makes $`I,J`$ coordinates, and the area form on the graph pulled from either end is $`S_{12}(I,J)dI\wedge dJ`$, as in [C, (6)]. The gauges preserving (3) allow addition of $`g(I)-g(J)`$ to S, for any analytic germ g. We fix the gauge so the pure terms of S are symmetric. Transposition of S represents overall reversal.

Put

```math
   k=n-2R,\quad t=\mu^k,\qquad
   (e_i)_{i=0}^{d-1}=
   \begin{cases}(0),&d=1,\\(0,1),&d=2.\end{cases}
```

Use cyclic indices. All maximizing polygons at the centers, for large n, consist of d excursions with $`k+e_i`$ local q-returns at the i-th visit, up to cyclic shift. This uses no nonlinear hypothesis. Briefly, [C, §2] localizes every maximizing polygon near this chain with d visits and all waiting times tending to infinity. For any such times closing is unique near the cuts by [C, (10)], and the centered negative length has leading term a positive constant times the sum of $`\mu`$ to those waiting times. Keeping the sum of the times fixed and comparing with a balanced trial, the deviations from equal times are bounded and then the leading strict gap forces precisely the words displayed, by [C, §4]. Both are unique up to cycling. Thus **each center itself has a unique maximizing orbit**. The net time and displacement follow from $`(2Rq+b,2Rp+h)`$ per excursion.

Write $`I_i`$ for the product at the i-th long visit. With the centering of [C, (4)], its cost is

```math
 \begin{aligned}
 D_d&=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q\\
 &=\operatorname{stat}\left[
       \sum_i\{I_i(\log(-I_i)-1)+(k+e_i)H_0(I_i)\}
                         -\sum_i S(I_i,I_{i+1})\right].
 \end{aligned}                                                       \tag{5}
```

Here $`\operatorname{stat}`$ means the value at the small critical point with $`I_i<0`$, not a minimum in these variables. The same formulas define local dynamical systems for interpolated S, not required to arise from a table. In particular replacing S by its transpose preserves the stationary value and, by reversal, the return normal form for either word.

Set $`I_i=t x_i,\ c_i=\mu^{e_i}`$, and put

```math
 \begin{aligned}
 C_0 &=S_1(0,0)+S_2(0,0), &a&=-\exp C_0,\qquad a_i^*=c_i a,\\
 V_i(y)&=\log(-y/c_i)+(k+e_i)(\Phi(ty)-\ell).
 \end{aligned}
```

A star distinguishes $`a_i^*`$ from a boundary site. For estimates regard $`t,\rho=kt`$ as small independent parameters: the last term in $`V_i`$ extends analytically as $`(\rho+e_i t)y\psi(ty)`$, where $`\psi(s)=(\Phi(s)-\ell)/s`$. We return to physical $`t,\rho`$ in comparisons.

### 3. Transfer in the two action coordinates

Use $`(x,y)=(x_i,x_{i+1})`$ on the graph at excursion i. The map to excursion $`i+1`$ is $`(x,y)\mapsto(y,z)`$, given near the cuts by

```math
 V_{i+1}(y)=S_2(tx,ty)+S_1(ty,tz),\qquad
                    \omega=t^2 S_{12}(tx,ty)\,dx\wedge dy .          \tag{6}
```

The equation is the same as stationarity in the corresponding variable of (5). It holds on general orbits through the charts, since the local return between two graphs matches $`t y=u_{i+1} w_{i+1}e^{-(k+e_{i+1})\Phi(ty)}`$. The outgoing cuts are the sections at which to compose the excursion and the subsequent wait. For physical parameters the d-fold transfer is thus the full Q-step return at the central polygon. For any small $`t>0,\rho`$ the formula defines a local symplectic map since $`S_{12}\ne0`$. The cyclic fixed point $`x_i^*(t,\rho)`$ tends to $`a_i^*`$ by the ordinary implicit function theorem, since at zero (6) gives independent scalar equations with derivative $`1/a_i^*`$.

The derivative of the i-th transfer at that solution has form

```math
          \begin{pmatrix}0&1\\ -1+o(1)&
                          (1+o(1))/(t\tau a_{i+1}^*)\end{pmatrix}.
                                                                    \tag{7}
```

For $`d=1`$ this forces $`\tau<0`$, since the trace of a maximizing return is at least two (the pinned twist Hessian test in [W, *The winding factor in the marked length spectrum of a convex billiard*, (11)](the-winding-factor-in-the-marked-length-spectrum-of-a-convex-billiard.md)). This sign can also be kept as a consequence of the physical first word upon later interpolating S. The trace over each full word is asymptotic to the product of the large entries; the determinant over the word is one. In particular both central maximizers are hyperbolic with positive multipliers for all sufficiently large n.

Consequently the data determine the following:

1. From each inner sample by continuity we have $`\beta(P/Q)`$ and thus the exact central length. This gives $`\beta(v),\beta'_+(v)`$ by (1) and convexity. By [F, Theorem 1] the first centers give $`\Phi`$ in (3). From (5), $`D_1\sim -at`$, by [C, (12)]; hence a is known after fixing a common R. The graphs on both sides of a comparison are understood at that same R.
2. Apply [F, Theorem 1] at each sufficiently late center itself, using its inner sample. No hypothesis on its own secondary connections is needed. This gives the entire contracting exponent function $`\phi_d(J)`$ of the central Q-return in canonical normal coordinates as in (3), including its constant term. These functions depend on n as well as d. In particular for $`d=1`$ the contraction at zero is asymptotic to $`t\tau a`$, so $`\tau`$ is known.

The gauge and the data already match the jets of S through degree two. Indeed (5) for $`d=1`$ has the diagonal as its only excursion term. If the diagonals differ first at degree j, with the linear terms already equal by a, interpolate linearly and differentiate the critical value. The leading difference is minus that coefficient times $`(ta)^j`$, impossible. The mixed coefficient of degree two is $`\tau`$, leaving only the pure terms, which have been split equally. We will work with arbitrary interpolations keeping these common two-jets fixed.

The rest of the proof concerns mostly **formal coordinates** at the central orbits. There is no assumption of a common size for all the normalizing neighborhoods as $`n\to\infty`$.

### 4. Central charts with a singular scale

In what follows we need control over each **fixed finite jet** of a normal chart. A factor $`1/t`$ occurs in (7) at each step; treating a central return as an arbitrary family of maps with a large multiplier would lose the information we need.

Use variables $`\xi,\eta,\ z=\xi\eta`$ and the notation

```math
             [U]_r=\sum_{p-q=r}U_{pq}\xi^p\eta^q,\qquad r\in\mathbb Z,
```

for series at zero. Write $`[U]_+`$ and $`[U]_-`$ for the sums over strictly positive and strictly negative r. From now on z denotes this product, not a third coordinate or a connecting orbit.

**Lemma 2.** For small $`t>0,\rho`$ there are formal charts

```math
   (x,y)=(X_i(\xi,\eta),Y_i(\xi,\eta)),\qquad
   \omega=t^2\tau\, d\xi\wedge d\eta,\qquad [X_i]_1=\xi
```

at the successive excursions. In these coordinates each transfer acts by

```math
     (\xi,\eta)\longmapsto
         (\lambda_i(z)\xi,\eta/\lambda_i(z)),\qquad
     \lambda_i=t\Lambda_i,\qquad
     \prod_i\lambda_i(z)=\exp[-\phi_d(t^2\tau z)].                  \tag{8}
```

For nonphysical parameters the exponent on the right just denotes the normal form of that return. Each coefficient of $`X_i,Y_i,\Lambda_i`$ extends analytically in $`t,\rho`$ through zero and there the series are

```math
       X_i=a_i^*+\xi,\qquad Y_i=a_{i+1}^*+\eta,\qquad
                         \Lambda_i=\tau a_{i+1}^*.                 \tag{9}
```

The assertion includes analytic dependence on any finite set of interpolation parameters of S with the fixed two-jet, uniformly over compact parameter boxes.

**Proof.** For fixed parameters first normalize the whole return at phase zero and transport by the intervening maps, using identity scalings between phases except for the last step. Scale the two normal coordinates so their product is $`t^2\tau z`$ and area is as displayed (one scaling is negative). At each phase the stable direction has nonzero x component: for the matrices in (7) with bottom entries $`A_i,B_i`$, its slopes solve $`r_i=-A_i/(B_i-r_{i+1})`$. The cyclic system has a solution by contraction on a box of radius $`O(t)`$, giving slopes $`r_i\sim t\tau a_{i+1}^*`$ and a contracting product. Dually the unstable direction has x/y slope $`O(t)`$, by forward iteration. As $`[X_i]_1`$ is $`\xi`$ times a unit in z, choose the product-preserving gauge independently in each chart to make $`[X_i]_1=\xi`$. This keeps (8), since successive gauge ratios telescope. In particular $`\lambda_i(0)=r_i`$. The stable first column is now $`(1,r_i)`$; area and the unstable slope force the other column to tend to $`(0,1)`$.

To show regularity in the parameters, retain the following subset of the exact chart equations. Compatibility of the first component of the transfer gives

```math
 \begin{aligned}
    [Y_i]_r&=(t\Lambda_i)^r[X_{i+1}]_r,&
    [X_{i+1}]_{-r}&=(t\Lambda_i)^r[Y_i]_{-r} &&(r\ge1),\\
    [Y_i]_0&=[X_{i+1}]_0=D_i(z).
 \end{aligned}                                                       \tag{10}
```

Eliminate the left sides. The functions $`D_i(z)`$ here are zero modes, distinct from the costs in (5); we use D with this local meaning only through the proof of the next lemma. Put

```math
      P_i=S_2(tX_i,tY_i),\qquad Q_i=S_1(tX_i,tY_i).
```

Read (6) in chart i for nonnegative modes and in chart $`i+1`$ for negative modes:

```math
 \begin{aligned}
 [V_{i+1}(Y_i)-P_i]_r &=(t\Lambda_i)^r [Q_{i+1}]_r          &&(r\ge0),\\
 [V_{i+1}(X_{i+1})-Q_{i+1}]_{-r}&=(t\Lambda_i)^r[P_i]_{-r} &&(r\ge2).
 \end{aligned}                                                       \tag{11}
```

In place of the negative mode of index $`-1`$ retain the area equation at mode zero:

```math
  [S_{12}(tX_i,tY_i)\{X_i,Y_i\}]_0=\tau,\qquad
        \{X,Y\}= X_\xi Y_\eta-X_\eta Y_\xi.                         \tag{12}
```

Divide (11) by t except at $`r=0`$. This is analytic: any term of positive mode r from $`V(Y_i)`$ uses positive factors from (10) of total positive index at least r, and likewise for negative modes of $`V(X_{i+1})`$. Nonconstant modes of P,Q already carry t. No negative power remains.

At $`t=\rho=0`$ the resulting system is triangular:

* Mode zero of (11) gives $`\log(-D_i/c_{i+1})=C_0`$.
* For $`r\ge2`$ the divided equations are $`-\tau[X_i]_r=0`$ and $`-\tau[Y_{i+1}]_{-r}=0`$.
* Positive mode one, after removing $`\xi`$, gives $`\Lambda_i/D_i=\tau`$. Indeed the only positive contribution of order t from $`V(Y_i)`$ uses the mode one of $`Y_i`$ once, and no negative modes.
* Writing $`[Y_i]_{-1}=\eta w_i(z)`$, (12) now reads $`(zw_i)'=1`$.

These equations are nonsingular at (9). More explicitly truncate X,Y through total degree N, $`\xi\Lambda_i`$ through N, and (12) through $`N-1`$, for any $`N\ge1`$. Equation (11) is kept through degree N. This is square: (12) has as many entries as the omitted mode, and the new scale has as many as the prescribed mode one. All products respect these truncations. Ordinary analytic implicit functions give the extensions. To see they are the actual jets, the true jets through degree one are close to (9) by the slope and area argument and the cyclic constant solution. Above degree one the newly entering coefficients at each degree satisfy linear equations once the lower ones are fixed, with invertible matrix by the same limiting system. Thus they must coincide. This argument uses existence at fixed parameters; there is no need to deduce all the omitted equations from the retained subset. Compact parameter sets are handled by a finite cover. This proves Lemma 2.

**Lemma 3 (variation of the charts).** Suppose we vary S in a direction whose first nonzero homogeneous term is Q of degree $`l\ge3`$. Coefficientwise as $`t,\rho\to0,\ t>0`$,

```math
 t^{2-l}(\dot X_i,\dot Y_i)\longrightarrow(F_i,G_i),\qquad
 [F_i]_+=F_i,\quad [G_i]_-=G_i,\qquad
 \partial_\xi F_i+\partial_\eta G_i
   =-\frac1\tau\,Q_{xy}(a_i^*+\xi,a_{i+1}^*+\eta).                 \tag{13}
```

The last derivative is an ordinary mixed derivative in the two arguments of Q.

Indeed the direct change in the divided equations and in (12) is $`O(t^{l-2})`$, divisible by that power analytically. By the invertible finite systems, so is the variation of all unknowns. From (10) we gain one more t in $`[\dot Y_i]_+`$ and $`[\dot X_i]_-`$. The same is true for $`\dot D_i`$ by (11) at mode zero: the direct change in $`P_i,Q_{i+1}`$ is $`O(t^{l-1})`$, as is their variation through the charts. In $`[V_{i+1}(Y_i)]_0`$ any dependence on negative modes uses a positive mode as well, and the derivative on the zero modes tends to the invertible scalar $`1/a_{i+1}^*`$. This proves the asserted mode restrictions. Now differentiate the **full** area identity, not just (12), use (9), and divide by $`t^{l-2}`$. This gives (13). All estimates here and below are uniform for interpolations as in Lemma 2.

### 5. An exact action response and its second variation

Fix a physical t and write

```math
            J=t^2\tau z,\qquad
      \mathcal W_d(z)=D_d+\int_0^J\phi_d(s)\,ds.                     \tag{14}
```

The constant term is essential. This series is known at the centers by §3. For interpolated S define it by the same formulas at the small closing solution. Transposition leaves it unchanged: the anti-symplectic switch $`(X,Y)\mapsto(-Y,-X)`$ in (3) takes the inverse of a segment to the reversed one with the same exponent, the inverse excursions to transposed graphs, and reverses the cyclic word, which here agrees up to shift. This also follows for (5) by reversing indices.

**Lemma 4.** For an interpolation with parameter $`\gamma`$ preserving the two-jet, at fixed t and z,

```math
           \dot{\mathcal W}_d(z)=
                         -\sum_i [\dot S(tX_i,tY_i)]_0.             \tag{15}
```

The dot on S means partial derivative with the arguments fixed.

**Proof.** Use the one-form $`\alpha=Y\,dX`$ in the physical local charts of (3). The excursion action

```math
                            E=I S_1+J' S_2-I-S
```

on the graph (4), writing $`J'`$ for its second argument, has **total** differential

```math
              dE=\alpha_{\rm end}-\alpha_{\rm start}
                                    -\dot S(I,J')\,d\gamma .
```

Indeed the initial form is $`dI-I\,d\log w`$ and the terminal one is $`J'\,d\log(-u)`$. Between graphs use the local action $`(k+e_i)(H_0-I_i\Phi)`$, which has no explicit parameter term. Summing on the orbit starting at the first outgoing cut gives a primitive for the full return, with value $`D_d`$ on the closed orbit by (5), and the sum of the explicit negative terms on differentiation.

Pull back this calculation to the chart of Lemma 2 at the starting cut, including the parameter variable. The form there can be written

```math
                    \alpha=t^2\tau\eta\,d\xi+dU+R_0\,d\gamma
```

by formal integration at fixed $`\gamma`$. Correct the summed action by subtracting terminal minus initial U. By (8) the differential at fixed $`\gamma`$ is $`-J\,d\phi_d`$, so the corrected action is precisely $`\mathcal W_d-J\phi_d`$, using its constant term. In the $`\gamma`$-derivative the terms $`-J\dot\phi_d`$ cancel. The remaining coboundary $`R_0\circ(\text{return})-R_0`$ has zero mode zero, since the return scales by functions of z alone. Taking that mode also removes the cumulative scalings in the arguments of each excursion term. This proves (15), using only finite jets at a time.

For a polynomial P denote its **divided derivatives** by

```math
 P_{p,q}(x,y)=[u^p v^q]P(x+u,y+v).
```

This convention applies also to Q and other polynomials below, but not to the original graph derivatives $`S_1,S_2,S_{12}`$. For two polynomials define

```math
 \mathcal B_h(P,Q)=
    \sum_{\substack{p+r=q+s=h+1\\p,q,r,s\ge1}}
         \min(p,q)\min(r,s)\,P_{p,q} Q_{r,s}\qquad(h\ge0).           \tag{16}
```

It is zero at $`h=0`$. If P,Q are homogeneous of degrees j,l it is homogeneous of degree $`j+l-2-2h`$ or zero.

Let $`\delta_P,\delta_Q`$ mean variations in fixed analytic directions with first homogeneous terms P,Q of degrees $`j,l\ge3`$ respectively. Vary linearly, so the directions do not vary with the parameters. We have for every fixed h

```math
 \begin{aligned}
 \lim_{n\to\infty} t^{-j}[z^h]\delta_P\mathcal W_d
     &=-\sum_i P_{h,h}(a_i^*,a_{i+1}^*),\\
 \lim_{n\to\infty} t^{2-j-l}[z^h]\delta_Q\delta_P\mathcal W_d
     &=\frac1\tau \sum_i\mathcal B_h(P,Q)(a_i^*,a_{i+1}^*).
 \end{aligned}                                                       \tag{17}
```

Both limits are uniform over the indicated compact interpolation boxes, even when n is restricted to a subsequence.

The first follows immediately from (15) and (9). Differentiating (15) once more, the limiting second expression per edge before taking coefficients is the zero mode of

```math
                   -P_x(x+\xi,y+\eta)F_i-P_y(x+\xi,y+\eta)G_i,
     \qquad (x,y)=(a_i^*,a_{i+1}^*).
```

By (13), if $`r>s\ge1`$, the coefficient of $`\xi^r\eta^{s-1}`$ in $`F_i`$ is $`-s Q_{r,s}/\tau`$; no term of $`\partial_\eta G_i`$ has that positive difference $`r-s`$. For $`s>r\ge1`$ the coefficient of $`\xi^{r-1}\eta^s`$ in $`G_i`$ is $`-r Q_{r,s}/\tau`$. At $`r=s`$ only the sum of the two coefficients is determined, namely $`-r Q_{r,r}/\tau`$, but now the paired p,q are equal. In the first case $`p<q`$, and in the second $`p>q`$; the factor from differentiating P is just the smaller index. The restrictions on the modes exclude terms with either index zero. These are exactly (16) and (17). In particular this calculation does not require the next terms of the scales $`\Lambda_i`$.

### 6. Detecting the relative sign

We prove the algebraic step separately. For any polynomial U,

```math
                   \partial_{xy}U_{h,h}=(h+1)^2U_{h+1,h+1}.
```

The analogous identity for (16) has one defect:

```math
 \partial_{xy}\mathcal B_h(P,Q)
   =(h+1)^2\mathcal B_{h+1}(P,Q)
       -(h+1)\sum_{\substack{p+r=h+2\\p,r\ge1}}pr P_{p,p}Q_{r,r}.   \tag{18}
```

Indeed use $`\partial_x P_{p,q}=(p+1)P_{p+1,q}`$ and its analogues. For the resulting indices $`p+r=q+s=h+2,\ p>q`$, hence $`s>r`$, the four terms together give the coefficient

```math
                qr\{p(q-1)+ps+(q-1)(r-1)+s(r-1)\}=qr(h+1)^2.
```

The other strict case follows by exchange. At $`p=q,\ r=s`$ the coefficient instead is

```math
         pr\{p(p-1)+2(p-1)(r-1)+r(r-1)\}=pr(h+1)h,
```

proving (18) including all boundary indices.

**Lemma 5.** Suppose P,Q are nonzero skew-symmetric homogeneous polynomials of degrees j,l, with no pure terms. Let U be symmetric homogeneous of degree $`j+l-2`$, possibly zero. For nonzero $`a,\gamma`$ and $`0<\mu<1`$, the polynomials

```math
                         E_h=U_{h,h}-\gamma\mathcal B_h(P,Q)
```

cannot vanish at both $`(a,a)`$ and $`(a,\mu a)`$ for all $`h\ge0`$.

**Proof.** They are symmetric and homogeneous. The first set of zeros makes them vanish on the entire diagonal. Let b,c be the largest indices such that $`P_{b,b}`$, respectively $`Q_{c,c}`$, are not identically zero. They are at least one: take the largest smaller exponent among the nonzero mixed monomials; divided differentiation of that order does not cancel. By skew symmetry and maximality,

```math
        P_{b,b}=\alpha(x^u-y^u),\qquad Q_{c,c}=\beta_0(x^v-y^v),
           \quad u,v>0,\qquad \alpha\beta_0\ne0.                   \tag{19}
```

For $`h\ge b+c-1`$, the defect in (18) vanishes. Descending from large h, $`E_h`$ therefore vanishes identically in that range: a symmetric function with zero mixed derivative and zero diagonal is zero. But then at $`h=b+c-2`$

```math
             \partial_{xy}E_h=\gamma(h+1)bc\alpha\beta_0
                                     (x^u-y^u)(x^v-y^v).
```

For symmetric E vanishing on the diagonal we have

```math
                  E(x,y)=-\frac12\int_x^y\int_x^y
                                    \partial_{12}E(s,t)\,ds\,dt.  \tag{20}
```

The displayed product has constant strict sign off the diagonal in the square with endpoints $`a,\mu a`$, since the two powers are strictly monotone there, not necessarily in the same sense. This contradicts the second zero.

We will also use the simpler consequence that a symmetric homogeneous U is zero if $`U_{h,h}(a,a)=0`$ for all h. The same descent applies without any defect.

### 7. Reconstruction

After the common choices of §3 write the two graph functions as

```math
        S=W+\Delta,\qquad \widetilde S=\widetilde W+\widetilde\Delta
```

with symmetric and skew parts respectively. There are no pure terms in either skew part. All differences start in degree at least three. If $`\Delta=\pm\widetilde\Delta`$, transpose if necessary. A first symmetric difference U is then impossible: interpolate the symmetric part and apply the first line of (17) for $`d=1`$, giving $`U_{h,h}(a,a)=0`$ for all h.

Otherwise put

```math
        A=\tfrac12(\Delta+\widetilde\Delta),\qquad
        B=\tfrac12(\Delta-\widetilde\Delta)
```

and write P,Q for their respective first nonzero homogeneous terms, of degrees j,l. Compare the series (14) in two stages. First compare $`W+\Delta`$ to $`\widetilde W+\Delta`$ by a straight segment. Then compare $`\widetilde W+\Delta`$ to $`\widetilde W+\widetilde\Delta`$ on the square

```math
             \widetilde W+\alpha A+\delta B,\qquad
                       -1\le\alpha,\delta\le1 .
```

By simultaneous sign reversal, i.e. transposition, the second difference equals **one half** of the integral of the mixed derivative of $`\mathcal W_d`$ over this square. In particular it is $`O(t^{j+l-2})`$ coefficientwise by (17). Any nonzero symmetric difference below that order is again ruled out by the first line of (17) and descent. Write U for the homogeneous term of $`W-\widetilde W`$ of degree $`j+l-2`$, allowing zero.

The total difference vanishes. Divide by $`t^{j+l-2}`$ and use both lines of (17). We obtain

```math
   \sum_{i=0}^{d-1}\left(U_{h,h}-\frac2\tau\mathcal B_h(P,Q)\right)
                      (a_i^*,a_{i+1}^*)=0\qquad(h\ge0).              \tag{21}
```

One can take these limits separately on the two unbounded sets; no common n is needed. For $`d=1`$ this gives the first zero in Lemma 5. For $`d=2`$ the two summands are equal by symmetry and give the second. This is a contradiction.

We have proved equality up to transposition of all Taylor coefficients of S, hence of the analytic graph germs. By [C, §8] this gives the asserted dynamical identification: use the common normal form at the periodic points, with gauges (and the anti-symplectic switch if needed), and transport the charts along the finite excursion. The charts at its ends agree by (4); on both tails they already agree by the local normal form. One can increase R simultaneously, subtracting the same $`H_0(I)+H_0(J)`$ from the graphs, to put both cuts inside the chart domains. This proves Theorem 1.

**A finite-jet feature.** Once $`\Phi,a,\tau`$ and the common two-jet are matched, for any integer $`D\ge3`$ it suffices for recovery of the graph through degree D up to transposition to compare the coefficients of (14) for $`0\le h\le D`$ to $`o(t^{2D-2})`$ along the two families. If neither relative sign matches the skew jets, both j,l in the proof are at most D; hence $`j+l-2\le2D-2`$, and all needed nonzero polynomials in (21) occur for $`h\le D-1`$. If the skew jets match after choosing a sign, a lower symmetric discrepancy through degree D is detected by the first variation, since the remaining skew discrepancy has higher degree. This statement concerns the **central** action and return invariants at the displayed scales, not a numerical stability estimate for extracting them from the inner lengths.

The second word has a specific role. It evaluates the defect (18) away from the diagonal, at a fixed ratio forced by the integer waiting times. No large or continuously adjustable time imbalance is used, and no power of k coming from nonlinearity at the original saddle is needed.
