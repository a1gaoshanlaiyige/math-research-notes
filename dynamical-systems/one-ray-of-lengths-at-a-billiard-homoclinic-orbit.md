# One ray of lengths at a billiard homoclinic orbit
## Rational slopes, the first nonlinear term and a sharp order of detection

*Research draft. Proposed proof, not externally reviewed or formalized. No priority claim.*

> **导读**　平面上三座障碍物都未知。看每圈恰好两次经过 3 号的周期光路，另外两座之间来回多少次，原本有两个独立的整数可选。这次只沿一条射线取整，甚至可以从所得标记中任意抽掉有限或无限多项，只要还剩无穷多项。
>
> 斜率无理时，不同阶的信息自然分开。有理时，有些信息看似会永远混在一起。但只要那条往复轨道的正规型不是纯线性的，连最靠近对角的 $`n=m+1`$ 都够。关键是把原来和指数项绑在一起的整数 m 当作自由变量，放大到刚好能改变两条轨道分量之比的尺度。文末给出一种按阶计量的代价，说明这种放大要多读多少阶，以及何时不能再少。
>
> 这里恢复的是碰撞动力学和飞行时间在一条同宿轨道附近的解析结构。它不等于把三座障碍物的边界都画了出来。

### 1. A one-parameter test

Take the exterior billiard of three disjoint compact planar convex bodies with regular real analytic boundaries of positive curvature. No line meets all three. Use the same labels for another such table. Write L for a cyclic marked perimeter (a repetition counts its whole length), and put

```math
   w_m=3(12)^{m-1}1,\qquad l_{m,n}=L(w_m w_n),\qquad
   \mathcal K=\text{the orbit of }(21)^\infty 3(12)^\infty
                   \text{ and its limiting two-cycle}.                \tag{1}
```

Here the right neighbor of 3 and its left neighbor are both 1. The orbit in (1) is on the collision section. No body is assumed known. We use the words and channel of [Osterman, author version, pp. 3–4, Theorem A](https://arxiv.org/pdf/2208.12244). We ask how much of that two-index family is needed for the local dynamical implication. We neither invoke that theorem nor assert that local analytic conjugacy of the collision maps without any further normalization preserves lengths: uniform dilation already requires care.

Use counterclockwise arclength s and tangential velocity r on each collision section, with primitive $`\alpha=r\,ds`$. Denote by F the collision map and by $`\tau`$ the flight distance to the next collision. A **matching** means a real analytic diffeomorphism H of neighborhoods of the corresponding compact sets (1), taking coded points to coded points of the same label and time, with a real analytic u such that

```math
   HF=\widetilde F H,\qquad H^*\widetilde\alpha-\alpha=du,\qquad
   \widetilde\tau\circ H-\tau=u\circ F-u.                              \tag{2}
```

The identities are local at the compact sets, shrinking open neighborhoods for compositions. No invariant open neighborhood is required. We call the base nonlinear if its two-step return in area-preserving saddle normal form has nonconstant multiplier function (see (4) below).

**Theorem 1.** Suppose $`m\to\infty,\ n>m`$, along an arbitrary infinite list of pairs. In any one of the following cases, equality of the lengths (1) on this list implies a matching:

* $`n/m`$ tends to a finite irrational number, or to infinity;
* $`n=cm+O(1)`$ for some rational $`c\ge1`$, and at least one base is nonlinear;
* $`n/m\to c\ge1`$ rational and $`|n-cm|\to\infty`$, with the proviso below.

In the last case the proviso is automatic for $`c=1`$, or for drift to the right, or if both bases are linear in normal form. In general it is enough that the list does not stay within bounded distance of any of the curves

```math
          n=cm-\frac{\log m}{j\log(1/\mu)},\qquad
          j\ge1,\quad cj\in\mathbb Z,                                 \tag{3}
```

where j is an integer and $`\mu`$ is the common contracting multiplier of the two-step return (it is already forced to agree). No assertion of an actual exception on (3) is intended.

In all cases equality can be replaced by a difference smaller than $`\exp(-Bn)`$ eventually for **every** fixed $`B>0`$. Conversely (2) implies exact equality for **all** sufficiently large m and n, independently. It even gives equality on cycles with any number of visits to 3 separated by sufficiently long strings $`(12)^{m_i-1}1`$.

Thus, with no assumption on the normal form, one can take for example $`n=\lfloor\sqrt{2}\,m\rfloor`$, or $`n=m+\lceil\log\log m\rceil`$, on any unbounded subsequence. The conclusion concerns a single channel, not the geometry of the scatterers. For the different problem where two of the scatterers are given, see the companion paper *One visit or two: the precision of a static billiard measurement*.

The input on analytic saddle charts is from [A, *Analytic conjugacy near the whole trapped set of an open billiard*](analytic-conjugacy-near-the-whole-trapped-set-of-an-open-billiard.md), §§2–4 only. We recall the local construction and its normalizations in §2. We do not need the uniform extension of conjugacies in that paper. Section 6 gives the order-of-detection result and examples for local analytic maps.

### 2. Two identical flights through the channel

By [A, §§2–3] coding by successive obstacle labels is a homeomorphism on the trapped set, and at the base point on body 1 there are symplectic coordinates with the following two-step return N and time reversal R:

```math
     N(X,Y)=(X e^{-\phi(XY)},Y e^{\phi(XY)}),\qquad
     \mu=e^{-\phi(0)}\in(0,1),\qquad R(X,Y)=(Y,X).                      \tag{4}
```

For the last normalization, physical reversal sends $`(s,r)`$ to $`(s,-r)`$. In saddle coordinates, reversal followed or preceded by the swap commutes with N and is symplectic. The centralizer elements have form $`(X c(I),Y/c(I))`$, $`I=XY`$, by [A, Lemma 4] (or compare the first nonresonant terms and then use the determinant). For reversal **after** the swap, the constant $`c(0)`$ is positive since both frame vectors have positive position component. Changing chart by the diagonal factor $`\sqrt{c(I)}`$ gives (4). The scalar $`\phi`$ is intrinsic: in a conjugacy between two such returns the linear parts first match; degree by degree all nonresonant terms vanish, leaving a diagonal scaling by functions of the product, and preservation of area forces the product unchanged.

Cut the excursion in (1) at times $`-b_0,b_0`$ with 3 at zero, $`b_0`$ a sufficiently large **odd** integer, common to the two tables. Both cuts use the chart on body 1. The initial point is on the unstable axis, the terminal on the stable one. The coordinates are nonzero by uniqueness of the two-cycle through the origin. Reversal and a simultaneous sign choice make them $`(0,a),(a,0)`$ with $`a>0`$. Write $`A=a^2`$. The symplectic map E of the excursion between the cuts has the analytic graph

```math
       (I/Y,Y)\longmapsto(X',J/X'),\qquad
       dS=\log Y\,dI+\log X'\,dJ,\qquad S(0,0)=0.                      \tag{5}
```

Indeed I and J are independent by transversality of the unstable and stable lines; the difference of the primitives $`Y\,dX`$ on the graph is $`J\,d\log X'-dI+I\,d\log Y`$. Thus (5) is integrable. Since $`R E R=E^{-1}`$, the graph is invariant under interchange of I and J and of Y and $`X'`$; in particular S is symmetric. Put

```math
 P(x,y)=2[S(x,y)-(x+y)\log a],\qquad
 \Omega(x)=\int_0^x(\phi(v)-\phi(0))\,dv .                             \tag{6}
```

Both vanish through order one. Use

```math
      k=m-b_0,\quad l=n-b_0,\qquad t=\mu^k,\quad w=\mu^l .
```

The number of two-step waits in each alternating stretch is exactly k or l, with no evenness restriction since the two-step multipliers are positive.

With $`L_*=L(12)`$ there is a real C such that

```math
\begin{split}
 l_{m,n}&=(k+l)L_*+2C+\mathcal F(t,w;k,l),\\
 \mathcal F&=\operatorname{stat}_{x,y}
  \left\{ x\left(\log\frac{x}{At}-1\right)
         +y\left(\log\frac{y}{Aw}-1\right)
         +k\Omega(x)+l\Omega(y)-P(x,y)\right\}.                        \tag{7}
\end{split}
```

Here x and y are the products XY during the two waits. The stationary equations are

```math
 x=At\exp(P_x-k\Omega'(x)),\qquad
 y=Aw\exp(P_y-l\Omega'(y)).                                           \tag{8}
```

For instance the stable coordinate at entry times the unstable coordinate at departure, times the stable return factor, gives the corresponding product. To verify the constants as well, write the chart primitive as $`Y\,dX+dB_0`$, and subtract the endpoint difference of $`B_0`$ from lengths. By $`d\tau=F^*\alpha-\alpha`$, the corrected excursion length in (5) is

```math
            C+I\log Y+J\log X'-I-S(I,J);
```

the corrected one-return length is $`L_*-I\phi(I)+\int_0^I\phi`$. Adding and using (8) gives (7), equivalently [A, (10)–(13)]. In particular the factor two on the **whole** nonlinear part in (6) uses the symmetry of S.

Dividing (8) by $`At,Aw`$ gives an analytic implicit problem in $`t,w,kt,lw`$ at zero with solution $`(1,1)`$ and identity Jacobian. The reconstructed waits stay in the local chart, by monotonicity of each coordinate in modulus along a wait and the remote choice of cuts. This is the actual periodic orbit by coding. All estimates hold uniformly under linear interpolation of $`P,\Omega`$ between two tables with the same $`A,\mu`$, using the equations even if an interpolated graph is not a billiard. In particular

```math
 \frac{x}{At},\frac{y}{Aw}=1+O(kt+lw),\qquad
 \mathcal F=-A(t+w)+O((kt+lw)(t+w)).                                  \tag{9}
```

For an interpolation indexed by $`\sigma\in[0,1]`$, the derivative of the critical value is just

```math
        k\,\Delta\Omega(x)+l\,\Delta\Omega(y)-\Delta P(x,y),           \tag{10}
```

where $`\Delta`$ means final minus initial, and x and y are taken at $`\sigma`$.

The agreement in Theorem 1 first gives $`L_*`$ by division by $`k+l`$, then C by subtraction, then $`\mu`$ by the k-th root of the absolute residual and finally A by division by $`-(t+w)`$. Our remaining task is to identify $`\Omega,P`$.

### 3. Separated scales

First suppose $`l/k\to c<\infty`$. Give the monomial $`x^i y^j`$ weight $`i+cj`$. For nonzero $`\Delta P`$ the least weight is attained on a finite nonempty set. Write q for the order of $`\Delta\Omega`$, using infinity for zero, and p for the least weight in $`\Delta P`$, with the same convention.

If c is irrational the pair of indices at weight p is unique. Thus the last term in (10), when present, is asymptotic to a single nonzero coefficient times $`t^i w^j`$, uniformly in the interpolation. Indeed truncate above a fixed total degree larger than p and use (9) and $`w=t^{c+o(1)}`$. Similarly the first two terms together are asymptotic, if present, to
$`k\,\Delta\Omega_q A^q t^q`$, since $`c>1`$. Different weights cannot cancel, and when $`p=q`$ the last term must be a pure x monomial, which lacks the factor k. Integrating (10) gives a contradiction unless both differences vanish. The first discrepancy is always at worst exponentially small in n.

If c is rational and $`|l-ck|\to\infty`$, on any subsequence where the sign of $`l-ck`$ is fixed the same argument takes the least j at weight p for a positive drift, the largest j for a negative drift. Indeed the associated factors at this weight are $`\mu^{j(l-ck)}`$; unequal weights remain exponentially separated. Even for $`c=1`$ we have $`l-k\to+\infty`$ in this case, so the y term of $`\Delta\Omega`$ is negligible. If $`p=q<\infty`$, cancellation requires negative drift, a positive winning j with $`cj`$ integral and

```math
                      \mu^{j(l-ck)}\asymp k .
```

A positive drift infinitely often would already rule out equality. Substituting back m and n gives precisely the bounded-distance proviso at (3).

Finally suppose $`l/k\to\infty`$. If $`\Delta\Omega`$ or $`\Delta P(x,0)`$ is nonzero then the smaller pure order wins, with a tie won by $`\Delta\Omega`$, all terms containing y being negligible even with the factor l. Otherwise factor the nonzero $`\Delta P`$, if any, as
$`y^{j_0}(b x^{i_0}+O(x^{i_0+1})+O(y))`$
with $`b\ne0`$. Formula (9) again gives a single leading term, of magnitude at least $`\exp(-Bn)`$ for some fixed B. This finishes the separated cases.

### 4. A second variable hidden on a rational ray

Pass to an infinite subsequence on a single line

```math
      l=ck+\delta,\qquad c=a_1/b_1\ge1,\quad (a_1,b_1)=1,\qquad
      w=B t^c,\quad B=\mu^\delta .                                    \tag{11}
```

Here $`a_1,b_1`$ are positive integers and $`\delta`$ is fixed; bounded drift has only finitely many possible values. If $`c=1`$, then $`B<1`$. We use B only as this fixed ratio in §§4–6.

Regard the residual as a function of $`T=t^{1/b_1}`$ and k. Its Taylor coefficients in T are polynomials in k. To see this substitute $`x=tX,\ y=t^cY`$ in (8); the scaled solutions are analytic near $`(T,kT^{b_1})=(0,0)`$. There are no singular logs left in (7), and a power $`x^j`$ multiplied by k for $`j\ge2`$ still leaves a positive power of t. Thus on the physical line $`T=\mu^{k/b_1}`$, the first differing T coefficient, if any, gives

```math
                     \Delta\mathcal F\sim c_0 k^d\mu^{\rho k},
      \qquad c_0\ne0,\quad d\in\mathbb Z_{\ge0},\
                         \rho\in b_1^{-1}\mathbb Z_{>0}.              \tag{12}
```

For example the Taylor tail after total degree D in the two small variables is bounded by a constant times $`((1+k)T)^{D+1}`$. Taking D larger than the proposed first exponent in T suffices. Hence arbitrarily sparse agreement with the specified accuracy implies equality of **all** the polynomial coefficients.

Take the derivative at fixed T with respect to the independent k, and then set $`k=0`$. By stationarity one obtains

```math
             \Omega(x)+c\,\Omega(y).
```

If $`\Omega\not\equiv0`$, let h be its order, $`\omega=\Omega_h\ne0`$. The leading term is

```math
       t^h\,\omega A^h\big(1+\mathbf 1_{c=1} B^h\big).                 \tag{13}
```

Thus nonlinearity, h and $`\omega`$ are detected simultaneously. For the rest of the proof take them to be common, $`h\ge2`$.

Set $`g=h-1`$. The additional parameter we can now use is

```math
                       s=k t^g .
```

Indeed (8) for $`X=x/t,\ Y=y/t^c`$ is analytic near $`T=s=0`$: all k terms in its exponent are multiplied at least by $`t^g`$. The same holds in the action. A term $`s^i t^\beta`$ gives exactly $`k^i t^{\beta+gi}`$, with no collision of **pairs** of exponents. This substitution respects the actual convergent series for fixed bounded k, so equality of the previous polynomials gives equality as germs in T and s. No evaluation of a truncated asymptotic expansion at exponentially large k is being assumed.

Write $`X_s,Y_s`$ for the limiting scaled solution at $`T=0`$. It is the same throughout the interpolation, given by

```math
 \log(X_s/A)=-s h\omega X_s^g,\qquad
 \log(Y_s/(AB))=
   \begin{cases}
       0,& c>1,\\
       -s h\omega Y_s^g,& c=1.
   \end{cases}                                                        \tag{14}
```

In particular $`X_s'\ne0`$ at zero. For $`c=1`$ also $`z=Y_s/X_s`$ has nonzero derivative there.

Unless both germs agree, define

```math
         R_*=\min\{p,q-g\},\qquad
         Q(x,y)=\sum_{i+cj=R_*}\Delta P_{ij}x^i y^j,\qquad
         b=\begin{cases}\Delta\Omega_q,&q-g=R_*,\\0,&\text{otherwise}.\end{cases}
```

If b is nonzero then $`R_*`$ is an integer. The leading possible coefficient at $`t^{R_*}`$, by (10) and (14), is

```math
            -Q(X_s,Y_s)
                +b s\big(X_s^q+\mathbf 1_{c=1}Y_s^q\big).             \tag{15}
```

We omit the entire second term if $`b=0`$. This calculation is valid by analytic interpolation for small T and s, and $`R_*\ge2`$. We show that (15) cannot vanish identically.

For $`c>1`$, $`Q(X_s,AB)`$ is a polynomial with distinct x powers for distinct index pairs. The other term, when present, is

```math
                  \frac b{h\omega}X_s^{R_*}\log(A/X_s).
```

It is not a polynomial. For $`c=1`$, divide (15) by $`X_s^{R_*}`$. The result is

```math
     -Q(1,z)+\frac b{h\omega}\,(1+z^q)
                                 \frac{\log(z/B)}{1-z^g}.             \tag{16}
```

Again the polynomial cannot cancel a nonzero log term; for example continue along $`0<z<1`$ toward zero. If b vanishes the polynomial alone suffices in either case. Thus (15) is nonzero, a contradiction proving equality of the two germs.

### 5. What the recovered data mean

Knowing $`\Omega`$ and $`\mu`$ identifies (4). Knowing A and P with the chosen sign identifies (5), as a map between actual neighborhoods of the two cuts in the common coordinates. Thus we have a local symplectic map H by matching coordinates on body 1 at the base point and transporting by the dynamics to the other base phase and along the excursion. Agreement at the second cut is exactly the common graph statement; the further tails are in the common saddle charts.

Here are details for both the neighborhood and the roof requirement. The central finite part of the excursion outside remote tails consists of distinct isolated points, disjoint from the periodic pair. At every point of the tails the germs agree with the base charts. We can take small open sets around the periodic pair on which the base maps are defined, covering all but finitely many excursion points and avoiding any finite central disagreement. Cover the remaining finite set by disjoint patches avoiding the smaller base sets, composing on slightly larger sets as needed. The maps agree as germs under one-step transport at every point of (1). The resulting local diffeomorphism is injective after shrinking near the compact set: otherwise collisions of images converge to a pair in the compact set, equal by injectivity there, contradicting local invertibility.

Start u on the base chart on 1 as the difference of the two primitive corrections $`B_0`$, second minus first, at matching coordinates. On a new patch define it by the last equation of (2). Differentiation using the flight identity preserves the middle equation of (2). The periodic return closes by equality of the corrected actions in (4), i.e. the common $`L_*,\phi`$ in the formula below (8). Along the finite excursion it closes by equality of the corrected actions in (5), i.e. common $`S,a,C`$. Hence u is consistent also on the tails and the matching exists.

Conversely the cyclic trajectories with one or more copies of the excursion separated by sufficiently long waits are uniformly close, at each position, to points of (1), even when there are many copies. Indeed every fixed length window then contains at most one 3 and occurs on (1). Use uniform continuity of coding on the compact shift. They and their H images stay in the patches for the identities and have the correct labels by continuity. The flight differences telescope and coding gives the required exact agreement. This proves Theorem 1.

### 6. How many orders can the ray lose?

Here an order is the exponent $`\rho`$ of t in (12), not its numerator in the variable T. We give a bound without an unspecified inverse-function loss. The sharpness and invisibility examples are in the **local reversible symplectic model**, not asserted to be realizable by convex obstacles.

**Theorem 2.** Use (11) with common $`L_*,C,A,\mu`$. If the first nonzero orders or leading coefficients of the scalar functions $`\Omega`$ differ (including when just one is zero), the difference is detected by order at most the smaller finite h. Otherwise suppose they have the common first term $`\omega x^h`$ and some discrepancy remains. With $`g=h-1`$ and $`R_*`$ from §4 one has

```math
 \rho\ \le\
 \begin{cases}
 R_*+g\left(\left\lfloor R_* /(a_1+b_1)\right\rfloor+1\right), &c>1,\\
 R_*+g(R_*+g+2),&c=1 .
 \end{cases}                                                          \tag{17}
```

If $`\Omega`$ is fixed, for **every** rational ray under consideration the sharper estimate is

```math
        \rho\le p+g\lfloor p/(a_1+b_1)\rfloor .                        \tag{18}
```

Equality in (18) is possible at all $`p=(a_1+b_1)M+d`$ with integers $`M\ge2,\ 0\le d<a_1+b_1`$.

In particular the upper bounds are linear in the order to be determined for a fixed nonlinear scalar and slope. For instance a discrepancy of ordinary degree D in P gives $`p\le cD`$; we need not know which orientations or monomials occur.

**Proof.** The first assertion follows from (13). In the remaining cases it is enough to bound the order of vanishing of (15) at $`s=0`$: each s order i costs g i extra t orders as explained above. A lower t order from other terms only helps.

For $`c>1`$, symmetry forces $`i\ge j`$ on the nonzero terms of Q, since otherwise the transposed monomial would have smaller weight. Possible j's are in one residue class modulo $`b_1`$, with $`j\le R_* /(1+c)`$. Thus there are at most $`1+\lfloor R_* /(a_1+b_1)\rfloor`$ terms. They are distinct powers of $`X_s`$. If the log term occurs, $`R_*`$ is integral and we can include the pure $`X_s^{R_*}`$ among these candidate powers whether or not its coefficient vanishes. In the variable $`\log X_s`$ the powers are exponentials and the additional log term uses one repeated exponent. A nonzero combination has zero multiplicity at most the number of candidate functions minus one: it solves the corresponding monic constant-coefficient ODE. This proves (17) and (18) here.

For $`c=1,\ b\ne0`$, multiply (16) by $`1-z^g`$, nonzero at $`z=B`$. Besides a polynomial of degree at most $`q=R_*+g`$ there are just two log terms, at powers 0 and q. The same ODE argument gives $`q+2`$. For $`b=0`$, the polynomial $`Q(1,z)`$ has reciprocal symmetry of order $`R_*`$, so a zero at $`B\in(0,1)`$ repeats with the same multiplicity at $`1/B`$; its multiplicity is at most $`\lfloor R_*/2\rfloor`$. This proves all bounds.

To check sharpness, take any fixed analytic data of (4)–(8) with $`P_{xy}(0,0)\ne0`$. This mixed derivative is the regular graph condition for (5) to give a diffeomorphism (solve for J at fixed I and Y). Conversely such symmetric P with arbitrary $`a>0`$ gives a local reversible symplectic graph by (5)–(6): closedness gives preservation of area, and interchange is reversal. Define

```math
 D(x,y)= (y/(AB))^{b_1}
              \exp[-b_1(P_y(x,y)-\delta\Omega'(y))]
               -(x/A)^{a_1}\exp[-a_1 P_x(x,y)] .
```

Keep the other data and replace P by

```math
                P+\epsilon [D(x,y)D(y,x)]^M(x^d+y^d)                   \tag{19}
```

with $`\epsilon\ne0`$ small. The weighted leading order of D is $`a_1`$, that of its transpose $`b_1`$ (both are 1 on the slope-one ray). Hence the change has least weight p as stated. The first jet and the mixed quadratic coefficient do not change.

On the physical line use (8) at $`P+\sigma\Delta P`$, where $`\Delta P`$ is the term added in (19). This gives **exactly**

```math
 D(x,y)=t^{a_1}
  \left(\exp[b_1\sigma\Delta P_y-a_1 k\Omega'(y)]
       -\exp[a_1\sigma\Delta P_x-a_1 k\Omega'(x)]\right).
```

Because $`M\ge2`$, both added derivatives are $`O(|D(x,y)|)`$. Absorbing the resulting $`O(t^{a_1}|D|)`$ yields $`D=O(k t^{a_1+g})`$, then uniformly

```math
       D(x,y)\sim a_1 h\omega A^g
                   (1-\mathbf1_{c=1}B^g)\, k t^{a_1+g}.
```

In the transposed D the first term has order $`t^{b_1}`$ with nonzero coefficient, the second higher order for $`c>1`$. For $`c=1`$ the net coefficient is $`1/B-B\ne0`$. Also $`x^d+y^d`$ has order $`t^d`$ with positive leading coefficient. All these coefficients are independent of $`\sigma`$. Thus the leading discrepancy by (10) is a nonzero constant times $`k^M t^{p+gM}`$. This proves sharpness. $`\square`$

If $`\Omega\equiv0`$, take exactly the same D and (19). Now D vanishes identically on the original stationary solution; the change and its gradient are zero there. The solution remains stationary, so the entire ray agrees exactly although P has changed. This construction also works on a finite union of rational lines by using the product of their corresponding factors. The diagonal $`m=n`$, omitted throughout the ray tests, is even less informative in the model: there $`x=y`$ by symmetry, and adding a multiple of $`(x-y)^4`$ leaves the stationary value unchanged even at a nonlinear base. These examples show what can and cannot follow from the local equations alone. No linearizability assumption, counterexample to geometric rigidity, or conclusion about short words is implicit in them.
