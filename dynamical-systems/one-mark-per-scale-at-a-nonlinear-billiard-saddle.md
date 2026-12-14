# One mark per scale at a nonlinear billiard saddle
## An infinite defect, a rank test on the sampling times, and recovery from a single diagonal

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　每个保留的 n 只给一个周长，反射次数可以是 n 的平方，甚至远大于它。这里不要求按反射次数控制误差，只要求误差比 n 的任何指数衰减都快。若原双曲点的正规形非线性，样本可以很稀，另一层深度也可以杂乱地选。仍能还原周期轨及其唯一接轨附近的解析辛动力学，允许整体反时。不是还原整张球桌。
>
> 长串中只有一个接缝。把接缝两侧都延到无穷远，只留下「每格费用乘格数，加一笔接缝费」。格数若精确抵消了两者的差，反而会泄露一个关于接轨的新恒等式。剩下一种逃路是格数以指数精度贴近代数函数，却永远不相等。格数是整数：除非采样点疏到一个指数长的区间里也只有有界多个，这条路也走不通。

### 1. The data

Take a bounded strictly convex planar billiard with regular real analytic boundary. Write $`L_{P,Q}`$ for the maximum perimeter with Q steps and winding P, using a positive period-one parameter and lifted increments in $`[0,1]`$. Write $`\beta(P/Q)=-L_{P,Q}/Q`$ with its convex continuous extension. Fix reduced $`v=p/q\in(0,1)`$. On both tables assume:

* The maximizing orbit at v is unique up to shift, and hyperbolic.
* The increasing minimizing connection is unique up to shift and lift. With periodic sites $`a_j`$ indexed in increasing order, $`a_{j+q}=a_j+1`$, this means the connection from $`a_{jp}`$ to $`a_{1+jp}`$ in phase j, removing lift p and subtracting $`q\beta(v)`$ per q steps, as in [D, §1] below.

At least one of the two q-returns is to have **nonconstant** exponent in analytic hyperbolic normal form. No transversality is assumed.

Put $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. Fix $`e\in\{0,1\}`$, and use

```math
 \begin{split}
 (U,V)&=(pn+h,qn+b),\\
 (\mathcal P,\mathcal Q)&=m(2U+p,2V+q)+(U+ep,V+eq).
 \end{split}                                                       \tag{1}
```

Both choices are primitive since $`qU-pV=1`$. Observe one mark for every n in an unbounded set $`\mathcal N`$ of positive integers, at positive integer depths

```math
              m=m(n)\to\infty,\qquad \log m=o(n).
```

Suppose for every $`C>0`$,

```math
                   L_{\mathcal P,\mathcal Q}
                   -\widetilde L_{\mathcal P,\mathcal Q}
                              =O_C(e^{-Cn}) .                       \tag{2}
```

This includes exact equality. The precision is in n, **not** $`\mathcal Q`$.

**Theorem 1.** The marked analytic symplectic germs along the periodic and connecting orbits agree up to overall reversal if any one of the following holds.

1. For infinitely many of the samples, m is exactly a fixed convergent real Puiseux germ at infinity in n.
2. The ratio $`\log m/\log n`$ has a subsequential limit in $`[0,\infty]`$ other than a strictly positive rational.
3. For every $`c>0`$ the counts $`\#(\mathcal N\cap [X,\exp(cX)])`$ are unbounded as $`X\to\infty`$.

Germ agreement means an analytic diffeomorphism on neighborhoods matching the marked compact sets and symplectically conjugating the collision maps, or doing so anti-symplectically to the inverse. No congruence of the full tables is asserted.

For instance $`m=n`$ on an arbitrary unbounded set qualifies. For arbitrary depths subject to the two growth conditions, the n's can be all powers of two or all factorials. A sufficient recursion is $`\log n_{i+1}=O((\log n_i)^A)`$ with A fixed, for example $`n_{i+1}=n_i^2`$.

More precisely, if recovery fails, there are finitely many real algebraic functions $`P_j(n)`$ with convergent Puiseux expansions and positive pole orders at infinity, and $`\delta>0`$, such that on all sufficiently large samples

```math
                          0<\min_j|m-P_j(n)|\le e^{-\delta n}.       \tag{3}
```

There are also $`c>0`$ and an integer J such that $`[X,\exp(cX)]`$ contains at most J samples for all large X. We do not assert that these two necessary conditions for failure are sufficient. In particular, we do not know that an exceptional pair exists.

**Inputs and comparison.** We use the localization and local action of [D, *A diagonal in the double Farey spectrum of a convex billiard*](a-diagonal-in-the-double-farey-spectrum-of-a-convex-billiard.md), §§1–2, with the inputs there; [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §§2,8 for graph coordinates and transport; and the ideas of [N, *One sparse sequence at a nonlinear billiard saddle*](one-sparse-sequence-at-a-nonlinear-billiard-saddle.md), §§2–3 and [O, *An odd number of excursions at a nonlinear billiard saddle*](an-odd-number-of-excursions-at-a-nonlinear-billiard-saddle.md), §§3–4. Unlike [D], the argument here cannot see interactions exponentially small in nm. It uses nonlinearity to make the single seam itself informative. We use no inverse theorem for inner lists. No priority claim is intended.

### 2. The cyclic cost

We give the conventions and the uniformity needed from [D]. With a sufficiently large common integer R use a cut $`(-Rq,Rq+b)`$ along the marked connection. The q-return is

```math
   (X_0,Y_0)\mapsto (X_0 e^{-\Phi(I)},Y_0 e^{\Phi(I)}),\quad I=X_0Y_0,
   \quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\quad
   \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

Put $`k=n-2R,\ t=\mu^k`$. The excursion sends $`(I/e^r,e^r)`$ to $`(-e^s,-J/e^s)`$ and has primitive $`dS=r\,dI+s\,dJ`$ on its graph. At the connecting point $`S=I=J=0,\ r=s=r_*`$ after normalization. Let

```math
              a=-e^{2r_*},\qquad \widehat S=S-r_*(I+J).
```

At transversality S is analytic in $`I,J`$; put $`\nu=1`$. Otherwise, after reversal if necessary, for odd $`\nu\ge3,\ 0<M\le1,\ c>0`$,

```math
 \begin{aligned}
 J&=MI+c^{-\nu}(s-r_*)^\nu+
                 O(I^2,I(s-r_*),(s-r_*)^{\nu+1}),\\
 r&=r_*-M(s-r_*)+O(I,(s-r_*)^2) .
 \end{aligned}                                                       \tag{4}
```

These graph functions are analytic in $`I,s`$. Put $`\tau=t^{1/\nu}`$ and use the edge value $`s_\tau(X,Y)=\widehat S(tX,tY)/t`$. In the tangent case use the auxiliary action $`K+Js`$ with $`K=S-Js`$ expressed in $`I,s`$, and vary $`s=r_*+c\tau W`$, before taking the stationary edge. In the scaled units, the edge derivative in W is $`c\tau`$ times the residual with Y first in

```math
 \begin{split}
     Y&=MX+W^\nu+O(\tau W^{\nu+1},\tau XW,tX^2),\\
     (r-r_*)/(c\tau)&=-MW+O(\tau W^2,\tau^{\nu-1} X).
 \end{split}                                                       \tag{5}
```

The scaled auxiliary value is analytic at bounded W through zero scale, starting with $`c\tau[W(Y-MX)-W^{\nu+1}/(\nu+1)]`$. The projected gradients are $`r-r_*,s-r_*`$ at stationarity.

Use two letters X and Y with waits $`k+e,\ k+1-e`$, respectively. For a letter i put $`e_X=e,\ e_Y=1-e,\ a_i'=a\mu^{e_i}`$. Define

```math
 \begin{split}
 f_i(B)&=B(\log(B/a_i')-1)+(T+e_i)\Omega(tB)/t,\\
 P(X,Y,X')&=f_X(X)+f_Y(Y)-s_\tau(X,Y)-s_\tau(Y,X'),\\
 C(X',X)&=f_X(X')-s_\tau(X',X).
 \end{split}                                                       \tag{6}
```

When $`M=1`$, keep w, the W on the closing edge, as a variable and write $`C(X',X,w)`$. Other edge roots use the approaching real branch as specified below. With $`d=2m+1`$ and physical $`T=k`$ the cost is

```math
 \begin{split}
 -L_{\mathcal P,\mathcal Q}-\mathcal Q\beta(v)-d\beta'_+(v)/q
   &=t\mathcal V_m,\\
 \mathcal V_m&=\operatorname{stat}\left\{\sum_{i=0}^{m-1}
            P(X_i,Y_i,X_{i+1})+C(X_m,X_0)\right\}.
 \end{split}                                                       \tag{7}
```

Indeed the difference bounds for the crossing times in [D, §2] use $`A=dn+m+e`$ here. Each increment is n or $`n+1`$; the minority is isolated by the two-step bound and the counts differ by one. Thus the cyclic word has exactly the form (7). The crossing limits in [D] use only $`A/d\to\infty`$, giving localization at every crossing uniformly in m. In particular all X,Y tend to $`a_X',a_Y'`$, and all edge W to the real odd roots of the limiting differences. We use only that every measured optimizer is such a stationary solution.

As in [D], (2) determines $`\beta(v),\beta'_+(v)`$ by the limit and difference quotient, and then $`\ell,a`$ since $`\mathcal V_m\sim-[(m+1)a_X'+ma_Y']`$. After subtracting this leading expression, the residual divided by m is $`O((1+k)t)`$ at transversality, while at tangency it is asymptotic to

```math
    -\frac{c\nu\tau}{\nu+1}
       (|a_Y'-M a_X'|^{1+1/\nu}+|a_X'-M a_Y'|^{1+1/\nu}).
```

Here the limiting wait derivatives vanish, the wait displacements are $`O(\tau+(1+k)t)`$, and the single closing edge adds $`O(\tau/m)`$ per pair. Hence the case and $`\nu`$ agree.

Let l be the least positive order of a nonconstant term in the two exponents. Write $`\Phi(I)=\ell+g I^l+O(I^{l+1})`$, initially allowing g zero on one side. Use

```math
        \theta=Tt^l,\qquad
        (u,z)=
        \begin{cases}
        (t,\theta),&\nu=1,\\
        (\tau^{1/\nu},\theta/\tau),&\nu>1 .
        \end{cases}                                                 \tag{8}
```

The physical parameters have $`u=e^{-\omega k}`$ with $`\omega>0`$ and $`z=k u^B`$ with B a positive integer. At zero t with fixed small $`\theta`$ write $`x_X=x,\ x_Y=y`$ for the leading actions, and

```math
        \log(x_i/a_i')+g\theta x_i^l=0,\qquad
                D_i=(1+lg\theta x_i^l)/x_i\ne0 .                     \tag{9}
```

### 3. Replacing the necklace by a line

Use a doubly infinite sequence of X sites indexed by $`i\in\mathbb Z`$. Each link from i to $`i+1`$ carries the ordinary term $`P(X_i,Y_i,X_{i+1})`$, except that the link from $`-1`$ to 0 carries $`C(X_{-1},X_0)`$ instead. Suppress the defect for a moment. The solution invariant by one cell will be called the center, and its value per ordinary link denoted by D. Restore the defect, solving for all letters, with w left free when present. Define

```math
 G=C(X_{-1},X_0)+\sum_{i\ne-1}
                        [P(X_i,Y_i,X_{i+1})-D].                      \tag{10}
```

**Lemma 2.** For small $`u,z`$ these solutions are analytic, also in small w if present. The sum converges locally normally. In the w case set $`F=-G_w/(c\tau)`$: it is analytic and $`F|_{u=0}=-w^\nu`$. For every physical optimizer in (7) there is a value $`G_*`$ from (10), evaluated at a small zero of F when applicable, such that

```math
                    \mathcal V_m=mD+G_*+O(e^{-c_1 km})             \tag{11}
```

for some $`c_1>0`$, as both indices tend to infinity. The zero may be complex.

**Proof.** First take transversality or $`M\ne\mu`$. All ordinary edge projections use simple roots when (5) is needed, the limiting differences being nonzero. The closing projection also does so unless w is kept free. Given the current letter variables, evaluate the two adjacent graph derivatives contributing to each letter equation; reset that letter by inverting its own $`f'_i`$ at this sum. At $`t=0`$ the pivots are (9). Graph derivatives and their first derivatives in the letter variables are $`O(\tau)`$ on fixed small complex neighborhoods with w held free. Thus on either a finite cycle or the line, in supremum norm this is an analytic substitution with Lipschitz constant $`O(u)`$ mapping a fixed product neighborhood into itself. Iteration from the leading values gives the claimed analytic dependence, including for the defect-free center.

Here and below analogues for arbitrarily many sites require only uniform convergence of each coordinate on smaller polydisks. After j iterations a site sees only links within distance $`O(j+1)`$, with absolute implicit constant. A homogeneous starting choice thus gives an $`O((C_1|u|)^j)`$ difference in fixed-point values between two locally matching neighborhoods of that radius. A finite list of starting choices determined by the incident links works equally well.

At $`M=\mu`$ there is no w. Call each edge going from the shorter wait to the longer small. Such edges are isolated. Both its neighboring limiting roots $`w_-,w_+`$ are strictly negative, including when one is at the closing link. Set each letter of type i to $`x_i(\theta)+\tau A_i`$, using separate displacements at different sites. On every small edge use $`W=u v_1`$ in (5) and divide by $`\tau`$. At $`u=z=0`$ the resulting right side for $`v_1^\nu`$ is

```math
                A_{\rm long}-\mu A_{\rm short}
                    =-\mu ac(w_-+\mu w_+)<0 .                       \tag{12}
```

Indeed the leading displacements are $`ca w_-`$ at its start and $`-c\mu^2 a w_+`$ at its end by the letter equations. The other displacements are obtained by the same rule, preceding root minus M times following root, multiplied by $`c a_i'`$, using zero for each small root. There are only finitely many local types. The division is analytic since the base difference is $`O(\theta)=O(\tau z)`$. Solve for $`v_1`$ near the real root. In the reset of the A's the regular W's vary by $`O(\tau)`$ per unit displacement and the small W's by $`O(u)`$; this follows from their implicit equations on fixed neighborhoods of the initial displacements. The reset itself uses the inverse of $`f'_i`$, subtracts $`x_i(\theta)`$ and divides by $`\tau`$; it is analytic since the graph gradients are $`O(\tau)`$ and $`f'_i(x_i(\theta))=O(t)`$. This again gives contraction $`O(u)`$. Every measured solution is captured: the convergence of the unscaled W's in (7) first gives the displayed limiting A's by the log equations, and then (12) gives the divided root. All estimates are uniform over the sites.

It follows that (10) converges normally, with geometric tails. Its finite counterpart, the cost in (7) at the constrained solution minus mD, differs by $`O(m(C_2|u|)^{c_2 m})`$ for some $`c_2>0`$. For example match the two neighborhoods of the defect to distance $`m/3`$ in ordinary cells, using an iteration count a sufficiently small fixed fraction of m on each. At all other cells compare both to the center. This comparison holds also for one w derivative on smaller disks by Cauchy's formula. In the finite value the w derivative is just the explicit derivative in C by stationarity; the same is true in (10) by the limit. Thus F has the indicated limit by (5). On a fixed small circle it is bounded away from zero and has $`\nu`$ interior zeros counted with multiplicity. Near zero it is a monic polynomial in w times a unit by Weierstrass preparation. At a measured root of the finite equation the modulus of F is $`O(e^{-c_3 km})`$, absorbing division by $`\tau`$. The distance to an infinite-line root is therefore $`O(e^{-c_3 km/\nu})`$, decreasing $`c_3`$ if needed. This proves (11). $`\square`$

Use the entire monic polynomial of values $`G_*`$ from the lemma. Its coefficients are analytic by the contour integrals of $`G^j F_w/F`$ for the power sums. Without w take the single value. We will use resultants of these polynomials after affine changes of the values. In particular, an identity saying that two finite lists have some common entry is analytic; no labeling of critical points or real selection assertion is implicit in its continuation.

### 4. Integer samples of an exponentially perturbed algebraic function

We record the separation argument independently. Throughout this section $`u=e^{-\omega k},\ z=k u^B`$ with constants as in (8). A scalar analytic germ in $`u,z`$ which is smaller than every $`e^{-Ck}`$ on an unbounded real sequence is zero: the first nonzero coefficient in u after substitution is a nonzero polynomial in k, as each power of k at fixed u-degree comes from just one monomial. The remainder is exponentially smaller, by convergence.

**Lemma 3.** Let D and $`\widetilde D`$ be analytic scalar germs, and let G and $`\widetilde G`$ now stand for two nonempty lists of roots of monic polynomials with analytic coefficients, all in $`u,z`$ near zero. Suppose at the sampled positive integers k, for some choice of entries,

```math
      m(D-\widetilde D)+G_*-\widetilde G_*
                              =O_C(e^{-Ck})\qquad(C>0) .            \tag{13}
```

Use positive integers m tending to infinity with $`\log m=o(k)`$. Then one of the following holds.

* For a convergent Puiseux germ $`P_0(k)`$ at infinity with positive pole order and positive leading coefficient, the lists $`D+G/P_0(k)`$ and $`\widetilde D+\widetilde G/P_0(k)`$ have a common value for every sufficiently large real k at the indicated $`u,z`$.
* On the samples, (3) holds with k as variable, and the numbers of samples in $`[X,\exp(cX)]`$ are bounded for some $`c>0`$.

In the second alternative **if the first fails**, no fixed convergent real Puiseux germ can give the exact depths infinitely often.

**Proof.** If $`D-\widetilde D=0`$, apply scalar separation to the resultant for the G lists. Then $`P_0=k`$ works. Otherwise the difference has modulus at least $`e^{-C_0 k}`$ eventually. The measured m is within $`O_C(e^{-Ck})`$ for every C of a root of

```math
       \prod_{i,j}\{w(D-\widetilde D)+G_i-\widetilde G_j\}=0 .       \tag{14}
```

This polynomial has analytic coefficients and is nonzero.

Here are details about the roots at infinity. Put $`h_0=1/k,\ u=h_0^A U,\ z=h_0^{AB-1}U^B`$ with A a large integer. Use the square-free part over the fraction field of analytic germs before substitution. Keep a finite list of nonzero germs covering the leading coefficient, denominators, discriminant and the identities of mutual divisibility of the original and square-free polynomials up to taking powers. For A sufficiently large every germ in this list becomes a monomial times a unit. Indeed its first U coefficient before the $`h_0^A`$ scaling is a nonzero finite Laurent polynomial in $`h_0`$; the possible negative order at U degree i is at most $`i/B`$. Thus after scaling the first coefficient has the smallest $`h_0`$ order. On a small product of punctured disks the roots are a finite covering; finite power covers in both variables remove permutation monodromy. The original polynomial gives a bound by a reciprocal monomial times a constant. Multiplying by this monomial and removing the axes gives convergent series. This is the elementary two-parameter case of the preparation in [D, §6].

Consequently each nonzero root begins with

```math
                         c_0 e^{-\gamma k} k^\rho,\quad
     \gamma\in\omega\mathbb Q,\quad \rho\in\mathbb Q,\quad c_0\ne0.
```

This follows by expanding first in the covered U and then in the covered $`h_0`$. A root which can occur infinitely often must have $`\gamma=0,\ \rho>0,\ c_0>0`$. It must be real along the whole eventual ray: otherwise its imaginary part likewise has a nonzero leading equivalent. Such a root has the form

```math
                    F(k)=P(k)+O(e^{-\delta k})                      \tag{15}
```

where P is a convergent Puiseux germ of positive pole order. In fact P is algebraic over $`\mathbb R(k)`$: insert F into (14) and take the lowest u-degree of that polynomial after $`z=k u^B`$. Its coefficient is a nonzero polynomial in $`k,w`$; evaluation at $`w=P(k)`$ must vanish identically since a nonzero Puiseux germ is not exponentially small. Any fixed real Puiseux germ matching m infinitely often would agree identically with some F by the same leading-term argument. This gives the first alternative, as does any F itself algebraic over $`\mathbb R(k)`$, by convergent Puiseux expansion of algebraic functions at infinity. In the latter case one can just use (15): a nonzero difference of two algebraic branches cannot be exponentially small.

Suppose now the first alternative fails. Discard branches used only finitely often. This proves (3) with strict positivity after discarding finitely many samples. It remains to bound their number. Fix one of the remaining F's and a nonzero polynomial $`R(k,w)`$ vanishing at its P. Use its distinct monomials $`k^i w^j`$, of number J. The J functions

```math
                             k^i F(k)^j                              \tag{16}
```

are linearly independent over $`\mathbb R`$ as germs by nonalgebraicity. Their evaluations at the samples assigned to F remain a nonsingular square matrix for **any** J distinct sufficiently large samples, even after F is replaced by the actual m's. We justify this assertion since the accuracy in (13) is qualitative.

On a real half-line change F by smooth bumps of radius $`1/3`$ at the assigned integers, of heights $`m-F(k)`$, with a fixed compactly supported smooth shape of value one at zero. The resulting $`\bar F`$ interpolates the integers; the changes and each fixed number of their derivatives decay faster than every exponential. Every nonzero element of the field of fractions of the convergent covered series above, restricted to the ray, has a leading equivalent of the displayed exponential-power form. Indeed the two successive first terms cannot cancel there. This field is closed under real differentiation by the formulas for $`h_0,U`$. Order (16) arbitrarily. Each initial Wronskian is nonzero as an analytic germ by independence: at an ordinary real point one can first take a basis with distinct Taylor orders, giving a nonzero leading Vandermonde. Hence it is bounded below in magnitude by some $`e^{-C_1 k}`$ for all sufficiently large k. The changes produced by the bumps in each such determinant are superexponentially small, since all entries before the changes are bounded by some fixed exponential. Thus every initial Wronskian for the interpolated functions is nonvanishing on a common half-line. This implies the assertion by Rolle's theorem: divide by the first function and differentiate; the shortened initial Wronskians are the corresponding old ones divided by powers of the first function, and induction bounds the distinct zeros of a nontrivial combination by $`J-1`$.

On the other hand the evaluation determinant at J such integers is an integer. Replace one column by the combination given by R with a nonzero coefficient there. This multiplies the determinant by a fixed nonzero real number. Each entry of the replaced column at $`k\ge X`$ is $`O(e^{-\delta X/2})`$ by (15) and the polynomial growth of m on these samples. On $`k\le\exp(cX)`$ each other entry is $`O(e^{C_2cX})`$ for a fixed $`C_2`$. Choosing c sufficiently small gives an integer determinant of modulus less than one, a contradiction. Take the minimum c and sum the bounds over the finite list of F's. $`\square`$

A fixed translation $`k=n-2R`$ preserves all stated tests, decreasing c or $`\delta`$ when needed. Positive rational power growth in (15) also proves that rule 2 of Theorem 1 precludes the second alternative alone. It remains to show that the **first** alternative implies germ recovery. This is the inverse part of the argument.

### 5. Varying the ratio

By (2), (7), (11) we may use Lemma 3. Assume its first alternative. Thus a critical-value resultant vanishes on the physical parameters for the two lists

```math
                              D+G/P_0(k).                            \tag{17}
```

The scalar in the denominator is the **same** for both sides. We can now allow independent small u and z with

```math
                         k=z/u^B=\theta/t^l                        \tag{18}
```

in that denominator and the waiting terms, initially for $`k>0`$ sufficiently large. Indeed set $`h_1=k^{-1/N}`$ for a common Puiseux denominator N, $`u=h_1^A U,\ z=h_1^{AB-N}U^B`$ with A sufficiently large. The resultant is analytic on this bidisk, since $`1/P_0`$ vanishes at the origin in $`h_1`$. Nonzero first U degree then first $`h_1`$ degree would contradict the identity along the physical ray. At fixed small u the continuation also works on either side of zero in z where the lists continue and $`|z/u^B|`$ stays sufficiently large: use a small semicircle, keeping one common branch of the now possibly complex scalar.

At tangency fix small nonzero z and let $`u\to0`$. The constant terms of G are $`-a_X'`$ on every branch and the remaining terms are $`O(\tau)`$, by (6), (10) and the contraction proof. The order-$`\tau`$ difference in D is therefore zero. The z-dependent term at that order in D is just

```math
                     z g\,\frac{(a_X')^{l+1}+(a_Y')^{l+1}}{l+1}.
```

Indeed $`f_i`$ at the limiting letter has this correction with its own letter, and the edge roots at leading order are independent of z even at $`M=\mu`$. At transversality take the limit at fixed $`\theta`$, then differentiate the common leading value of D in $`\theta`$ at zero to get the same coefficient without z. Thus g is common and nonzero.

We continue (17) to a fixed small open interval of $`\theta`$, bounded away from zero, as t decreases to zero. At $`M=\mu`$ we need the side on which

```math
                H(\theta)=x_{\rm long}(\theta)
                              -\mu x_{\rm short}(\theta)<0 ;
```

its derivative at zero is nonzero by (9). The side is common whenever needed. The ordinary nonzero-root charts and the free w chart present no obstruction. We check the uniform continuation on the line when $`M=\mu`$.

Use the letter displacements $`A_i`$ of Lemma 2. In fixed small neighborhoods of their limiting values in that proof the small-edge equation in W has

```math
 W^\nu=H(\theta)+\tau(A_{\rm long}-\mu A_{\rm short})
                   +O(\tau |W|+\tau |W|^{\nu+1}+t).
```

The second term is strictly negative of order $`\tau`$ on real neighborhoods by (12). The real negative solution has magnitude comparable to $`(|\theta|+\tau)^{1/\nu}`$: rescale by this size and use the simple negative root on a compact range separated from zero. It depends analytically on the data locally, also for the displacements in fixed sufficiently small complex neighborhoods. Its displacement derivatives are $`O(\tau/(|\theta|+\tau)^{1-1/\nu})=O(u)`$. Thus the reset on the line stays contracting and near its limiting displacements along the whole continuation. For fixed nonzero $`\theta`$ one can again work in the original letter variables with simple ordinary roots. This proves the continuation; the contour used for any free w is uniform by (5).

At fixed $`\theta`$ we now have

```math
 \rho=y/x,\qquad \rho_0=\mu^{1-2e},\qquad
                     z_0=g\theta x^l=\frac{\log(\rho/\rho_0)}{1-\rho^l}.
                                                                    \tag{19}
```

The ratio ranges over an open interval. At tangency compare the order-$`\tau`$ coefficient of D there. Again G has common constant term, the leading wait value for a single X, and is otherwise $`O(\tau)`$ from it. Up to a known nonzero factor and $`|x|^{1+1/\nu}`$, the coefficient gives

```math
              c\big(|\rho-M|^{1+1/\nu}+|1-M\rho|^{1+1/\nu}\big).
```

The finite nonzero branch points are exactly $`M,1/M`$ by analytic continuation from that interval; at coincidence the terms add. With $`M\le1`$ this gives M and then c. Shrink the interval to keep both ordinary edge differences nonzero.

### 6. Three independent inputs

Use the new waits

```math
 f_i(B)= B\{\log(B/x_i)-1-g\theta x_i^l\}
                                    +(\theta/t^l+e_i)\Omega(tB)/t, \tag{20}
```

which agree with (6) at (9). We show that the resultant for (17) vanishes for **independent** $`x,y,\theta`$ near a regular point of (19), with these waits and $`k=\theta/t^l`$. In the new parameters k is a scalar, not a length of a physical block.

First the lists are defined by the same constructions. Equation (9) for the leading letter is now built into (20), and its pivot is still $`D_i`$. We are off the ordinary branch points. With fixed small $`\theta\ne0`$, the resultant is analytic in a fixed root of t at zero, since the only additional power cover needed beyond $`\tau`$ is for $`1/P_0(\theta/t^l)`$. Each coefficient is algebraic over $`\mathbb C(x,y,\theta)`$, where the constants include the tables' Taylor data. For the waits this follows by expanding $`\log(B/x_i)`$ at $`B=x_i`$; the coefficients of the graph use only algebraic operations and simple limiting roots. At any finite order the iteration of §3 for the letters is exact through that order after finitely many steps, and only finitely many ordinary links contribute to (10), since dependence on each extra link costs a factor $`O(\tau)`$. In particular before solving the seam the coefficients at each order are polynomials in w with algebraic coefficients, using the analytic generator in (5). The power sums of the seam values likewise have algebraic coefficients: at zero scale $`F=-w^\nu`$, so at each order the residues in §3 involve only finite jets. This avoids taking roots of an equation with a possibly multiple zero in the new parameters.

Secondly the change

```math
                 x,y,\theta,t\ \mapsto\
                 b_1x,b_1y,b_1^{-l}\theta,t/b_1
```

for positive $`b_1`$ near one multiplies every value (17) by $`b_1`$. Indeed (20) has this covariance, the unscaled edges and the scalar k are unchanged, and the small-root prescriptions are preserved (rescale w by $`b_1^{1/\nu}`$). If the resultant is the product of J differences, its coefficient at $`t^r`$ has degree $`J+r`$ in this scaling of $`x,y,\theta`$. Divide by $`(-x)^{J+r}`$. What remains is algebraic in $`\rho,z_0`$, and it vanishes along (19). But $`\rho,z_0`$ on that arc are algebraically independent by the infinite monodromy of the logarithm. A nonzero algebraic germ vanishing along the arc would force the nonzero constant coefficient of its minimal polynomial, after clearing denominators, to vanish there. This is impossible. All coefficients thus vanish identically and convergence gives the assertion.

### 7. The frozen center

Put $`\lambda=1/\theta`$ and scale all costs by $`\lambda`$. The new letter terms and the scale of the edge terms are

```math
 \begin{split}
      H_i(B)+\lambda f_i^0(B),\qquad
      H_i(B)&=\Omega(tB)/t^{l+1}-g x_i^l B,\\
      f_i^0(B)&=B(\log(B/x_i)-1)+e_i\Omega(tB)/t,\qquad
                    \text{edge term }-\lambda s_\tau .
 \end{split}                                                       \tag{21}
```

Write $`D^\lambda,G^\lambda`$ for the center and seam in these units. The resultant of

```math
       D^\lambda+\pi G^\lambda,\qquad
                \pi=1/P_0(1/(\lambda t^l))                           \tag{22}
```

and its counterpart vanishes initially by §6. We can carry this identity to $`\lambda\to0`$ along a fixed path in a bounded complex region. At t zero the letter pivots are $`lg x_i^{l-1}+\lambda/x_i`$; avoid the two forbidden points and stay away from zero itself until the end. Use a final radial segment to zero. On the compact path including its endpoint and for $`x,y`$ in smaller neighborhoods the pivots are uniformly nonzero. Thus the same reset with (21) and derivatives of $`\lambda s_\tau`$ gives the unique nearby solutions at fixed w for all small t. The remaining equation at w is always the original edge equation, even at $`\lambda=0`$, i.e. before the limit we divide the stationarity equation by its factor $`\lambda`$. The same small circle works since at $`t=0`$ the two endpoints of that edge have identical leading letter. The lists continue, and $`\pi\to0`$ at the end on every such continuation. All statements henceforth hold for each sufficiently small fixed positive t, with $`x,y`$ free locally.

At $`\lambda=0`$ let U and V denote the solutions near x and y of $`H_X'(U)=H_Y'(V)=0`$. Every X site has action U and every Y site V. The seam value is $`H_X(U)`$ on every branch. Thus (22) gives equality of

```math
                          H_X(U)+H_Y(V)
```

and its counterpart. Differentiating in x and in y yields U and V individually (the multipliers $`-lg x_i^{l-1}`$ are nonzero). Hence $`\Phi`$ agrees by the stationarity equations and variation of U, and $`\Omega`$ agrees as well. U and V are independent local coordinates by their nonzero derivatives.

The difference between any two seam values from the two tables is now $`O(|\lambda|)`$, since the zeroth values agree even at fixed w. It follows that the first derivatives of $`D^\lambda`$ at zero agree: the compensating term in (22) is $`o(|\lambda|)`$. By stationarity these derivatives give

```math
                s_\tau(U,V)+s_\tau(V,U)=
                \widetilde s_\tau(U,V)+\widetilde s_\tau(V,U).       \tag{23}
```

But this is the entire edge part of the center action at arbitrary arguments near $`(U,V)`$. Thus $`D^\lambda`$ itself agrees for small $`\lambda`$ by the common stationary equations. Cancelling it and dividing by the nonzero $`\pi`$ in (22) shows that the two lists of $`G^\lambda`$ have a common value for every sufficiently small nonzero $`\lambda`$ on the final segment. In particular there is no need to disentangle equal-order coefficients of the Puiseux scalar and of the edge.

### 8. Two ends of the seam

Write $`E(A,B,w)`$ for the auxiliary closing edge $`s_\tau(A,B)`$, without the minus sign, omitting w if not present. At $`\lambda=0`$ its endpoints are U. With w present let $`w_0`$ run through the distinct small solutions of $`E_w(U,U,w_0)=0`$. Near a generic U these solutions can be taken analytic in U, each with constant multiplicity. Indeed use preparation and the square-free part in the one base variable U, avoiding the isolated zeros of denominators and discriminant. Repeated factors throughout are allowed. Shrink the open patch for both tables, at the current fixed t. Without w use just the one edge.

For such a limiting root define

```math
 \begin{split}
     R_1&=\partial_1 s_\tau(U,V),\qquad
     R_2=\partial_2 s_\tau(V,U),\qquad B_0=(f_X^0)'(U),\\
     E_0&=E(U,U,w_0),\qquad E_i=\partial_i E(U,U,w_0)\quad(i=1,2).
 \end{split}
```

The derivatives $`E_i`$ hold w fixed. For a value tending by its root to $`w_0`$, the expansion is

```math
 \begin{split}
 G^\lambda={}&H_X(U)+\lambda(f_X^0(U)-E_0)\\
 &-\frac{\lambda^2}{2H_X''(U)}
 \left\{ (B_0-R_1-E_2)^2+(B_0-R_2-E_1)^2
                              -(B_0-R_1-R_2)^2 \right\}
          +o(|\lambda|^2).                                         \tag{24}
 \end{split}
```

To see this first fix w. One may compute the Taylor coefficients on a finite cycle minus m centers, then take its limit, by the normally convergent estimates of §3 along the compact path. At $`\lambda=0`$ the Hessian in all letters is diagonal. The linear term is the explicit perturbation at those letters. The quadratic coefficient is minus one half the sum of the squares of the perturbing gradients divided by the individual diagonal entries, by differentiating the stationary equations. The Y terms cancel, as do all ordinary interior X terms except for the subtraction of one more center. One endpoint has outgoing ordinary edge and incoming closing edge; the other has outgoing closing edge and incoming ordinary edge. This gives exactly (24) at fixed w. If the limiting root has multiplicity j, its perturbation is $`O(|\lambda|^{1/j})`$ by the order of $`E_w`$ and the uniform $`O(|\lambda|)`$ displacement in the divided equation. The explicit $`E(U,U,w)`$ changes by $`O(|\lambda|^{1+1/j})`$. It already carries a factor $`\lambda`$. This justifies (24) also for multiple roots.

For each U,V some pair of limiting roots gives equal first and second coefficients, by taking a sequence on the final segment and a subsequence with fixed limiting pair. Some fixed pair does so identically on an open patch: these are finitely many analytic equality loci. Thus $`E_0`$ agrees, and $`E_1+E_2`$ agrees by differentiating it in U. Also $`R_1+R_2`$ agrees by (23). Equality of the braces in (24) now implies

```math
      (R_1-R_2-E_1+E_2)^2=
      (\widetilde R_1-\widetilde R_2-\widetilde E_1+\widetilde E_2)^2 .
```

On an open patch choose one sign by analytic factorization. Differentiating in V removes all seam terms. Together with the mixed derivative of (23), this gives

```math
     \partial_{12}s_\tau(U,V)=
       \partial_{12}\widetilde s_\tau(U,V)
        \quad\text{or}\quad
     \partial_{12}s_\tau(U,V)=
       \partial_{12}\widetilde s_\tau(V,U) .                         \tag{25}
```

The sign is the same for the reverse orientation, by the sum.

For clarity, a single choice in (25) holds throughout the regular two-color patch and at all sufficiently small t. The two analytic factors for the alternative, or just their product, continue off the smaller patches to the connected regular patch at each t. The product thus vanishes identically there, hence also jointly in the regular variables and scale. At $`M<1`$ the transposed choice is impossible: at leading order divided by $`\tau`$, the mixed derivative is

```math
                   -cM/(\nu W^{\nu-1}),\qquad W^\nu=V-MU ,
```

with a different branch line on transposition. Otherwise transpose the second table if needed, which is precisely overall reversal.

Finally, (25) leaves only the action gauge. We spell this out to ensure that the two regular sectors do not get separate gauges. At transversality each coefficient of the difference of edge values is a polynomial in U,V. At tangency each coefficient in $`\tau`$ is a Laurent polynomial in $`W=(V-MU)^{1/\nu}`$ with polynomial coefficients in U: solve (5) recursively by division by $`\nu W^{\nu-1}`$. For the transposed choice when $`M=1`$ the real odd root changes sign. The coefficients describe the two orientations by the same Laurent expressions. Vanishing mixed derivative on an open set is thus a Laurent identity. The first derivative of a difference coefficient in U, at fixed V, is independent of W and so polynomial in U. The other derivative is polynomial in V by using $`U=(V-W^\nu)/M`$. Integrate and use homogeneity of positive degree and (23). Only differences of pure equal powers remain, with opposite coefficients, i.e. the formal unscaled gauge $`B(I)-B(J)`$. It starts above linear degree since the scaled edge has zero constant-scale term. On one fixed regular ray the difference of projected first derivatives is analytic in $`\tau`$ and equals its one-variable formal gauge derivative evaluated at $`tU`$. This gives convergence in I. The analytic shear of the hyperbolic axes removes that gauge; equality on an open sector gives equality of the analytic graph germs in regular graph coordinates. Transport along the orbit and its tails as in [S, §8] gives the marked conjugacy claimed in Theorem 1. $`\square`$

The placement of the integer tests in this argument matters. Before the rank test the integer depth may depend arbitrarily on the outer index. After it, the only cancellation law requiring inversion is a single convergent Puiseux germ, which can be continued to the frozen center. No bound on the number or simplicity of maximizing branches other than the scalar analytic preparation at the seam is needed.
