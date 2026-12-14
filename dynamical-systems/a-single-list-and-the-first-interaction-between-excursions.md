# A single list and the first interaction between excursions
## The inverse problem at a tangency of unequal slopes

*Research draft. Not externally refereed or formally verified.*

> **导读**　只看一种绕数的极长内接多边形，再读它附近的标记长度。多边形绕基准周期轨很多圈，出去又回来的次数固定，至少三次；比整倍数多一圈或少一圈，只选一边。若最优接轨相切而两侧斜率不同，这一列数据就足以恢复沿轨道的解析辛动力学。不要求双曲周期轨有任何非线性项。这里只复原局部动力学，不断言能认出整张球桌。
>
> 难点是两段远行可能有相同的测量尺度。分支点能把不同尺度拆开，却不能拆开相等的两个。再算一阶，发现前一段对下一段的影响只通过平均值传过去。第三段远行因而给出一次额外的导数检测，恰好够用。

### 1. Result

Consider a bounded strictly convex planar billiard with regular real analytic boundary. In a positive period-one boundary parameter take the maximum perimeter $`L_{P,Q}`$ of inscribed polygons in Q steps of winding P, with increments in $`[0,1]`$. Use the continuous convex extension of $`\beta(P/Q)=-L_{P,Q}/Q`$.

Fix a reduced $`v=p/q\in(0,1)`$ with a unique maximizing orbit up to cyclic shift, hyperbolic. Suppose its increasing minimizing connection is unique modulo time and lift. As usual this means that, for the increasingly ordered lifted sites $`a_i`$ with $`a_{i+q}=a_i+1`$, there is only one minimizer of excess negative length with

```math
 z_{iq+j}-ip\longrightarrow a_{jp}\quad(i\to-\infty),
 \qquad z_{iq+j}-ip\longrightarrow a_{1+jp}\quad(i\to+\infty),
 \qquad 0\le j<q,
```

subtracting $`q\beta(v)`$ per q edges and identifying shifts by q steps with lift adjustment. Other gaps follow by translation. We assume this connection is tangent with **unequal slopes** in the precise sense of (3) below.

Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$. Fix **one** integer $`d\ge3`$ and **one** sign $`\epsilon=\pm1`$. Form the centers

```math
 A_n=dn+\epsilon,\qquad P=pA_n+dh,\qquad Q=qA_n+db.
```

They are reduced. Given $`0<B<Q,\ PB\equiv-1\bmod Q,\ h'=(1+PB)/Q`$, the data are just

```math
                           L_{mP+h',mQ+B} .                         \tag{1}
```

Use any unbounded set of positive integers n, and at each retained n any unbounded set of positive integers m. In a comparison allow differences $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$.

**Theorem 1.** In this class the data (1) determine the analytic symplectic germ of the billiard dynamics along the periodic and connecting orbits, up to overall reversal. More explicitly there is an analytic diffeomorphism of neighborhoods of the corresponding compact sets carrying one onto the other and conjugating the collision maps symplectically, or conjugating one to the inverse of the other anti-symplectically. For even d the restriction to this class of contacts is itself detectable among tables satisfying just the first two uniqueness assumptions with the hyperbolic maximizing orbit.

In particular the theorem allows a precisely linear saddle normal form if one occurs. We make no realization assertion about this case. For odd d the comparison is within the unequal-slope class. Neither a shape conclusion nor a priority assertion is intended.

**Inputs.** We use the following companion arguments.

* [S, *Two lists with the same excursion count in an analytic billiard*](two-lists-with-the-same-excursion-count-in-an-analytic-billiard.md), §§2–3, 5–6, 8 for the dynamical reduction, and its stated inputs including recovery of the return normal form at each retained late center by [*A single Farey sequence and the local normal form of a convex billiard*](a-single-farey-sequence-and-the-local-normal-form-of-a-convex-billiard.md), Theorem 1.
* [R, *Two regular rays at a tangent billiard connection*](two-regular-rays-at-a-tangent-billiard-connection.md), §§4–7 for the indecomposable rational function and the wave equation. See also [*Passing through a resonant ray of a billiard connection*](passing-through-a-resonant-ray-of-a-billiard-connection.md), §§4–6 for the limiting ray of zero opening.

[S] separates the observations of the repeated and other waits by comparing two lists. Here we have only one. We instead use ramification to separate scales, and when two scales agree, use the first interaction of the angular means. The latter occurs **after** the term normally used for the inverse test.

### 2. The three openings

Use the symplectic q-return chart

```math
       (X_0,Y_0)\longmapsto(X_0 e^{-\Phi(I)},Y_0 e^{\Phi(I)}),
 \quad I=X_0Y_0,\quad \ell=\Phi(0)>0,\quad\mu=e^{-\ell},\quad
 \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

Use a common sufficiently large fixed R to cut the excursion at times $`-Rq,Rq+b`$, and write its graph

```math
 (I/w,w)\longmapsto(u',J/u'),\qquad
 r=\log w,\quad s=\log(-u'),\quad dS=r\,dI+s\,dJ .                    \tag{2}
```

At the connection $`r=r_*,s=s_*,I=J=S=0`$; put $`a=-\exp(r_*+s_*)<0`$. At tangency $`K=S-Js`$ is analytic in $`I,s`$, and

```math
 \begin{aligned}
 r=K_I&=r_*-M(s-s_*)+O(|I|+(s-s_*)^2),\\
 J=-K_s&=MI+c^{-\nu}(s-s_*)^\nu+
       O(I^2+|I(s-s_*)|+|s-s_*|^{\nu+1}),\quad c,M>0,
                 \quad \nu\ge3\text{ odd}.                         \tag{3}
 \end{aligned}
```

Unequal slopes means $`M\ne1`$; by reversal arrange $`0<M<1`$. Reversal transposes (2) on interchanging endpoints, replacing M by $`1/M`$; our cyclic word is unchanged up to shift after reversal. These are the conventions of [S, §2].

Put $`e=\mathbf 1_{\{\epsilon=-1\}},\ k=n-2R-e,\ t=\mu^k,\ \tau=t^{1/\nu}`$. The balanced word has d waits of lengths $`k+e_i`$ in q-returns, $`e_i=e`$ except for $`e_{d-1}=1-e`$, indexed cyclically with wait i just before excursion i. Use

```math
 x_i=a\mu^{e_i},\qquad H_i=x_{i+1}-Mx_i,\qquad
 \begin{array}{c|c|c}
   \text{edge}&(x_i,x_{i+1})/a&\text{multiplicity}\\ \hline
   A&(\mu^e,\mu^e)&d-2\\
   B&(1,\mu)&1\\
   C&(\mu,1)&1 .
 \end{array}                                                       \tag{4}
```

Labels B,C in the rest of the argument refer to edges, not markings or error rates.

We recall the exact inputs from [S]. Localization and (5)–(6) there, the balanced competitor and Lemma 2 give unique hyperbolic maximizing centers for large n. None of these steps require d even when $`M<1`$. Indeed the lifted count is d, balanced integer waits minimize the leading cost, and there is just one cyclic word. The only possible level above zero in [S, (10)–(11)] is the single B if $`M=\mu`$; both its neighbors have negative limiting roots, exactly as needed there. Thus the same proof and the single-level form of [S, Lemma 3] apply unchanged for odd d. For even d one can test for transversality first by [S, (13)] and distinguish $`M=1`$ below by the multiplier.

Continuity reads the central lengths from (1). As in [S, (5)–(7)], one obtains $`\beta(v),\beta'_+(v)`$, then $`\ell,a`$ by the exponential rate and coefficient of

```math
 D_d=-L_{P,Q}-Q\beta(v)-d\beta'_+(v)/q
                  \sim -t\sum_i x_i.
```

One also reads $`\nu`$ by the exponent of the next nonzero term

```math
        -t\tau\frac{c\nu}{\nu+1}\sum_i |H_i|^{(\nu+1)/\nu} .          \tag{5}
```

The exponent function $`\phi_d(J_c)`$ of the full central return, in its canonical normal form with action $`J_c`$, is known at each late center by the indicated one-saddle theorem. In units $`-\log\tau`$ its constant term $`\phi_d(0)`$ has limiting ratios

```math
 \begin{cases}
  d,& M<1,\ M\ne\mu,\\
  d-1+1/\nu,& M=\mu,\\
  2\sum_{i=0}^{(d-2)/2}\nu^{-i},& M=1,\ d\ \text{even}.
 \end{cases}                                                       \tag{6}
```

Indeed [S, (10),(12)] give a factor asymptotic to a positive constant times $`\tau^{\nu^{-j}}`$ on level j. For even $`d\ge4`$ the last ratio is strictly less than three. In the middle case c is now known from (5).

In the first case of (6) every edge is regular at leading order. We show that **one** list determines $`M,c`$ even for $`d=3`$. Set $`r_0=(\nu+1)/\nu`$. Use the initial angular functions of [R, (14),(17)–(18)],

```math
 \begin{aligned}
 W=u+B'\zeta+C'/\zeta,\quad b'=B'C',\quad
 H={\rm ct}\,W^\nu=u^\nu h_0(z),\qquad
 Z=C'[W^\nu]_1=u^{\nu+1}g_0(z),\qquad z=b'/u^2 .
 \end{aligned}                                                      \tag{7}
```

Here $`[\,]_j`$ extracts Laurent coefficient j and $`{\rm ct}=[\,]_0`$. Begin at $`u=H^{1/\nu}`$ real, $`z=0`$. Define an algebraic germ $`\mathfrak b`$ by

```math
 \mathfrak b(g_0(z)h_0(z)^{-r_0})=z h_0(z)^{-2/\nu}.
```

Thus $`b'=|H|^{2/\nu}\mathfrak b(Z/|H|^{r_0})`$.

In the measured, uncalibrated scale $`J_c=t\tau z'`$ we obtain the following identity of coefficientwise limits:

```math
 \lim_{n\to\infty} \tau^{-d} \exp(-\phi_d(t\tau z'))
 =
 \prod_i\left\{
 -\frac{c M x_{i+1}}{\nu |H_i|^{(\nu-1)/\nu}}
 \frac{\nu\,\mathfrak b(z'/s_i)}{z'/s_i}
 \right\},\qquad s_i=c|H_i|^{r_0}.                                 \tag{8}
```

Indeed [R, Lemma 2] or [S, (15)–(20)] gives a factor $`\tau\Lambda_i`$ per edge. Normalize the positive first mode of X to $`\xi`$, the normal variable, and let the second variable be $`\eta`$ with $`\xi\eta=Z=z'/c`$. At the limit $`C'=-\eta/M,\ \Lambda_i\xi=c x_{i+1}B'`$, hence $`\Lambda_i=-c M x_{i+1} b'/Z`$. This proves (8), using only regular finite jets before taking the limit.

The log of $`\nu\mathfrak b(s)/s`$ has derivative $`(\nu-1)/2`$ at zero by expanding (7). It has infinitely many nonzero coefficients: an exponential of a nonconstant polynomial cannot be algebraic, by its growth along a suitable ray. Thus (8) after division by its constant and taking logs gives $`\sum_i s_i^{-j}`$ for an unbounded set of positive j. These determine the multiset of the $`s_i`$, by successively taking the largest inverse scale and its multiplicity from the limits. Its largest **scale** is $`s_C=c|a|^{r_0}(1-\mu M)^{r_0}`$, strictly. From the constant in (8) and the multiset one reads $`M c^{2/r_0}`$ by multiplying each factor by $`\nu s_i^{(\nu-1)/(\nu+1)}/(-x_{i+1})`$ and taking the positive d-th root of the product. Division by $`s_C^{2/r_0}/a^2`$ gives $`M/(1-\mu M)^2`$, strictly increasing. This recovers M and then c.

### 3. Leading test and its angular expansion

Arrange $`r_*,s_*`$ to agree by constant normal gauges. The ordinary gauge on the saddle multiplies the two coordinates by $`e^{-g(I)},e^{g(I)}`$. Use the finite-order normalization of [S, §8], with weights $`\nu,1`$ on $`I,s-s_*`$, removing the pure $`(s-s_*)^{\nu j}`$ coefficients of K at weights $`\nu j,\ j\ge2`$. Its leading gauge direction in the variables $`I=tX,\ s=s_*+c\tau W`$ is a multiple of
$`(MX+W^\nu)^j-X^j`$. Work to arbitrarily large finite order; convergence of the gauge is handled at the end.

Consider the first weight N of difference in K or in $`\Omega`$, with I of weight $`\nu`$. If finite it exceeds $`\nu+1`$. At each center compare $`D_d+\int_0^{ct\tau Z}\phi_d(s')\,ds'`$ for the two tables. The comparison in [S, (8), Lemma 3, §8] applies up to, but **not** including, separation of the readings. To recall the procedure, write $`T=k`$ as a parameter on the nonlinear wait and compare the responses at fixed normal action, first changing waits and then interpolating K. At fixed Z-order the identities continue coefficientwise with T independent. At weight N a waiting discrepancy with term $`c_w I^l`$ gives $`c_w\sum (T+e_i)x_i^l`$; no leading graph term involves T. Hence this discrepancy is absent. The leading graph difference is $`\tau^N P(X,W)`$, with P a nonzero homogeneous polynomial in the indicated weights.

Write $`G(x,y,Z)`$ for its single-edge mean

```math
 \begin{gathered}
 H=y-Mx,\quad \gamma=y+Mx,\qquad
 X=x-[W^\nu]_+/M,\quad Y=y+[W^\nu]_-,\\
                  G(x,y,Z)={\rm ct}\,P(X,W),                        \tag{9}
 \end{gathered}
```

using (7) and retaining strictly positive or negative Laurent powers. Its limiting test is

```math
                (d-2)G_A+G_B+G_C=0,                                \tag{10}
```

where the subscripts use (4). In (10) we rescale to $`a=1`$. Indeed simultaneous dilation by a real factor b of W and $`b^\nu`$ of x,y dilates Z by $`b^{\nu+1}`$, G by $`b^N`$; use $`b^\nu=a`$ to deduce the rescaled identity. If $`M=\mu`$, B uses the positive boundary node after this dilation. This is precisely the one-level continuation in [S, §§5–6], or the negative node before rescaling in [*Passing through a resonant ray*, §4]. It uses fixed-order identities rather than convergence of the normal charts on a common region. All other terms use the indicated regular germ from (7).

We collect some angular facts from [R]. Put $`\rho^2=-4b'`$. In the real sector from $`H>0,\ Z=0`$, continuation to $`Z<0`$ reaches $`H=0`$ at the largest Legendre zero of degree $`\nu`$, with $`u>0`$. There (7) is still regular and the functions have local expansions at $`x=y=0,\ Z=-1`$

```math
 \begin{aligned}
 \sigma(H,Z)=\rho^2&=\sum_{r\ge0}c_r H^r(-Z)^{(2-\nu r)/(\nu+1)},
                                      && c_0>0,\ c_1\ne0,\\
 G(x,y,Z)&=\sum_{j\ge0}(-Z)^{(N-\nu j)/(\nu+1)}G_j(x,y),\\
 G_{xy}&=\tfrac M4\partial_Z(\sigma G_Z).                            \tag{11}
 \end{aligned}
```

Here $`G_j`$ has ordinary degree j. These are [R, (21)–(25)]: in the coordinates $`u,\rho,\gamma`$, (9) is polynomial of weight N and satisfies $`\Delta G=|\nabla H|^2 G_{\gamma\gamma}`$, which in $`x,y,Z`$ gives the last equation. For negative H begin by negating W and x,y; the degree-j reading on such a ray is therefore $`(-1)^{N+j}G_j(x,y)`$, evaluated at the originally specified x,y. The same expansions hold for the dilational derivatives $`xG_x,yG_y`$, replacing $`G_j`$ by its corresponding derivatives. Write **allowed** for a degree j with

```math
                        N-\nu j\in(\nu+1)\mathbb Z_{\ge0}.
```

A polynomial in Z on any ray contributes only at allowed degrees: scale x,y by $`s>0`$ with $`Z=-1`$ fixed, so the original Z becomes $`-s^{-(\nu+1)/\nu}`$ and the prefactor is $`s^{N/\nu}`$. At allowed degrees the sign for negative H is positive.

### 4. Separation by branching

**Lemma 2.** If the three openings in (4) have distinct absolute values, every term in (10) is polynomial in Z. In the only remaining case $`H_A=-H_B\ne0`$, $`G_C`$ and $`(d-2)G_A+G_B`$ are polynomials in Z.

**Proof.** Write $`w=Z^\nu,\ K_0=\mathbb C(w)`$. For $`H\ne0`$ the variable z in (7) satisfies

```math
 F(z)=w/H^{\nu+1},\qquad F=g_0^\nu/h_0^{\nu+1},\qquad
               u=Zh_0(z)/(Hg_0(z)).                                \tag{12}
```

We use [R, Lemma 4] and its proof. With $`m_0=(\nu+1)/2`$, this F has degree $`m_0\nu`$ and is indecomposable over $`\mathbb C`$. Its finite nonzero branch set is nonempty, with total ramification $`2m_0-2`$ away from zero and infinity. Also $`h_0,g_0`$ have no common zero, and $`z=\infty`$ is a pole of F.

The field $`K_H=\mathbb C(z)`$ has no proper intermediate fields over $`K_0`$. Moreover $`G/Z^N\in K_H`$: in (9) replace $`\gamma`$ by $`u^\nu h_0(z)\gamma/H`$ and $`b'`$ by $`u^2 z`$, then use (12). The same holds for its two dilational derivatives in x,y by implicit differentiation, or by the Euler identity. Opposite openings give the same field with the same chosen z. The term of zero opening, if present, is a finite sum of powers of $`(-Z)^{1/(\nu+1)}`$ of nonnegative degree by (9); it is analytic at zero in Z by (10), hence polynomial. These powers are of the form $`N-\nu j`$ in the root variable, so this term divided by $`Z^N`$ belongs to $`K_0`$.

For the largest outstanding absolute opening, $`K_H`$ meets the normal closure of the smaller-opening fields, even with Z adjoined, only in $`K_0`$. Otherwise it is contained there, which is impossible by taking a nonzero finite branch value of F of largest modulus: after the scaling $`H^{\nu+1}`$ no other field branches there. The assertion uses the elementary fact that at an ordinary value all sheets are unramified, and so is their splitting field. Thus (10) divided by $`Z^N`$ makes the group at this opening rational over $`K_0`$. Remove it and repeat. The resulting group readings are rational functions of Z. They have no finite poles: all branches in (7) over finite Z away from zero have bounded z and nonzero $`h_0`$, so bounded $`u,b'`$, and (9) is polynomial in $`u,b',\gamma`$; at zero use the original germ. This proves the lemma. $`\square`$

Suppose the openings have distinct absolute values. If (9) is nonzero, take the lowest j in (11). Then $`(G_j)_{xy}=0`$. At a forbidden degree the separate vanishings at $`(1,1),(\mu,1)`$ kill such a polynomial. At an allowed degree (10) instead forces

```math
                      j\ge1,\qquad G_j=b_0(y^j-x^j),\quad b_0\ne0 ,
                                                                    \tag{13}
```

since both powers have the same strictly positive total evaluation and a constant cannot survive. Degree $`j+1`$ is forbidden and also has zero mixed derivative, hence vanishes. As in [R, §7], if $`d_0=N-\nu j>0`$ the symmetric part of $`G_{j+3}`$ has mixed derivative

```math
       \frac{M(1+M)b_0 c_1 d_0(d_0+1-2\nu)}{8(\nu+1)^2}
                           (y-x)(y^j-x^j).
```

The coefficient is nonzero since $`d_0`$ is a positive multiple of $`\nu+1`$. Yet $`j+3`$ is forbidden and this symmetric part vanishes at all four corners of $`[\mu,1]^2`$. Integration gives a contradiction. Hence $`d_0=0`$. The conclusion after this last step is given in §7.

### 5. The first interaction

It remains to treat equal absolute openings. The C opening is strictly largest by (4), so equality is $`H_A=-H_B`$ for the other two, at $`M=(1+\mu)/2`$ if $`e=0`$ or $`M=2\mu/(1+\mu)`$ if $`e=1`$. In particular all edges are regular. Continue to use $`a=1`$. Denote the means of W on these edges by $`u_A,u_B=-u_A,u_C`$. The following information comes from the **next** coefficient in the response.

**Lemma 3.** With $`x_i,y_i=x_{i+1}`$ the rescaled edge endpoints, put

```math
 \begin{aligned}
 D_C&=x_C G_{C,x}+M y_C G_{C,y},\\
 L_A&=
 \begin{cases}
   -x_A G_{A,x}+M y_B G_{B,y},& e=0,\\
    x_B G_{B,x}-M y_A G_{A,y},& e=1 .
 \end{cases}
 \end{aligned}                                                       \tag{14}
```

Here $`G_{i,x}=G_x(x_i,y_i,Z)`$, and likewise for y. Define the normalized primitives

```math
 \mathcal J f=Z^{-1}\int_0^Z f(z')\,dz',\qquad
 \mathcal T f=Z(\mathcal J f-f).
```

There are rational functions $`P_C,P_A,Q_0`$ of Z with

```math
      \mathcal J D_C=P_C+Q_0\mathcal J u_C,\qquad
      \mathcal J L_A=P_A-Q_0\mathcal J u_A.                          \tag{15}
```

In their Laurent expansions at infinity, powers in $`P_C,P_A`$ are congruent to N modulo $`\nu`$, those in $`Q_0`$ to $`N-1`$.

**Proof.** First compute the interaction using the measured value of a. On each edge use the integrated area version of [R, Lemma 2] as in [S, §5]. Write the two scaled actions as $`X_i,Y_i`$, the two scaled logs as $`U_i=(r_i-r_*)/(c\tau), W_i=(s_i-s_*)/(c\tau)`$. Use a Laurent variable with

```math
         [X_i]_1=1,\qquad {\rm ct}((\partial X_i)U_i)=Z,\qquad
                                 \partial=\zeta\partial_\zeta .
```

This is just dilation of the angular variable in each chart, using $`\xi=\zeta,\eta=Z/\zeta`$. In particular at order zero,

```math
 \begin{gathered}
 U_i=-MW_i,\quad [W_i]_{-1}=-Z/M,\quad
 H_i={\rm ct}\,W_i^\nu,\quad [W_i^\nu]_1=-M,\qquad
 [W_i]_1[Y_i]_{-1}=Z,\\
                  l_i=\tau\Lambda_i,\qquad
                  \Lambda_i|_{\tau=0}=c y_i[W_i]_1 .
 \end{gathered}                                                       \tag{16}
```

In all order-zero formulas on the right, brackets refer to the base chart. The first line uses (9); the product relation follows also by symmetry between opposite extreme coefficients of a power. For clarity, the log equation in positive modes is

```math
 [V_{i+1}(Y_i)]_r=c\tau([W_i]_r+l_i^r[U_{i+1}]_r),\qquad
 V_i(X)=\log(X/x_i)+(T+e_i)(\Phi(tX)-\ell),
 \qquad r\ge1.
```

There is the reverse negative equation in $`X_{i+1}`$ for $`r\ge2`$ with the same scaling of the opposite chart. The actions satisfy

```math
  [Y_i]_r=l_i^r[X_{i+1}]_r,\qquad
  [X_{i+1}]_{-r}=l_i^r[Y_i]_{-r}\quad (r\ge1),\qquad
  [Y_i]_0=[X_{i+1}]_0 .
```

We only need the coefficient of $`\tau`$ when computing the mean test of P after removing $`\tau^N`$. Denote it temporarily by a dot. Thus t and the nonlinear wait in the divided log modes make no contribution since $`t=\tau^\nu,\ \nu\ge3`$.

* The new positive modes of $`Y_i`$ vanish except for mode one, which is $`c y_i[W_i]_1`$. The new negative modes of $`X_i`$ vanish except for mode minus one, which is $`c x_i Z`$ by (16). These expressions use no other angle.
* The mean equation gives

```math
          [\dot X_i]_0=c x_i(u_{i-1}-M u_i)+cZ .                     \tag{17}
```

Indeed in $`\log X_i`$ the new negative first mode contributes $`-c x_i Z/x_i^2`$ to the derivative of its mean since $`[X_i]_1=1`$. Equivalently use $`Y_{i-1}`$ with the other sign of the modes.
* In the divided log equations for $`|r|\ge2`$, the opposite log carries $`l^{|r|}`$, so does not intervene yet. But we **must** keep the next action mode for $`|r|=2`$: log division has cost one power. Define on each edge

```math
         \mathfrak a=[X]_2/[X]_1^2,\qquad \mathfrak d=[Y]_{-2}/[Y]_{-1}^2 .
```

These expressions are invariant under dilation of the Laurent variable. They are analytic near zero in Z by the normal grading and the nonzero leading coefficients in (16) (or by the formulas below). Up to terms from edge i alone we have

```math
 \begin{aligned}
  [\dot W_i]_2[Y_i]_{-1}^2&=c y_i Z^2\mathfrak a_{i+1},\\
  [\dot U_i]_{-2}[X_i]_1^2&=c x_i Z^2\mathfrak d_{i-1}.                \tag{18}
 \end{aligned}
```

Indeed in $`[\log Y_i]_2`$ the order-two coefficient is
$`\Lambda_i^2([X_{i+1}]_2/y_i-1/(2y_i^2))`$ using the base values. The square of the first mode gives only a single-edge term by (16), and the first summand gives the first line of (18). The reverse calculation uses $`\Lambda_{i-1}[Y_{i-1}]_{-1}=c x_i Z`$. This accounts for all coupling in the chart derivative: the remaining mode-one log equation determines the correction to $`\Lambda_i`$, which is not needed for the new action modes. The graph and integrated area are local to each edge.

We make explicit the effect of (18) on the mean test. For the limiting single edge use a parameter $`\lambda'`$ and the generating function in $`X,W`$

```math
                    -MXW-W^{\nu+1}/(\nu+1)+\lambda' P(X,W),
```

adding $`YW`$ at stationarity in W to obtain the projected potential $`\mathcal S(X,Y)`$, with derivatives U,W. Use $`\delta`$ for differentiation in $`\lambda'`$ at zero. The projection is regular as a germ at $`Z=0`$ in the two original normal variables, since H is nonzero. The limiting equations prescribe means x,y, no negative X or positive Y modes, no U modes below $`-1`$ or W modes above 1, and

```math
             [X]_1[U]_{-1}=[Y]_{-1}[W]_1=Z.
```

They persist to first order in $`\lambda'`$ by the same invertible linearization. Equivalently, with means and $`[X]_1=1`$ fixed, these are stationarity under the free modes of

```math
                 {\rm ct}\,\mathcal S(X,Y)-Z\log([X]_1[Y]_{-1}).    \tag{19}
```

The area identity gives the unused first condition because
$`{\rm ct}(U\partial X+W\partial Y)=0`$. All computations can be made away from $`Z=0`$ formally; at any fixed variation order the unperturbed and differentiated solutions have finite Laurent support, as the linearization first fixes high W modes from $`U=-MW+\lambda'P_X`$ and the prescribed high modes, then the two scalar equations in (7) together with area and normalization, then the action modes. In particular the resulting coefficients are rational functions of $`u,b',Z`$ on the edge.

The mean change in the test G from (17) and its right counterpart is $`G_x[\dot X]_0+G_y[\dot Y]_0`$, by allowing just these means to vary in the limiting system. For the high-mode forcing (18), keep both means fixed and the projected action modes free as in (19). The resulting change of G is

```math
          -[\dot U]_{-2}[X]_1^2\,\delta\mathfrak a
                  -[\dot W]_2[Y]_{-1}^2\,\delta\mathfrak d .         \tag{20}
```

Indeed let $`\mathfrak H`$ be the Hessian of (19) in the free modes. The derivative of its gradient in direction $`\lambda'`$ at fixed chart is the gradient of $`{\rm ct}\,P`$, so this gradient equals $`-\mathfrak H`$ applied to the chart change in direction $`\lambda'`$. Pair with the chart change caused by (18) and use symmetry. The gradient change in the latter direction is exactly the forcing on the second modes with the correction for first modes: for example on Y the first-mode component is $`-2[Y]_{-2}[\dot W]_2/[Y]_{-1}`$ by differentiated integrated area. Pairing gives $`[Y]_{-1}^2[\dot W]_2\,\delta\mathfrak d`$, as claimed with the outer minus. This argument concerns just the high-mode forcing, separated by linearity from all local terms and the prescribed means.

**Why the primitive occurs.** For the system of (19), also before differentiating in $`\lambda'`$, one has

```math
 \begin{gathered}
     Z^2\mathfrak a=\mathcal T[U]_0,\qquad
     Z^2\mathfrak d=\mathcal T[W]_0,\\
              \delta[U]_0=G_x,\qquad\delta[W]_0=G_y .                \tag{21}
 \end{gathered}
```

For the first identity compare the coefficient of mode one in $`dU\wedge dX=-dW\wedge dY`$, taking variables $`Z,\log\zeta`$ at fixed means with $`[X]_1=1,\ [U]_{-1}=Z`$. The right side has zero such coefficient since Y has constant mean, while the left side gives
$`2\mathfrak a+Z\partial_Z\mathfrak a+\partial_Z[U]_0=0`$. Integrate from zero. There is no constant of integration since the second mode is bounded there. For the other case reverse Laurent powers, interchange the endpoints and normalize the corresponding first mode. Dilation depending on Z does not change a constant mode or the ratios of modes used here. Boundedness through the variation follows also by using the original two normal coordinates, where modes have their prescribed orders and the linearized equations have regular pivots. The last two identities follow by taking mixed derivatives of the stationary value (19), whose partials in $`x,y,\lambda'`$ are $`[U]_0,[W]_0,{\rm ct}\,P`$ respectively.

It follows from (17)–(21) that modulo sums of single-edge functions, after dividing by c, the coupling is

```math
 \begin{aligned}
  &\sum_i x_i\{\mathcal B(u_{i-1},G_{i,x})
                        -M\mathcal B(u_i,G_{i-1,y})\},\\
  &\mathcal B(f,g)=fg-Z^{-2}(\mathcal T f)(\mathcal T g)
                   =\partial_Z\{Z(\mathcal J f)(\mathcal J g)\}.      \tag{22}
 \end{aligned}
```

In detail, at order $`\tau^{N+1}`$ of the comparison using [S, (8)], the change of P caused by the variation of its chart enters with an overall minus sign. The only other terms are evaluations of the next polynomial on a single edge, a possible waiting discrepancy of this higher weight (independent of angle at leading order), or the local terms set aside in (17)–(20). Local terms are rational in $`Z,u_i,b'_i`$: after linearization the only operations are finite Laurent arithmetic, Taylor coefficients of the log at a nonzero mean with finitely many opposite modes, and the scalar pivots of (7). All are uniform in the graph interpolation; dependence on it at this order is polynomial because the base solution is common. No interpolation factor is left on (22). This comparison is legitimate coefficientwise by [S, Lemma 3], here solely its regular case with T independent; take for instance $`T=0`$. Normalizations of the graph can be taken beyond weight $`N+1`$.

Scale again to $`a=1`$; (22) scales by $`b^{N+1}`$ when $`b^\nu=a`$, and rational single-edge functions remain so. The edge order for $`e=0`$ is a string of A's then B,C, and for $`e=1`$ it is a string of A's then C,B. Since the B and A fields coincide, and $`u_B=-u_A`$, the part of (22) using both fields, up to an overall sign, is

```math
                      \mathcal B(u_A,D_C)+\mathcal B(u_C,L_A).       \tag{23}
```

For example at $`e=1`$ the cross terms are $`u_A x_C G_{C,x}-M u_C y_A G_{A,y}+u_C x_B G_{B,x}-M u_B y_C G_{C,y}`$ with products replaced by $`\mathcal B`$. This verifies the signs in (14). Hence (23) is a sum of single-field functions.

### 6. Removing the integral

We finish Lemma 3. Each of $`\mathcal J u_i,\mathcal J G_{i,x},\mathcal J G_{i,y}`$ belongs to the field $`\mathbb C(Z,z_i)`$ by (21) and the rational linearization above, where $`z_i`$ is as in (12). We give the details on powers. This field is a direct sum of the $`\nu`$ spaces $`Z^j\mathbb C(z_i)`$ for $`0\le j<\nu`$: adjoining Z is cyclic over $`K_0`$ and the intersection with $`K_{H_i}`$ is trivial by indecomposability and the strictly larger degree of the latter. These spaces are preserved by $`Z\partial_Z`$ and distinguished by $`Z\mapsto e^{2\pi i/\nu}Z`$ with $`z_i`$ fixed. A primitive of a function in class j, in the normalized sense of $`\mathcal J`$, stays in class j. Indeed the only possible extra term is a constant divided by Z. It cannot occur in the other class if all sheets above $`z_i=0`$ are regular there. In the present formulas this regularity follows from (16),(19)–(21) with **any** of the $`\nu`$ initial roots $`u^\nu=H_i`$: the same formal calculation works with each such choice, with nonzero pivots. Thus $`\mathcal J u_i`$ is in class one and $`\mathcal J D_C,\mathcal J L_A`$ in class N, by (12) and the differentiation statement in Lemma 2.

Over $`K'=\mathbb C(Z)`$ the fields for A and C are linearly disjoint: by the largest branch argument of Lemma 2, $`K_{H_C}`$ is disjoint from the normal closure of the A field with Z adjoined (trivial intersection with a Galois extension). Extend the base by Z to get the assertion. Consequently in their compositum one can project away the sum of the two fields by applying the centered trace on each tensor factor, that is, identity minus normalized trace. These projections commute with $`d/dZ`$ since differentiation extends uniquely to algebraic fields in characteristic zero and commutes with conjugation over the base. Apply both to (23). By (22) the derivative of

```math
      Z\big(\overline{\mathcal J u_A}\,\overline{\mathcal J D_C}
               +\overline{\mathcal J L_A}\,\overline{\mathcal J u_C}\big)
```

is zero, with bars denoting centering. Constants are in the base, so this doubly centered expression vanishes. Neither $`\mathcal J u_i`$ is in the base: otherwise $`u_i=(Z\mathcal J u_i)'`$ is too, impossible since $`u_i/Z`$ in (12) is a nonconstant rational function of degree at most $`m_0`$, not a rational function of F. Thus the rank-one tensor equality gives (15) over $`K'`$, including when both other centered factors vanish. The classes just proved force $`Q_0`$ to be in class $`N-1`$, and $`P_A,P_C`$ in class N, by uniqueness. This proves Lemma 3. $`\square`$

We will use only the following consequences of (15), writing $`D_{C,j}, L_{A,j}`$ for the readings of (14) in ordinary degree j at $`Z=-1`$ with the sign convention of (11). Say j is **integral** when $`N-\nu j`$ is a multiple of $`\nu+1`$, now with either sign. For the scaled primitive readings at scale s use the convention $`s^{N/\nu}(\mathcal J D_C)(-s^{-(\nu+1)/\nu})`$, and analogously for the other functions, with weight one for a single u. Applying $`\partial_Z Z`$ to a primitive's monomial at ordinary degree j multiplies its coefficient by $`1+(N-\nu j)/(\nu+1)`$.

In (15) the rational P terms involve only integral degrees. In either $`Q_0`$ term the product with $`\mathcal J u`$ is the product of
* a Laurent series with degrees r satisfying $`N-\nu r\equiv1\bmod(\nu+1)`$, from $`Q_0`$ with weight $`N-1`$;
* a Taylor series with the **same nonzero constant** for A and C, from $`\mathcal J u`$ with weight one.

Indeed $`H_A,H_C>0`$, and both approach the same positive node at $`Z=-1`$ as $`s\downarrow0`$. At that node the constant for $`\mathcal J u`$ is $`(\nu+1)/(\nu+2)`$ times that for u, either directly by integration using $`u\sim u_* (-Z)^{1/(\nu+1)}`$ at $`-\infty`$ or by the algebraic identity

```math
        \mathcal J u=\frac{\nu+1}{\nu+2}u+
                          \frac{\nu H b'}{(\nu+2) Z}.
```

This follows from (21) and (7), using $`(\nu+2)C'^2[W^\nu]_2=\nu b'H-uZ`$ by differentiating $`W^\nu`$ in the Laurent variable.

Hence if $`Q_0\ne0`$, its first degree r in this scaling is nonintegral, and

```math
        D_{C,r}=-L_{A,r}\ne0;\qquad D_{C,i}=L_{A,i}=0
                  \quad (i<r\text{ nonintegral}).                    \tag{24}
```

Here r cannot be negative since both differentiated readings are analytic in s at zero, and $`1+(N-\nu r)/(\nu+1)\ne0`$. If $`Q_0=0`$, there is no nonintegral degree at all. These statements follow along the real sector by analytic continuation; rational poles in (15) on the path are removable in the identities, or can simply be bypassed.

### 7. The collision is harmless

Again take the first nonzero $`G_j`$ in (11), with $`(G_j)_{xy}=0`$. By Lemma 2 we know, at every forbidden degree i,

```math
   G_i(\mu,1)=0,\qquad
   (d-2)\mu^{ei}G_i(1,1)+(-1)^{N+i}G_i(1,\mu)=0.                    \tag{25}
```

At an allowed degree use (10) with all signs positive.

We first show that a forbidden harmonic term cannot be the first term, nor the next one after an allowed first term. Such a term of degree i is necessarily of the form

```math
             G_i=B_0(x^i-\mu^i y^i),\qquad i>0,\quad B_0\ne0.
```

By (25), $`N+i`$ is odd and $`1+\mu^i=(d-2)\mu^{ei}`$. Since $`d-2`$ is an integer, this requires $`e=1`$. In particular i is nonintegral. All earlier nonintegral terms of G are zero in the two situations under consideration. Thus (24) forces $`D_{C,i}+L_{A,i}=0`$, as $`D_{C,i}\ne0`$. But substituting in (14), with the minus sign for the B reading,

```math
  D_{C,i}+L_{A,i}
   =iB_0\{(1-M)\mu^i-1+M\mu^{2i}\}
   =-iB_0(1-\mu^i)(1+M\mu^i)\ne0 .
```

This proves the assertion.

Consequently j is allowed, $`G_j`$ is as in (13), and $`G_{j+1}=0`$ since its mixed derivative is also zero. Suppose $`d_0=N-\nu j>0`$. Degree $`j+2`$ is nonintegral, but cannot be the first degree r in (24), since $`d_0-2\nu\equiv2\bmod(\nu+1)`$. Thus $`D_{C,j+2}=0`$. Also (11) gives

```math
    (G_{j+2})_{xy}=K(y^j-x^j),\qquad
       K=\frac{M b_0 c_0 d_0(d_0+1-\nu)}{4(\nu+1)^2}\ne0 .
```

This polynomial $`G_{j+2}`$ is skew. Indeed the symmetric part is a multiple of $`x^{j+2}+y^{j+2}`$, and (25) summed over the three readings kills the multiple, since all signs are positive here. It follows that for some constant L

```math
             G_{j+2}(x,1)=
             \frac{K}{j+1}(x-x^{j+1})+L(1-x^{j+2}) .
```

The zero at $`x=\mu`$ by (25) is simple: the ratio of the two displayed binomials is $`\sinh(jv'/2)/\sinh((j+2)v'/2)`$ for $`x=e^{-v'}`$, with nonzero derivative since $`s\coth s`$ strictly increases for $`s>0`$. But by Euler's identity at that zero, $`D_{C,j+2}=(1-M)\mu\,\partial_x G_{j+2}(\mu,1)`$. This is a contradiction, proving $`d_0=0`$ in the collision case as well.

**Conclusion.** In either case of Lemma 2 the only possible first term is (13) with $`N=\nu j`$. Subtract $`b_0\{(MX+W^\nu)^j-X^j\}`$ from P. Its test is precisely $`b_0(y^j-x^j)`$, since X and Y have one Laurent sign each. This subtraction preserves (10) and the polynomial tests; it preserves the consequences of (15) at nonintegral degrees, since the derivatives of the subtracted test have no Z dependence and are concentrated in the allowed degree j. Any new first term would be forbidden, which we have excluded. Thus the remaining mean vanishes throughout the patch. By (9) this is a polynomial identity in $`u,b',\gamma`$, so putting $`B'=C'=0`$ proves the remaining polynomial zero. The original discrepancy was precisely a gauge, contrary to the normalization. There is therefore no first weight of difference.

The common waiting function and the formally gauged graph give analytic agreement. For the graph this follows by [S, end of §8]: on any regular ray $`I=-\tau^\nu,\ J=-c'\tau^\nu,\ c'>0,\ c'\ne M`$, the projected first derivatives of the two original graphs are analytic in $`\tau`$, and their difference has the series of the gauge derivative evaluated at $`-\tau^\nu`$. This proves convergence in I. In nonsingular graph coordinates the formal equality is now analytic. The common normal chart, followed over the periodic phases, matches the transports on the two tails across the finite connecting segment, as in [S, §8] and its references. Shrinking around the compact marked set gives the asserted conjugacy, with the possible inversion in §2. $`\square`$

The proof uses at least one edge A. It gives no one-list conclusion at equal slopes, or for a two-excursion center in the exactly linear case.
