# One trace splits the two excursions of a marked billiard polygon

**导读。** 在一条双曲极大周期轨旁，只看中途远行两次的标号。周长的驻值把正走和反走相加，恰好看不见反对称项。若原周期轨的正规形不是恰线性的，可以先从一列长短不同的停留中恢复整个对称和，再用每个新周期轨的一项线性数据拆开两种走法。两列整数甚至可以不相交。这里的结论是恢复解析辛动力学的局部胚，允许整体反时；不是一般球桌的全局刚性。全篇为候选证明，未经同行评议。

## 1. Statements

For a bounded planar strictly convex billiard with regular real analytic boundary, let $`L_{P,Q}`$ be the largest perimeter in Q steps with winding P, using a positive period-one boundary parameter and lifted increments in $`[0,1]`$. Use the convex continuous extension of $`\beta(P/Q)=-L_{P,Q}/Q`$. Fix a reduced $`v=p/q\in(0,1)`$. Take

```math
0<b<q,\qquad pb\equiv-1\bmod q,\qquad h=(1+pb)/q,\qquad
 P=p(2n+1)+2h,\quad Q=q(2n+1)+2b .                              \tag{1}
```

These are primitive markings. When the maximizing orbit is unique up to cycling, write $`T_{P,Q}`$ for the trace of its linearized Q-step return.

At v require a unique maximizing orbit up to cycling, hyperbolic. Also require a unique increasing minimizing connection modulo time and lift. Specifically, index the lifted periodic sites in increasing order by $`a_j`$ with $`a_{j+q}=a_j+1`$, one step advancing p sites. Between the asymptotic phases

```math
z_{iq+j}-ip\longrightarrow
 \begin{cases}
    a_{jp}&i\to-\infty,\\
    a_{1+jp}&i\to+\infty ,
 \end{cases}
 \qquad 0\le j<q ,
```

assume uniqueness for the minimum of excess negative chord length with $`q\beta(v)`$ subtracted per q steps, modulo translation by whole q-blocks with the corresponding lift. Other gaps are equivalent.

**Theorem 1.** Compare two tables in this class. Suppose at least one has nonconstant exponent function in the analytic hyperbolic normal form of the q-return at v. Suppose that on two possibly different unbounded sets of positive integers n, respectively,

```math
\begin{aligned}
  L_{P,Q}-\widetilde L_{P,Q}&=O_C(e^{-Cn}),\\
  T_{P,Q}-\widetilde T_{P,Q}&=O_C(e^{-Cn})
 \end{aligned}
              \qquad\text{for every } C>0 .                        \tag{2}
```

The traces are well-defined for large n. Then the analytic symplectic dynamical germs along the compact unions of periodic and connecting orbits agree up to overall reversal. That is, on neighborhoods there is a symplectic analytic conjugacy, or an anti-symplectic analytic conjugacy to the inverse.

In place of both lines of (2), it suffices to observe just the maximum perimeters

```math
L_{mP+pn+h,\ mQ+qn+b}                           \tag{3}
```

for any unbounded n and, for each, any unbounded m. Errors in comparing (3) may be $`O_{n,C}(e^{-Cm})`$ for every $`C>0`$.

**What the length alone gives.** Under just the first line of (2) we recover the q-return normal form and the symmetrized generating function of the excursion on the regular sectors specified in §3. Antisymmetric changes really do disappear in the abstract local problem (§5).

**Inputs.** We use the following companion manuscripts by title.

* [S] *Two lists with the same excursion count in an analytic billiard*, §§2–3 and end of §8, for localization, the local graph, the primitive telescope and final chart transport. We use those arguments for d equal to two; the inverse theorem there is not used.
* [N] *One sparse sequence at a nonlinear billiard saddle*, §§2–4 for the method of separating the integer from the small exponential, including the opening of a resonant edge. We give the calculation here, extending it to the trace. The argument in [N] that uses two distinct ordinary vertices next to an exceptional wait is unavailable: here they would be the same vertex.
* [F] *A single Farey sequence and the local normal form of a convex billiard*, Theorem 1, only to replace (2) by (3).

There is no restriction on odd contact order, equality of slopes, or slope resonances. The hypothesis on the exponent concerns the original return, not the returns at (1).

## 2. The local readings

Use the canonical q-return and waiting functions

```math
(X_0,Y_0)\mapsto(X_0 e^{-\Phi(I)},Y_0e^{\Phi(I)}),\qquad
  I=X_0Y_0,\quad \ell=\Phi(0)>0,\quad \mu=e^{-\ell},\quad
  \Omega(I)=\int_0^I(\Phi(s)-\ell)\,ds .
```

Fix a common sufficiently large R. From time $`-Rq`$ to $`Rq+b`$ write the excursion as

```math
(I/w,w)\mapsto(u,J/u),\quad
   r=\log w,\quad s=\log(-u),\qquad dS=r\,dI+s\,dJ .
```

At the connection $`I=J=S=0,\ r=r_*,s=s_*`$. Set $`a=-e^{r_*+s_*}<0`$, $`\widehat S=S-r_*I-s_*J`$, and use a constant normal gauge to make the two limiting logs equal. At transversality S is analytic in $`I,J`$ with $`S_{12}(0,0)\ne0`$. At tangency the regular coordinates are $`I,s`$, with $`K=S-Js`$ analytic and

```math
\begin{aligned}
    r=K_I &=r_*-M(s-s_*)+O(I,(s-s_*)^2),\\
    J=-K_s&=MI+c^{-\nu}(s-s_*)^\nu
              +O(I^2,I(s-s_*),(s-s_*)^{\nu+1}),
  \qquad M,c>0,\quad \nu\ge3\text{ odd}.                          \tag{4}
 \end{aligned}
```

Inverting and switching by $`(X_0,Y_0)\mapsto(-Y_0,-X_0)`$ transposes the graph, keeping the saddle exponent. This also preserves the two-step cyclic action and trace. Thus start with $`M\le1`$ if tangent. For transverse connections put $`\nu=1`$.

Write

```math
k=n-2R,\qquad t=\mu^k,\quad \tau=t^{1/\nu},\qquad a_0=a,\quad a_1=\mu a .
```

By [S, §§2–3], the maximizing orbit for large n is unique up to cycling, hyperbolic, and has two excursions separated by k and $`k+1`$ local returns. To recall, localization at each gap gives the two crossings and two diverging waits summing to $`2k+1`$; the leading excess cost for waits $`k_i`$ is $`-a\sum_i\mu^{k_i}(1+o(1))`$, minimized with a strict relative gap by the balanced multiset. Existence and uniqueness of the local competitor follow by the ordinary implicit pivots below, with one further scaling in the resonant case.

Use an independent T for the nonlinear waiting terms, physically $`T=k`$. On the projected branches put

```math
\begin{aligned}
 f_i(X)&=X(\log(X/a_i)-1)+(T+i)\Omega(tX)/t\qquad(i=0,1),\\
 S_t(X,Y)&=\widehat S(tX,tY)/t,\qquad
 \Sigma_t(X,Y)=S_t(X,Y)+S_t(Y,X),\\
 V&=\operatorname{stat}_{X,Y}\{f_0(X)+f_1(Y)-\Sigma_t(X,Y)\}.
 \end{aligned}                                                      \tag{5}
```

The actions around the cycle are $`tX,tY`$ and $`tY,tX`$. By the telescope of [S, (5)], at the physical parameters

```math
-L_{P,Q}-Q\beta(v)-2\beta'_+(v)/q=tV\sim-t(a_0+a_1).
```

One may first use K and the auxiliary variable s at each tangent edge, adding $`Js`$ at stationarity. The two leading actions have $`X\to a_0,Y\to a_1`$. Thus (2)'s first line gives $`\beta(v),\beta'_+(v)`$ by the limit and difference quotient, then $`\ell,a`$ by rate and coefficient. At tangency the next term in $`tV`$ is

```math
-t\tau\{\mathcal L(a_0,a_1)+\mathcal L(a_1,a_0)+o(1)\},\qquad
 \mathcal L(X,Y)=\frac{c\nu}{\nu+1}(Y-MX)^{1+1/\nu}                 \tag{6}
```

using the real odd root. This follows by substitution in $`K+Js`$ and stationarity of the leading wait, as in [S, (13)]. The coefficient is nonzero. At transversality the remainder is only $`O((1+k)t^2)`$, so $`\nu`$ is identified.

At a regular projected solution let

```math
m_1=(S_t)_{12}(X,Y),\quad m_2=(S_t)_{12}(Y,X),\qquad
   H=\operatorname{Hess}_{X,Y}(f_0+f_1-\Sigma_t).
```

Writing $`D_0,D_1`$ for the diagonal entries of H, differentiation of stationarity at the middle action yields the two consecutive matrices in action pairs

```math
\begin{pmatrix}0&1\\-m_1/m_2&D_1/m_2\end{pmatrix},
 \qquad
 \begin{pmatrix}0&1\\-m_2/m_1&D_0/m_1\end{pmatrix}.
```

Thus the trace of their product satisfies

```math
T_{P,Q}-2=\frac{\det H}{m_1m_2} .                 \tag{7}
```

For nonphysical T use this as a definition of the continued trace. Near the physical solutions $`H\to\operatorname{diag}(1/a_0,1/a_1)`$; both mixed derivatives tend to zero with identical sign by (4) or by regularity at transversality. This gives hyperbolicity as well.

For (3), continuity first gives each $`L_{P,Q}`$ exactly. The identity $`Q(pn+h)-P(qn+b)=1`$ makes these inner markings right Farey neighbors. By [F, Theorem 1] at each sufficiently late center they give in particular the trace exactly. No uniform error bound over n or an assumption on connections at the centers is needed.

## 3. A continuum of regular ratios

Here we detail the continuation used on the two observables, following [N, §3]. Let l be the first positive order of a nonconstant term of either exponent. Write on each side

```math
\Phi(I)=\ell+g I^l+O(I^{l+1}),\qquad \theta=Tt^l .
```

The leading g may initially be zero on one side. With $`\theta`$ independent, $`f_i`$ are analytic in their argument, t and $`\theta`$. The limiting actions $`x=x_0(\theta), y=x_1(\theta)`$ are the solutions near $`a_i`$ of

```math
\log(x_i/a_i)+g\theta x_i^l=0,\qquad
       d_i=(1+lg\theta x_i^l)/x_i\ne0 .                               \tag{8}
```

**Lemma.** The values V on the two sides agree identically at small fixed $`\theta`$ in an open one-sided interval at zero and all sufficiently small positive t. The same holds for $`1/(T_{P,Q}-2)`$ when the trace data are included. One has the same $`g\ne0`$. The interval can be chosen to have regular limiting projections on both edges.

**Proof.** In the transverse case use the analytic implicit system of (5), with leading diagonal pivots $`d_i`$. For (4), on an edge with scaled arguments X,Y put $`s-s_*=c\tau W`$. Then

```math
Y=MX+W^\nu+O(\tau W^{\nu+1},\tau XW,t X^2).
```

The errors belong to the indicated analytic ideal. With nonzero limiting $`Y-MX`$ the limiting root is simple and we have an analytic solution in $`\tau,\theta`$, using (8). For $`M=\mu`$, take $`\theta=\tau z`$ and first leave W of the vanishing edge free. The stationary log equations have the same pivots (8), and the opposite root is regular; at zero its value is $`w'=(a-\mu^2a)^{1/\nu}<0`$. The last equation after elimination reads

```math
W^\nu=y-\mu x+\tau F(W,\theta,\tau),
          \qquad F(0,0,0)=-\mu ac(1+\mu)w'<0.                     \tag{9}
```

In fact the log shifts on the first and second actions at $`W=0`$ are $`c\tau w'`$ and $`-c\tau\mu w'`$ to first order. Substitute $`W=\tau^{1/\nu}\widehat W`$ and divide by $`\tau`$; at $`z=0`$ the limiting root is simple and nonzero. This gives an analytic branch in $`u=\tau^{1/\nu},z`$, the physical one by [S, Lemma 2].

At transversality instead set $`u=t,\ z=\theta`$ without dividing by $`\tau`$. In the chosen variables V is analytic since $`K+Js`$ after subtraction and scaling is regular. So is the reciprocal in (7). Indeed $`t\partial^2S`$ has entries $`O(\tau)`$ at regular limiting roots and $`O(\tau^{1/\nu})`$ in (9). In the latter case division by $`J_s`$ uses

```math
J_s\sim (\nu/c)\tau^{\nu-1}W^{\nu-1}
```

at $`z=0`$, with the same nonzero leading unit near there after the indicated rescaling. This proves the Hessian facts after (7).

At tangency substitute $`z=k\tau^{\nu l-1}`$; at transversality use $`z=k u^l`$. In a convergent series in $`u,z`$, each u-order now has a coefficient polynomial in k, and the original monomial is recovered from that order and k-degree. A nonzero first polynomial cannot give an error smaller than every exponential in n. Indeed truncate at a sufficiently large total degree, using $`u=\exp(-\ell k/\nu^2)`$ and $`z=k u^d`$ with $`d=\nu(\nu l-1)`$ or $`d=l`$, respectively. The tail then has at least one extra power of u up to polynomial factors. This argument applies to either unbounded sequence separately. It proves equality as germs in $`u,z`$. Passing to the reciprocal in (2) costs nothing by (7).

Differentiate V in $`\theta`$ at zero with fixed t, then let t decrease to zero. By stationarity the limit is $`g(a_0^{l+1}+a_1^{l+1})/(l+1)`$. This gives the same g on both sides, hence not zero. If (9) is needed, choose the side with $`y-\mu x<0`$, possible by (8). For all small positive t the negative root continues simply there, of magnitude comparable to $`(|\theta|+\tau)^{1/\nu}`$ by (9). Its power derivative dominates the $`O(\tau)`$ error derivative, and the projected Hessian entries after multiplying by t remain $`o(1)`$. Thus equality extends by analyticity for each such t. Otherwise choose either side and shrink. This proves the lemma. $`\square`$

Set $`\rho=y/x`$. By (8) the ratio varies over an open interval, and

```math
z_0=g\theta x^l=\frac{\log(\rho/\mu)}{1-\rho^l}.            \tag{10}
```

In particular $`z_0`$ is not algebraic over the rational functions of $`\rho`$: analytic continuation around zero gives infinitely many values. All comparisons below are on a smaller interval with the projections regular.

## 4. Separating the two readings

At the regular limiting arguments expand

```math
\Sigma_t(X,Y)=\sum_{j\ge1}\tau^j A_j(X,Y).
```

Every coefficient is homogeneous of degree $`1+j/\nu`$ under common positive dilation and is algebraic on the sector. In fact solve (4) successively starting with the real odd root, or use the ordinary Taylor series of a transverse graph. Only finitely many Taylor coefficients and divisions by powers of a simple root are needed at a fixed order. Homogeneity follows by absorbing a dilation into t. This reasoning does not require equality of M or c in advance.

Compare V by its first possible differing order. If the first difference in $`\Omega`$ is $`a_r I^r`$, $`r\ge l+2`$, its contribution at order $`\nu(r-l-1)`$ is

```math
a_r\theta(x^r+y^r).
```

At the first differing order j of the $`A_j`$ the contribution is
$`- (A_j-\widetilde A_j)(x,y)`$. Use only terms at the smaller of the orders, with infinity for equality. These formulas follow by stationarity, or by interpolating the two projected functionals with their common diagonal pivots. After division by $`|x|^{1+j/\nu}`$ at the comparison order j, a waiting difference contributes a nonzero algebraic multiple of (10), impossible even in a tie. If only the graph contributes, homogeneity and the open interval of ratios give coefficient equality on the sector, a contradiction. Hence the entire wait and the projected sum agree. In particular for small positive t the two functionals in (5) are identical locally, with the same critical actions and Hessian.

We verify that the critical actions cover an open subset of the actual $`(I,J)`$-plane. The map is

```math
(t,\theta)\longmapsto (tX,tY),\qquad
         (X,Y)=(x,y)+O(t^{1/\nu})
```

analytically in $`\tau,\theta`$ on the chosen regular interval. Its Jacobian is $`t x^2\rho'(\theta)+o(t)`$, nonzero upon shrinking. Equivalently the projected sums agree already on sectors by the preceding coefficient argument.

Now use the second line of (2). By (7) the products $`m_1m_2`$ agree, since the Hessian determinant is common and nonzero. The sums $`m_1+m_2`$ agree as the mixed derivative of $`\Sigma_t`$. Therefore the two mixed derivatives are determined as a pair, and by analyticity on a connected open patch we can match them by a **single** choice of ordering. Indeed the product of the two candidate differences is identically zero there. Use the reversing switch once if necessary. We have proved

```math
S_{12}(I,J)=\widetilde S_{12}(I,J)           \tag{11}
```

on an open sector. Matching by analyticity also works if the two roots of the quadratic coincide identically.

## 5. Extension to the unprojected graph

We give the details because (11) on a sector at a tangency does not by itself say the two projected potentials are analytic at the origin. There are single-variable differences

```math
r-\widetilde r=f(I),\qquad s-\widetilde s=g_1(J)
```

there. At transversality f and $`g_1`$ are analytic through zero. At a tangency they too are analytic through zero, as follows.

Along $`I=tX,J=tY`$ with X,Y in an open rectangle of regular directions, the two differences have convergent series in $`\tau`$, with degree-j coefficients homogeneous of degree $`j/\nu`$. For the first difference its coefficients are independent of Y there; thus each is a constant times $`(-X)^{j/\nu}`$. On the other hand they extend analytically to $`X=0`$ by continuation in complex X at fixed nonzero Y, avoiding the two possible simple-root exclusions $`Y=M X`$ of the two tables. Indeed the recursive construction uses just the corresponding roots and their powers in denominators, with polynomial numerators. At $`X=0`$ both roots are nonzero; local monodromy there therefore excludes a nonzero coefficient unless j is divisible by $`\nu`$. The other difference is treated by continuing Y at fixed nonzero X; the same exclusion works since both slopes are positive. Convergence at any one regular pair gives the asserted convergent one-variable series.

Consequently the coordinate change on graphs adding $`f(I)`$ and $`g_1(J)`$ to the two logs identifies the full analytic germs. To see this, use the regular coordinates $`I,r`$; the changed identities hold on an open set accumulating at the origin and hence identically. The constants vanish by our choice of logs. The same identities now hold also on the swapped sector: on each of its regular directions the approaching real projected branch is unique by the simple scaled odd root (or ordinary transversality). Differentiating equality of the projected sums gives $`f+g_1=0`$. The change is precisely the saddle normal gauge

```math
(X_0,Y_0)\mapsto(e^{-f(I)}X_0,e^{f(I)}Y_0).
```

With the common normal form, transport around the periodic phases and along the two tails and finite excursion gives the germ conjugacy, as in [S, §8]. This completes the proof.

**Why the split is needed in the local calculation.** For abstract analytic excursion graphs one can start with

```math
S=r_*(I+J)-IJ
```

and add $`\epsilon IJ(J-I)`$. These are regular local symplectic data since the mixed derivative is nonzero near zero. The two-step stationary values, including their entire dependence on the wait parameters, do not change at all. But the mixed derivative changes from $`-1`$ to $`-1+2\epsilon(J-I)`$, not by a normal gauge or a transposition, and the product in (7) changes off the diagonal. This is not an assertion that such a pair of graphs is realized by convex billiards.
