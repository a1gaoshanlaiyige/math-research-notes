# Transcendence degree and the spacing of marked-length samples
## How many exponentially accurate rational samples can lie in one window?

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　若两张非线性双曲台球桌不能从一串标长区分，采样的整数深度就必须以指数精度贴近一条代数曲线。这里给出每个短指数窗里的样本数上界。计数单位不是次数，也不是方程里的单项式数，而是**需要几个代数无关的实数来给出这条曲线**。
>
> 上界可以逐个整数取到。对于斜率为二次无理数的有理函数，还有一个尖锐间隔：一旦最初几次观测足以定出有理函数，下一次至少要等到误差倒数的指数尺度。证明用到共轭插值曲线在无穷远的第二个系数。只对大行列式取范数会损失指数中的常数。

### 1. Two arithmetic assertions

For rational y write $`H(y)=\max(|a|,b)`$ in lowest terms $`y=a/b,\ b>0`$. Take a real algebraic function P on a positive ray, by which we mean a function algebraic over $`\mathbb R(X)`$, on a single branch with a convergent Laurent series in $`X^{-1/l}`$ for some positive integer l. Its polynomial

```math
F(X,P(X))=0
```

is irreducible in $`\mathbb R[X,Y]`$, normalized by fixing one nonzero coefficient to one. Let $`\mathbf a`$ be its remaining coefficients and define

```math
\tau(P)=\operatorname{trdeg}_{\mathbb Q}
                                          \mathbb Q(\mathbf a).
```

Zeros in the coefficient list can be retained or dropped. Changing the normalizing coefficient or translating X by a rational does not change the number.

**Theorem 1 (short windows).** Suppose at an unbounded set of distinct positive integers x we have rational values $`y_x`$ satisfying

```math
y_x-P(x)=(C+o(1))x^\sigma e^{-\omega x},
                \qquad C\ne0,\quad \omega>0,\quad \sigma\in\mathbb R .
                                                                    \tag{1}
```

Then for some $`c>0`$ and every sufficiently large X, at most $`\tau(P)`$ of these samples satisfy

```math
X\le x\le e^{cX},\qquad H(y_x)\le e^{cX}.          \tag{2}
```

For integer samples the height condition can be dropped, decreasing c. In particular if all the coefficients are algebraic, integers satisfying (1) cannot occur on an unbounded set.

The constant c is not universal. No smoothness of the little-oh in (1) is assumed. Nonvanishing and the asymptotic shape there matter.

Our second result gives a quantitative bound for rational functions, in a regime where a further node is separated from the earlier ones. Fix a real quadratic irrational $`\gamma`$, $`r\ge1`$, and $`\eta\in\{0,1\}`$ with

```math
s=2r-1-\eta\ge1 .
```

Let $`A,B`$ be coprime real polynomials with degrees $`r,r-1`$ and leading coefficients $`\gamma,1`$, respectively. For $`\eta=1`$ require $`A(0)=0,\ B(0)\ne0`$. Thus $`R=A/B`$ has at most s algebraically independent coefficients in the above sense. In $`\eta=1`$ the known point at zero is an additional interpolation condition.

**Theorem 2 (quadratic slope).** For any fixed $`D`$ and $`\omega>0`$, suppose $`s+1`$ integers $`x_0<\cdots<x_s`$, with $`x_0`$ sufficiently large, have integer values satisfying

```math
|m_i-R(x_i)|\le x_i^D e^{-\omega x_i}.
```

There is a constant $`C_0`$ independent of the nodes such that

```math
\log x_s\ \ge\ \omega x_0-C_0\log x_{s-1}.        \tag{3}
```

Hence if $`\log x_{s-1}=o(x_0)`$, the next sample requires at least $`\exp((\omega-o(1))x_0)`$. This theorem does not need a lower error bound or a specified sign. In general (3) is not claimed with an error merely logarithmic in the **first** node.

In §6 both the number $`\tau(P)`$ and the coefficient $`\omega`$ in this last conclusion are attained for every positive s using exact billiard data. The arithmetic assertions and their proofs are independent of the dynamical inputs.

### 2. Power series on widely differing nodes

We give the determinant estimate we will use. Write $`D(t_1,\ldots,t_h)=\det(f_j(t_i))`$, where the $`f_j`$ are real convergent power series of distinct initial orders $`d_1>\cdots>d_h\ge0`$, with initial coefficients one. Uniformly for small $`t_1>\cdots>t_h>0`$,

```math
D(t_1,\ldots,t_h)=(1+O(t_1))\det(t_i^{d_j}) .
                                                                    \tag{4}
```

In particular its principal term does not require any separation ratios.

Here are elementary details. For descending nonnegative integer exponents $`a_1>\cdots>a_h`$, divide $`\det(t_i^{a_j})`$ by $`\prod_{i<j}(t_i-t_j)`$. The result $`S_{\mathbf a}`$ has nonnegative integer coefficients and contains $`\prod t_i^{a_i-h+i}`$. It is between this monomial and $`(1+a_1)^{h^2}`$ times the monomial at the indicated ordered arguments. Indeed for $`j=1,\ldots,h-1`$, in this order, subtract $`t_h^{a_j-a_{j+1}}`$ times column $`j+1`$ from column j. Expansion on the last row and division give

```math
S_{\mathbf a}(t_1,\ldots,t_h)
   =\sum_{\substack{a_{j+1}\le b_j<a_j\\1\le j<h}}
        t_h^{\sum a_j-\sum b_j-h+1} S_{\mathbf b}(t_1,\ldots,t_{h-1}).
```

The indicated monomial comes from $`b_j=a_j-1`$ throughout. All other choices move powers from larger to smaller arguments, and there are at most the stated number of summands after full expansion. Now expand D by multilinearity, discard repeated orders and rearrange each surviving exponent list into descending order $`\mathbf a`$. Necessarily $`a_j\ge d_j`$ for all j. Any noninitial term has excess degree $`v=\sum(a_j-d_j)>0`$ and, in units of the principal determinant, contributes at most a polynomial in v times $`C^v t_1^v`$ for a fixed C, including the power series coefficients. The number of choices of that degree is polynomial in v, giving (4).

We need one further fact. Let $`Q_1,\ldots,Q_h`$ be independent real series in $`x^{-1/l}`$ with finitely many negative powers. Suppose a last column consists of samples

```math
b_x=(c_*+o(1))x^\rho e^{-\omega x},
                              \qquad c_*\ne0 .
```

For any $`h+1`$ sufficiently large positive integer nodes $`x_0<\cdots<x_h`$, let $`D_i`$ denote the h by h evaluation determinant of the Q's after omitting node i. Then

```math
\left|\sum_{i=0}^h (-1)^i b_{x_i}D_i\right|
                    \ge c_0 |b_{x_0} D_0|,\qquad
       |D_0|\ge x_h^{-C_1}                                        \tag{5}
```

for fixed $`c_0>0,C_1<\infty`$. The empty minor is one.

Use a constant change of basis to make distinct initial orders by elimination, and extract a common power of x from each row, leaving ordinary power series with variable $`t=x^{-1/l}`$ as in (4). The second assertion in (5) follows since t and distinct t-differences are bounded below by inverse powers of $`x_h`$ for integer nodes. To see the first, set $`\Delta_i=x_i-x_0`$. We have

```math
|D_i/D_0|\le C_2(1+\Delta_i)^{C_2}.                 \tag{6}
```

In fact all ratios of the extracted powers involve only $`x_i/x_0`$. The two ordered t-lists in the symmetric polynomial $`S_{\mathbf d}`$ differ by coordinatewise factors between 1 and $`(x_i/x_0)^{1/l}`$, so positivity and homogeneity suffice. The Vandermonde ratio is

```math
\prod_{j\ne i,0}
           \frac{|x_j^{-1/l}-x_0^{-1/l}|}{|x_j^{-1/l}-x_i^{-1/l}|}.
```

Each factor is at most $`C(1+\Delta_i)^2`$, by
$`|a^{-1/l}-b^{-1/l}|\asymp |a-b|/(\min(a,b)^{1/l}\max(a,b))`$.
This proves (6).

If (5) failed, take a sequence with $`x_0\to\infty`$ and each $`\Delta_i`$ fixed or tending to infinity. Only fixed gaps can contribute to the sum normalized by $`b_{x_0}D_0`$, by (6). Write them as $`\Delta_0=0,\ldots,\Delta_j`$ for some j. In the ratios for these nodes, the power and symmetric polynomial factors tend to one. Factors in the Vandermonde ratio involving a gap tending to infinity also tend to one: the change of the first argument by a fixed amount changes that t-distance by relative $`O(1/\Delta_k+1/x_0)`$ at node k. The other factors converge by ordinary differentiation. Consequently the normalized limit is

```math
\sum_{i=0}^j e^{-\omega\Delta_i}
                    \prod_{\substack{1\le k\le j\\k\ne i}}
                    \frac{\Delta_k}{\Delta_k-\Delta_i}
                    \,(-1)^{\mathbf1_{i>0}} .                       \tag{7}
```

For $`i=0`$ the product is one. This is the divided difference of $`e^{-\omega t}`$ at $`\Delta_0,\ldots,\Delta_j`$, multiplied by $`(-1)^j\prod_{k=1}^j\Delta_k`$. It is strictly positive by repeated Rolle's theorem (and is one for $`j=0`$). This contradiction proves the uniform estimate. In particular even samples separated by one can be used.

### 3. Algebraic interpolation at the measured points

We use a height bound with an elementary proof. Fix a number of variables and degree bounds. At a nonsingular common real zero u of as many integer polynomials as variables, any further integer polynomial Z, all with coefficients at most H in absolute value, satisfies

```math
Z(u)=0\quad\text{or}\quad |Z(u)|\ge H^{-C},
                              \qquad H\ge2 .                         \tag{8}
```

Only the fixed bounds enter C. To prove this let the equations be $`P_i=0`$, and replace them by $`P_i+\epsilon X_i^d=0`$, with d larger than their degrees. The zero continues for small $`\epsilon`$ by nonsingularity. For each monomial with all exponents below d, multiply by Z and reduce any excess exponents by $`X_i^d=-P_i/\epsilon`$. Total degrees decrease at each reduction; use any fixed order. This gives a bounded square array on these monomials, with entries integer polynomials in $`1/\epsilon`$ of bounded degree and coefficients $`O(H^{C'})`$. At the continued zero, the value of Z is an eigenvalue by evaluation, since the list includes 1. Take the highest $`1/\epsilon`$ coefficient of the characteristic polynomial and pass to the limit after dividing by this power. This nonzero integer polynomial of bounded degree and height $`O(H^{C''})`$ vanishes at $`Z(u)`$. Remove any power of the variable and use the nonzero integer constant term to obtain (8). This argument does not require a finite complex zero set for the original equations.

**Proof of Theorem 1.** Put $`h=\tau(P)`$. Reorder the coefficients so that the first h form a transcendence basis. Each remaining one satisfies a polynomial relation over the first h with integer coefficients after clearing denominators, with nonzero derivative in that remaining coordinate at $`\mathbf a`$. Indeed the characteristic is zero and the chosen first h coordinates are algebraically independent. These relations, one for each dependent coordinate, give a nonsingular local chart of dimension h through $`\mathbf a`$, written $`\mathbf a(u)`$ with free coordinates u and $`u=u_0`$ at the original point. In particular its first and second derivatives are bounded in a fixed small neighborhood. Write $`F_u`$ for the polynomial with these coefficients and the same fixed normalizing coefficient.

The following are independent series of the type in (5):

```math
Q_j(x)=\left.\partial_{u_j} F_u(x,P(x))\right|_{u=u_0},
                            \qquad 1\le j\le h .
```

Indeed any constant linear combination that vanishes gives a polynomial in $`X,Y`$ divisible by F. This follows first over $`\mathbb R(X)`$ by irreducibility and then by primitivity over $`\mathbb R[X]`$. Its degree is at most that of F, and its coefficient at the normalizing monomial is zero. Hence the polynomial is zero and so is the linear combination of directions.

At a sampled point define $`E_i(u)=F_u(x_i,y_{x_i})`$, $`b_i=E_i(u_0)`$. Since $`F_Y(x,P(x))`$ is a nonzero Puiseux germ, (1) gives

```math
b_i=(c_*+o(1))x_i^\rho e^{-\omega x_i},
                \qquad \nabla E_i(u_0)=Q(x_i)+O(x_i^{C_3} e^{-\omega x_i})
                                                                    \tag{9}
```

for some $`c_*\ne0,\rho,C_3`$, with Q a row vector. Derivatives of $`E_i`$ through second order are bounded by fixed powers of $`x_i`$ near $`u_0`$.

Suppose there are $`h+1`$ nodes in (2); take them in increasing order. Constants in exponents denoted by O in what follows are independent of c and X; take c sufficiently small depending on these bounds and $`\omega`$. By (5), the matrix on nodes 1 through h of the gradients in (9) is invertible with inverse of norm $`e^{O(cX)}`$, since the errors are exponentially smaller. Thus we can solve

```math
E_i(u')=0 \quad (1\le i\le h),\qquad
                      |u'-u_0|\le \exp(-\omega x_0+O(cX)).
```

For example, use the inverse linear part to iterate the remainder on twice the radius given by the linear step. The product of the inverse norm, the second derivative bound and that radius tends to zero. The solution is nonsingular. For $`h=0`$ use the original coefficients without this step.

Now $`\mathbf a(u')`$ is a nonsingular solution of a square system in the **full** coefficient variables: the $`h`$ sample equations, linear in these variables, and the fixed polynomial relations. Nonsingularity follows by restricting to the kernel of the differentials of the fixed relations. All equations, including the additional evaluation at node 0, can be cleared to integer polynomials of height $`e^{O(cX)}`$ by (2). The value of the additional polynomial is $`O(\exp(-\omega x_0+O(cX)))`$ after clearing. By (8) it must be zero.

This is impossible. Indeed the h columns Q on nodes 0 to h would now combine to the column $`-b_i`$ up to entrywise errors of size $`\exp(-2\omega x_0+O(cX))`$, by Taylor expansion and (9). The absolute augmented determinant would be at most this size, with an adjusted O constant. Its lower bound in (5) is $`\exp(-\omega x_0-O(cX))`$. This proves the assertion. The polynomial growth in (1) absorbs the height test for integers after shrinking c. $`\square`$

The argument uses all the polynomial relations on the *actual* coefficients that lower their transcendence degree. Replacing h by the dimension of an arbitrary family containing the curve need not be as precise.

### 4. Interpolants with prescribed quadratic slope

We prepare the sharper gap estimate. In Theorem 2 let

```math
X=x_0,\qquad M=x_{s-1},\qquad Y=x_s .
```

Throughout §§4–5 exponents denoted simply by C are fixed, can increase, and do not depend on the nodes. It is enough to consider $`\log M\le cX`$ for sufficiently small fixed c, as otherwise (3) is trivial on increasing $`C_0`$.

At the first s integer pairs interpolate a rational function $`A_*/B_*`$ with the given degrees and leading coefficients and with the zero at 0 when required. Its s free coefficients are denoted by $`u_*`$; write u for the corresponding coefficients of $`A,B`$. This interpolation has a unique solution, with

```math
|u_*-u|\le M^C e^{-\omega X}.                      \tag{10}
```

Indeed first replace the data by $`R(x_i)`$. The linear map on coefficient changes

```math
\delta A\, B-A\,\delta B=x^\eta P(x),\quad \deg P<s,
                                                                    \tag{11}
```

is an isomorphism by coprimality and dimension. The interpolation matrix therefore has inverse bounded by $`M^C`$, by the integer-node Lagrange formula and polynomial bounds on $`B`$. The data perturbation is $`O(M^C e^{-\omega X})`$. This proves (10), and $`A_*,B_*`$ remain coprime. The coefficients belong to $`K=\mathbb Q(\gamma)`$; indeed the linear system has integer matrix and right side in K. All coefficients have representations

```math
(a+b\gamma)/d,\qquad a,b,d\in\mathbb Z,\quad
                      0<d\le M^C,\quad |a|+|b|\le M^C.              \tag{12}
```

This follows by determinants. A bounded number of arithmetic operations in K preserves such bounds with a changed C. In particular any nonzero such number has absolute value at least $`M^{-C}`$, by its field norm.

Use a bar for the other embedding of K. The cross difference is exact:

```math
\bar A_* B_* - A_* \bar B_*
         =(\bar\gamma-\gamma)\,x^\eta\prod_{i=0}^{s-1}(x-x_i).       \tag{13}
```

The zeros and leading coefficient prove the identity. At Y we have

```math
|m_s-A_*(Y)/B_*(Y)|\le M^C e^{-\omega X}.         \tag{14}
```

Indeed changing only the free coefficients of these rational functions changes their values on the far positive ray by at most a fixed multiple of the coefficient change, since the slope is fixed. The error $`Y^D e^{-\omega Y}`$ is decreasing eventually. By (13), $`m_s B_*(Y)-A_*(Y)\ne0`$. Its norm has absolute value at least $`M^{-C}`$ by clearing the denominators of the coefficients **before** evaluation at the integer Y. Its conjugate has size at most $`M^C Y^r`$. Together with (14) this gives

```math
Y^{2r-1}\ge e^{\omega X}M^{-C}.                 \tag{15}
```

This already suffices for $`r=1`$. For $`r\ge2`$ we use it only to make Y larger than the fixed powers of M needed below, by choosing c sufficiently small.

### 5. The conjugate curvature at infinity

For $`r\ge2`$ write

```math
A_*(x)/B_*(x)=\gamma x+\beta_*+c_*/x+O(x^{-2}).
```

In this section $`c_*`$ denotes the Laurent coefficient, not the constant of (9). It and $`\beta_*`$ are bounded and satisfy (12), and the remainder bound is uniform by (10). The key point is

```math
|\bar c_*|\longrightarrow\infty .       \tag{16}
```

It would not be sufficient just to bound the heights of the coefficients.

Put $`d=r-1`$. Write $`b_1,b_2`$ for the coefficients following the monic term of $`B_*`$, setting $`b_2=0`$ for $`d=1`$. Let $`e_j`$ be the elementary symmetric sums of the positive nodes $`x_0,\ldots,x_{s-1}`$, with $`e_0=1`$. Modulo $`B_*`$, (13) specifies the entire polynomial $`\bar B_*-B_*`$, since it has degree less than d:

```math
\bar B_*-B_* \equiv
  (\gamma-\bar\gamma)\,(A_*)^{-1}
           \sum_{j=0}^s(-1)^j e_j x^{s+\eta-j}\pmod {B_*}.           \tag{17}
```

The remainder maps are analytic in the input coefficients near $`A,B`$, by coprimality and monicity. Hence all coefficients on the left are $`O(e_s)`$. Consider the coefficient of $`x^{d-1}`$ on the right, first using the fixed $`A,B`$ instead of $`A_*,B_*`$. In that linear combination of $`e_j`$, at least one coefficient with

```math
j\ge s-d+1=r+1-\eta
```

is nonzero. In fact the d powers $`x^\eta,\ldots,x^{\eta+d-1}`$ form a basis modulo B, using $`B(0)\ne0`$ if needed; multiplication by the inverse of A is an isomorphism. Take the largest index j with nonzero coefficient. Successive $`e_j`$'s increase by at least a fixed multiple of X, and replacing the fixed coefficients back by the starred ones costs $`O(M^C e^{-\omega X})=o(1)`$, including the symmetric sums. Thus

```math
|\bar b_1|\asymp e_j,\qquad M=o(e_j),\qquad e_s=o(e_j^2).
```

Indeed $`j\ge2,\ 2j>s`$; the product of the j largest nodes dominates M by a diverging factor and its square dominates the product of all s nodes by a diverging factor.

Divide (13) by $`B_*\bar B_*`$ and compare coefficients at infinity. In the numerator after the leading term the next two coefficients, in monic units, are $`-e_1,e_2`$. In the denominator they are $`b_1+\bar b_1,b_2+\bar b_2+b_1\bar b_1`$. Consequently

```math
\frac{\bar c_*-c_*}{\bar\gamma-\gamma}
   =(b_1+\bar b_1)^2-(b_2+\bar b_2+b_1\bar b_1)
                              +e_1(b_1+\bar b_1)+e_2
      \sim \bar b_1^2 .
```

Here $`e_1=O(M)`$, $`e_2=O(M^2)`$. This proves (16).

**Proof of Theorem 2.** The rational number

```math
N=(m_s-\gamma Y-\beta_*)(m_s-\bar\gamma Y-\bar\beta_*)
```

has denominator $`\le M^C`$ by (12). By (16), $`(\gamma-\bar\gamma)c_*`$ is not rational for large X, since rationality would force $`\bar c_*=-c_*`$. We have

```math
M^{-C}\le |N-(\gamma-\bar\gamma)c_*|
                \le M^C(Y^{-1}+Y e^{-\omega X}).                   \tag{18}
```

For the upper bound multiply out using (14) and the Laurent expansion. For the lower bound clear denominators in the difference. If its magnitude exceeds one there is nothing to show. Otherwise N itself is bounded, so the difference has a representation (12) and the norm bound applies. By (15) the first term on the right is negligible relative to the left, on choosing c sufficiently small. The other term proves (3). $`\square`$

The step in (18) is a norm of the **linear part**. The coefficient just beyond it is not allowed to disappear into that rational norm. No assumption of a nonzero $`1/x`$ term in the originally given R was made.

### 6. Application to the two-excursion spectrum

Here we specify the dynamical inputs so the conclusions for marked lengths are separate from the arithmetic lemmas. All companion results are used as candidate theorems, not as independently established literature.

For a strictly convex analytic planar billiard denote the maximum perimeter of Q steps of winding P by $`L_{P,Q}`$, using a positive period-one lift with increments in $`[0,1]`$. Fix reduced $`p/q\in(0,1)`$, and consider two tables with the hypotheses of [M, *One mark per scale at a nonlinear billiard saddle*](one-mark-per-scale-at-a-nonlinear-billiard-saddle.md), §1: the maximizing periodic orbit at $`p/q`$ is unique up to cycling and hyperbolic, the increasing minimizing connection is unique up to time and lift, and the analytic normal-form exponent of at least one of the two q-returns is nonconstant. Choose $`0<b<q,\ pb\equiv-1\bmod q,\ h=(1+pb)/q`$, and fix $`e\in\{0,1\}`$. Use the primitive marks

```math
(U,V)=(pn+h,qn+b),\qquad
     (\mathcal P,\mathcal Q)=m(2U+p,2V+q)+(U+ep,V+eq).               \tag{19}
```

Assume $`m=m(n)`$ is a positive integer, $`m\to\infty,\ \log m=o(n)`$ on the sampled set, and

```math
L_{\mathcal P,\mathcal Q}-\widetilde L_{\mathcal P,\mathcal Q}
                          =O_C(e^{-Cn})\quad\text{for every }C>0 .
```

If conjugacy of the marked analytic symplectic germs up to reversal fails, [M, Lemmas 2–3 and §§5–8] give finitely many branches with the following property. Each sufficiently large sample can be assigned to a branch j with

```math
m-P_j(n)=(C_j+o(1))n^{\sigma_j}e^{-\omega_j n},
              \quad C_j\ne0,\quad\omega_j>0,                       \tag{20}
```

where each $`P_j`$ is algebraic over $`\mathbb R(n)`$ with a convergent Puiseux expansion at infinity.

For clarity, the leading equivalent in (20) uses the **proof** of [M, Lemma 3]. In the notation there one has $`k=n-2R,\ u=e^{-\omega k},\ z=k u^B`$. If recovery fails, the center difference is nonzero, and m agrees to all exponential orders with a root of [M, (14)]. In the covered expansion with $`h_0=1/k,\ U_0=u/h_0^A`$, the part of degree zero in the covered $`U_0`$ is algebraic in k. It is the $`P_j`$ after translation. A root having no further part would give the first alternative of that lemma, which implies recovery there. For every remaining branch take the first positive covered $`U_0`$-degree and its leading power in the covered $`h_0`$. This gives exactly (20). Retain only branches used infinitely often. Thus Theorem 1 bounds the sample count in every sufficiently short exponential window by

```math
\sum_j \tau(P_j).                   \tag{21}
```

This is an upper bound, not an assertion of independence of the different branches.

**Transverse case.** If both connections are transverse, there is just one branch. Its leading function R is rational in n. Indeed the center and defect are single analytic functions of $`(u,z)`$, with $`u=e^{-\ell k}`$, $`\ell`$ the common positive constant of the return exponents. The numerator and denominator of the branch are the differences of the defect and center, with one minus sign. After substitution the coefficients of each u-degree are polynomials in k. Both differences start at the same degree for m of positive pole order and subexponential growth. The next nonzero correction to the ratio has exponential rate $`\omega_j`$ a positive integer multiple of $`\ell`$. In particular for $`m=\lfloor\sqrt 2\,n\rfloor`$ the reduced numerator and denominator of R have degrees $`r,r-1`$ with the prescribed slope. There can be at most $`2r-1`$ samples per sufficiently short exponential window, and Theorem 2 applies with $`\eta=0`$. The version with $`\eta=1`$ applies if R has the specified zero after a fixed integral translation.

**Attainment.** By [E, *Exactly equal marked perimeters on an exceptional diagonal*](exactly-equal-marked-perimeters-on-an-exceptional-diagonal.md), §§1,4,6–8, for every $`s\ge1`$ there are actual positive-curvature analytic tables at $`p/q=1/2,\ e=0`$, with transverse connections and different nonlinear return normal forms, whose marked perimeters agree exactly on an unbounded set with $`m=\lfloor\sqrt 2\,n\rfloor`$. In that construction $`k=n-2R_0`$, $`r=\lceil(s+1)/2\rceil`$, $`\eta=2r-1-s`$; the reduced leading function $`A(k)/B(k)`$ has exactly the form of Theorem 2. By [E, (27)], (1) holds with $`\omega=\ell`$, since the nonzero correction is a rational function times $`e^{-\ell k}`$ with exponentially smaller remainder. The samples obey

```math
\log k_{i+s}=\ell k_i+k_i^{2/3}+O(1),\qquad
       \log k_{i+s-1}=o(k_i).
```

The second statement follows from the first and $`k_{i+1}/k_i\to\infty`$, or directly when $`s=1`$.

Therefore (3) has the sharp leading coefficient even for exact perimeter data. Further, the s free coefficients of $`A,B`$ are **algebraically independent over the algebraic numbers**. Indeed $`\tau(R)\le s`$, whereas Theorem 1 and the s nodes starting at $`k_i`$ give $`\tau(R)\ge s`$; algebraic extension of the constants does not change transcendence degree. This last conclusion concerns the leading cancellation curve of a *pair* of tables, not the transcendence degree of either table in isolation.
