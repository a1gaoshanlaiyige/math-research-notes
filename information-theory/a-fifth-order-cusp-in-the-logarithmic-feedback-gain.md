# A fifth-order cusp in the logarithmic feedback gain
## A Gaussian support function for arbitrary polytopes

*Research draft. We use the projection estimates of [D] below. The channel interpretation also uses [E]. No external review or priority claim.*

> **导读**　把信道沿一条解析曲线变动，容量、色散、行数、秩和偏度的可选范围全不变。最优反馈码的对数项系数能否出现尖点？我们给出一族严格正的 $`12\times12`$ 表。扣掉常数和四次项以后，下一项是严格非零的 $`|\lambda|^5`$，不是 $`\lambda^5`$。
>
> 对一般多胞形，我们先求四次优化的支撑价格，再用这些价格拼出一个中心对称的凸集。五次系数是它在一个高斯方向上的平均宽度的一半。难点是策略可以依赖全部过去，四次最优解还可能不唯一。证明中有一个简短的整数论步骤：模某个奇素数看两个相邻的 Hermite 多项式在 1 处的值。这使整条四次核足以固定下一步需要的预测。

### 1. Setting and result

We retain the notation of [D, *Which output directions determine the fourth-order feedback cost?*](which-output-directions-determine-the-fourth-order-feedback-cost.md). Here are the definitions, with the main estimates recalled in §2. Let $`\mathcal B\subset\mathbb R\times\mathbb R^r`$ be a fixed compact polytope, with points $`(b,u)`$, distinct extreme first coordinates $`b_-<b_+`$ and

```math
 \begin{split}
 U_s&=\{u:(b_s,u)\in\mathcal B\}\quad(s=-,+),\\
 L&=\operatorname{span}\big[(U_--U_-)\cup (U_+-U_+)\big],\qquad
 P=\operatorname{proj}_{L^\perp},\qquad z_s=P U_s .
 \end{split}                                                          \tag{1}
```

Identify a singleton with its element. Use Euclidean and Frobenius norms. In a common filtration with initial standard normal $`X_0`$, take Brownian motions B scalar and W standard r-dimensional, not required jointly Gaussian. For small real $`\lambda`$, allow any predictable controls in $`\mathcal B`$, subject to

```math
 \begin{split}
 dX_t&=-X_t\,dt/2+dB_t,\qquad dY_t=dW_t-\lambda u_t X_t\,dt,\qquad
 Y_0=0,\qquad d[W,B]_t=\lambda u_t\,dt .
 \end{split}                                                          \tag{2}
```

Only Y is public. Use hats at t for projection onto its history through t. Write

```math
 \begin{split}
 g(x)&={\bf1}_{|x|<1},\qquad s(x)=-\text{ on }(-1,1),\quad
                                  s(x)=+\text{ elsewhere},\\
 \langle f\rangle&=T^{-1}\int_0^T E f_t\,dt,\qquad
               \|f\|^2=\langle |f|^2\rangle,\qquad m_t=\widehat{X_tu_t}_t,\\
 D_b&=\langle |b_t-b_{s(X_t)}|\,|1-X_t^2|\rangle,\qquad
 D_T=D_b+\lambda^2\|m\|^2/2,\qquad
 \Delta(\lambda)=\lim_{T\to\infty}\inf D_T .
 \end{split}                                                          \tag{3}
```

The infimum is over experiments (2). The limit exists by superadditivity after multiplying by T, as in [D]. Changing $`(Y,W)`$ to $`(-Y,-W)`$ makes $`\Delta`$ even.

Let $`\gamma,\varphi,\Phi`$ denote standard normal law, density and distribution function. Use

```math
 T_w f(x)=E f(e^{-w/2}x+\sqrt{1-e^{-w}}\,N),\qquad N\sim\gamma,
 \qquad K_w^f=(\partial_x-x)T_w f,\quad w>0 .
```

With $`H(x)=xz_{s(x)}`$ form the convex problem

```math
 \begin{split}
 Q_w(v)&=\int K_w^H(x)v(x)^\top\,d\gamma(x),\qquad
 C_4=\min_v \tfrac12\int_0^\infty |Q_w(v)|^2\,dw,\\
          &\hspace{10mm} v\ \text{measurable even},\qquad
                                  v(x)\in U_{s(x)}\quad\gamma\text{-a.e.}
 \end{split}                                                          \tag{4}
```

Fix any minimizer v. Its kernel Q is unique, and the even continuous vector

```math
                  d(x)=\int_0^\infty Q_w^\top K_w^H(x)\,dw
```

satisfies $`|d(x)|\le C(1+x^2)`$, $`d(x)\cdot(r-v(x))\ge0`$ for a.e. x and every $`r\in U_{s(x)}`$. These are [D, §2], with continuity by dominated convergence. Use Borel representatives. The following is a closed convex set in L:

```math
 \mathcal D=\left\{y\in L:
      |y\cdot x(r-v(x))|\le d(x)\cdot(r-v(x))
       \quad\text{for a.e. }x,\ \text{all }r\in U_{s(x)}\right\}.       \tag{5}
```

Testing the finitely many vertices on each region suffices. It contains zero, is symmetric and bounded: on each region choose one finite nonzero x for which the inequalities hold, bounding y on a spanning family. For the latter argument one may select the two x's in a common full-measure set by first testing a countable dense subset of $`\mathcal D`$. A finite version is given in §3.

Put $`A=\operatorname{span}\mathcal D`$, $`P_A=\operatorname{proj}_A`$, and set

```math
 \begin{split}
 J(a)&=\max_{y\in\mathcal D} y\cdot a,\qquad
 F(x)=xP_Av(x),\qquad R_w=\int K_w^F(x)v(x)^\top\,d\gamma(x),\\
 Z&\sim\mathcal N\left(0,\int_0^\infty R_w R_w^\top dw\right),
                     \qquad C_5=E J(Z).
 \end{split}                                                          \tag{6}
```

The covariance is allowed to be singular. These definitions use only the fixed polytope, normal integrals, and the solution of (4). In particular no controlled process has to be optimized in (6).

**Theorem 1.** For every polytope as above,

```math
      \boxed{\displaystyle
      \Delta(\lambda)= C_4\lambda^4+C_5|\lambda|^5+o(|\lambda|^5).}    \tag{7}
```

The set $`\mathcal D`$ and coefficient $`C_5`$ do not depend on the chosen minimizer. When $`z_-=z_+`$ one always has $`\mathcal D=\{0\}`$. When $`z_-\ne z_+`$, the fifth coefficient is positive if and only if $`P_Av`$ is nonzero on a set of positive normal measure. No uniqueness of the pointwise minimizers of $`d(x)\cdot r`$ is required.

**Theorem 2.** There is a real analytic family of strictly positive $`12\times12`$ memoryless channel tables, of constant rank ten, for which the logarithmic coefficient of optimal fixed-length feedback transmission has no two-sided Taylor expansion through order five at zero. More precisely, for either average or maximal error,

```math
 \log(M^*/d_{\rm list})=nC+\sqrt{nV}\Phi^{-1}(\varepsilon)
       +\left(\tfrac12+2\varphi(1)(b_+-b_-)-\Delta(\lambda)\right)
                                      \log n+o(\log n).              \tag{8}
```

The quantities C, V and both b endpoints are fixed, $`V>0`$; (7) holds with $`C_4,C_5>0`$ given in §7. Here $`M^*`$ is the maximal size for equiprobable messages, noiseless feedback, no cost constraint and list size at most $`d_{\rm list}`$. Natural logarithms are used throughout. Formula (8) uses [E, *The entropy price of a logarithmic feedback gain*](the-entropy-price-of-a-logarithmic-feedback-gain.md), Theorem 1, in the form recorded in [D, §1]. The coding limit is first taken at **fixed** table, with arbitrary positive integer list bounds and compact interior ranges of error; the small parameter here is not a finite-length scaling.

### 2. Projection estimates used

Assume $`\lambda>0`$ from now on. Constants may depend on the fixed polytope. We distinguish the time-averaged second norm in (3) from $`\|\,\|_p`$, the ordinary p-norm under the experiment at a specified time. For $`u_t^\#`$ nearest to $`u_t`$ on $`U_{s(X_t)}`$, put $`e_t=u_t-u_t^\#`$, and use the public Brownian innovation $`dV=dY+\lambda m\,dt`$, now writing V for a process. Define

```math
 N_t^Q=\int_0^t Q_{t-l}\,dV_l,\qquad
 \mathcal R^2=\|Pm-\lambda N^Q\|^2+\|(1-P)m\|^2 .
```

The estimates [D, (15)–(16), (19)–(20)] are

```math
 \begin{split}
 &\langle (1+X^2)|e|\rangle\le C\sqrt{D_b},\\
 D_T&\ge\lambda^4 C_4+\lambda^4\langle d(X)\cdot(u^\#-v(X))\rangle
         +D_b/2+\lambda^2\mathcal R^2/4-C(\lambda^{11/2}+\lambda^4/T).
 \end{split}                                                          \tag{9}
```

On the correct faces, i.e. for $`b_t=b_{s(X_t)}`$,

```math
 \begin{split}
 D_T={}&\lambda^4 C_4+\lambda^4\langle d(X)\cdot(u-v(X))\rangle
          +\lambda^2\mathcal R^2/2+O(\lambda^5\|m\|+\lambda^4/T),\\
 \|Pm-\lambda N^Q\|&\le C\lambda^2+C\lambda\sup_t\|u_t-v(X_t)\|_4 .
 \end{split}                                                          \tag{10}
```

Use essential suprema. For any centered test f of at most polynomial growth the projection formula [D, (12)] reads, with $`w=t-l`$,

```math
 \widehat{f(X_t)}_t
   =\lambda\int_0^t
       \left(\widehat{K_w^f(X_l)u_l^\top}_l
            +\widehat{T_wf(X_l)}_l m_l^\top\right)dV_l.               \tag{11}
```

By [D, (13)], for fixed $`p\ge2`$,

```math
       \|\widehat{a(X_t)}_t-\gamma a\|_p
                       \le C_p\lambda\|a\|_{L^{2p}(\gamma)}.         \tag{12}
```

Projections of any fixed test of polynomial growth are uniformly continuous in second norm in time, uniformly over policies, by the short-interval estimate after [D, (13)]. All of these facts apply also to nonsmooth tests in the indicated classes.

We will repeatedly use two consequences for any fixed odd f of at most linear growth:

```math
 \int_0^\infty \|K_w^f\|_{L^2(\gamma)}^2dw\le2\|f\|_{L^2(\gamma)}^2,
 \qquad
 \|\widehat{T_w f(X_l)}_l m_l^\top\|_2\le C_f\lambda e^{-w/2}.         \tag{13}
```

For the first, let $`H_j`$ be normalized probabilists' Hermite polynomials. The expansion of $`K_w^f`$ has coefficient $`-\sqrt{j+1}e^{-jw/2}\gamma(fH_j)`$ in degree $`j+1`$, $`j\ge1`$, so the squared multiplier integrates to $`(j+1)/j\le2`$. The second follows from (12) at $`p=4`$, the bounded fourth moment of m, and exponential decay of $`T_w f`$ in eighth norm, by [D, §3]. In particular R in (6) is square integrable.

### 3. Prices as local substitutions

The set in (5) does not depend on v. Indeed any other minimizing selector $`\tilde v`$ has the same Q, and both minimize $`d(x)\cdot r`$ on the corresponding face for a.e. x. Testing (5) at $`\tilde v(x)`$ shows $`P_A(\tilde v-v)=0`$ a.e. All inequalities in (5) then pass from v to $`\tilde v`$; the reverse inclusion follows by symmetry. In particular F is unchanged.

If $`z_-=z_+=z`$, then $`K_w^H=e^{-w/2}z(1-x^2)`$, so $`d(x)=O(|1-x^2|)`$. In (5) bound the projection of a difference of two vertices by using the inequalities for both vertices. Sending x to 1 through each region shows that every y annihilates the directions of both faces. Thus $`\mathcal D=\{0\}`$, as claimed.

We need a finite substitution rule. For any fixed $`\epsilon>0`$ there are finitely many functions

```math
  \psi_i(x)={\bf1}_{I_i}(x)(r_i-v(x)),\qquad
  a_i=\int x\psi_i\,d\gamma,\qquad b_i=\int d\cdot\psi_i\,d\gamma
```

with $`I_i`$ a bounded interval in a single region, $`r_i`$ a vertex of its face, such that for each $`h\in L`$ there are nonnegative Borel coefficients $`c_i(h)`$ satisfying

```math
 \sum_i c_i(h)a_i=h,\qquad
 \sum_i c_i(h)b_i\le J(h)+\epsilon|h|,\qquad
 \sum_i c_i(h)\le C_\epsilon |h| .                                    \tag{14}
```

Here $`b_i`$ are substitution costs, distinct from the first coordinate of an action. If L is zero use no functions.

Indeed use all rational subintervals of $`(0,1)`$ and $`(1,\infty)`$, all corresponding vertices and all reflections. The inequalities $`y\cdot a_i\le b_i`$ recover (5) by differentiation and evenness. Reflection negates $`a_i`$ without changing $`b_i`$. The vectors span L: any annihilator in L would annihilate all $`r_i-v(x)`$ for a.e. x on the respective regions and hence all face differences. Start with a spanning collection with its reflections. The finite dual polytopes are now uniformly bounded, and by compactness some finite collection cuts the dual set down to within distance $`\epsilon`$ of $`\mathcal D`$. For this collection the minimum nonnegative cost to realize h is the support function of that finite dual polytope, by finite linear programming duality. Feasibility follows from the reflected spanning set and all costs are nonnegative. One can take an optimum with linearly independent active columns by eliminating dependencies without increasing the objective. On each independent subset the coefficients are given on its cone by a fixed linear map. Choose the first optimum in a fixed enumeration of these subsets; this proves the measurability and last bound in (14).

### 4. Recovering invisible tests from one visible kernel

The following density assertion is useful precisely because u is bounded. Write $`\mathcal E_1`$ for the space in $`L^1(\gamma)`$ of even centered functions. If $`z_-\ne z_+`$, the linear span of

```math
       x\longmapsto\int_0^\infty \alpha(w)^\top K_w^H(x)\,dw,
             \qquad \alpha\in L^2(dw;\mathbb R^r)
                        \text{ with bounded support},                \tag{15}
```

is dense in $`\mathcal E_1`$. We do not claim density in second norm.

Here is the arithmetic observation. Put $`p_j=\sqrt{j!}H_j`$ and $`a_j=p_j(1)`$; then $`a_0=a_1=1`$ and $`a_{j+1}=a_j-ja_{j-1}`$. For odd $`j\ge3`$, integration of the Hermite recurrence against the normal density gives

```math
   \int xg(x)p_j(x)\,d\gamma(x)
           =-2\varphi(1)(a_j+j a_{j-2})
           =-2\varphi(1)(a_{j-1}+a_{j-2})\ne0 .                       \tag{16}
```

For an odd prime p, $`a_p\equiv1\bmod p`$ by the explicit coefficients $`p!(-1)^k/(2^kk!(p-2k)!)`$ of $`p_p`$: all but the leading one are divisible by p. Thus $`a_{p+1}\equiv1\bmod p`$ as well, and the recurrence repeats modulo p in blocks of length p. For $`j\ge5`$ take any prime divisor of $`j-2`$: the final sum in (16) is 2 modulo that odd prime. At $`j=3`$ the sum is 1. The same argument with a divisor of j gives $`a_j\ne0`$ for every positive odd j.

Every function (15) belongs to $`\mathcal E_1`$, by (13) and the Hermite expansion there. Let a bounded even function annihilate all of them. Its integral against each coordinate of $`K_w^H`$ is zero for a.e. w, and hence for all $`w>0`$ by continuity. Expand in powers of $`e^{-w/2}`$ using (13); the series converges absolutely inside the unit disk. For each odd $`j\ge3`$, the vector $`\gamma(HH_j)`$ is a nonzero multiple of $`z_--z_+`$ by (16). Thus the annihilator's coefficient of $`H_{j+1}`$ vanishes. Only degrees zero and two could remain, and boundedness rules out the quadratic. The even part of any bounded annihilator is therefore constant. This proves the density by duality. It also proves that any two minimizing selectors when $`z_-\ne z_+`$ differ by a constant vector a.e., by testing their difference against (15). All kernels $`K_w^F`$ have zero mean; hence R in (6) is independent of the minimizer, also trivially in the equal-projection case.

The same computation decides strict positivity. By symmetry and the definition of A, J is positive off $`A^\perp`$, and the range of $`R_w`$ lies in A. Consequently $`C_5=0`$ implies $`R_w=0`$ a.e. For $`z_-\ne z_+`$,

```math
                  R_w P=2\varphi(1)(T_w F)(1)(z_--z_+)^\top           \tag{17}
```

by integration on the two regions. Thus $`(T_w F)(1)`$ vanishes identically for $`w>0`$. Its expansion in powers of $`e^{-w/2}`$ has coefficients $`\gamma(FH_j) H_j(1)`$. To justify point evaluation, apply $`T_{w/2}`$ to the second-norm expansion at time $`w/2`$; the transition density from 1 relative to $`\gamma`$ is square integrable. This also gives absolute convergence by Cauchy. Since F is odd and all odd $`H_j(1)\ne0`$, we obtain $`F=0`$ a.e. The converse follows directly from (6).

### 5. The prediction forced by near optimality

Work along arbitrary $`\lambda\downarrow0`$, $`T\to\infty`$ with $`T\ge\lambda^{-2}`$, and policies satisfying

```math
                         D_T\le C_4\lambda^4+O(\lambda^5).
```

Such policies exist by [D, Theorem 1] and superadditivity. By (9) and nonnegativity,

```math
     D_b=O(\lambda^5),\qquad \mathcal R=O(\lambda^{3/2}),\qquad
     \|\widehat{H(X)}-\lambda N^Q\|=o(\lambda).                      \tag{18}
```

Indeed $`\|Xe\|^2\le C\sqrt{D_b}`$, and $`P u^\#=z_{s(X)}`$.

We claim that the same innovation necessarily predicts the other test:

```math
       \|\widehat{F(X)}-\lambda Z^\circ\|=o(\lambda),
                \qquad Z_t^\circ=\int_0^t R_{t-l}\,dV_l.             \tag{19}
```

When $`z_-=z_+`$ we have $`F=0`$. Otherwise for a scalar test a write

```math
         \Theta_l(a)=\widehat{a(X_l)u_l^\top}_l-\gamma(a v^\top)
```

and apply this row by row to vector tests. By (11), (13) and (18), Itô isometry gives

```math
       \frac1T\int_0^T\!\int_0^{T-l}
                       E|\Theta_l(K_w^H)|^2\,dw\,dl=o(1).
```

Thus $`\|\Theta(a)\|=o(1)`$ for every test a in (15): use Cauchy up to time T minus the support length of $`\alpha`$, and the uniform second moment and vanishing time fraction on the remaining interval. But

```math
 \langle|\Theta(a)|\rangle\le 2M\gamma|a|,\qquad
 \|\Theta(a)\|_p\le 2M\|a\|_{L^p(\gamma)}
 \quad\text{at each time for the second inequality},
```

where $`M\ge1`$ bounds $`|u|`$. Hence $`\langle|\Theta(a)|\rangle\to0`$ for **every** fixed even centered integrable a by §4. For such a of finite fourth moment this implies $`\|\Theta(a)\|\to0`$ by interpolation, and by approximation it holds for every such a of finite second moment. For each $`w>0`$ the test $`K_w^F`$ is even and centered, with finite second norm. Integrating the squared convergence over w is legitimate by the first part of (13). Now apply (11), (13) and the isometry once more, this time to F, to obtain (19). In particular we have not assumed a deterministic limiting strategy or conditional independence of X and the observed history.

For the lower bound in (7), use (5), then conditional Jensen for the convex function J:

```math
 \begin{split}
 \langle d(X)\cdot(u^\#-v(X))\rangle
      &\ge\langle J(X(u^\#-v(X)))\rangle\\
      &\ge\left\langle J\big(\widehat{F(X)}-P_A m+
                                             P_A\widehat{Xe}\big)\right\rangle\\
      &=\lambda E J(Z)+o(\lambda).
 \end{split}                                                          \tag{20}
```

Here J is even, ignores $`A^\perp`$ and is Lipschitz. Use (18)–(19), $`\|P_A m\|\le\mathcal R`$, and the Gaussian marginal of $`Z_t^\circ`$, with covariance converging to that in (6), in the last line. This is a Cesàro assertion; no uniform stationary initialization of the predictor is needed. Substitution into (9) proves the lower bound by choosing near-infima with excess $`o(\lambda^5)`$. Such horizons can be arbitrarily large.

### 6. Paying exactly the support price

Fix $`\epsilon>0`$ and the substitutions (14). Empty lists of substitutions cause no problem. Use a deterministic time mesh. At the left endpoint l of a cell put

```math
             h_l=-(1-P)\widehat{X_l v(X_l)}_l,\qquad
             c_{i,l}=c_i(h_l).
```

If the coefficients sum to more than one, set them all to zero on that cell. For the interval open on the left use

```math
               u_t=v(X_t)+\sum_i c_{i,l}\psi_i(X_t),\qquad
               b_t=b_{s(X_t)}.                                      \tag{21}
```

This is a convex combination on the required face even if the intervals in (14) overlap. The process can be constructed cell by cell, just as for [D, (21)]: take independent Brownian noise in addition to B and form W with the prescribed bracket and complementary matrix square root. Projections at the left endpoint use only the law already constructed. All tests are Borel and can be applied predictably to the continuous X.

The unmodified coefficients are $`O_\epsilon(\lambda)`$ in each fixed probability norm by (12) and (14), since $`xv(x)`$ is odd. The exceptional event at any given cell has probability $`O_{\epsilon,j}(\lambda^j)`$ for every fixed j. In particular $`\sup_t\|u_t-v(X_t)\|_4=O_\epsilon(\lambda)`$. We may take the mesh so fine for each fixed $`\lambda,T,\epsilon`$ that the cost in second norm of changing any of the finitely many projected tests below from its current value to its left-end value is at most $`\lambda^3`$, using §2. Constants in these estimates do not depend on T.

In $`(1-P)m_t`$, replace the baseline by $`-h_l`$ and the correction tests by $`\widehat{X_l\psi_i(X_l)}_l`$. The latter can be replaced by $`a_i`$ at a total cost $`O_\epsilon(\lambda^2)`$ in second norm after multiplication by the coefficients, by (12) with $`p=4`$ and Hölder. Equation (14) cancels the result except on the exceptional event, whose contribution is negligible by Hölder. Thus

```math
              \|(1-P)m\|+\mathcal R=O_\epsilon(\lambda^2)
```

by (10). The same substitutions applied to the price tests $`d(x)\cdot\psi_i(x)`$, replacing their projections by $`b_i`$, give

```math
 \begin{split}
 \langle d(X)\cdot(u-v(X))\rangle
    &\le \langle J(h_l)+\epsilon |h_l|\rangle+O_\epsilon(\lambda^2)\\
    &\le \left\langle J\big(\widehat{F(X)}\big)\right\rangle
                                 +C\epsilon\lambda+O_\epsilon(\lambda^2).
 \end{split}                                                          \tag{22}
```

The time brackets in the first line assign the left-end value to the full cell. The inequality applies also when coefficients are discarded, since the right-hand price is nonnegative. The constant C is independent of $`\epsilon`$, by (12) for the baseline alone. In this calculation one must first keep the random coefficients inside the public projection and only replace the tests by their Gaussian means. No similar replacement of the baseline would give the fifth term.

By (12) the last bound is $`O_\epsilon(\lambda)`$. Hence (10) places these policies in the regime of §5 for $`T\ge\lambda^{-2}`$, with $`\epsilon`$ fixed. Now (19) shows that the first term on the right in the last line of (22) is $`\lambda E J(Z)+o_\epsilon(\lambda)`$, where the ratio of the remainder to $`\lambda`$ tends to zero for each fixed $`\epsilon`$. In (10), $`\|m\|=O_\epsilon(\lambda)`$, so both the squared residual term and error there are $`O_\epsilon(\lambda^6)`$. Take T arbitrarily large (for example near the limit in (3) to $`o(\lambda^5)`$), then $`\lambda\downarrow0`$, then $`\epsilon\downarrow0`$. Equations (20) and (22) prove (7).

### 7. A nonzero fifth term on strictly positive analytic tables

Take the convex hull of the three vertices

```math
          (b_-,(1,0)),\qquad(b_-,(2,0)),\qquad(b_+,(0,1)).          \tag{23}
```

Thus L is the first axis. Write

```math
       f_1(x)=xg(x),\qquad f_2(x)=x(1-g(x)),\qquad
       q_j(w)=2\varphi(1)(T_w f_j)(1),\qquad
       D(x)=\int_0^\infty q_2(w)K_w^{f_2}(x)\,dw .
```

Both q functions are strictly positive by reflection in zero. We claim the coefficients in (7) are

```math
 \boxed{\displaystyle
   C_4=\int_0^\infty q_2(w)^2\,dw,\qquad
   C_5=\sqrt{\frac{2}{\pi}}
       \left(2\int_0^\infty q_1(w)^2\,dw\right)^{1/2}
          \min_{0<x\le1}\frac{D(x)}x>0 .}                             \tag{24}
```

Try $`v(x)=(g(x),1-g(x))`$. The only nonzero row of Q is the second, equal to $`q_2(w)(1,-1)`$ by integration by parts. Thus the first coordinate of d is D. To prove optimality and the strict sign in (24), put $`a=e^{-w/2}`$, $`\tau^2=1-a^2`$ and $`h=T_w f_2`$. For $`x>0`$,

```math
       \frac{h(x)}{ax}=
           \Pr\{|(ax,0,0)+\tau N_3|>1\},\qquad N_3\sim N(0,I_3).
                                                                    \tag{25}
```

Indeed integrating a shifted normal density on a sphere of radius y gives radial density $`y[\varphi_\tau(y-ax)-\varphi_\tau(y+ax)]/(ax)`$, where $`\varphi_\tau`$ is the one-dimensional normal density of standard deviation $`\tau`$. Integrating for $`y>1`$ gives (25). The derivative of its right-hand side in x is strictly positive on $`x>0`$: condition on the last two coordinates and differentiate the probability of missing a centered interval. Hence for $`0<x\le1`$, $`h'(x)-xh(x)>0`$, since the term from the derivative of the ratio is strictly positive and the remaining term has sign $`1-x^2`$. At zero the derivative of h is positive as well. By symmetry and the integrable bounds [D, (9)], D is continuous and strictly positive on the closed interval $`[-1,1]`$.

It follows that our v is minimizing by the first variation, giving the displayed $`C_4`$. The set $`\mathcal D`$ on the first axis is the centered interval of radius $`\min_{0<x\le1}D(x)/x`$, because only the first coordinate on the inner region is available for substitutions. Here (5) tests almost every x, but continuity includes the one-sided endpoints in this minimum. The only nonzero row of R is the first, $`q_1(w)(1,-1)`$, proving the formula for $`C_5`$.

**Realization.** We give the details so there is no hidden change of rank, or extra choice of input laws at the crossing. Start with $`p_*=(4,3,2,1)/10`$, and let C and V be the mean and variance of $`\log(4p_i)`$ at $`p_*`$, under that probability vector. Hold C and V fixed. For p varying near $`p_*`$ put $`U_i=(\log(4p_i)-C)/\sqrt V`$. The first three moments of U under p are local real analytic coordinates: before centering and scaling, the derivatives of normalization and three moments are evaluations at the four distinct values $`s_i=\log(4p_i)`$ of $`s^j+j s^{j-1}`$, $`0\le j\le3`$, with the derivative term zero at $`j=0`$. This is an invertible triangular modification of a Vandermonde matrix. Take $`b_-=\sqrt V E_{p_*}U^3/6`$, and $`b_+=b_-+G`$ for a fixed sufficiently small $`G>0`$.

Inputs are a type $`t=1,2,3`$ as in (23) and a shift modulo four. An output is a uniform index $`j=1,2,3`$ and a position modulo four. Write $`A(j)\in\mathbb R^2`$ for the values of any two centered orthonormal functions on the uniform three points. For the pair $`(b,u)`$ of type t, choose the four-letter law $`p_{t,j}`$ near $`p_*`$ having

```math
      E U=\lambda u\cdot A(j),\qquad E U^2=1,\qquad
                                      E U^3=6b/\sqrt V .              \tag{26}
```

Conditional on j use this law translated by the input shift, plus one extra position when $`(t,j)=(2,2)`$ or $`(3,3)`$. These rows are strictly positive and real analytic for all small real $`\lambda`$. Uniform shifts in each type yield the uniform output Q on twelve letters. Under each row the information $`\log(W_x(y)/Q(y))`$ has mean C and variance V by (26); at input law S the mutual information is $`C-D(SW\Vert Q)`$. Hence capacity is C with all inputs available, and a column has distinct positive entries.

At $`\lambda=G=0`$, on a nonconstant Fourier mode of the four positions with character $`\zeta\ne1`$ at one, the three types yield the matrix

```math
            \begin{pmatrix}1&1&1\\1&\zeta&1\\1&1&\zeta\end{pmatrix}
```

up to a common nonzero Fourier coefficient of $`p_*`$ and the choice of conjugation. Its determinant is $`(\zeta-1)^2`$. The constant mode contributes one dimension, so the rank is ten. It stays ten: the lower bound persists for small G and $`|\lambda|`$, and both centered functions of j have zero mean in every row. They therefore form the full required orthonormal basis for the coding input [D, §1]. Each row has pair $`(b,\lambda u)`$ by (26), and mixtures of uniform shifts give the entire scaled triangle already using capacity-achieving laws. Thus (8) applies. Since $`C_5`$ is strictly positive, evenness in $`\lambda`$ excludes a two-sided Taylor expansion through degree five. This proves Theorem 2.
