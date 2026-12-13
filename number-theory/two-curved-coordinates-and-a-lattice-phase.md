# Two curved coordinates and a lattice phase
## A power saving for the off-diagonal of a twisted divisor sum

> **导读。** 两个任意的离散权和两个几乎能看清格点的函数，能否合起来模拟一枚相位？这里把问题局部化到小方格。若能模拟，在许多方格上各函数都必须有一根很重的傅里叶谱线。相邻方格不能随意更换这根线：最后两列方格会要求同一个函数同时落在两条不同的代数曲线上。从整数格来的额外频率在此不能省掉。下面给出具体的幂节省判据，不假设谱线预先稀疏，也不要求离散权光滑。研究稿，未经外部同行评议。

### 1. A discrete estimate

Put $e(t)=\exp(2\pi i t)$. We use sequences with $N\to\infty$. A bound called **small-scale** in this proof means at most $N^{o(1)}$ in absolute value, not necessarily tending to zero. We write $O_*(1)$ for it. A quantity is **regular** if it and its reciprocal are $O_*(1)$; we write $\asymp_*1$. A **saving** means a bound $O(N^{-\kappa})$ for some fixed $\kappa>0$. Failure of a saving allows passage to a subsequence on which the absolute value is at least $N^{-o(1)}$. The constants for different derivatives in an $O_*(1)$ hypothesis need not be the same.

Take $M\asymp_*N$, $Z\asymp_* N^2$; both positive. At the two integral indices $m,n$ put
$$
 z=m/M,\quad w=n/M,\qquad x=\xi z^{-1/2},\quad y=\zeta w^{-1/2},
 \qquad \xi,\zeta\asymp_*1.
$$
The two real scales may have either sign. Write
$$
       u=a x^2+xy,\qquad v=b y^2-xy, \qquad
       \Phi=A x^2+B y^2+Kxy.                                      \tag{1}
$$
All coefficients are real and $O_*(1)$, with $K$ regular. Assume $b$ regular; $a$ may be zero. We impose **no separation** of $ab$ from $-1$. One can always interchange the indices, negating the two new arguments if necessary, so it suffices that at least one of $a,b$ be regular.

Let $W$ be smooth and supported on $1/4<z,w<4$, with all fixed derivatives $O_*(1)$. Suppose $|u|,|v|\ge N^{-o(1)}$ on its support. Let $G_1,G_2$ be smooth on $\mathbb R$ with
$$
          \|G_i^{(j)}\|_{L^2(\mathbb R)}\le N^{j+o(1)}
                     \qquad(0\le j\le 6).                          \tag{2}
$$
The superscript here denotes an ordinary derivative. A smooth Fourier transform evaluated at frequency $N^{1+o(1)}u$, multiplied by the square root of the absolute frequency scale, is the example to bear in mind.

**Theorem.** For arbitrary complex coefficients $c_m,d_n=O_*(1)$, there is a saving in
$$
       \frac1{M^2}\sum_{m,n} c_m d_n W(z,w)\,
                 G_1(u)G_2(v)e(Z\Phi).                             \tag{3}
$$

This sequence formulation also gives a fixed open range of exponents about the ones displayed. More precisely, if for each positive integer $j$ one had arbitrarily large counterexamples to a saving $N^{-1/j}$ with all the subpower factors bounded by $N^{1/j}$ (enforcing the derivative bounds for W up to order $j$), diagonal selection would contradict the theorem. There is no assertion here of a good numerical exponent.

We give the local arithmetic obstruction first.

### 2. Two incompatible algebraic curves

Over any ordered field of characteristic zero take $bC\ne0$ and any $a,R$. Suppose two distinct nonzero values $u_1,u_2$ have ratio outside $\{1,-1,2,1/2\}$. For each $u_i$ fix a value $P_i$. It is impossible for infinitely many distinct nonzero $v$ to have a common choice $Q=Q(v)$ such that, for **both** $i$, one can choose $x,y$ with
$$
 \begin{gathered}
       xy(2by-x)\ne0,\qquad a x^2+xy=u_i,\qquad b y^2-xy=v,\\
           xP_i+(2by-x)Q=Cx^3+R/y^3 .                             \tag{4}
 \end{gathered}
$$
In particular $R$ need not be zero.

To verify this write $u=u_i$, $s=xy/u,\ t=v/u$. Then
$$
          (1+ab)s^2+(t-1)s-t=0.
$$
If $a\ne0$, division by x gives
$$
 Q=\frac{s}{s+2t}\left(\frac{C u(1-s)}a-P_i\right)
                  +\frac{R b}{u^2(s+2t)(s+t)} .                    \tag{5}
$$
For $ab\notin\{0,-1\}$ the discriminant, up to a square, is
$(u+v)^2+4abuv$. It has two distinct roots in the algebraic closure. The two discriminants for $u_1,u_2$ represent independent square classes in the rational function field in v: otherwise their pairs of roots would agree, which would force $u_1^2=u_2^2$.

Moreover (5) is not fixed by the quadratic involution. To see this parametrize the curve by $t=s((1+ab)s-1)/(1-s)$. If $R\ne0$, at $s=0$ the second term has a pole of order three whereas the other branch $s=1/(1+ab)$ above $t=0$ is finite. If $R=0$, as $s\to\infty$ the first term has a pole (also when $1+2ab=0$), whereas the other branch at $s=1$ is finite. These are statements about rational functions. Hence no branch of one Q equals any branch of the other: the two quadratic extensions intersect just in the ground rational function field. The product of the four differences of the branches is a nonzero rational function; outside finitely many exceptional arguments, a common value would force it to vanish.

If $ab=-1$ the equation for s is linear, $s=t/(t-1)$, and $x^2=u^2/(a(u-v))$. In (5) the first term has an unavoidable pole at $v=u$, while the other term does not. The possible other finite poles are at $0,u/2$. The restriction on ratios therefore suffices. Finally, if $a=0$, then $xy=u$ and
$$
            Q=\left(\frac{b(Cu^2+R/u)}{u+v}-P_i\right)/(1+2v/u).
$$
At least one of the two arguments has $Cu_i^3+R\ne0$. The resulting pole at $-u_i$ is not shared. This proves the obstruction.

### 3. Controlling concentration

Suppose (3) has no saving and pass to a subsequence where its modulus is at least $N^{-o(1)}$. We first justify two reductions:
* On the support of W we may require the absolute Jacobian of $(u,v)$ in $(z,w)$, as well as $|u_w|,|v_w|$, to be at least $N^{-o(1)}$.
* We may replace (2) by the pointwise bounds
$$
                  |G_i^{(j)}|\le N^{j+o(1)}\quad(0\le j\le4).
                                                                    \tag{6}
$$
Only a loss by a small-scale factor in the lower bound is allowed.

Here are details, including the sampling at the lattice. For each G form the nonnegative envelope
$$
 E(t)^2=N\int_{\mathbb R}\frac{\sum_{j=0}^6 N^{-2j}|G^{(j)}(s)|^2}
                                      {(1+N^2(s-t)^2)^2}\,ds .
$$
We have $\int E^2=O_*(1)$. The fundamental theorem of calculus on a length $1/N$ interval and Cauchy give $|G^{(j)}(t)|\ll N^j E(t)$ for $j\le5$. Also $|(E^2)^{(j)}|\ll_j N^j E^2$, and the envelope at arguments differing by $r/N$ is comparable up to a factor $O((1+|r|)^2)$. Thus an average on lattice points of absolute products, or of squares in one coordinate, may be bounded by the corresponding integral of envelopes times $O_*(1)$ on a set enlarged by one cell. Indeed within a cell of side $1/M$ the arguments move by at most $N^{-1+o(1)}$. The same bound holds with an envelope in place of a G. Cell enlargements preserve subpower lower cutoffs up to constant factors.

Put $t=y/x$. In coordinates $x,t$ both arguments are $x^2$ times a function of t. On the relevant set each derivative in x with t fixed has regular size. On a t-set of length h, the integral of either envelope squared is therefore $O_*(h)$ by a one-variable substitution, with the same estimate on the lattice up to adding $N^{-1+o(1)}$ to h for a bounded number of intervals. Now
$$
    \frac{\partial(u,v)}{\partial(x,y)}
          =2x^2(2ab t-a+b t^2),\qquad u_y=x,\qquad v_y=x(2bt-1).
$$
The leading coefficients in these last t-polynomials are regular. The set where either nonconstant polynomial has modulus below $\delta$ has length $O_*(\sqrt\delta)$ for $\delta<1$, by factoring over $\mathbb C$. By Cauchy we can remove it, and a comparable transition, at this cost times a small-scale factor. Choose $\delta$ a sufficiently small **regular** number to retain the lower bound, using smooth cutoffs with derivatives $O_*(1)$. This choice is possible since the costs just displayed involve only already fixed small-scale factors. It proves the first reduction.

On this smaller set the map to $u,v$ has bounded multiplicity: the quadratic equation in §2 gives at most two choices of $xy$, and the nonzero arguments and $b\ne0$ give at most two sign choices for each. The degenerate linear equation when $ab=-1$ is never identically zero. Change variables using the Jacobian bound. By the envelope estimate and the one-cell comparison, the cost of restricting to $E_i\le T$ for both slots is $O_*(1)/T$; indeed on $E_i>T$ use $\int E_i 1_{E_i>T}\le \int E_i^2/T$ and Cauchy for the other envelope on its bounded (up to $O_*(1)$) range. In the cell comparison the threshold may decrease by an already fixed small-scale factor. Take T sufficiently large but $O_*(1)$, and multiply each G by a smooth cutoff in $E_i^2/T^2$ equal to one through 1 and zero beyond 4. This proves (6) with the required lower bound.

### 4. A short shift and local Fourier tests

Cauchy in n removes $d_n$. Use a shift in m of length J, an integer that can be as large as desired subject to $J=O_*(1)$. More explicitly, average the inner m sum over translates by $1,\ldots,J$, extending by zero, and use Cauchy in the untranslated index before expanding the square. The diagonal is $O_*(1)/J$, with factors independent of J. Taking J large enough, there is a nonzero $|h|\le J$ such that the normalized sum of the product of the row at $m+h$ with the conjugate row at m, now with the single arbitrary coefficient $c_{m+h}\overline{c_m}$, has modulus at least $N^{-o(1)}$. In this sum both z and w remain on the original lattice.

Write $x_+=\xi(z+h/M)^{-1/2}$. The new phase can be written
$$
  Z\{\Phi(x_+,y)-\Phi(x,y)\}
       =M\varphi(x,y)+O_*(1),\qquad
    \varphi(x,y)=C x^3y,\qquad C=-\frac{Z K h}{2M^2\xi^2},           \tag{7}
$$
after putting the pure x term into the arbitrary coefficient. Here and below an $O_*(1)$ **smooth phase remainder** is placed inside the exponential as part of the smooth weight: all its fixed derivatives are $O_*(1)$, by Taylor's formula. In particular $C$ is regular. The two G-products are now
$$
 G_1(u+\lambda(z,w)/N)\overline{G_1(u)},\qquad
 G_2(v+\mu(z,w)/N)\overline{G_2(v)},                                 \tag{8}
$$
with $\lambda,\mu$ and fixed derivatives $O_*(1)$. All the lower bounds on the original support from §3 still apply.

Tile in $z,w$ with a smooth partition of unity of mesh $r=N^{-3/5}$, using translates of a fixed compactly supported bump in each direction (normalize the sum of translates to one). Write
$$
         M_0=Mr=N^{2/5+o(1)} .
$$
On each tile meeting the support use coordinates $s=(z-z_*)/r,\ t=(w-w_*)/r$ about its center; they run over translates of $M_0^{-1}\mathbb Z$ in fixed bounded intervals. Replace the smooth weight by its central value, except for the partition bumps. Replace $u,v,\varphi$ by their linearizations in $z,w$ about that center, and freeze both shifts in (8). The error per normalized tile (divide by $M_0^2$) is $O_*(r+Nr^2)$, a saving by (6). The centers inherit the subpower lower bounds.

There are at least $r^{-2}N^{-o(1)}$ tiles with normalized sum of modulus $\ge N^{-o(1)}$: sum absolute contributions and use the pointwise upper bounds. For a tile round the central values of $u,v$ to the nearest points $u_i,v_j$ of $r\mathbb Z$. These indices form a bipartite graph with $O_*(1)/r$ possible vertices on either side. It has at least $r^{-2}N^{-o(1)}$ **distinct edges**. To see the multiplicity bound, divide the original domain into $O_*(1)$ small squares so that in each meeting the centers the derivative matrix stays within half the least singular value at one such center. This is possible by the Jacobian lower bound and the derivative bounds. On each such square distances are contracted by at most a small-scale factor, by integration relative to the reference matrix. Thus only $O_*(1)$ original centers can round to a given pair.

For each of these edges keep one good tile. We prove the following assertion, with x and y evaluated at the tile center.

**Local test.** There are lists of $O_*(1)$ numbers $P_i$ at each first index, and $O_*(1)$ numbers $Q_j$ at each second index. All the numbers are $O_*(1)$. For each edge, some entries from its two lists and an integer $d=O_*(1)$ satisfy
$$
           x P_i+(2by-x) Q_j=C x^3+\frac{2d\zeta^2}{y^3}
                                         +O(N^{-2/5+o(1)}).       \tag{9}
$$

To prove this, in (8) permit rounding the two frozen shifts to a mesh of size $N^{-o(1)}$ sufficiently fine to retain half the good-tile lower bound. This uses (6), so there are only $O_*(1)$ choices in total. For each possible first shift and each $u_i$, expand the first product as a Fourier series in $(u-u_i)/r$, multiplying first by a smooth cutoff supported on $[-D/2,D/2]$ equal to one on $[-D/3,D/3]$, for a common sufficiently large $D=O_*(1)$. This accommodates every linearized tile. Use period D and write coefficients $A_k$. Do likewise for the second argument with coefficients $B_l$. The coefficients depend on the **rounded argument and the shift**, not on the center of the tile in the other coordinate. Parseval and (6) give
$$
 \sum_k (1+|k|/M_0)^6 |A_k|^2+
 \sum_l (1+|l|/M_0)^6 |B_l|^2=O_*(1).                              \tag{10}
$$
For example the third derivative with respect to $(u-u_i)/r$ has size $O_*((Nr)^3)$, and all period factors are small-scale.

The localized sum, up to a bounded by $O_*(1)$ multiplier and unit phases on its terms, is a sum of
$$
       A_k B_l\,\mathcal X(\theta_{kl})\mathcal Y(\tau_{kl}),
\quad
  (\theta_{kl},\tau_{kl})
       = M_0\nabla\varphi + (k/D)\nabla u+(l/D)\nabla v.             \tag{11}
$$
Gradients here are in $z,w$ at the tile center. The functions $\mathcal X,\mathcal Y$ are the normalized sums at those frequencies over s and t respectively, with their partition bumps; only the first has the arbitrary coefficient. For example
$\mathcal X(\theta)= M_0^{-1}\sum_s \chi(s)c'_{m(s)}e(\theta s)$.
Consequently
$$
 \begin{split}
   |\mathcal Y(\tau)|&\ll_j (1+\operatorname{dist}(\tau,M_0\mathbb Z))^{-j},\\
  \int_0^{M_0} (|\mathcal X|^2+|\mathcal X'|^2)\,d\theta&=O_*(1).
 \end{split}
$$
The first bound uses repeated finite differences of the fixed bump. The second uses orthogonality; the squared moduli are periodic even though the grids are shifted.

Here is the large-coefficient inference from (11). Use dyadic ranges for
$$
        T=1+\max(|k|,|l|)/M_0,\qquad
        J'=1+\operatorname{dist}(\tau_{kl},M_0\mathbb Z).
$$
At fixed k there are $O_*(TJ')$ possible l in such a range, and conversely, since both second partial derivatives $u_w,v_w$ (derivatives in the second coordinate) are bounded away from zero up to small-scale factors. Thus (10), Cauchy and the first bound above with $j=4$ bound the range by $O_*(T^{-2}(J')^{-3})$, using the larger frequency for the factor $T^{-3}$. It suffices to consider $T,J'=O_*(1)$, by cutting these summable tails at sufficiently large small-scale parameters. In this range any unit band of $\theta_{kl}$ modulo $M_0$ has $O_*(1)$ pairs, by invertibility of the two gradients with inverse of size $O_*(1)$, allowing $O_*(1)$ lifts in both coordinates. Hence on these pairs
$$
                    \sum_{k,l}|\mathcal X(\theta_{kl})|^2=O_*(1),
$$
by bounding local suprema by the integrals of the square and the squared derivative. Terms on which $|A_k|\le\alpha$ therefore cost $O_*(\alpha)$ by Cauchy, (10), and the multiplicity at fixed l. Likewise for small $|B_l|$. There must be a pair with both coefficients at least $N^{-o(1)}$ in modulus. All the thresholds here can be chosen uniformly on the good tiles by using the common lower bound.

List $P_i=-k/(D M_0)$ for such large first coefficients over all rounded shifts and similarly $Q_j=-l/(D M_0)$. By (10) the lists have the asserted size. Now $\tau_{kl}=d' M_0+O_*(1)$. Divide by $M_0$ and then by $y_w=-y^3/(2\zeta^2)$; this is (9) (with the signed integer $d=d'$). In particular the extra term in (9) is necessary: on the lattice there is no reason for $d$ to vanish.

### 5. From approximate incidences to exact ones

Pigeonhole the integer d and both list **positions**, retaining at least $r^{-2}N^{-o(1)}$ edges. We now have fixed $P_i,Q_j$ at the respective vertices of a subgraph and the same $R=2d\zeta^2$ on every edge. At each edge (4) holds to errors admitting a saving, since $u_i,v_j$ differ from the actual arguments by $O(r)$, and (9) holds. All quantities are $O_*(1)$.

There are two first indices with regular values of
$$
   |u_1-u_2|,\quad |u_1+u_2|,\quad |2u_1-u_2|,\quad |u_1-2u_2|
$$
(using subscripts 1 and 2 for the selected indices), and at least $r^{-1} N^{-o(1)}$ common neighbors. Indeed, the number of ordered pairs with a marked common neighbor is at least $r^{-3}N^{-o(1)}$ by Cauchy on second degrees. Pairs within $\delta$ of one of the forbidden relations account for $O_*((\delta+r)r^{-3})$ such choices by the lattice spacing. Take $\delta$ sufficiently small and regular, and average. From the common neighbors take $\lfloor\log N\rfloor$ values of v with all mutual distances at least $N^{-o(1)}$, for example by taking equally spaced ranks in their ordered list.

We include the elementary passage to a field to avoid needing explicit exponents in an algebraic separation bound. Take the countable family of real sequences consisting of the coefficients, the two first values with their labels, and the successive chosen second values with their labels and witnessing coordinates on both edges (arbitrary initial values when an index has not appeared yet). For every polynomial in these quantities over $\mathbb Q$, pass by diagonal selection to a common subsequence where its sign is eventually fixed and the logarithm of its modulus divided by $\log N$ has a limit in $[-\infty,0]$, using $-\infty$ at zero. Every such evaluation then either admits a saving or has regular modulus. The evaluations admitting a saving form a prime ideal in the ring of evaluated polynomials: sums and bounded-by-$O_*(1)$ products preserve savings, and a product of regular moduli is regular. The quotient embeds in its field of fractions, ordered by eventual sign on nonzero classes. Indeed adding a saving to a regular value does not change its eventual sign.

In this field the approximations become equalities, every stipulated regular nonzero quantity remains nonzero, the two first arguments avoid the forbidden ratios, and the second arguments are infinitely many distinct nonzero elements. In particular $2by-x$ survives because of the lower bound on $v_w$. This is impossible by §2. The contradiction proves the theorem. $\square$

### 6. The shape of the phase covered here

For instance let $D_1,D_2\ge0$ and $c\ne0$ with $D_1,D_2,c=O_*(1)$ and $1/c=O_*(1)$. Completing the square in t in the expression
$$
         -D_1 x^2+D_2 y^2-c t^2-2(x-y)t
$$
gives the phase $-D_1x^2+D_2y^2+(x-y)^2/c$. At $t=-(x-y)/c$ the two arguments $D_1x^2+x t,\ D_2y^2+y t$ become $u/c,v/c$ with $a=cD_1-1,\ b=cD_2+1$. At least one of $|a|,|b|$ is at least one. Restricting to smooth pieces where both arguments are bounded away from zero up to small-scale factors, (3) gives a saving, absorbing the dilations into the functions. This includes $D_1=D_2=0$: that is the rational case $ab=-1$ in §2. The same application works for two nonpositive $D_i$. The lower bound on the arguments cannot simply be dropped from the concentration step of this proof.
