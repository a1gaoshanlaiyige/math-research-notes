# An exact plateau from one commutator

**中文导读。** 取 $n$ 为素数幂，用 $1+n$ 让阶 $n$ 的循环群作用于阶 $n^2$ 的循环群。在等边张量价格的最后一段，全部最优换基问题只剩两个正实数和一个不等式。$n\ge16$ 时不等式不影响答案；较小时，一小部分质量必须从普通乘法转移到交换子。关键是任何换基后都能保住这些三元组，且只用第一次交换产生的项就能付足所需质量。本文给出平台的精确高度和起点，含二进制；末节给出只用整数运算的可复核证书。

*Internal research note. The price is equilateral and fixed-star, as in [C: Commutation and the last plateau of a group tensor](commutation-and-the-plateau.md). No priority claim.*

## 1. A constrained minimum

Let $n=p^a\ge2$, $p$ prime, $m=n^2$, $c=n-1$. Take
$$
 G=C_m\rtimes C_n,\qquad yxy^{-1}=x^h,\qquad v_p(h-1)=a
$$
where $x,y$ generate the two factors, respectively, and $1\le h<m$. The action is well-defined since $h^n\equiv1\bmod m$.

Use the price $\Phi_p(G;\lambda)$ in [C, (1)] of the tensor with entries $1_{xyz=1}$ in the group bases, with $|p|_p=1/p$ and natural logarithms. For $s\ge2$ put
$$
 Z_s(w)=\sum_{i=0}^{s-1}e^{-iw},\qquad
 F_s(w)=\frac{(s-1)w+3\log Z_s(w)}2,\qquad
 \omega_s=\arg\min_w F_s(w).
$$
Here $i$ in the sum is an integer index. For comparison with the direct product, the unconstrained minimum is $F_m(\omega_m)+F_n(\omega_n)$.

**Theorem.** Write
$$
 (u_0,v_0)=\arg\min_{v\le cu}\{F_m(u)+F_n(v)\},\qquad
 B=F_m(u_0)+F_n(v_0).
$$
Then for every $\lambda>0$,
$$
 \boxed{\displaystyle \Phi_p(G;\lambda)\ge B,\qquad
 \Phi_p(G;\lambda)=B\ \Longleftrightarrow\
 \lambda\ge\lambda_0=\frac{(m-m/p)u_0}{2\log p}.}             \tag{1}
$$
In particular $\lambda_0<1$. For $n\ge16$ the minimum is unconstrained. For $n<16$ it is strictly above the unconstrained value and occurs at $v_0=cu_0$.

Indeed the functions are strictly convex and coercive. By [C, Theorem 2 and §6], $c\omega_m\ge\omega_n$ exactly for $n\ge16$. In that range (1) follows at once from [C, Theorem 1], since $(n-n/p)\omega_n\le(m-m/p)\omega_m$. Otherwise the minimizer satisfies
$$
   \omega_m<t:=u_0<\omega_n/c,\qquad v_0=ct,                 \tag{2}
$$
by the signs of the derivative along the boundary. Also [C, §6] gives $s\omega_s<2.15$ and $4\omega_4<2$ (use (9) there). In the unconstrained regime $(m-m/p)u_0<2.15(1-1/p)<2\log p$. In (2) the same numerator is below $2.15\,n(1-1/p)/(n-1)$, sufficient for $p$ odd and for $p=2,\ n\ge8$. At $n=4$ replace $2.15$ by $2$; at $n=2$ use $t<\omega_2=\log2$.

For the global excess $E_\lambda$, the difference from the direct product is just the difference at $p$, by [C, (3)]. At $\lambda\ge1$ this is $B-F_m(\omega_m)-F_n(\omega_n)$.

## 2. Two types of surviving triples

Assume $n<16$. Use the rectangle
$$
 I=\{0,\ldots,m-1\}\times\{0,\ldots,n-1\},\quad
 W(i,j)=i+cj,\quad W_*=(m-1)+c(n-1),\quad Z=Z_m(t)Z_n(ct).
$$
The probability vector $\pi(i,j)=e^{-tW(i,j)}/Z$ satisfies
$$
 3\,\mathbb E_\pi W=W_*,\qquad \tfrac32 h(\pi)=B,           \tag{3}
$$
where $h(\pi)$ denotes entropy, by stationarity along (2). Use two families of **unordered** triples of points of $I$, allowing repetitions:
$$
\begin{array}{c|c|l}
 &\text{sum of the three points}&\text{extra condition}\\ \hline
 E_0&(m-1,n-1)&\text{none}\\
 E_1&(m-n,n)&i y-j x\ne0\bmod p\ \text{for two points }(i,j),(x,y).
\end{array}                                                     \tag{4}
$$
In $E_1$ the determinant condition is independent of the pair up to sign, since both coordinate sums are divisible by $p$. The total $W$ in either family is $W_*$.

We recall the basis convention from [C, §§2–3]. At a minimum, which may be taken over a larger valued field, one common matrix can be used on the three legs by cyclic symmetry and uniqueness up to rescaling. Write $\tau$ for the coefficient of the identity in the group algebra. Before diagonal expansions, the rows form an integral basis with integral inverse. Using $X=x-1,\ Y=y-1$ for the generators and $M_{ij}=X^iY^j$, order monomials by
$$
 D(i,j)=i+\beta j,\qquad \beta=\sqrt2/2.
$$
Eliminate in decreasing order of expansion, taking the first residual monomial as pivot and normalizing. These changes preserve the norm after expansion. The resulting rows $U_{ij}$ reduce to $M_{ij}$ plus terms of strictly higher $D$.

**Lemma 1.** For each triple in (4), some ordering $a,b,d$ gives a unit $\tau(U_aU_bU_d)$.

**Proof.** In the residue algebra $X^m=Y^n=0$. The rewriting rule [C, (6)] takes the form
$$
 YX=XY+\kappa X^n+\text{terms of higher }D\text{ than }n,\qquad
 \kappa=(h-1)/n\bmod p\ne0 .
$$
Each correction raises degree by at least $c-\beta>0$. This proves the assertion for $E_0$: only the uncorrected term survives in the product, and $\tau(M_{m-1,n-1})=\pm1$.

For two monomials indexed by $a=(i,j), b=(x,y)$, their commutator has no uncorrected part. At degree $D(a)+D(b)+c-\beta$ it has exactly the term
$$
       \kappa(jx-iy) X^{i+x+c}Y^{j+y-1}.                        \tag{5}
$$
Indeed choose one crossing to correct and use the uncorrected rule everywhere else; there are $jx$ choices in the forward product and $iy$ in the reverse. Collect powers after ordering; out-of-range terms vanish. A zero coefficient means the term is absent. Replacing either input by a strictly higher monomial puts the commutator strictly above the displayed degree. For $E_1$ the remaining point $d$ complements the exponents in (5) to $(m-1,n-1)$. Thus $\tau([U_a,U_b]U_d)$ is a unit, as required. $\square$

## 3. From a marginal to the exact scale

For a triple $e$, let $A_e$ be the sum of the three coordinate vectors in $\mathbb R^I$, counting multiplicities.

**Lemma 2.** There are nonnegative real numbers $z_e$ on (4) such that
$$
                     \sum_e z_e A_e=3\pi .                      \tag{6}
$$
In particular $\sum z_e=1$. The proof is in §§4–5.

Write $u_a=\lambda\log|d_a|_p$ for the row expansions in Lemma 1. By (6), the scaled log tensor norm is at least $3\sum_a\pi_a u_a$: use the ordering of each triple from the lemma, noting that the weights are the same on the three legs. Each inverse Smith penalty is at least $h(\pi)/2-\sum_a\pi_a u_a$ by the entropy inequality. This proves the lower bound by (3).

If equality holds, equality in entropy forces, after common rescaling, $u_a=tW(a)/2$. The norm bound is now $\exp(tW_*/(2\lambda))$. We spell out the scale argument of [C, §4] in this setting. The lattice spanned by the expanded rows contains the standard lattice, and the determinant of its $\tau(AB)$ pairing has absolute value $\exp(|G|tW_*/(2\lambda))$ by reflection of the rectangle. Pairing with $1$ in the third slot gives the entry bound $\exp(tW_*/(2\lambda))$, so division by a scalar of that modulus makes the pairing perfect. The triple bound forces the lattice to be closed under multiplication.

Take $\rho$ of valuation $1/(m-m/p)$. In the test lattice on powers of $X/\rho,Y/\rho$ from [C, (8)] the reduction of $X/\rho$ is not nilpotent. The pivot row $U_{10}$ has on reduction no constant term or linear $Y$ term, since $\beta<1$. If its constant coefficient has valuation below $v_p(\rho)$, augmentation of powers bounds $|d_{10}|_p$ by $|\rho|_p^{-1}$. Otherwise $U_{10}/\rho$ belongs to the test lattice and reduces there to $X/\rho$ plus a scalar, still not nilpotent (use augmentation for a nonzero scalar). Its powers therefore all have test norm one. As the powers of $d_{10}U_{10}$ stay bounded, again $|d_{10}|_p\le|\rho|_p^{-1}$. This gives $\lambda\ge\lambda_0$.

Conversely use the ordered monomials with expansion sizes $\exp(tW(a)/(2\lambda))$, by limits if needed. The proof in [C, §5] applies: $2\lambda\log p$ covers both $(m-m/p)t$ and $(n-n/p)ct$, and commutation has zero first weight gap since $c=n-1$. Thus all triple coefficients after expansion are bounded by $\exp(tW_*/(2\lambda))$. The three penalties sum to $3\log Z/2$. This gives (1), subject only to Lemma 2.

## 4. An exact repair of a proposed marginal

Write $r=e^{-t}$. At $n=2$ label $(i,j)$ by $2i+j$. On the six triples
$$
    007,\quad016,\quad025,\quad034,\quad123,\quad124
$$
use respectively $3/Z$ times the weights
$$
   r^4,\quad r^3,\quad r^3,\quad r^2-b,\quad b,\quad b,
   \qquad b=(r-r^3)/2 .
$$
All are nonnegative since $1/2<r<1$. This gives (6) on positions $1$ through $7$. At position zero the remaining identity is $2r^4+2r^3+r^2-b=1$, which is precisely (3) after expansion.

Here is the repair criterion used for the other eight prime powers. Work in mass $D_0>0$. Suppose proposed weights on all triples sum to $D_0$, every weight is at least $P$, and the residual
$$
       b=3D_0\pi-\sum_e z_e A_e
       \quad\text{satisfies}\quad
       \|b\|_1\le E,\qquad 2(m+n)(1+6n)E<P.                       \tag{7}
$$
We claim they can be corrected exactly and divided by $D_0$ to give (6).

The residual has zero total and zero $W$ moment. Add $\alpha=\sum_{ij}j b_{ij}$ to one weight of type $E_1$, subtracting it from one of type $E_0$. By (4) the new residual $b'$ has both coordinate moments zero. Also $|\alpha|\le nE$ and $\|b'\|_1\le(1+6n)E$.

Write $\delta_v$ for a unit coordinate vector at $v$. For each step $v\to v+e_i$ of the rectangle in a positive coordinate direction,
$$
  \delta_{v+e_i}-\delta_v-\delta_{e_i}+\delta_0
$$
is the difference of two type-$E_0$ columns, using the common third point $(m-1,n-1)-v-e_i$. Telescope along shortest positive paths from the origin to each point, weighted by the entries of $b'$. The extra terms sum to zero by the two moments and the total. Thus $b'$ is corrected at $\ell^1$ cost at most $2(m+n-2)(1+6n)E$ in triple weights. Including the first two changes the cost is below $P$, so positivity is preserved.

## 5. Reproducible integer certificate

The following Python 3 certificate uses no packages. The zero of $\sum_{a\in I}(3W(a)-W_*)r^{W(a)}$ is bracketed by bisection on $[1/2,1]$, since the mean increases strictly in $r$ and (2) gives $t<\log2$. More explicitly $\omega_n<2.15/n$ for $n\ge3$, hence $t<2.15/(n(n-1))$. The arrays L,U enclose $D r^j$, and a,b enclose the exact target $3D\pi$ entrywise.

In each iteration the proposed **rational** masses on the two families are $D-R,R$, distributed in proportion to the products of three positive integers. The rule for updating the integers is only a search heuristic. The proof is the final check: floor bounds every rational weight from below; mrg uses their individual floors, so err bounds the residual norm by allowing three units per column in addition to the interval errors. This is (7) with $D_0=D$. No assertion of numerical convergence is used.

```python
def check(n,p):
    m=n*n
    pts=[(i,j) for i in range(m) for j in range(n)]
    N=len(pts)
    w=[i+(n-1)*j for i,j in pts]
    W=w[-1]
    D=1<<100
    def sign(x):
        A=0
        for j in range(W,-1,-1):
            A=A*x + ((3*j-W)*w.count(j) << (100*(W-j)))
        return A
    lo,hi=D//2,D
    assert sign(lo)<0<sign(hi)
    for _ in range(99):
        u=(lo+hi)//2
        if sign(u)>0: hi=u
        else: lo=u
    assert hi==lo+1
    L=[D]
    U=[D]
    for _ in range(W):
        L.append(L[-1]*lo//D)
        U.append((U[-1]*hi+D-1)//D)
    assert U[-1]-L[-1]<3*W
    low=sum(L[t] for t in w)
    top=sum(U[t] for t in w)
    a=[3*D*L[t]//top for t in w]
    b=[(3*D*U[t]+low-1)//low for t in w]
    R=sum(ai*j for ai,(i,j) in zip(a,pts))-(n-1)*D
    assert 0<R<D
    E=[[],[]]
    for c in (0,1):
        for l,(i,j) in enumerate(pts):
            for u in range(l,N):
                x,y=pts[u]
                z=m-1-c*(n-1)-i-x
                t=n-1+c-j-y
                v=n*z+t
                if 0<=z<m and 0<=t<n and u<=v and (not c or (i*y-j*x)%p):
                    E[c].append((l,u,v))
    x=[D]*N
    for _ in range(241):
        mrg=[0]*N
        floor=D
        for edges,mass in zip(E,(D-R,R)):
            val=[x[i]*x[j]*x[k] for i,j,k in edges]
            s=sum(val)
            floor=min(floor,mass*min(val)//s)
            for z,(i,j,k) in zip(val,edges):
                y=z*mass//s
                mrg[i]+=y
                mrg[j]+=y
                mrg[k]+=y
        err=sum(max(abs(t-l),abs(t-h)) for t,l,h in zip(mrg,a,b))+3*sum(map(len,E))
        if 2*(m+n)*(1+6*n)*err<floor: break
        x=[u*(v+2*t)//(3*v) for u,v,t in zip(x,mrg,a)]
    print(n,p,_,len(E[0]),len(E[1]),floor//err,flush=True)
    assert 2*(m+n)*(1+6*n)*err<floor

for n,p in [(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13)]:
    check(n,p)
```

For comparison, the output columns are $n,p$, zero-based iteration, the two edge counts, and $\lfloor P/E\rfloor$:

```text
3 3 22 50 19 569
4 2 46 235 63 1246
5 5 62 832 536 1879
7 7 99 5767 4401 5415
8 2 111 12544 4060 7876
9 3 130 25010 13356 11565
11 11 162 81374 70375 18421
13 13 191 218167 194184 31957
```

This proves Lemma 2 and completes the theorem.
