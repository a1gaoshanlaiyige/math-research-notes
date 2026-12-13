# A trace congruence for short transfers

> **导读。** 如果特殊纤维的零化理想不含孤立方向，达到较低候选厚度就必须付出很大的秩。证明的关键是把一次停步产生的系数放到整个迹的外面。此时只剩二跳与三跳；两者的计数比例不同，迫使另一条原先可能避开大秩的分支满足一条模素数的同余式。文末保留有孤立方向时的修正项。研究稿，未经同行评议。

## 1. Rank without a multiplicity hypothesis

For a prime $p\ge4096$ put
```math
 W=\lceil\sqrt{12p}\rceil,\qquad D=W-2,\qquad
 \Delta=W^2-12p\le W-4 .
```
As in [R: *Long stationary runs or an exact pair of zero divisors*](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), use the first Frobenius test for smooth commutative formal groups over a finite field of characteristic $p$: all pullbacks and one finite flat transfer with the $D$-th powers of both radicals zero. A transfer is invisible if it imposes no additional condition on tangent maps. For formal Jacobians the transfer is ordinary pushforward on relative $K_0$. Rank means rank of the finite free algebra on a local base component, taking the maximum if necessary.

For a local geometric special algebra $B_0$ let
```math
   \mathfrak b=\operatorname{rad}B_0,\qquad S=\operatorname{ann}_{B_0}\mathfrak b.
```
An isolated direction is a socle vector in $\mathfrak b$ surviving modulo $\mathfrak b^2$. We say there are none if $S\cap\mathfrak b\subseteq\mathfrak b^2$.

**Theorem.** Suppose all local geometric special algebras have no isolated directions. If a transfer is not invisible, some integers $H,a,r$ as in [R, (2)] satisfy
```math
 \begin{gathered}
 W=H+3(a+1),\qquad p=(a+1)H-r,\qquad
 12r=\Delta-(W-6(a+1))^2,\qquad r\ge1,\quad H\ge6r+2,\quad a>2r-2,\\
 \operatorname{rank}\ \ge 1+ H M N,\qquad
 M=\left\lfloor\frac{H-1-\lfloor H/2\rfloor}{2r}\right\rfloor,\qquad
 N=\left\lceil\frac{a-2r+2}{r}\right\rceil .                     \tag{1}
 \end{gathered}
```
In particular bounded $\Delta$ forces rank $\gg_\Delta p^{3/2}$; we do not require infinitely many primes in such a strip. There is no assumed bound on embedding dimension, socle dimension, or number of indecomposable factors.

The large-multiplicity branch of [R] already satisfies (1). The point is to handle the possible failure of that argument, not to suppose the complementary multiplicities are large. In the remaining case the active summand $V$ of [R] has the exact-pair structure there, and its number of tangent generators $k_V=\dim V/V^2$ obeys
```math
             H(k_V-2)+6\equiv0\pmod p,\qquad
             k_V\ge (1-6/H)p/r .                                \tag{2}
```
This gives a stronger rank bound $1+(H-6)p/(2r)$ in that case.

## 2. Repeat a stationary factor before taking the trace

We use [R, §§2–6], together with
* [C: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §2;
* [L: *When the special fibre is level*](two-returns-at-the-level-transfer-bound.md), §2, only the calculation up to (3).

We work over an algebraic closure of the residue field $k$, still written $k$. Use the notation of [R]. Thus $A\to B$ is finite free local with radicals $\mathfrak n,I$, and $\mathfrak b=V\oplus V'$ is a sum of ideals with $V$ active and indecomposable. Write $\hat x\in I$ for the witness, reducing to generic $x\in V$, $d=\max\{i:V^i\ne0\}$. There is a rectangular switch
```math
          X=m_{\hat x}=\mathcal R T,\qquad Y=T\mathcal R,\qquad J=Y_0 .
```
At stopping order $l$, $H=D-l+1\ge d+2$, and $\mathfrak n^uY^v=0$ for $u+v\ge D-1$. In particular $\mathfrak n^{l-1}Y^{H-1}=0$, $\mathfrak n^{l-2}Y^H=0$. The largest length of $J$ is $d$, with $t=H-d\le2r$.

Use the basis in which $Y$ shifts each non-top one place along its chain. A top of a length-$j$ chain jumps to position $u$ of a length-$i$ chain via
```math
     q_{ij,u}\in\operatorname{Mat}(\mathfrak n),\quad
       0\le u<\min(i,j),\quad q_{ij}=q_{ij,0}.
```
Position 0 is the bottom. Write
```math
 Z_{ij}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ j},
 \qquad U_j=-\sum_{i<H-j}q_{ji}Z_{ij}.
```
Each $U_j$ has entries in $\mathfrak n^3$. For $j\ge2$, $i=H-j$, [R, (7)] gives
```math
       mU_j=mZ_{ji}Z_{ij}=m q_{ji} Z_{ij}
                    \quad (m\in\mathfrak n^{l-3}).                \tag{3}
```
The right sides lie in $\operatorname{soc}A$; we omit absent blocks.

Denote the spaces in [R, (1)] by $C_j$, with dimensions $h_j$, and put $Q=\operatorname{End}_{B_0}(V)$. For arbitrary $k$-linear $\lambda:A\to k$, each
```math
                  A_j(m,\lambda)=\lambda(mU_j),\qquad j\ge2
```
factors through the quotient of the length-$j$ multiplicity space onto $C_j$. On $C_j$ the same element of $Q$ acts for every $j$, by [R, (9)–(10)]. We call the image of that element in $Q/\operatorname{rad}Q=k$ its scalar $f$; it is independent of choices because $C_d\ne0$.

We need only use multipliers
```math
        m=m_0\beta,\quad m_0\in\mathfrak n^{l-6},\qquad
        \beta\text{ an entry of some }U_i,\quad i\ge2.           \tag{4}
```
In particular $m\mathfrak n^4=0$, by the socle assertion for (3). If all evaluations with (4) have $f=0$, the large-multiplicity argument of [R, §§5–6] applies unchanged for runs of length at least two: with the other slots fixed, one of those other slots supplies $\beta$. Hence each tensor factor acts by the radical on the corresponding $C_j$. The argument on $C_{H-j}$ uses either symmetry of dimensions from an invertible individual pair, or the radical action of **all** individual pairs if none is invertible, exactly as in [R, §5]. A single stationary slot already implies $\min(h_j,h_{H-j})\ge1$ by the factorization into two jumps in [R, (9)–(10)], with no condition on $f$. This proves (1) in this case. We have $l=3a+2\ge6$ throughout the stated range, since $6(a+1)=W+O(\sqrt W)$ with error at most $\sqrt{\Delta}$.

Assume henceforth that some (4) and $\lambda$ give $f\ne0$. By [R, §4] the exact-pair alternative holds. In particular
```math
    V^2=xV,\quad \ker(x|_V)=S_V,\quad S_V\subseteq V^t,\quad
    \sum_{j\ge2}h_j=k_V,\quad h_j=h_{H-j},\quad \dim V=Hk_V/2.
```
Thus
```math
        \mathcal S:=\sum_{j\ge2}\operatorname{tr} A_j(m,\lambda)
                      = k_V f .                                  \tag{5}
```
Indeed the trace passes to the quotient since each $A_j$ kills its kernel, and the radical acts nilpotently. The count in (5) concerns the active summand, not the total dimension of the special algebra.

## 3. Two and three jumps

Set $F_{\rm tr}=\lambda(m\operatorname{tr}X^H)=\lambda(m\operatorname{tr}Y^H)$; the second equality uses the rectangular switch. We claim
```math
                        (6-2H)F_{\rm tr}=H\mathcal S .             \tag{6}
```
This count does not assume the absence of isolated directions.

A jump $q_{ij,u}$, followed by shifting up to its target top, takes $i-u$ steps. Let $T_b$ be the sum of the traces of products of $b$ jumps arranged in order around a closed walk of total step length $H$, with a specified first jump. Thus we sum over ordered tuples, not necklaces. Apply $\lambda(m\,\cdot)$ to this sum. Then
```math
                   F_{\rm tr}=\frac H2 T_2+\frac H3 T_3 .         \tag{7}
```
In fact a trace walk with $b$ jumps can be marked at any of its $b$ jumps. Rotating the marking to the initial time gives the ordered products, each with $H$ choices of time for the mark in the original walk. This works also for repeated walks. There is no one-jump term as $d<H$, and (4) kills all terms with at least four jumps.

For a jump let $v=H-i-j+u$. If $v\le0$, that jump is the linear part in the jumps of a block of $Y^{H-1}$ (start at bottom $j$, finish in position $i-1+v$). If $v<0$, the analogous block of $Y^H$ ends in position $i+v$. Indeed prior to the jump there are $j-1$ shifts, and the final position then determines $u$ uniquely. Consequently in a triple, terms having any $v\le0$ vanish: against $m\mathfrak n^2$ the whole first block vanishes and its order-two remainder also vanishes.

In a pair, with offsets $u,u'$, we have $u+u'=i+j-H$, so the corresponding values are $-u',-u$. If either is negative replace that jump by its block of $Y^H$ minus its terms of order at least two. The whole block gives zero against $m\mathfrak n$, and in the remainder the other jump has $v\le0$, hence again gives zero. Thus only $i+j=H,\ u=u'=0$ remains, with both lengths at least two. Replacing the second jump by the complementary $Z$ makes no difference: the error has order at least two and the other jump has $v=0$. Therefore
```math
                                 T_2=\mathcal S                    \tag{8}
```
by (3).

Now fix the first jump $q_{ij,u}$ of a triple with $v>0$. The other two jumps sum, with the intervening shifts, to the two-jump part of the block from bottom $i$ to top $j$ in $Y^{H+u-1}$: include the initial $i-1$ shifts to the top, then the $H-i+u$ steps of the remaining walk. There is no linear part because $i+j<H+u$, and parts with three or more jumps contribute zero after multiplication by $m q_{ij,u}$. Thus we can take the **entire** block; it gives zero if $u\ge1$, since $m\mathfrak n Y^H=0$. If $u=0$, we obtain $Z_{ji}$ with $j<H-i$. Summing at $i\ge2$ yields $-\mathcal S$. At $i=1$ it yields the trace of the length-one diagonal block of $Y^H$ with the same evaluation: all $j\le d$ satisfy $j<H-1$, and the last arrow to a length-one chain is necessarily a jump. But $mY^H$ is killed by $J$ on either side since $mY^{H+1}=m\mathfrak n Y^H=0$. Only length-one chains can contribute to its trace. Therefore
```math
                              T_3=-\mathcal S+F_{\rm tr}.          \tag{9}
```
Together (7)–(9) give (6). Dropping the length-one term in this calculation would change the congruence.

## 4. Scalar from actual multiplication

We show that the scalar of the element $m\hat x^H$ in a suitable basis, under $\lambda$, is $-f$. This is the step where an abstract matrix need not suffice.

Choose a basis of $B$ lifting 1 by 1 and a basis of $\mathfrak b$ into $I$, adapted to the powers, the socle, and $V\oplus V'$. Lift each basis vector in degree $j$ into $I^j$. Write $\operatorname{sc}$ for the coefficient of 1 and $\operatorname{pr}_V$ for special projection. We first explain which infinitesimal directions are used.

Let $E\subseteq\mathfrak n$ be the $k$-span of the entries of $Z$ and **all** coefficients of $I^H$ in this basis. They belong to $\mathfrak n$ by the height bound. With $m,\lambda$ fixed, the directions $\mu$ on $\mathfrak n$ given by
```math
                \mu(a)=\lambda(m e a),\qquad e\in E
```
give augmented first-order deformations killing $I^{H+1}$. For entries of $Z$ this is [C, §2], type I. For coefficients of $I^H$, they kill $\mathfrak n\cap I^2$ since $\mathfrak n^{l-3}I^{H+2}=0$, and the coefficients of $I^{H+1}$ since $\mathfrak n^{l-2}I^{H+1}=0$. We may take linear combinations. In particular the calculation [R, (8)–(10)] works with this enlarged set: it used only the indicated augmentation, height, and the pair decomposition of the form restricted to the span of the relevant coefficients.

For each such $\mu$, use $\epsilon^2=0$ and base change by $a\mapsto\epsilon\mu(a)$ on $\mathfrak n$. For $s\in S$ and $v\in V$, define
```math
 P_s^\mu(v)=\operatorname{pr}_V(\epsilon^{-1}\tilde s\tilde v),
 \qquad c_s(\mu)=P_s^\mu\bmod\operatorname{rad}Q\in k .          
```
Here tildes denote the chosen lifts in this deformation. The product is zero on the special fibre, so the notation means extracting the square-zero coefficient, which is radical by augmentation. Associativity gives $P_s^\mu\in Q$. For $s\in S\cap\mathfrak b^2$ changing a lift within $I^2$ only adds multiplication by a radical vector, a nilpotent in $Q$. In particular $c_s(\mu)=0$ for $s\in S\cap(V')^2$: write $s$ as a sum of products of external vectors and group one of them with $v$ first. Its product with $v$ has radical first-order coefficient, and multiplication by the other external vector gives zero active projection.

When there are isolated directions, choose their basis in $V'$ and adjust lifts so that $c_s(\mu)=0$ on them too. Indeed adding $b\cdot1$ with $b\in\mathfrak n$ adds $\mu(b)$ to this functional of $\mu$, and every linear functional on our subspace of $\mathfrak n^*$ is obtained in that way. The span of coefficients of $I^H$ is independent of the chosen free basis: it is an ideal of $A$ since $I^H$ is an $A$-module. Thus this adjustment does not change the directions.

For $s\in S_V\subseteq V^t$ the scalar $c_s(\mu)$ depends only on the restriction of $\mu$ to $E$. Indeed if this restriction vanishes then the deformation kills $I^H$, whence
```math
      x^{d-1}P_s^\mu(x)=\operatorname{pr}_V
                       (\epsilon^{-1}\tilde s\hat x^d)=0 .
```
This makes $P_s^\mu$ a nonunit, since it kills $x^d\ne0$.

Set $z=m\hat x^H\in I^{D-2}$, $F=\lambda(\operatorname{sc} z)$. For $a\in\mathfrak n$,
```math
            \lambda(a z)=\sum_i \mu_i(a)s_i,\qquad
                   \mu_i(a)=\lambda(m e_i a),                    \tag{10}
```
where $s_i$ is the chosen socle basis, $e_i$ the $s_i$-coordinate of $\hat x^H$. Indeed $a z\in I^{D-1}\subseteq\operatorname{soc}(A)\otimes S$. Multiplying $z$ by a lifted $v\in V$ and using the same inclusion gives, on $V/V^2$,
```math
                       F\,1+\sum_i P_{s_i}^{\mu_i}=0.
```
This is [L, (3)]: the special radical part of $\lambda(z)$ times $v$ lies in $V^2$, while every correction in $\mathfrak n$ reads precisely the coordinates in (10). The active projection of $S$ is in $V^2$, even with isolated external directions. An element of $Q$ acting by zero on $V/V^2$ cannot be invertible, so
```math
                         F=-\sum_i c_{s_i}(\mu_i).                \tag{11}
```

Finally decompose the form $(b,c)\mapsto\lambda(mbc)$ **on $E\times E$** as a sum of tensors $\mu\otimes\nu$ of its rows via its nondegenerate quotient. By the restriction property just proved and the zero scalars for external directions, (11) yields
```math
   -F=\sum_{\mu,\nu}\sum_i\mu(e_i)c_{s_i}(\nu)
       =\sum_{\mu,\nu}c_{\Sigma_\mu(x)}(\nu)=f .                 \tag{12}
```
Indeed $\epsilon^{-1}\hat x^H=\Sigma_\mu(x)\in S_V$ in the first deformation, using [R, (8)], so the socle coordinates are $\mu(e_i)$. In the second deformation the lift used there to define $L_{\mu\nu}$ lies in $I^2$ and gives the same scalar as our lift. The pair decomposition gives exactly the common action on $C_j$ by [R, (9)–(10)]. There is no extension of the tensor identity to $\mathfrak n\times E$.

## 5. Finishing the rank estimate

The matrix of multiplication by $z=m\hat x^H$ maps lifted radical vectors to $\operatorname{soc}(A)\otimes S$, and kills all chosen lifts of $\mathfrak b^2$. With no isolated directions, the only remaining diagonal entry is $\operatorname{sc}z$, so $F_{\rm tr}=F$. Substituting (5) and (12) in (6) gives
```math
                         (H(k_V-2)+6)f=0 .
```
Since $f\ne0$, the congruence in (2) follows. By symmetry $k_V\ge2$ since $d>t$. Write $H(k_V-2)+6=b p$ with $b>0$. From $p=(a+1)H-r$ we obtain $br\equiv-6\bmod H$, hence $br\ge H-6$. This proves the lower bound on $k_V$ in (2).

Now $1+\dim V=1+Hk_V/2$ is at least $1+(H-6)p/(2r)$. This implies (1), since
```math
    MN\le\frac H{4r}\frac{a+2-r}{r}
                     \le\frac{p+r}{4r^2}
                     \le\frac{(H-6)p}{2Hr}.
```
For the last inequality use $H\ge(W-\sqrt W)/2>90$, $r\le H/6$, $p>H$. This completes the proof.

**The missing trace when isolated directions are allowed.** In the adjusted basis let $G$ be the matrix of multiplication by $z$ on the isolated coordinates, evaluated under $\lambda$: take these basis lifts as inputs and project the outputs onto their corresponding socle coordinates. The general identity is
```math
              (6-2H)\operatorname{tr}G
                         =\big(H(k_V-2)+6\big) f .               \tag{13}
```
Indeed $F_{\rm tr}=F+\operatorname{tr}G$. Formula (13) isolates what the congruence argument would still have to control. An isolated vector multiplies the special radical to zero, but its lift need not multiply $I^{D-2}$ to zero. In particular we have not used the trace of a rectangular switch as if it automatically equalled the scalar of the original algebra element.
