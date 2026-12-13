# All resonances of a primitive weird pair
## A triangular distribution and a factor of three

> **导读**　在 $M=2^{k+1}-1$ 的一层里，按较大素数 $q$ 到较小素数 $p$ 的最近整数倍的距离分组。若此距离介于 $M^\alpha$ 与 $M^\beta$ 且 $2/3<\alpha<\beta<7/10$，原始怪数 $2^kpq$ 的个数以 $3(\beta-\alpha)M/(4\log M)$ 为主项。两个素数都靠近 $2M$ 的常见分支只占三分之一。每个分支变换后的另两项参数在同一三角形上均匀分布。本文为研究稿，未经同行评议。

### 1. The shell

Let $M=2^{k+1}-1,\ P=\log M$. We count odd prime pairs $p<q$ such that $2^kpq$ is primitive weird: its proper divisors have sum greater than the number but no subset sums to it, and no proper divisor is weird. The variable defining the shell is

```math
R=\operatorname{dist}(q,p\mathbb Z),\qquad
       q=\ell p+\rho R,\qquad \rho\in\{+1,-1\}.
```

Thus $\ell$ is the nearest integer to $q/p$. It is unique, and $0<R<p/2$.

**Theorem.** For fixed $2/3<\alpha<\beta<7/10$, the number of these pairs with $M^\alpha\le R<M^\beta$ is

```math
\frac{3(\beta-\alpha)}{4}\,\frac M{\log M}
                                     +O_{\alpha,\beta}(M/\log^2 M).
                                                                    \tag{1}
```

No other restriction on the primes is imposed. In particular their sizes need not be comparable. In this shell asymptotically two thirds of the pairs have $q>\ell p$, and one third $q<\ell p$. The familiar branch near $p,q\sim 2M$ contributes only one third of (1).

Here we use [the local prime estimate][L] and give a formula on individual shells, with any fixed log saving for the logarithmically weighted pairs. The question of infinitude is treated in [the initial existence paper][E]. The result here does not claim an asymptotic for the entire layer.

There are two immediate lower bounds. Denote the number in the full layer by $W_k$, and the count through N, summing layers, by $W(N)$. Then

```math
\liminf_{k\to\infty}\frac{W_k\log M}M\ \ge\ \frac1{40},\qquad
 \liminf_{N\to\infty}\frac{W(N)\log N}{N^{1/3}}
 \ \ge\ \frac1{40\cdot2^{1/3}}
       +\sum_{\ell\ge2}\frac1{10\ell(\ell+1)}
             \left(\frac{2\ell}{(\ell+1)^2}\right)^{1/3}.          \tag{2}
```

In the second bound $W(N)$ counts prime pairs to the first power, not arbitrary shapes. The bounds follow in §5.

### 2. A formula retaining the nearest integer

Fix $0<\epsilon<1/100$. Let

```math
M^{2/3+\epsilon}\le U\le M^{7/10-\epsilon},
                  \qquad H=M/U,\qquad 1\le a<b\le2.
```

In the following formula the shell is $a\le s<b$, where $s=R/U$. The remaining coordinates are

```math
\begin{split}
     d&=p-M,\qquad Q(p)=M(p+1)/d,\qquad
     D=Q(p)-q,\qquad \Delta=dD,\\
     P_\ell&=(1+1/\ell)M,\qquad u=|p-P_\ell|,\qquad
     w=\ell uD/M,\qquad E=\{\Delta/p\},\\
     z&=\begin{cases}
         (\ell+1)(1-E),&\rho=+1,\\
         (\ell+1)E-\ell,&\rho=-1 .
        \end{cases}
 \end{split}                                                       \tag{3}
```

The braces give fractional part in $[0,1)$. Let
$\mathcal T=\{(w,z):w,z>0,\ w+z<1\}$.

For every $\ell\ge1$ allow $\rho=+1$, and also $\rho=-1$ if $\ell\ge2$. Choose functions $F_{\ell,\rho}(s,w,z)$ of modulus and Lipschitz constant at most one on $[1,2]\times\mathbb R^2$. Then, for every fixed $A>0$, uniformly in these functions and the endpoints,

```math
\begin{split}
  &\frac1M
    \sum_{\substack{p<q,\ 2^kpq\ {\rm primitive\ weird}\\ a\le R/U<b}}
       (\log p)(\log q)\,F_{\ell,\rho}(s,w,z)\\
  &\quad=\sum_{\ell,\rho}\frac1{\ell(\ell+1)}
        \int_a^b\frac{ds}{s}\iint_{\mathcal T}
                          F_{\ell,\rho}(s,w,z)\,dw\,dz
          +O_{\epsilon,A}(P^{-A}).                                 \tag{4}
 \end{split}
```

Throughout the sums p and q are odd primes. Thus in the limit the nearest integer and side select the branch. The logarithmic distance and the uniform point of the triangle are independent of that choice and of each other.

For a check involving both sides, take $k=12,\ M=8191$. The following rows give $p,q,q-2p,\Delta,\lfloor\Delta/q\rfloor$ and the first and last residues $(\Delta-jq)\bmod p$ as j runs from zero to that floor:

```math
\begin{array}{rrrrrrr}
    12211&24859& 437& 95312&3&9835&8524\\
    12347&24281&-413&230632&9&8386&12103 .
  \end{array}
```

The primes can be checked through 157 by trial division. The residues run monotonically between the endpoints, strictly between M and p.

### 3. Trapping every branch, including the exceptional last step

Recall from [the counting paper, §1][C] that necessarily $M<p<2M$, and the excess over twice the integer is

```math
\sigma(2^kpq)-2^{k+1}pq
           =M(p+1)-d q=\Delta,\qquad 0<\Delta<Mp.
```

Here $\sigma$ denotes sum of all divisors. For $M<p<2M$ and $\Delta>0$ the exact remaining test is

```math
M<(\Delta-jq)\bmod p<p
            \qquad(0\le j\le t:=\lfloor\Delta/q\rfloor).           \tag{5}
```

Indeed the only usable odd terms in a representation of the excess are $1,p,q$, each with any integer coefficient between 0 and M by binary expansion. Since $\Delta<Mp$, the quotient on division by p and the number of copies of q are automatically less than M. Complementing a sum of distinct proper divisors converts a representation of the number to one of the excess and conversely. All proper divisors are deficient, as in [C]. In particular the numerical checks above suffice.

In this section assume $U\le R\le2U$. For $t=0$, put $i=\lfloor\Delta/p\rfloor$. We have $0\le i\le\ell$ and

```math
(M-i-\ell d)p=\rho d R+\Delta-i p-M,\qquad
                0<\Delta-i p-M<d.
```

Thus $M-i-\ell d$ is a nonzero integer of size $O(Ud/M)$. This forces $d\gg H$ and $\ell\asymp M/d\ll U$. For example the latter comparability follows from
$|M-i-\ell d|=o(d)$ and $i\le\ell$. Hence

```math
|d-M/\ell|\ll 1+U/\ell^2,\qquad
                 |i-(M-\ell d)|\ll U/\ell .
```

Given d and i, the strict double inequality $M<\Delta-i p<p$ specifies an open interval of length one for q. Consequently all these pairs together cost

```math
\ll\sum_{\ell\ll U}(1+U/\ell^2)\min(\ell,U/\ell)
                                      \ll U\log M.                 \tag{6}
```

One cannot simply assume that t is positive on all branches.

For $t\ge1$, the consecutive residues in (5) differ as ordinary integers by $-\rho R$, since $d<p/2$. In particular

```math
t R<d,\quad d>U,\quad Q(p)/2<q<Q(p),\quad
     \ell\asymp M/d\ll H,\quad 0<D<2q/U\ll\ell H.                  \tag{7}
```

Indeed $\Delta<(t+1)q\le 2tq$ and $D=\Delta/d$. Now

```math
(M-\ell d)p=\rho dR+\Delta-M.
```

The last two terms on the right are $O(MH)$, using (7). Their ratio to $dR$ is $O(H^2/U)=O(M^{-3\epsilon})$. Thus

```math
p=P_\ell-\rho u,\qquad
             u\asymp U/\ell^2 .                                   \tag{8}
```

For a given $\ell$ there are $O(U/\ell^2)$ possible p, since $U/H^2$ tends to infinity. At each such p we have $\lfloor\Delta/p\rfloor\ll H$; as above each value of this floor allows at most one q by (5) at $j=0$. Hence the number of pairs on a branch is at most $O(M/\ell^2)$, **without any primality condition beyond the geometric test**. Also $p,q\ll M^2$. By (6)–(8) it suffices to treat

```math
\ell\le P^{A+5}.                         \tag{9}
```

This agrees with the convergent tail of (4).

### 4. Continuous geometry, then the prime sampling

Fix a branch in (9). Write $g=\ell+1$. Consider real variables x and y in place of p and q. Use the coordinates

```math
x=P_\ell-\rho u,\qquad y=Q(x)-D,\qquad
      s_0=\ell g u/U,\qquad w=\ell uD/M.
```

Use the box $1/2\le s_0\le3,\ 0\le w\le W_0$, where $W_0$ is a sufficiently large absolute constant; its enlargement will be $1/3\le s_0\le4,\ -1\le w\le W_0+1$. In these boxes

```math
\begin{split}
      y-\ell x&=\rho\ell u x/(x-M)+M/(x-M)-D,\qquad |D|\ll\ell H,\\
      s&=|y-\ell x|/U=s_0+O(M^{-c}),\qquad y=(\ell+1)M+O(U).
  \end{split}                                                       \tag{10}
```

Here and below we may take $c=1/20$. In fact $x/(x-M)=g+O(U/M)$, and any fixed power of P is absorbed by the power savings. The sign of $y-\ell x$ is $\rho$, and $x<y$ (also for $\ell=1$ by the choice of side). For $\ell\ge2$ the inequality $x<2M$ is clear, while at $\ell=1$ it follows from the side again. In particular there is no ambiguity about the nearest integer. By (7)–(8), every actual pair to be counted with $t\ge1$ belongs to the box: first $u\asymp U/\ell^2,\ D\ll\ell H$, then (10) by the same calculation.

At such a pair we have

```math
g t R/p=w+O(M^{-c}),\qquad
       gM/p=\ell+\rho\ell u/p .                                    \tag{11}
```

For the first identity use $t=dD/q+O(1)$, $gd/p=1-\rho\ell u/p$, (10) and $s_0=\ell g u/U$. It holds throughout the box for $t=\lfloor (x-M)D/y\rfloor$. The endpoints of the residue progression in (5) give the following equivalent tests in the box for $D>0$:

```math
\begin{array}{ll}
     0<z<1-\ell u/p-gtR/p,& \rho=+1,\\
     -\ell u/p<z<1-gtR/p,& \rho=-1 .
  \end{array}                                                       \tag{12}
```

Sufficiency uses that the indicated ordinary progression stays strictly within the permitted interval, so no wrapping occurs. Also $t=0$ implies $D\ll\ell^2$ and $w=O(M^{-c})$. Thus up to strips of width $O(M^{-c})$ we want precisely the triangle in (4) and $a\le s_0<b$.

**Fractional part by residue class.** Fix reduced classes $i,j\bmod g$ of p and q respectively. In the enlarged box use

```math
\begin{split}
   \Psi(x)&=(Q(x)+\ell^2 x)/g,\\
   E&=\left\{\Psi(x)-(\ell^2 i+j)/g-\rho wM/(gx)\right\}.
 \end{split}                                                        \tag{13}
```

At the primes this is the exact E of (3), since $gd/p=1-\rho\ell u/p$. The terms added using the residue classes cancel a large derivative. Indeed

```math
\Psi'(x)=\big(\ell^2-M(M+1)/(x-M)^2\big)/g,\qquad
    |\Psi'(x)|\asymp U/M,\qquad \Psi''(x)\ll\ell^2/M.
```

For the lower bound, expand $(1-\rho\ell u/M)^{-2}$; its deviation from one is of order $\ell u/M\gg 1/M$. At fixed w the derivative in $s_0$ of the unwrapped phase in (13) has magnitude comparable to $B=U^2/(M\ell^2)$, and its second derivative is $O(B)$, including the much smaller correction from $wM/(gx)$.

The area element is

```math
dx\,dy=(M/\ell)\,(ds_0/s_0)\,dw.                 \tag{14}
```

In this area measure at fixed w, we can replace E by an independent uniform variable on $[0,1)$ with error $O(B^{-1})$ in the integral in $ds_0/s_0$. This applies to bounded functions uniformly Lipschitz in $s_0$ at fixed E and w, on any subinterval, and permits arbitrary measurable cutoffs depending just on E and w. To check it, change variable to the unwrapped phase, discard the two unfinished periods, and freeze $s_0$ and its measure density on each full period. The change of $s_0$ is $O(B^{-1})$, and that of its density in the new variable is $O(B^{-2})$. These estimates prove the asserted error, also for the integral already averaged over E.

It follows that inside the enlarged box the area of strips of thickness $\delta$ around any of the conditions

```math
s_0=a,b,\qquad w=0,\qquad z=0,\qquad w+z=1,\qquad
                                  E=0\bmod 1
```

is $O((M/\ell)(\delta+M^{-c}))$, with thickness measured by the displayed coordinates or expressions. For the phase cutoffs this uses the slope of magnitude g from E to z. On the main triangle that map gives density $1/g$ in z on both sides. The continuous integral with the restrictions in (4), now using $s_0$ and the triangle exactly, is therefore

```math
\frac{M}{\ell g}\int_a^b\frac{ds_0}{s_0}
             \iint_{\mathcal T} F_{\ell,\rho}(s_0,w,z)\,dw\,dz
                  +O((M/\ell)M^{-c}).                            \tag{15}
```

**Passage from area to primes.** On each fixed reduced class give each prime mass $\varphi(g)\log p$. Spread this mass uniformly to its left over length $h=H P^{-J}$ with $J=100(A+10)$, independently on each axis. The new densities are of the form

```math
G_i(x)=\frac{\varphi(g)}h
             \sum_{\substack{x<p\le x+h\\ p\equiv i\bmod g}}\log p .
```

On the two projections of the enlarged box we have, for any fixed $D_1>0$,

```math
\|G_i-1\|_2+\|G_j-1\|_2\ll_{\epsilon,A,D_1}
                                                  U^{1/2}P^{-D_1}
```

by [the local prime estimate, (1)][L]. Indeed the respective centres are $P_\ell$ and $gM$, the outer half lengths can be fixed multiples of U, and h differs from the reciprocal length at either centre by at most a fixed log power. The changes in centre size cost at most log powers, so the exponent margin $\epsilon/2$ suffices.

Every vertical or horizontal fibre has length $O(\ell H)$: use $|Q(x)-y|\ll\ell H$ and $|Q'(x)|\asymp\ell^2$. Hence on the enlarged box the integral of $|G_i(x)G_j(y)-1|$ is
$O_{\epsilon,A,D_1}(M\ell P^{-D_1})$. This follows on expanding in the two errors, applying Cauchy on the box to their product, and using the fibre bounds for the single-variable integrals.

It remains to check that we may spread the prime masses **before** imposing the sharp test. A displacement by h on each axis changes $s_0,w$, and the unwrapped phase in (13), by $\ll P^{-J}\ell^3$, using (10) and the bounds on $Q',\Psi'$. The corresponding change in z is $\ll P^{-J}g^4$ except within this much of the phase discontinuity. All points displaced from the original box stay in the enlargement, and the same is true for reverse displacements. Compare the test at the original pair, including $t\ge1$, with the triangle and $s_0$ test at the displaced pair. By (10)–(12) a disagreement forces the **displaced** pair into one of the above strips of width $O(P^{-J}g^4+M^{-c})$. Indeed a pair passing the triangle test is away from the artificial outer edges of the box; the only inner edge requiring attention is $w=0$. Elsewhere the change in the test function costs at most this width by its Lipschitz bound. Thus the integral discrepancy is bounded using the strip areas and the density estimate, with no regularity assumed of the original atomic measure.

Average (15) and these errors over the $\varphi(g)^2$ pairs of reduced classes, cancelling the two mass factors. No prime of either size divides g in (9). Taking $D_1=J$, the errors summed over (9) are $O_{\epsilon,A}(MP^{-A})$. The discarded tails and (6) give (4).

### 5. Counting without weights

Write $c_1=1,\ c_\ell=2$ for $\ell\ge2$. For the number of pairs in an individual shell, (4) gives

```math
M\log(b/a)\sum_{\ell\ge1}
       \frac{c_\ell}{2\ell(\ell+1)\log P_\ell\log((\ell+1)M)}
                          +O_{\epsilon,A}(MP^{-A}).                \tag{16}
```

In fact use the constant tests $P^2/(\log P_\ell\log((\ell+1)M))$ and divide by $P^2$. On the branches in (9) with $t\ge1$, each prime is within $O(U)$ of the corresponding centre, so this removal of weights has a power-saving relative error. The other branches are negligible as before. The same assertion holds restricted to any designated branches.

Now $\sum c_\ell/(\ell(\ell+1))=3/2$. The sum in (16) is $3/(4P^2)+O(P^{-3})$, since $\sum\log(\ell+1)/\ell^2$ converges. Partition $[M^\alpha,M^\beta)$ into dyadic intervals with at most one unfinished interval and fix $\epsilon$ smaller than the two exponent margins. Summing (16) proves (1), including the stated proportions by separating the branches.

For the first part of (2) let $\beta-\alpha$ increase to $1/30$ after taking the lower limit. For the second, take first a fixed finite collection of branches. For each fixed $\ell$, throughout the range contributing to (1) with $t\ge1$,

```math
2^kpq\sim M^3(\ell+1)^2/(2\ell).
```

Thus for $0<\delta<1$ one may include all sufficiently large layers up to
$M\le T_\ell=(1-\delta)(2\ell N/(\ell+1)^2)^{1/3}$.
The sum of the admissible $M=2^{k+1}-1$ up to this cutoff is at least $T_\ell-O(\log N)$, apart from any fixed initial segment. Also $\log M\le (\log N)/3+O(1)$. The lower-limit contribution of this nearest integer is therefore at least

```math
\frac{3(\beta-\alpha)c_\ell}{2\ell(\ell+1)}
            (1-\delta)\left(\frac{2\ell}{(\ell+1)^2}\right)^{1/3}.
```

Let $\delta$ decrease to zero, take the full available exponent length and then enlarge the finite collection. This gives (2). The order $N^{1/3}/\log N$ for this family has a matching upper bound in [C]. $\square$

[C]: counting-two-prime-primitive-weird-numbers.md
[L]: primes-in-local-windows-of-reciprocal-length.md
[E]: primitive-weird-numbers-in-every-large-dyadic-layer.md
