# Two split conductors and the exact threshold in fixed characteristic

> **导读**　有限域上阿贝尔簇各次幂的算术 Tate 类，最少需要从第几次幂开始生成？在 Frobenius 分裂域为阿贝尔扩张的范围内，极值的系数只取 2、4、6。本文处理此前遗漏的特征二和高斯情形。核心算术问题是同时控制两个理想类的符号。我们先选五个素数，只规定不同素数之间的二次符号，再从中抽出一对，让每个单独素数上未知的符号相消。无需假定任何自旋符号的等分布。本文是研究稿，未经同行评议。

Let $J(X)$ be the least positive $j$ such that all arithmetic Tate classes on all powers of an abelian variety $X$ over a finite field are generated from powers through $j$ by linear combinations, cup products and homomorphism pullbacks and pushforwards over that field. There is no bound on intermediate powers or depth. Coefficients are rational $\ell$-adic for $\ell\ne p$, not integral; arbitrary algebraic correspondences are not operations here. Write $J_{\rm mix}(D;p)$ for the maximum in dimension at most $D$, over all finite fields of fixed characteristic $p$, allowing mixed factors but requiring abelian Frobenius splitting field. Put

```math
w(p)=
 \begin{cases}
 6 & p\equiv1\pmod3,\\
 4 & p\not\equiv1\pmod3,\quad p\equiv1\pmod4,\\
 2 & \text{otherwise}.
 \end{cases}
```

**Theorem.** For every prime $p$ one has

```math
J_{\rm mix}(D;p)=w(p)(D-3)\qquad (D\ge10^5). \tag{1}
```

In each dimension $g\ge5$ the lower example can be a principally polarized product over some finite field of characteristic $p$ of two geometrically simple factors, of dimensions $1$ and $g-1$. For every $t\ge1$ it has

```math
J(X_{\mathbf F_{Q^t}})=\frac{w(p)}{\gcd(w(p),t)}(g-3), \tag{2}
```

where $\mathbf F_Q$ is the original field.

The upper bound and the even-dimensional examples are in [Two factors change the scale](mixed-abelian-characteristic.md). For odd characteristic with $w(p)\ne4$ use [Two inert conductors](two-inert-conductors.md). Here we prove (2) for **odd $g$** and the two remaining cases: $w(p)=4$ and $p=2$. We do not require ordinarity, a prime field, or a uniform bound on the size of that field. The result concerns generation, not algebraicity.

## 1. The two principal primes

Write $g-1=mB$, with $B$ odd and $m\ge2$ a power of two. Use the following imaginary quadratic fields with bar denoting complex conjugation:

```math
\begin{array}{c|ccc}
  & F & \xi & \gamma\\ \hline
 w(p)=4 & \mathbf Q(i) & 1+i & \text{a Gaussian prime of norm }p\\
 p=2 & \mathbf Q(\sqrt{-7}) & \sqrt{-7} & (1+\sqrt{-7})/2 .
\end{array}
```

Both rings of integers are principal ideal domains, for example by the imaginary quadratic Minkowski bound $2\sqrt{|\operatorname{disc}F|}/\pi<2$. The only ramified prime is $(\xi)$; $p$ splits as $(\gamma)(\bar\gamma)$. The quotient $\bar\xi/\xi$ has exact order $w(p)$. The two rational square classes of $N\xi,N\gamma$ are independent **over $F$**. They are $2,p$ in the first case and $7,2$ in the second. Indeed a positive rational number that is a square in an imaginary quadratic field is already a square over $\mathbf Q$.

We shall construct a totally real cyclic field $E$ of degree $m$ split completely at both rational primes $N\xi,N\gamma$. Write

```math
K=FE,\quad H=\operatorname{Gal}(K/F)=\langle h\rangle,\quad T=h-1,\quad
 A=\operatorname{Cl}(K)_{(2)}/\operatorname{ext}\operatorname{Cl}(E)_{(2)}.
```

The notation $(2)$ here means 2-primary part. Denote by $P_a$ a prime of $K$ above $(a)$, for $a=\xi,\gamma$, also writing its image in $A$ as $P_a$. Our target is

```math
P_\gamma=\sum_{h'\in H}n_{h'} h'P_\xi\text{ in }A,
                       \qquad \sum n_{h'}\text{ odd}. \tag{3}
```

The parity matters even if both classes vanish.

Here and below we use the standard [ray class theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168) and [Chebotarev theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173), the [cyclic Hasse norm theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243), and [Hilbert reciprocity](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=257). Write $(x/\mathfrak l)$ for a quadratic residue symbol at an odd prime where $x$ is a unit. For an odd local field, the Hilbert symbol of $\varpi^a u,\varpi^b v$ is the residue symbol of $(-1)^{ab}u^b/v^a$ for units $u,v$. In particular two coprime odd prime elements that are squares at all dyadic places satisfy ordinary symmetric quadratic reciprocity in any totally imaginary field here.

## 2. Selecting the conductors

For $a\in\{\xi,\gamma,\bar\xi,\bar\gamma\}$ put $L_a=F(\sqrt a)$. Fix an integer $M$ divisible by $16\cdot7p$. All congruences to 1 modulo $M$ in extensions mean congruences modulo $M\mathcal O$. We construct five distinct odd rational primes $\lambda_i$ split as $\pi_i\bar\pi_i$ in $F$, away from $M$, with

```math
\begin{gathered}
 \lambda_i\equiv1\bmod 4m,\qquad \pi_i\equiv1\bmod M,\\
 a\ \text{a }4m\text{-th power at both primes above }\lambda_i,\\
 w_{i,a}\in \mathcal O_{L_a},\qquad
               w_{i,a}\equiv1\bmod M,\quad N_{L_a/F}w_{i,a}=\pi_i. \tag{4}
\end{gathered}
```

Here $w_{i,a}$ generates one of the two primes over $\pi_i$. For $i<j$ require

```math
(\pi_i/\bar\pi_j)=1,\qquad(\bar\pi_i/\bar\pi_j)=-1,\qquad
 (w_{i,a}w_{i,\bar a}/\bar\pi_j)=-1\quad(a=\xi,\gamma). \tag{5}
```

The last symbols are taken in a common splitting field at a place over $\bar\pi_j$ with the same residue field. Equivalently take the product of the two symbols at places of $L_a,L_{\bar a}$. The choices do not matter by $(\pi_i/\bar\pi_j)=1$ and the norm identities. We identify a prime element and its ideal in a denominator.

**Existence.** Take a fixed finite Galois extension $L/\mathbf Q$ containing $F,\mu_{4m}$, the $4m$-th roots of all four $a$'s, and the ray class fields of $F$ and every $L_a$ of modulus $M$. Restrict to rational primes split completely in $L$. This supplies (4): a prime over $\pi_i$ in $L_a$ has a generator equal to 1 modulo $M$, and the norm of that generator is precisely the chosen generator $\pi_i$, since no nontrivial unit of $F$ is 1 modulo $M$.

At step $j$, in $L^\times/L^{\times2}$, the four classes

```math
\pi_i,\quad\bar\pi_i,\quad
                w_{i,\xi}w_{i,\bar\xi},\quad w_{i,\gamma}w_{i,\bar\gamma}
                       \qquad(i<j)
```

are jointly independent. Indeed valuations over different $\lambda_i$'s are disjoint. At a fixed $i$, primes above $\bar\pi_i$ detect its own element only. At primes over $\pi_i$, the parity function of $\pi_i$ is the constant one. The parity of $w_{i,a}$ selects one of the two primes of $L_a$, so it is a constant plus the quadratic character of $a$, on the places indexed by $\operatorname{Gal}(L/F)$. The last two products thus give, up to constants, the independent characters of $N\xi,N\gamma$. This proves independence. Kummer theory allows the four prescribed signs independently for each $i$. Apply Chebotarev in the normal closure over $\mathbf Q$, choosing a place with the desired Frobenius representative, trivial on $L$; its restriction to $F$ is designated $\bar\pi_j$. This proves (5).

Consequently for distinct $i,j$ we have $(\pi_i/\pi_j)=-1$ and $(\pi_i/\bar\pi_j)=1$, by conjugation and reciprocity. Also

```math
(\pi_i/\bar\pi_i)=1. \tag{6}
```

To check it write $\pi_i=A_i+B_i\sqrt{-e}$ with $e=1$ or 7 and integral coefficients by the congruence in (4). Reduction modulo $\bar\pi_i$ gives $2B_i\sqrt{-e}$ up to sign. Both 2 and $\sqrt{-e}$ are squares there: for 2 and $i$ use $\lambda_i\equiv1\bmod8$, and for $\sqrt{-7}$ use (4) with $a=\xi$. Every odd prime divisor of $B_i$ sees $\lambda_i=A_i^2+eB_i^2$ as a nonzero square. Rational reciprocity, with $\lambda_i\equiv1\bmod8$, gives $(B_i/\lambda_i)=1$.

For $a=\xi,\gamma$ let $\sigma_a$ denote the involution of $L_a/F$. Mark each $i$ with two signs

```math
s_{i,a}=(w_{i,a}/\sigma_a(w_{i,a}))\,(w_{i,a}/\bar\pi_i). \tag{7}
```

The second symbol uses either prime of $L_a$ over $\bar\pi_i$, by (6). Among five indices choose two with identical marks and rename them 1 and 2, in their original order. This is the only use of the marks. **No distribution theorem about individual signs is needed.**

## 3. Reducing four primes to one bit

Put $\Pi=\pi_1\pi_2,\ D_0=\lambda_1\lambda_2=\Pi\bar\Pi$. For each $\lambda_i,\ i=1,2$, choose a primitive character of order $m$ modulo that prime. The product of the characters defines a cyclic degree-$m$ field $E$ of conductor $D_0$. It is totally real, and both rational primes $N\xi,N\gamma$ split completely by (4). Its quadratic subfield is $\mathbf Q(\sqrt{D_0})$ by taking the $m/2$-th power of the character. As before $K=FE$ and $H=\langle h\rangle$. The four primes of $F$ over $D_0$ are totally ramified in $K/F$, and no others ramify.

Let $\mathcal L/K$ be the unramified abelian extension corresponding by class field theory to the quotient $A$ in §1. The kernel of the quotient is stable under $\operatorname{Gal}(K/\mathbf Q)$, so $\mathcal L/\mathbf Q$ is Galois. On $A$ complex conjugation $c$ acts by minus one, since the product of an ideal and its conjugate is extended from $E$. Set $\mathcal G=\operatorname{Gal}(\mathcal L/F)$, writing the subgroup $A$ additively. Each of the four inertia groups maps isomorphically onto $H$. Choose an inertia lift $s$ of $h$ over $\pi_1$, and write another, at $\pi_2$, as $x s$, $x\in A$. Write $csc^{-1}=z s$; then the conjugate inertia generators are $z s$ and $(z-x)s$.

In particular $\mathcal G=A\rtimes\langle s\rangle$, its commutator is $TA$, and $A/TA$ is generated by $x,z$. For the last assertion note that the abelianization is generated by the four inertia images, since $F$ has class number one and is imaginary. Two characters on $A$, denoted by $\chi,\psi$, are supplied by

```math
K(\sqrt\Pi)=K(\sqrt{\bar\Pi}),\qquad K(\sqrt{\lambda_2}).
```

Both extensions are unramified over $K$: at the four odd conductor primes the valuations of the radicands are even because $m$ is even, and at two the radicands are squares by (4). Both are biquadratic over $E$. For the first one use $\sqrt{D_0}\in E$ and complex conjugation, which sends $\sqrt\Pi$ to $\sqrt{D_0}/\sqrt\Pi$ up to sign; for the second one this is immediate. Neither radicand is square in $K$ since the unique quadratic extension of $F$ there is $F(\sqrt{D_0})$. The characters kill ideals extended from $E$: for a prime away from the discriminants its extended Artin symbol is the square of its Frobenius in the biquadratic extension, hence trivial. Thus both extensions do lie in $\mathcal L$. They are abelian over $F$. Evaluating their characters on inertia differences gives

```math
\chi(z)=-1,\quad\chi(x)=1,\qquad
                  \psi(z)=1,\quad\psi(x)=-1. \tag{8}
```

Indeed $\Pi$ has odd valuation at precisely the two unbarred conductor primes, and $\lambda_2$ at the two over the second conductor.

Take the Frobenius $f\in A$ above $\pi_1$ in $\mathcal L/K$, using the prime defining $s$. It commutes with $s$ because inertia is tame of order $m$ and $\lambda_1\equiv1\bmod m$. Equivalently, a commutator with inertia lies both in $A$ and in inertia, whose intersection is trivial. Since the residue degree in $K/F$ is one,

```math
\chi(f)=(\bar\Pi/\pi_1)=1,\qquad
                  \psi(f)=(\lambda_2/\pi_1)=-1
```

by (5)–(6). Thus $f\equiv x\bmod (2,T)A$ by (8), and $Tf=0$. It follows that

```math
TA/(2,T)TA\ \text{is generated by the image of }Tz,\qquad
            Ty\equiv Tz\bmod (2,T)TA\quad\text{if }\chi(y)=-1. \tag{9}
```

The quotient in (9) may be zero. This costs nothing: we only need two classes to give its same generator.

For each $a=\xi,\gamma$, take $v\in K^\times$ with $N_{K/F}v=a$. Such an element exists by the cyclic Hasse norm theorem. At conductor primes $a$ is an $m$-th power locally by (4) and Hensel lifting, at the prime $(a)$ there is complete splitting, and elsewhere units are norms in unramified extensions. On fractional ideals, in additive notation,

```math
(v)=P_a+T\mathfrak d . \tag{10}
```

Indeed both sides before the correction have the same norm, so the difference has coefficient sum zero on every cyclic orbit of primes and is a difference under $h$. We can and do take $\mathfrak d$ with no terms at the totally ramified primes.

The next section proves that the choice of our two conductors forces $\chi(\mathfrak d)=-1$ for both $a$'s. Assuming this, (9)–(10) show that $P_\xi,P_\gamma$ both generate $TA/(2,T)TA$. Thus $P_\xi$ generates $TA$ over $\mathbf Z_2[H]$: on the quotient by its span, $T$ is nilpotent modulo two because $H$ is a 2-group, and the quotient is finite. Since $P_\gamma-P_\xi\in(2,T)TA$, we may express $P_\gamma$ as $P_\xi$ plus a combination of its translates with even augmentation. Reducing coefficients modulo an even annihilator proves (3), including when $TA=0$.

## 4. Computing the character without a spin hypothesis

Fix $a$, write $\sigma=\sigma_a$, $w_i=w_{i,a}$, $w=w_1w_2$, so $N_{L_a/F}w=\Pi$. In the quadratic subextension put

```math
N_{K/F(\sqrt{D_0})}v=X+Y\sqrt{D_0},\qquad
                X^2-D_0Y^2=a,\qquad W=(X+\sqrt a)/Y\in L_a^\times .
```

The identity $N_{L_a/F} W=D_0$ will exchange the two norm equations. Here $Y\ne0$ because $a$ is nonsquare in $F$.

For a prime $\mathfrak l\nmid 2aD_0$ write $k_{\mathfrak l}=\nu_{\mathfrak l}(Y)$, and set

```math
C_\pm=\prod_{\mathfrak l\nmid2aD_0}
          (\Pi/\mathfrak l)^{\max(0,\pm k_{\mathfrak l})}.
```

We have

```math
\chi(\mathfrak d)=C_- . \tag{11}
```

To see this, norm (10) down to $F(\sqrt{D_0})$. The nontrivial involution replaces $h$, and the norm of $\mathfrak d$ there computes $\chi$ by restricting the quadratic character of $F(\sqrt\Pi)/F$. At an inert prime the norm back to $F$ has even valuation, and $Y$ is integral there. At a split prime, the two valuations of $X+Y\sqrt{D_0}$ are $n,-n$. The sum of the two ideal coefficients of the normed $\mathfrak d$ is congruent modulo two to their difference, hence to $n$. If $n\ne0$, taking the difference of the conjugate elements shows $k_{\mathfrak l}=-|n|$; otherwise $k_{\mathfrak l}\ge0$. This proves the local formula. There is no contribution at conductor primes by the choice in (10). At dyadic primes $\Pi$ is a square, and so it is at the odd prime $(a)$ when present, by (4) and the choice of $M$.

For $\mathfrak l=(\pi_i)$ put $k_i=\nu_{\pi_i}Y,\ Y_i=Y/\pi_i^{k_i},\ S_i=\Pi/\pi_i$. Here $k_i\ge0$ and $X$ is a unit, since $D_0$ has valuation one and the two valuations in $X^2-D_0Y^2$ have different parity. Hilbert reciprocity over $F$ applied to $(\Pi,Y)$ gives

```math
C_- C_+ =\prod_i (Y_i S_i^{k_i}/\pi_i). \tag{12}
```

Indeed at $\bar\pi_i$ the unit $\Pi$ is square by (5)–(6), and the other omitted primes contribute trivially as in (11). The signs from minus one vanish at $\pi_i$.

Now apply Hilbert reciprocity over $L_a$ to $(w,W)$. Dyadic places contribute one since $w\equiv1\bmod M$. If $(a)$ is odd, it is ramified in $L_a/F$ and $W$ is a unit there by its norm, so this contribution is one too.

**(i)** Above $\mathfrak l\nmid 2aD_0$, the contribution is trivial unless $k_{\mathfrak l}>0$. For $k_{\mathfrak l}<0$ one has $\nu_{\mathfrak l} X=k_{\mathfrak l}$ and $W$ is a unit. For $k_{\mathfrak l}=0$ use integrality and its unit norm. For $k_{\mathfrak l}>0$, $a$ is square locally, and the valuations of $W$ are $-k_{\mathfrak l},k_{\mathfrak l}$. The product of local symbols is then $(\Pi/\mathfrak l)^{k_{\mathfrak l}}$. Altogether these contributions give $C_+$.

**(ii)** At $\bar\pi_i$, $w$ is a unit on both branches, with the same quadratic symbol on each because $\Pi$ is square there. The two valuations of $W$ sum to one. This gives $(w/\bar\pi_i)$.

**(iii)** At $\pi_i$, write the two values of $w$ as $\pi_i u,v_0$, in that order, so that $u v_0=S_i$ and the second branch is $\sigma(w_i)$. The two valuations of $W$ are $-k_i,1+k_i$; the respective unit parts have quadratic symbols $(Y_i/\pi_i)$ and $(S_iY_i/\pi_i)$. Indeed on the first of these valuation branches the unit part is congruent to $2X/Y_i$; $X^2\equiv a\bmod\pi_i$ and $a$ is a fourth power, so $2X$ is square. For the other use $N W=D_0$ and $(\bar\Pi/\pi_i)=1$. In either ordering the product of local Hilbert symbols is

```math
(Y_i S_i^{k_i}/\pi_i)\,(w/\sigma(w_i)).
```

For example, if the first $w$-branch has $W$-valuation $-k_i$, the expression inside the residue symbol is $u^{-k_i}v_0^{1+k_i}Y_i$ up to squares. In the opposite order it is $u^{1+k_i}v_0^{-k_i}S_iY_i$, with the same square class.

Multiplying, using (11)–(12), gives

```math
\chi(\mathfrak d)=
             \prod_{i=1,2}(w/\sigma(w_i))\,(w/\bar\pi_i). \tag{13}
```

The self factors in (13) are the two identical signs (7), so they cancel. The two off-diagonal factors in the first product cancel by reciprocity over $L_a$ and application of $\sigma$: $(w_1/\sigma(w_2))=(w_2/\sigma(w_1))$. For the other product, a prime of $L_a$ above $\bar\pi_1$ is generated by $\overline{w_{1,\bar a}}$. Thus

```math
(w_{2,a}/\bar\pi_1)
       =(w_{2,a}/\overline{w_{1,\bar a}})
       =(\overline{w_{1,\bar a}}/w_{2,a})
       =(w_{1,\bar a}/\bar\pi_2).
```

All uses of reciprocity here involve elements equal to 1 modulo $M$, and the branch choices in the last symbols do not matter by (5). The surviving sign is exactly $(w_{1,a}w_{1,\bar a}/\bar\pi_2)=-1$ by (5). This completes (3).

## 5. The norm phase and the Tate lattice

Multiply (3) by a positive odd integer $f$ annihilating the odd part of $\operatorname{Cl}(K)$, clearing also a representative of the extended class. In multiplicative notation this gives

```math
(v_0)=P_\gamma^f\prod_{h'\in H}(h'P_\xi)^{a_{h'}}
                                \operatorname{ext}I,\qquad
                   b=\sum a_{h'}\ \text{odd}
```

for a fractional ideal $I$ of $E$. All primes over $(\xi)$ are fixed by conjugation since the underlying rational prime is split in $E$ and ramifies in $F$. The norm of the extended ideal to $F$ is generated by the positive rational number $r=N_{E/\mathbf Q}I$, by multiplying the $H$-conjugates. Hence

```math
\begin{gathered}
 \Gamma=N_{K/F}v_0/(\xi^b r),\qquad (\Gamma)=(\gamma)^f,\quad
                      \Gamma\bar\Gamma=p^f,\\
 U=\bar v_0/v_0,\qquad (U)=(\bar P_\gamma/P_\gamma)^f,\qquad
 N_{K/F}U=\delta\,\bar\Gamma/\Gamma,\qquad
                          \delta=(\bar\xi/\xi)^b . \tag{14}
 \end{gathered}
```

In particular $\delta$ still has order $w=w(p)$.

Take $Q=p^{fB}$, $\alpha=\Gamma^B$, $\beta=\Gamma^B U$. These are integral Weil $Q$-numbers by (14). At the $m$ primes over $(\gamma)$, $\alpha$ has slope one throughout; $\beta$ has slope one except for the value $1-1/B$ at $P_\gamma$. At their conjugates the slopes are complementary. The isolated exception kills any stabilizer in $H$; the complementary list is not a translate, since if $B=1$ then $m=g-1\ge4$, and otherwise it has no ones. Every positive power of $\beta$ therefore generates $K$, and every positive power of $\alpha$ generates $F$. Since $p$ splits completely, the [Honda–Tate criterion, Remark 2.3](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives multiplicities $1,B$ over the original field and every extension, hence geometrically simple nonisogenous factors of dimensions 1 and $mB$. Both isogeny classes contain principally polarized varieties over the original field by [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2), since both $F/\mathbf Q$ and $K/E$ ramify at a finite place.

For their product orient the pairs by $\alpha,h'\beta$ with $h'\in H$. By the signed-count criterion in [Two factors change the scale, §2](mixed-abelian-characteristic.md), impose even coordinate sum and normalized product one. The valuation equations for signed coordinates $x,y_j$ are

```math
x+\sum_j y_j-2 y_i/B=0\qquad(i\in H).
```

Their primitive solution is $z=(mB-2;-B,\ldots,-B)$, since $B$ is odd. It has even sum $-2$. Its normalized product is

```math
\frac{\alpha^{mB-2}Q}{N_{K/F}(\beta)^B}
                              =\delta^{-B},
```

of order $w$. Extending by degree $t$ raises this phase to its $t$-th power without merging any labels. The exact relation lattice is therefore generated by $wz/\gcd(w,t)$. The width of $z$, dividing the last coordinates by their multiplicity $B$, is $mB-2=g-3$. This proves (2), hence (1). ∎
