# Sharp disk lengths for every Frobenius layer using only automorphisms

> **导读**　把交换形式群放到一个素域截断圆盘上，遗忘坐标，只记得到的阿贝尔群与可逆换元作用。恢复总次数 $p^r$ 以内的所有加法律同态，究竟要把圆盘多留几项？
>
> 对 $p\ge5,\ r\ge2$，答案恰是多留 $3p^{r-2}$ 项。排除切空间上的一个特征值后，答案降到 $2p^{r-2}+\lfloor p^{r-2}/p\rfloor$。最后这段取整项不能省：一次幂次更高的修正可以抵消第一道检验，到下一次三次项检验才会暴露。本文是未经同行评议的研究稿。

## 1. The two cutoffs

Let $k=\mathbf F_p$, $p\ge5$. For $r\ge2$ put

```math
 M=p^r,\qquad a=p^{r-2},\qquad P=pa,\qquad
 N_{\rm all}=M+3a,\qquad N_{\ne2}=M+2a+\lfloor a/p\rfloor .
 \tag{1}
```

The disk $R_N=k[T]/T^{N+1}$ has **length** $N+1$. Let $I=TR_N$ and $\Gamma_N=\operatorname{Aut}_k(R_N)$. For a finite-dimensional smooth commutative formal Lie group $G/k$ let $A_N(G)=G[I]$, with its substitution action. A bud means a law up to the indicated total degree, and $H$ is $F$ on the tangent space in the covariant Cartier convention $V\gamma(T)=\gamma(T^p)$.

**Theorem.** Evaluation is a bijection

```math
 \operatorname{Hom}(\operatorname{bud}_N G,\operatorname{bud}_N G')
       \longrightarrow
 \operatorname{Hom}_{\Gamma_N}\big(A_N(G),A_N(G')\big)
 \tag{2}
```

in the following cases:

* $N=N_{\rm all}$, without restrictions;
* $N=N_{\ne2}$, if $2$ is not an eigenvalue of the source $H$.

The right side consists of **all equivariant additive maps**, with no filtration marked. Restriction from order $N$ to order $M$ identifies the left side with the Hom set at order $M$. Both cutoffs are sharp even for distinguishing isomorphism classes. For the first one the lower examples have height one; for the second they have dimension five and nilpotent tangent Frobenius.

For any still larger disk one can first recover the stated quotient by the order filtration. We do not claim that every equivariant map on a larger disk is itself a bud map there. The full group in (2) can be replaced by two generators, a primitive scaling and $T\mapsto T+T^2+2T^3$, by the commutator argument at the end of [*How long a prime-field disk detects the second Frobenius layer?*](genus-five-first-prime-field-automorphisms.md), cited as [S]. Indeed the first two scaling weights differ and for each increase $m\ge3$ at least one of $m-2,m-4$ is nonzero modulo $p$.

The case $r=2$ is [S]. The proof below explains why the two constants persist and why a third, smaller scale enters for $r\ge3$. We use [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), cited as [B], and the conventions and Dieudonné realization in [*Sharp Verschiebung cutoffs*, §§2–3](linear-verschiebung-rigidity-and-two-pullbacks.md), cited as [V]. In particular if $\mathcal M$ denotes the module of $p$-typical curves, then for $M\le N<pM$ the left side of (2) is naturally

```math
 \operatorname{Hom}_{\mathbf Z_p,V}
       (\mathcal M/V^{r+1}\mathcal M,\mathcal M'/V^{r+1}\mathcal M').
 \tag{3}
```

We will work through $M+3a$ or a lower precision as appropriate. All sums of points and differences of curves use the formal group law, unless additive coordinates are explicitly specified.

## 2. Introducing a formal parameter for noninvertible arguments

Take typical curves $\gamma_1,\ldots,\gamma_d$ lifting a tangent basis of $G$, similarly $\gamma'_j$ for $G'$. Write $C_{ji}(X,Y)$ for the unique coordinate series such that

```math
 \gamma_i(X)+\gamma_i(Y)-\gamma_i(X+Y)
                         =\sum_j\gamma_j(C_{ji}(X,Y)).
 \tag{4}
```

Each monomial of $C_{ji}$ involves both variables. With $h=S_1(X,Y)=(X^p+Y^p-(X+Y)^p)/p$, evaluated as an integral polynomial before reduction, we have

```math
             C_{ji}(X,Y)=H_{ji} h+O((X,Y)^{p^2}).
 \tag{5}
```

Indeed, the left side of (4) is $\sum_{\ell\ge1}(F^\ell\gamma_i)(S_\ell(X,Y))$ by [B, (4)], with $S_\ell$ homogeneous of degree $p^\ell$. In expanding $F\gamma_i$ on $h$, any $V$ term or secondary carry has degree at least $p^2$. In particular the $C_{ji}$ have order at least $p$.

An intertwiner $\phi$ on the right of (2) preserves the order filtration, as in [S, §2]: for $n\ge2$ the images of the differences $U_j-1$, $U_j T=T+T^j$ for $j\ge n$, generate $G[I^n]$. Choose series $\delta_i$ lifting $\phi\gamma_i(T)$. We can and do choose them to be sums of terms $\gamma'_j(T^n)b_{ji,n}$ with $n\equiv1\bmod(p-1)$ and integer digits $0\le b_{ji,n}<p$. This follows from the tame scaling weights $[s]^n$ for $s\in k^\times$, where $[s]$ denotes the Teichmüller lift. More directly, remove the lowest degree successively; at each step the leading term of the difference has weight one, and subtracting a digit of that weight preserves equivariance.

For any parameter $f$ (nonzero linear coefficient) we know $\phi\gamma_i(f)=\delta_i(f)$. These values determine $\phi$ by the generators above. Define

```math
 D_i(X,Y)=\delta_i(X)+\delta_i(Y)-\delta_i(X+Y)
                                   -\sum_j\delta_j(C_{ji}(X,Y)).
 \tag{6}
```

The $D_i$ vanish through order $n$ precisely when the rule $\sum_i\gamma_i(X_i)\mapsto\sum_i\delta_i(X_i)$ gives a homomorphism at that order. Indeed use (4) to collect equal basis indices in a sum; after the initial additions only carries remain to be collected, and combining an argument of order $v$ with one of positive order gives new carries of order at least $v+1$. Thus the process terminates at finite precision. Conversely a bud homomorphism must have this coordinate rule and must respect (4).

We require an identity in which all unknown evaluations at nonparameters have been removed. Define series $E_i(Z,U)$ recursively in the target by

```math
          E_i(Z,U)=-D_i(Z,U)+\sum_j E_j(Z,C_{ji}(Z,U)).
 \tag{7}
```

Every monomial of $D_i$ contains $U$, and substituting $C_{ji}$ for $U$ raises total degree by at least $p-1$. Thus (7) is a well-defined convergent formal recursion. For any $u\in I^2$, applying (4) at $T,u$ and using the parameter values gives

```math
                  \phi\gamma_i(u)=\delta_i(u)+E_i(T,u).
```

This follows by decreasing induction on the order of $u$, since $C_{ji}(T,u)$ has strictly larger order. Consequently, for parameters $f,g,f+g$,

```math
  D_i(f,g)-\sum_j E_j(T,C_{ji}(f,g))=0\qquad\bmod T^{N+1}.
 \tag{8}
```

In the formal expression in $(T,X,Y)$ on the left, with $X,Y$ in place of $f,g$, the first nonzero homogeneous term of the family $(D_i)$ survives unchanged, since the second term has strictly higher order. This is why the extra variable in (7) can be used even over a finite field.

## 3. A valuation test for the first bad degree

Here is the interpolation bound we need. Suppose

```math
   F(T,z)=T^n\big(A(z)+T B(T,z)\big)\in k[[T,z]],\qquad
                   \operatorname{ord}_z A=\theta<\infty .
```

There exists $z\in T k[[T]]$ with

```math
      \operatorname{ord}_T F(T,z)\le n+\theta+v_p(\theta!).
 \tag{9}
```

Indeed choose points $z_i=T\sum_j i_j T^j$ for $0\le i\le\theta$ using the base-$p$ digits $i_j$ of $i$. The divided difference of order $\theta$ of $T^{-n}F$ on these points is a unit: modulo $T$ it is the coefficient of $z^\theta$ in $A$. This follows first on monomials, for which the divided difference is zero below degree $\theta$, one at degree $\theta$, and a positive-degree homogeneous symmetric polynomial above it. The denominator in the $i$-th evaluation has valuation $\theta+v_p(i!(\theta-i)!)\le\theta+v_p(\theta!)$, proving (9).

Suppose the first bad total degree of (6) is $n\le M$. There is no degree-one error. The order-$(n-1)$ map is a bud map. If $n$ is not a power of $p$, it has a unique extension to order $n$ by [B, (2)]. Comparing the prescribed series with this extension shows that the first error is a nonzero vector times

```math
                      \Delta_n=X^n+Y^n-(X+Y)^n
```

in at least one column. Changes of the degree-$n$ terms evaluated on $C_{ji}$ do not yet enter. Moreover $n\equiv1\bmod(p-1)$, since the prescribed and extended curves have weight one.

If $n=p^j$, the leading error is a nonzero vector times $h^{p^{j-1}}$. To see this and record the slightly stronger precision needed later, lift the order-$(n-1)$ map by choosing typical target series $\delta_i^0$ extending its values on the $\gamma_i$. For the corresponding (6), **through degree $pn-1$**, the only possible term is

```math
                         U_i h^{n/p}
 \tag{10}
```

in additive high-order coordinates. Indeed the source carries in (4) have order at least $p$, so the known order-$(n-1)$ law can be applied to them through degree $pn-1$. In the Witt expression the discrepancy on $S_\ell$ is the difference between $F^\ell\delta_i^0$ and an arbitrary typical lift of the known image of $F^\ell\gamma_i$ modulo $V^j$. This lies in $V^{j-1}$, since the known map commutes with $V$ and $VF=p$; iterate using preservation of the filtration by $F$. For $\ell\ge2$ it disappears at this precision. For $\ell=1$ only its first tangent coefficient remains, giving (10). Addition on arguments of order at least $n$ is ordinary in the $\gamma'_i$ coordinates through degree $pn-1$. Changing the degree-$n$ digits themselves cannot affect (10) in degree $n$ since $\Delta_n=0$. This proves the stated leading error. Some $s\in k^\times\setminus\{-1\}$ has $h(1,s)\ne0$, since $h(1,Y)$ has degree $p-1$, is nonzero and vanishes at $0,-1$. Using $f=T,g=sT$ in (8) rules out this case.

For non-power $n$ set

```math
       \alpha=p^{v_p(n)},\quad \beta=p^{v_p(n-\alpha)},\qquad
       \theta=\alpha+\beta .
```

In (8) take $f=T,\ g=(1+z)T$. The polynomial $1+(1+z)^n-(2+z)^n$ has order exactly $\theta$ at $z=0$. In fact the first two powers of $p$ in the base-$p$ expansion of $n$, with repetitions, are $\alpha,\beta$. A singleton power $l$ gives zero coefficient because $2^{n-l}=1$; the first possible nonsingleton is $\alpha+\beta$, whose binomial coefficient is nonzero and for which $2^{n-l}=1/2$. The binomial assertion follows by multiplying the digit factors of $(1+z)^n$. Therefore (9) applied to a nonzero leading coordinate bounds the detection order by

```math
            n+\theta+v_p(\theta!)\le n+\frac{p}{p-1}(\alpha+\beta).
 \tag{11}
```

We record the arithmetic with its one exception. If $\alpha=\beta$, then $n\le M-(p-1)\alpha$ by congruence and $n<M$. So (11) is below $M$. If $\alpha<\beta$, then $\beta\le M/p$ and $n\le M-\beta+\alpha$ since $M$ is divisible by $\beta$ and $n\equiv\alpha\bmod\beta$. Thus (11) is at most

```math
              M+\frac{\beta+(2p-1)\alpha}{p-1}.
```

For $\beta\le a$ this is $<M+2a$ as $\alpha\le\beta/p$. For $\beta=pa$ it is again $<M+2a$ if $\alpha\le a/p$. If $\beta=pa,\ \alpha=a$, the congruence $n\equiv1\bmod(p-1)$ forces

```math
                     n=n_*=M-pa+a .
 \tag{12}
```

Indeed $n-a$ is a positive multiple of $(p-1)pa$. We have proved that if (6) fails by degree $M$, it first fails at (12).

## 4. Isolating the possible errors above the exceptional degree

In both cases still possible, (6) vanishes below $n_*$. The resulting bud map extends uniquely through $M-1$ by [B, (2)], since $P<n_*<M$. Choose typical lifts $\delta_i^0$ of those extended images. Through the precision under consideration write $\delta_i$ as $\delta_i^0$ plus corrections of orders $n\ge n_*$ in the $\gamma'$ coordinates. We can absorb the degree-$M$ correction into the typical lifts. Write the other corrections as matrices $B_n$ on the monomials $T^n$, with $n\equiv1\bmod(p-1)$. These correction coordinates are literally additive through the required precision, since $p n_*>M+3a$. Denote $B_{n_*}$ by $B$, allowing zero.

In these high additive coordinates, (6) becomes exactly

```math
                     U h^P+\sum_n B_n\Delta_n
 \tag{13}
```

with the column convention that the $i$-th column records the $i$-th input curve. Indeed (10) applies at $n=M$, and corrections on the $C_{ji}$ vanish. Recursion (7) now operates linearly on (13). In (8) the channel from $B_n$ has first term $B_n\Delta_n(T,(1+z)T)$, and all subsequent terms have order at least $n+(p-1)\alpha$, with $\alpha=p^{v_p(n)}$: in $\Delta_n(T,U)$ every power of $U$ is at least $\alpha$, and the substitution for $U$ has order at least $p$. The same observation shows that the channel of $U h^P$ has no subsequent terms in range.

For the exceptional channel the next term matters. Up to degree $M+3a$ its entire contribution in (8) is

```math
                   B\Delta_{n_*}(f,g)-BH\,T^{M-P}h(f,g)^a .
 \tag{14}
```

Indeed $\Delta_{n_*}(T,C_{ji})$ contributes first $-T^{M-P}C_{ji}^a$, by $n_*/a\equiv1\bmod p$. Using (5), all remaining terms start at least at $n_*+2(p-1)a>M+3a$, including any second iteration of (7). The sign follows from the minus in (8) and the minus on $D$ in (7).


Combine (14) and $Uh^P$ by leaving $(U-BH)h^P$ in the ordinary list of channels and setting aside the expression

```math
             K=B\Delta_{n_*}(f,g)+BH\big(h(f,g)^P-T^{M-P}h(f,g)^a\big).
 \tag{15}
```

For $f=T,\ g=(1+z)T$ and every $z\in Tk[[T]]$, this has order at least $M+2a$: the first term does by its root multiplicity $(p+1)a$; in the second the constant coefficients of the normalized powers cancel over the prime field and $h(1,1+z)$ has no linear term in $z$. More generally $K$ has this order for any parameters $f,g,f+g$, since the derivatives of $h$ at their two nonzero linear coefficients vanish, and the first term has the same multiplicity at every allowed tangent ratio.

Consequently the remainder of (8), after removing **only** $K$, vanishes through $M+2a-1$. If any $B_n$ for $n_*<n<M$ remains, take the first one. Its leading normalized polynomial is the same as in §3, since $(U-BH)h^P$ does not yet contribute. Estimate (11) now gives a contradiction. Then $(U-BH)h^P$ is the only possible term in degree $M$, so using suitable constant slopes as in §3 gives $U=BH$.

For later use, through degree $M+3a$ and at $f=T,\ g=(1+z)T$, $z=cT+dT^2+\cdots$, we have

```math
 \begin{aligned}
 [T^{M+2a}]K&=(-B/2+BH/4)c^2,\\
 [T^{M+3a}]K&=(-B/2+BH/2)cd-BHc^3/4 .
 \end{aligned}
 \tag{16}
```

There is no term between these degrees. In fact $h(1,1+z)=h(1,1)-z^2/4+z^3/4+O(z^4)$, and in $\Delta_{n_*}(1,1+z)$ the only term of positive degree at most $(p+2)a$ is $-z^{(p+1)a}/2$, by the digit expansion $(1+z^a)(1+z^{pa})^{p-1}$ and its counterpart with 2 in place of 1.

## 5. The smaller interference scale

In the remaining channels write $n=M+j$; thus $0<j\le3a$ and $p-1\mid j$. Here

```math
 \alpha=p^{v_p(j)},\qquad \beta=p^{v_p(j-\alpha)} .
```

In fact $j\ne\alpha$ by the congruence, $j\ge(p-1)\alpha$, and $(j-\alpha)/\beta$ is a positive integer congruent to $-1\bmod(p-1)$. Hence $j\ge(p-2)\beta+\alpha$ and $\alpha,\beta\le a/p$ since $j\le3a$. These are exactly the parameters of §3 since $j<M$.

**Through $M+2a-1$.** We claim the only indices with $j\le2a$ that can occur are

```math
                       j=2a-2\alpha,\qquad \alpha\le a/p .
 \tag{17}
```

To see this, take the smallest surviving $j$ in the list after setting aside (15). If $\alpha<\beta$, then $2a-j=l\beta-\alpha$ with $l\ge1$ and $l\equiv3\bmod(p-1)$, so the gap is at least $3\beta-\alpha$. This exceeds $p(\alpha+\beta)/(p-1)$. If $\alpha=\beta$, the gap is a positive multiple of $\alpha$ with multiplier congruent to $2\bmod(p-1)$. Unless (17) holds it again exceeds the bound in (11) after subtracting $n$. Thus all other possibilities are ruled out by (9). The channel at (17) itself vanishes below $M+2a$ on the chosen parameters: its first term has multiplicity $2\alpha$, and its recursion begins in degree at least $M+2a+(p-3)\alpha$. Remove it and repeat. This proves the claim.

The next two coefficients of the channel (17) are especially simple. For $z=cT+dT^2+\cdots$ they are the corresponding matrix times

```math
 \begin{array}{c|c}
 \text{degree}& \text{coefficient}\\ \hline
 M+2a & 3c^2/2\\
 M+2a+\alpha & 3cd-3c^3 .
 \end{array}
 \tag{18}
```

There is nothing in between. Indeed $n/\alpha\equiv-2\bmod p$, so the normalized coefficients of $z^{2\alpha}$ and $z^{3\alpha}$ are $\binom{-2}{2}/2$ and $3\binom{-2}{3}/4$. The recursion starts too late to affect either coefficient.

We need one more consequence of (9). Let $b$ be any power of $p$ with $1\le b\le a$. If the sum of channels with $2a<j\le2a+b$ vanishes below $M+2a+b$ on the chosen parameters, **all these channels have zero matrix**. In fact $j=2a+b$ is excluded by congruence. For $0<j-2a<b$, one has $\alpha<b$ and $\beta\le b$: the difference $j-2a-\alpha$ is nonzero by the same congruence and has absolute value $<b$. Thus $2a+b-j$ is at least $3\alpha$ if $\alpha=\beta$, and at least $4\beta-\alpha$ if $\alpha<\beta$. In the latter case write the gap as $l\beta-\alpha$ and use $l\equiv4\bmod(p-1)$, $l>0$. Both bounds strictly exceed $p(\alpha+\beta)/(p-1)$. Applying (9) to a first surviving channel proves the assertion.

Suppose now that some matrix in (17) is nonzero. Choose the smallest $\alpha$ for which this happens. Up to degree $M+2a+\alpha-1$ the combined contribution of $K$ and the channels (17) is concentrated at $M+2a$, and its coefficient there must be zero since later channels cannot contribute. The preceding paragraph with $b=\alpha$ removes all later channels through $M+2a+\alpha$. But at this final degree (18) with $c=1,d=0$ gives a nonzero matrix times $-3$, a contradiction. Both cutoffs allow this test. This proves the disappearance of (17).

At $M+2a$ formula (16) gives $B(2-H)=0$. At the shorter cutoff this forces $B=0$ by hypothesis. At the longer one, (16) now vanishes strictly below $M+3a$. The preceding gap argument with $b=a$ removes all later channels, and the second line of (16) with $c=1,d=0$ gives $BH=0$, hence $B=0$ without a hypothesis. At the shorter cutoff the same gap argument with $b=a/p$ removes all later channels when $r\ge3$; for $r=2$ there are none.

We conclude $U=BH=0$ and (6) vanishes through the required order. The corresponding bud map agrees on every parameter and hence everywhere. Uniqueness follows since the values on $\gamma_i(T)$ determine the coordinate map. This proves (2).

## 6. Sharpness for unrestricted tangent operator

For one less than the long cutoff, take height-one Cartier lattices over $\mathbf Z_p$ with

```math
 F=2,\qquad F'=2+c p^{r-1},\qquad
                  c\,2^{r-1}\equiv2\bmod p ,
```

and $V=p/F$, $V'=p/F'$. As in [V, §§2–3] these define connected groups. The order-$M$ buds are different by (3), since on the cyclic group of order $p^{r+1}$ the two scalars for $V$ differ at valuation $r$. Let $\gamma,\gamma'$ be the corresponding generators. In (4), written with typical curves using the Witt sum, the primed carries differ from the unprimed ones by precisely $2\gamma'(h^P)$ after replacing the unprimed generator by the primed generator. Indeed $F'-F$ acts on $h$ as $c(F')^{r-1}$ on $h^P$, and the corresponding differences on $S_j$ for $j\ge2$ vanish by degree.

Use $\Phi$ of [S, (11)–(12)], which we recall. For $f=uT+vT^2+wT^3+\cdots$ put, through degree $p^2+2$,

```math
 \Phi(f)=T^{p^2-p}f-(3-2u^{p-1})vT^{p^2+1}
             -(u^{p-2}v^2+2(1-u^{p-1})w)T^{p^2+2}.
```

It is equivariant for all substitutions with nonzero linear term, and its additive difference on $f,g$ is $2(T^{p^2-p}h-h^p)$. Raise to power $a$: the precision becomes exactly $N_{\rm all}-1$ because $a(p^2+3)=N_{\rm all}$. Then

```math
             \gamma(f)\longmapsto \gamma'(f)+\gamma'(\Phi(f)^a)
 \tag{19}
```

is an equivariant isomorphism. Indeed the extra term on the left in the Witt sum relation has additive difference $2(T^{M-P}h^a-h^P)$, which pays exactly the $-2h^P$ discrepancy of the carries together with $2\Phi(h)^a=2T^{M-P}h^a$ on the right. Higher carries do not see the correction. These relations suffice, by the same finite-filtration argument as in [S, §2]: on generators $\gamma_i(f)$ with $f\in I^j$ they impose additivity modulo the next layer and identify each successive quotient with the tangent layer. The extra term raises each nonzero order or vanishes, so (19) is triangular. The isomorphism descends to every smaller disk.

## 7. Sharpness with nilpotent tangent operator

For $r=2$ use [S, §6]; henceforth assume $r\ge3$ and put $b=a/p$. First construct two groups. On a free lattice with basis

```math
             x,Fx,F^2x,y,Fy,\qquad V^i x,V^i y\quad(1\le i\le r)
```

use the indicated shifts, reverse steps given by $FV=VF=p$, and

```math
 \begin{aligned}
 F^3x&=-V^r x+ V^{r-1}Fy,&
 F^2y&=-V^r y+eV^{r-1}Fx,\\
 V^{r+1}x&=-pF^2x+pV^{r-1}y,&
 V^{r+1}y&=-pFy+epV^{r-1}x .
 \end{aligned}
 \tag{20}
```

Here $e$ is a unit. These rules give $FV=VF=p$ also at the four ends. Both operators are nilpotent modulo $p$, so this is a connected Dieudonné lattice as in [V]. The first five vectors give a tangent basis; $H$ has two nilpotent chains of lengths three and two. Distinct residues of $e$ give nonisomorphic order-$M$ buds. In fact (3) recovers $F$ modulo $V^r$ by dividing $p$ by $V$, and $F^3\mathcal M\subset V^{r-1}\mathcal M$. On $Q=\mathcal M/V\mathcal M$ one thus knows $D_0=V^{1-r}F^3$, which takes $x,y$ to $Hy,eH^2x$ respectively and kills $HQ$. The composition

```math
 Q/\ker H^2\xrightarrow{D_0}(\ker H\cap HQ)/H^2Q
                    \xrightarrow{Hz\mapsto D_0z} H^2Q
```

is $eH^2$, as in [S, §6].

Choose any such pair, with tangent bases $\gamma,\gamma'$ written as rows. Up to $V^r$ they satisfy

```math
          F\gamma=\gamma H+(V^{r-1}\gamma)R,\qquad
          F\gamma'=\gamma'H+(V^{r-1}\gamma')R',\qquad R-R'=HS\bmod p
 \tag{21}
```

for some matrix $S$: the only changed column is a multiple of $Fx$ in the last digit. Use the same integral $H$ on both sides, taking the indicated Jordan entries.

We give the isomorphism through degree $N_{\ne2}-1=M+2a+b-1$. The two interfering indices from §§4–5 are now used constructively. Let $f=uT+vT^2+wT^3+\cdots$, and set

```math
 \begin{gathered}
  d_2=(1-u^{p-1})v,\qquad d_3=(1-u^{p-1})w,\qquad q=u^{p-2}v^2,\\
  U_1=T^{M+a},\qquad U_2=T^{M+2a},\qquad Z=T^{M-P},\qquad j_0=M+2a-2b,\\
  E(f)=Z f^a-vU_1-qU_2,\qquad
  L(f)=uT^{j_0}-2vT^{j_0+b}+(-2w+3q)U_2,\qquad
  J=(SH/2-S)/3 .
 \end{gathered}
```

Define the following assignment, where the terms in the second line are in the additive high layers:

```math
 \begin{aligned}
 \gamma(f)\longmapsto\ &\gamma'(f)+\gamma'(f^P)S\\
     &-\gamma'(E(f))S+\gamma'(d_2U_1+d_3U_2)SH+\gamma'(L(f))J .
 \end{aligned}
 \tag{22}
```

Use fixed integer lifts for all multipliers, in particular the same lift of $S$ each time. The first correction need not be killed by $p$.

**Equivariance.** On parameters $E(f)=f^{n_*}$ and $L(f)=f^{j_0}$ by direct binomial expansion: $n_*/a=p^2-p+1$ and $j_0/b=p^3+2p-2$. Also $d_2=d_3=0$. If $u=0$, take a substitution $z=sT+tT^2+\cdots$, $s\ne0$. For an expression $A$ write its error as $A(f(z))-A(f)(z)$. The three expressions $E(f),d_2 U_1+d_3 U_2,L(f)$ then have respective errors

```math
                          2stvU_2,\quad stvU_2,\quad -6stvU_2 .
```

For example $Z(z)=Z-(t/s)T^M$ up to terms of order at least $M+P$, and $U_1(z)=s^2 U_1+stU_2$ in range. Also $T^{j_0+b}$ substitutes to $s^2 T^{j_0+b}-stU_2$. Using $[T^3]f(z)=2stv+s^3w$ gives the three errors. Their combination is zero since $-2S+SH-6J=0$.

**Additivity.** Write $\Delta$ for additive difference on the arguments $f,g$, and $h=S_1(f,g)$. The primed replacement of the original Witt carries differs from the actual primed carries by $\gamma'(h^P)(R-R')$, by (21); higher carries are unchanged because the differences are in $V^{r-1}$ and $p^2P=pM$. The additive difference contributed by $\gamma'(f^P)S$ is exactly $\gamma'(h^P)HS$, paying this discrepancy. On the argument $h$ itself the added terms of (22) give, after the multiplier $H$, the high-coordinate value

```math
                    (h^P-Zh^a)SH .
```

They vanish on higher carries. By the two coefficients $[T^{p+1}]h=-\Delta d_2$ and $[T^{p+2}]h=-\Delta d_3-\Delta q/2$, this last value equals

```math
              \big((\Delta d_2)U_1+(\Delta d_3+\Delta q/2)U_2\big)SH .
```

But $\Delta E=-(\Delta q)U_2$ and $\Delta L=3(\Delta q)U_2$. Thus the second line of (22) contributes exactly this amount, by $S+3J=SH/2$. This verifies all the defining relations. The assignment is triangular with identity on successive layers, so it is an isomorphism and descends to all shorter disks. This completes the sharpness proof.
