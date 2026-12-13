# An integer interval with a cyclic subgroup of index two
## Exact thresholds from a seven-step obstruction and an additive array

> **导读**　同一有限域、同一维数、同一伽罗瓦 CM 域里，生成宽度可逐个取遍 1 到常数倍平方根的整数，配对的另一侧恒为 1。伽罗瓦群已有指数二循环子群。每对的未过滤普通张量谱相同；不声称不同整数之间也同谱。本文为研究稿，未经同行评议。

The [full interval theorem](a-full-square-root-interval-for-complementary-tate-thresholds.md) [P] gives every small multiple of the square root against threshold one, using a substantial nonabelian 2-group. The [index-two construction](an-index-two-cyclic-subgroup-and-the-first-dihedral-gap.md) [I] gives a separation on this scale with a single dihedral factor of order eight, without specifying the integer on the hard side. Here we obtain both features simultaneously. Two details are important: the rounding is done on **prefix sums**, and the final integral lifting uses **additive**, not arbitrary, rectangular arrays.

### 1. Statement

For a lattice in labelled coordinates let J be the least positive integer j for which lattice vectors of maximum norm at most j generate it over the integers. For an ordinary geometrically simple abelian variety over a field of size Q, choose one Frobenius root $\alpha_i$ from each conjugate pair. As in [the dihedral paper](a-dihedral-obstruction-for-cyclic-by-eight-cm-fields.md) [D], §1, write

```math
L_t=\{b\in\mathbf Z^g:\prod_i(\alpha_i/\sqrt Q)^{tb_i}=1\},
 \qquad J_t=J(L_t).
```

Here t is a field-extension degree. The [signed-count criterion](quadratic-extension-amplification.md), §1, identifies the width with the source self-product threshold for arithmetic Tate classes, using linear combinations, cup products and homomorphism pullbacks and pushforwards with arbitrary intermediate powers.

**Theorem.** For absolute constants $M,m_0,c_0>0$, with M an odd squarefree integer, let $m\ge m_0$ be any integer prime to $2M$, and put $g=4Mm$. For every prime p there are one finite field of characteristic p and one Galois CM field E with

```math
\operatorname{Gal}(E/\mathbf Q)=D_8\times C_{Mm},
          \qquad |D_8|=8,
```

such that **every** integer

```math
1\le j\le c_0\sqrt m
```

is realized by a pair of ordinary geometrically simple principally polarized abelian varieties over this finite field, of dimension g. They have the following properties.

* Every positive power of every Frobenius generates E. The entire list, two varieties per j, is pairwise nonisogenous even over the algebraic closure.
* For every $t\ge1$ the two relation lattices in the pair are saturated integral orthogonal complements of rank $g/2$ with

```math
(J_t,J_t')=(j,1).
```

Each has a full independent system of width one.
* With the indicated labels, at every modulus the two unfiltered relation-code tensors agree on all cut ranks and all ordinary characteristic-zero tensor spectral values. This comparison is **within** each pair, not across j.

Complex conjugation is the central commutator of the dihedral factor. The rotations times the odd factor form a cyclic subgroup of index two. By [I, §§1–2], if we restrict m to be squarefree, the dimensions still have positive lower density and in the same dimensions an abelian Galois CM field of degree $2g$ allows only saturated width one in this setting. The constant M below is large; no minimal dimension is asserted.

### 2. Flatness at a prescribed mean

Put

```math
R=\mathbf Z[X]/(X^m-1),\quad X^*=X^{-1},\quad
 \Phi=\sum_{i=0}^{m-1}X^i,\quad T=\sum_{i=0}^6X^i,\quad
 \epsilon v=v(1).
```

The norm on R is on coefficients. The constant M will be divisible by 105. For an integer $S\ge1$ with $1470S\le c_1\sqrt m$, for an absolute sufficiently small $c_1>0$, we use

```math
\begin{gathered}
 A_x=0\ (0\le x\le6),\qquad A_x\in\{-1,1\}\ (7\le x<m),\\
 A(1)=1470S,\qquad |A(\rho)|\ge1470S\quad(\rho^m=1).                \tag{1}
 \end{gathered}
```

Indeed take the [flat Littlewood polynomial](https://annals.math.princeton.edu/2020/192-3/p06) of degree $m-1$ as in [P, §2], with modulus in $[\delta\sqrt m,C\sqrt m]$ on the unit circle. Make the value at one positive, and zero the seven positions. Write B for this polynomial with seven holes. Its sum is even, so for $c_1\le\delta/4$ and m sufficiently large we must flip a nonnegative integer $k_1=(B(1)-1470S)/2=O(\sqrt m)$ of its positive entries. Choose uniformly from the positive positions. At nontrivial m-th roots their indicator has Fourier value $(B(\rho)-T(\rho))/2$, so the expected change is $O(1)$. The bounded-difference estimate of [P, §2] gives fluctuations $O(\sqrt{k_1\log m})=o(\sqrt m)$ simultaneously at all these roots for some choice: the same transposition coupling applies on the positive set alone. This proves (1), uniformly in S. The signs need not be chosen in the same way for different S.

Multiplication by T is injective and $TR=\{v:7\mid\epsilon v\}$, since $T(1-X)=1-X^7$ and 7 is prime to m. Put $P=A/T\in R$, so $\epsilon P=210S$. For each prefix of P let its sum have representative in $[0,209]$ modulo 210, including the empty and full prefixes, whose representatives are zero. Take H to be the successive differences of these representatives. Then

```math
\epsilon H=0,\quad H\equiv P\bmod210,\quad
 \left|\sum_{x\in I_0}H_x\right|\le209
             \quad\text{for every cyclic interval } I_0 .          \tag{2}
```

The last statement includes wrapping intervals since the total is zero. Also $A\equiv\Phi+T\bmod2$ and T is invertible modulo two, so

```math
H\equiv P\equiv1+\Phi\bmod2.            \tag{3}
```

### 3. The residue space and its kernel

We recall the spaces of [I, §3]. Use the four representatives $W_{s,t}e_j=(-1)^{tj}e_{s+j}$ of the signed elements of $D_8$, with $s,t,j$ in the two-element field; indices in these formulas are local. Extend functions on the representatives oddly to the group. The matrix transform, also with cycle and $Y=C_7\times C_{15}$ variables, is

```math
N_{s+j,j}=F_{s,0}+(-1)^jF_{s,1},
 \qquad N_{i,0}\equiv N_{i+1,1}\bmod2 .                          \tag{4}
```

The congruence characterizes integrality of F among integral N. The transform is an orthogonal similarity. In particular $\|N\|_\infty\le2\|F\|_\infty$, and each F entry is one half of a sum or difference of the indicated two entries.

Let I denote the six order-seven characters of Y and K its six characters of order three or five. At cycle frequency $\rho=1$ use the full matrix for I and zero for K. Otherwise, including all remaining Y frequencies at $\rho=1$, use the row line $(P,1)$ at trivial Y frequency and $(H,1)$ at nontrivial Y frequency, evaluating at $\rho$. This defines U; let V be its orthogonal complement. They have equal dimension and are rational. Write $\Lambda_U,\Lambda_V$ for the full integral intersections in **function** coordinates. By [I, §3] the generators of $\Lambda_V$ have width bounded by an absolute $L_0$: that proof uses (3), $\epsilon H=0$, the uniform bound on H and $TP=A$, with $P-H$ divisible by 210. It does not require any larger lower bound on $A(1)$.

Before imposing parity, the integral matrices in U are precisely

```math
\begin{aligned}
 N_{i,1,y}&=v_{i,y},\qquad b_i=\sum_{y\in Y}v_{i,y},\\
 N_{i,0,y}&=H v_{i,y}+(P-H)b_i/105+d_{i,y}\Phi.                  \tag{5}
 \end{aligned}
```

Here $v_{i,y}\in R$, its augmentations as a vector on Y vanish on the frequencies K, and the integers $d_{i,y}$ are supported in Fourier space on I. In fact the first two terms on the right implement the row lines. The zero sector imposes the stated vanishing; the full sector adds precisely the last term, with integral coefficients since all earlier terms are integral. In particular

```math
\sum_y N_{i,0,y}=P b_i.
```

Define

```math
\theta(F)=(\epsilon b_0,\epsilon b_1)\bmod7\ \in\mathbf F_7^2.
```

**Lower bound.** If a component of $\theta(F)$ is nonzero, put $w=T^{-1}b_i$ over the rationals. Step-seven differences of w are integral, so all its coefficients are congruent modulo one. Their common class is killed by seven and is nonzero since $b_i\notin TR$. Hence $\|w\|_2\ge\sqrt m/7$. By (1) and Parseval,

```math
210\|F\|_\infty\ \ge\ \|P b_i\|_\infty
       =\|Aw\|_\infty\ \ge\ m^{-1/2}\|Aw\|_2
       \ \ge\ 1470S/7=210S .                                      \tag{6}
```

**Uniform generation of the kernel.** First ignore parity but retain the two zero residues. In either row:

* All translates of $v_y=1-X^7$ at a single y generate the augmentation-zero changes; $P(1-X^7)=A(1-X)$ is bounded.
* The augmentation vectors $r\in\mathbf Z^Y$ vanishing on K with total divisible by seven form a fixed lattice. For each vector of a fixed basis put $v_y=r_y$ at cycle position zero and in one slot add $(\sum r_y/7)(T-7)$. This preserves the augmentations and makes the total $(\sum r_y/7)T$.
* Use a fixed integral basis of the d space.

These are bounded in (5) by absolute constants. To impose (4), (3) first gives $\epsilon v_{i,y}\equiv d_{i+1,y}\bmod2$ by augmentation. Remove the paired words $N_{i+1,0,y}=N_{i,1,y}=d_{i+1,y}\Phi$, using the fixed basis. They are allowed because their Fourier support is in the full sector, and their residue vanishes by the zero Y mean. We are left with d zero and all augmentations even. Now both rows of v agree modulo two. Use the first generators in both rows identically to kill this common parity: these words satisfy (4) and the translates span the augmentation-zero subspace modulo two. All entries are then even. Halving still gives zero residues since seven is odd; use the generators before parity and double each to return to (4). This proves integral generation of $\ker\theta$ in width at most an absolute $L_1$.

### 4. Two lifts within constant additive error

Choose $0\le l<30$ with $m-7l\equiv0\bmod30$. Put $L=(m-7l)/15$, a positive even integer for sufficiently large m. Partition the cycle into 15 consecutive intervals indexed by $b\in C_{15}$, the first of length $L+7l$ and the others of length L. For $y=(a,b)$ take $v_y$ to be the indicator of interval b if $a=0$, and zero otherwise; then subtract $lT$ in the first slot $y=(0,0)$. Thus

```math
\sum_y v_y=\Phi-lT,\qquad
             \epsilon v_{a,b}=L\mathbf1_{a=0}.
```

The augmentations are even and vanish on K in Fourier space. Take $v_{0,y}=v_y,\ v_{1,y}=\pm v_y,\ d=0$. Both choices satisfy (4) by (3) and the even middle multiplier in (5). Their residues $(m,\pm m)\bmod7$ are independent.

For the positive row,

```math
(P-H)(\Phi-lT)/105
                     =2S\Phi-l(A-HT)/105.                         \tag{7}
```

The last term has bounded coefficients. So does each $Hv_y$: convolution with an interval sums H over a cyclic interval, and the correction involves at most 29 copies of $HT$. The other row only changes sign. Thus column zero in (5) is bounded by $2S+O(1)$, column one by 30. Inverting (4) gives width at most $S+L_2$ for an absolute constant $L_2$. These two lifts together with the kernel generators generate **all** of $\Lambda_U$. In particular, for the unsliced space

```math
S\le J(\Lambda_U)\le\max(L_1,S+L_2).
```

The bounded error, rather than just a multiplicative estimate, is what permits an exact interval.

### 5. From bounded error to exact width

Take three auxiliary cyclic variables of lengths $h,k,11$, with $k=h+10$, as in [I, §4]. They are odd squarefree, pairwise coprime and prime to 105. Require h and k also prime to 11. By that elementary sieve we may fix h sufficiently large for [I, §§4–5] and

```math
h>\max(L_0,L_1,L_2+1).
```

All constants on the right are independent of h. Require m prime to the auxiliary lengths. For our target j choose

```math
S=11h(j-1)+1.                          \tag{8}
```

Fix $c_0\le c_1/(1470\cdot11h)$; thus (1) is available.

At trivial frequency in all three variables, $\mathcal U,\mathcal V$ use U,V. At a single active (nontrivial) h or 11 frequency, give the full space to $\mathcal U$, zero to $\mathcal V$; at a single active k frequency, do the reverse. At two or more active frequencies, give pure column one of (4) to $\mathcal U$, pure column zero to $\mathcal V$. These are rational orthogonal complements of half rank since $(h-1)+(11-1)=k-1$. The proof of [I, §4] applies to $\mathcal V$ without change: the only bounded input needed is $L_0<k$, and it gives integral width one.

For a word in $\mathcal U$ sum over h and 11 **at fixed k position**. This is independent of that position since a lone k frequency is forbidden. It gives a word in $\Lambda_U$, whose residue is not identically zero as a function on the enlarged lattice: a constant lift multiplies the residue by $11h$, prime to seven. Thus by (6) the generating width is at least

```math
\left\lceil S/(11h)\right\rceil=j.
```

**An additive array lemma.** Every integer a with

```math
|a|\le11h(j-1)+h                           \tag{9}
```

is the total of an $h\times11$ integral array of entries $c_r+d_u$ in $[-j,j]$. By negation take $a\ge0$. Choose $0\le t_0\le10$ with $a-ht_0$ divisible by eleven, and let d be a length-eleven zero-one list with $t_0$ ones. Choose the h integers $c_r$ with sum $(a-ht_0)/11$. This sum is at least $-jh$. For $t_0>0$ it is at most $(j-1)h$ by (9), so take all $c_r$ between $-j$ and $j-1$; for $t_0=0$ it is at most $jh$, so the upper endpoint j is allowed instead. This proves the lemma including $j=1$.

Apply the lemma to each function entry of each generator from §§3–4, which satisfies (9). This gives words of width at most j, constant on k, in $\mathcal U$: their total over h and 11 lies in U, either lone variable is unrestricted, and additivity makes their mixed terms vanish. **Arbitrary** arrays of the correct total would not have sufficed.

Sum all eleven translates of each such word in the length-eleven variable. The result is constant in that variable and in k; its h slices sum to the original generator. The kernel of h summation in this sector is generated by differences of ordinary coordinate vectors between two h slots, allowed in width one. We have therefore generated all integral words with only h varying among the auxiliary variables, including all constant lifts. Interchanging h and eleven gives the same assertion for eleven varying. With only k varying the word must be a constant lift.

For clarity, to obtain all remaining sectors integrally, retain one auxiliary variable and split each other variable of length q using the operators $\mathbf1\sum$ and $q\,\mathrm{id}-\mathbf1\sum$. The four outputs sum to the product of the two lengths times the input. At every split variable, use the all-ones basis in the constant space and differences against the basepoint in the augmentation-zero space. These are bases of the respective full integral intersections. The residual prescription on the retained variable depends only on which split variables are active, so the coefficients in these bases satisfy it. When neither is active we have just treated the problem. Otherwise the two prescriptions at trivial and nontrivial retained frequency are nested among zero, pure column and full. The column condition in function coordinates is simply equality or opposite equality of the two entries for each s; all three lattices have width-one generators. If the trivial prescription is smaller, use one-slot words in the smaller space and differences between slots from the larger. If the trivial prescription is larger, use constant words from it and one-slot words from the smaller, since differences of slices must lie in the smaller space. Multiplication by the split bases preserves the width of each generator. Finally the three products of two lengths have gcd one. Bézout thus gives the full integral generation assertion, proving

```math
J(\Lambda_{\mathcal U})=j,\qquad
                   J(\Lambda_{\mathcal V})=1.                      \tag{10}
```

### 6. All pairs on one field

We explain precisely why the simultaneous arithmetic construction of the signs costs only a constant factor here. In [I, §5], the base signs are

```math
f_0(s,t,x)=
   \begin{cases}
     A_x+(-1)^tT_x&\text{for }\mathcal U,\\
     (T^*)_x-(-1)^t(A^*)_x&\text{for }\mathcal V .
   \end{cases}
```

They are signs with the correct t dependence at zero and rank one at every cycle frequency. The nontrivial Y corrections use only H, its first differences and a constant cycle vector with the fixed rational Y projectors, uniformly bounded by (2). The one-active and several-active constructions there use just the support and rank assertions for $f_0$ and the coprimality of the lengths with $105m$. Thus that proof applies with its sign-list length bounded solely in terms of $h,k,11$, not j or m. Take the same final prime z as there, large enough for every list, and

```math
M=105\cdot h k\cdot11z.
```

The last z variable is unrestricted spectrally, hence in function coordinates gives independent copies of the lattices in (10); this preserves the widths by insertion and projection of slices. The sign assembly of [I, §5] gives **one** sign function on each side whose left translates span the prescribed rational space. The oriented separation there holds verbatim: a sole owned variable admits all matrix entries and all cycle, Y and z frequencies; its primitive character and its square separate its coordinate and the global sign, and mixed pure-column frequencies detect the other auxiliary positions. In particular distinct oriented positions give distinct sign columns, even allowing the two opposite orientations.

No two tables in this entire construction can be right translates. Within a j, their ranks differ at a sole active h frequency, a rank preserved by right translation. Across different j, right translation is an integral signed permutation commuting with all left translations, so preserves the unordered pair of generating widths of the span's full integral intersection and its integral orthogonal complement. Those unordered pairs are $\{j,1\}$, counting multiplicity. This also distinguishes the **easy** tables from one another although every one has width one.

Apply [D, §7] and [I, §6] **once**, to the fixed group $D_8\times C_{Mm}$. As there, use [Fehm–Legrand, Theorem 1.1 and §2.3](https://arxiv.org/pdf/2011.07536#page=1) with splitting at p, a different odd prime and infinity, followed by the central imaginary quadratic twist. This gives a Galois CM field E split at p, with a finite prime ramifying over its maximal real subfield. For one choice of a prime $\mathfrak p$ above p and one principal power $\mathfrak p^a=(\gamma)$, take for every table

```math
Q=p^a,\qquad
        \pi_f=\prod_{\sigma:\,f(\sigma^{-1})=1}\sigma\gamma.
```

The norm $\operatorname{Nm}_{E/\mathbf Q}\gamma=Q$ is positive; opposite orientations use complementary factors. At $w\mathfrak p$ the valuations divided by a of the conjugates $\tau\pi_f$ are $(1+f(w^{-1}\tau))/2$. Thus every power still separates all conjugates, and two tables cannot yield conjugate powers even after extension. The valuation-zero relations after normalization are exact: writing the normalized product with integer exponents, each $w\gamma$ occurs to half their total, an integer, so the product is one. The annihilator of either sign span therefore gives the other lattice at every extension degree, without an additional phase restriction.

The ordinary [Honda–Tate realization](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) and the finite ramification criterion of [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) give simple principally polarized representatives; simplicity persists since every power generates E and remains ordinary. All the asserted nonisogenies follow as above. Finally both lattices are spanned rationally by signs, and the unfiltered tensor conclusion follows from exact duality at composite as well as prime moduli in [the half-rank paper](the-square-root-exponent-at-half-rank.md), §§2,8. No identification of the filtered images, or of the priced tensor models, is asserted.
