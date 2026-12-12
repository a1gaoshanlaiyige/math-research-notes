# Switch circuits and their shadows
## A uniform square-root rank loss in the lower bound for abelian Tate source powers

选一个权重为一的二进制位作为开关。低权矩阵的一条极小依赖可以覆盖整个边界层的下影，从而把起始幂次下界中的多项式损失收窄到秩的平方根。

[1 · 循环约化](cyclic-primary-reduction.md)　[2 · 高斯修补](clipped-gaussian-repair.md)　[3 · 秩的过渡](rank-transition.md)　**4 · 开关回路**

### 1. The estimate

Use the setup of [The complete rank transition for abelian Tate source powers](rank-transition.md), abbreviated [R]. Thus $J(X)$ is the first positive j for which the arithmetic rational $\ell$-adic Tate classes on the powers through j generate those on all powers under linear combinations, cup products, homomorphism pullbacks and pushforwards over the base. Intermediate powers and depth are unrestricted. The prime $\ell$ is different from the characteristic p. Write $J_{\le r}(D;p)$ for the maximum over base-isotypic X in characteristic p of dimension at most D with abelian Frobenius splitting group of generator rank at most r.

With natural logarithms, set

```math
L=\log D,\quad \tau^2=L(\log(2\tau)-1)\quad\text{(large root)},\qquad
 d=\min\{r,\lfloor L/\tau\rfloor\},\quad T=L/d,\qquad
 A_d(D)=\sqrt D\, e^{-T/2}(2T)^{-(d-1)/2}.
```

We improve the unspecified polynomial in the rank in the lower bound of [R] to give, with absolute constants for all sufficiently large D, all $r\ge2$ and every p,

```math
\boxed{\displaystyle
     A_d(D)/\sqrt d\ \ll\ J_{\le r}(D;p)\
                    \ll\ A_d(D)\sqrt{d\log(2T)} .}                          \tag{1}
```

The upper bound is unchanged. The lower bound holds at **each** integer rank $2\le d\le L/\tau$, with rank exactly d. In every sufficiently large dyadic dimension we give ordinary geometrically simple principally polarized examples, with 2-group splitting field, and the lower obstruction persists under base extension and arbitrary geometric homomorphisms.

Write $J_{\rm ab}(D;p)$ for the same maximum without a rank constraint, still in the base-isotypic setting. In this case we obtain

```math
\boxed{\displaystyle
    \sqrt{\log(2\tau)}\,\sqrt D\,e^{-\Psi(L)}
       \ \ll\ J_{\rm ab}(D;p)\
       \ll\ \tau\sqrt D\,e^{-\Psi(L)},\quad
      \Psi(L)=\tfrac12(\tau+(L/\tau)\log(2\tau)).}                           \tag{2}
```

Indeed for $d=\lfloor L/\tau\rfloor$ the stationary-point estimate in [R, §2] gives $A_d(D)\asymp\sqrt{\tau D}\,e^{-\Psi(L)}$ and $\tau/d\asymp\log(2\tau)$.

The combinatorial mechanism is different from the deletion trees in [R]. We use a circuit in a binary matrix of subset relations. With one distinguished bit, the **entire shadow** of a weight level, rather than that level itself, is the relevant lower bound on circuit size. To make this useful even when the digit lengths are huge compared with the rank, we change the orders of a few cyclic factors. This pays for exact weight adjustment by a binary expansion while the main mass is still estimated by an ordinary two-variable second-moment argument.

### 2. A binary switch lemma

Give a finite set of bits positive integer weights, one distinguished bit $\tau_0$ having weight one. Let $w(x)$ be the sum of the weights in bit subset x. On the **other** bits put

```math
I_0=\{x:w(x)<k\},\quad I_1=\{x:w(x)<k-1\},\quad
                S=I_0\setminus I_1,\quad
        \downarrow S=\{x:\ x\subseteq s\text{ for some }s\in S\}.
```

Assume $S\ne\varnothing$ and the full other-bit set $*$ is outside $I_0$. Let M be the matrix over $\mathbf F_2$ with columns indexed by all bit subsets, rows indexed by the bit subsets of weight $<k$, and entries $\mathbf1_{u\subseteq x}$. We claim that M has a column circuit of size at least $|\downarrow S|$ on which a row of weight exactly k has nonzero pairing with the circuit vector. Here a circuit is a minimally dependent set of columns.

Write $M_i$ for the analogous subset matrix with rows $I_i$ on the other bits only. The indicator columns labelled by $I_i$ form a basis, by triangularity. A pair $(a,b)$ of coefficient functions on the layers $\tau_0=0,1$ is in the kernel of M exactly when

```math
M_0(a+b)=0,\qquad M_1 b=0 .                          \tag{3}
```

Let f be the unique dependence on $I_0\cup\{*\}$, with $f(*)=1$. Its support J contains every s in S, since the row s there sees only s and $*$. Take a subset $S'\subseteq S$ and set

```math
b_x=\sum_{s\in S'}{\bf1}_{x\subseteq s}
                                  \quad\text{in }\mathbf F_2 .
```

Every row in $I_1$ pairs to zero with b: a proper subface has an even number of intermediate subsets. Hence $(f+b,b)$ obeys (3). It is a circuit vector. Indeed any kernel pair $(a',b')$ supported in it has $a'+b'$ supported in $I_0\cup\{*\}$, so that sum is zero or f. In the zero case $a'=b'$ is supported on $D_0=\operatorname{supp}(b)\setminus J\subseteq I_1$, forcing it to vanish. Subtract the original pair for the other case.

Its support has size $|J|+2|D_0|$. Including each s independently with probability one half gives mean size $|J|+|\downarrow S\setminus J|\ge|\downarrow S|$. A maximizing set $S'$ can be taken nonempty, since the empty choice gives the minimum value $|J|$. For any $s\in S'$ the row consisting of s and $\tau_0$ has weight k and pairs to one. This proves the claim.

### 3. From binary circuits to genuine integral moments

Use $P=2^a,\ M_*=P/2$, and a block

```math
Y_0=\prod_{i=1}^m C_{P_i},\qquad P_i=P/2^{q_i},
                    \qquad q_i\ge0 .
```

The index $x_i$ ranges from 0 through $P_i-1$. Give its bit j weight $2^{q_i}(j+2)2^{j-1}$. Thus

```math
w(x)=\sum_i 2^{q_i} w_0(x_i),\qquad w_0(t)=\sum_{h=1}^t2^{v_2(h)} .
```

Use the lowest bit of a full-length coordinate as the switch. Let $\zeta$ be a primitive $2P$-th root, $\pi=1-\zeta,\ O=\mathbf Z[\zeta],\ \omega_i=\zeta^{2^{q_i+1}}$. Then $v_\pi(2)=P$.

For integer moment conditions

```math
\sum_{x\in\mathcal A} c_x\prod_i\omega_i^{x_i y_i}\in O
                                    \qquad(y\in Y_0)                       \tag{4}
```

use the equivalent monic Newton tests

```math
Q_u(X)=\prod_i\prod_{0\le t<u_i}(X_i-\omega_i^t) .
```

At the nodes $(\omega_i^{x_i})$ the normalized rows

```math
\pi^{-2w(u)} Q_u(\omega^x)
```

are integral and reduce modulo $\pi$ to $\mathbf1_{u\subseteq x}$, using **bit** containment. Indeed for $x_i\ge u_i$ the unnormalized valuation in that coordinate is $2^{1+q_i}(w_0(x_i)-w_0(x_i-u_i))$. The floor expansion of $w_0$ shows this is at least $2^{1+q_i}w_0(u_i)$, with equality precisely when subtraction has no binary borrow. At $x_i<u_i$ the value is zero. The residue field has two elements.

Now take the circuit of §2 and extend its columns in M to a spanning set with exactly that one dependence: start with all but one circuit column, extend to a basis with any further columns, then restore the last one. Denote this resulting set of nodes by $\mathcal A$. There are exactly $\#\{u:w(u)<k\}+1$ of them. Append the weight-k row of §2. On these columns the square matrix of normalized rows is invertible modulo $\pi$. Consequently every moment vector satisfies $\pi^{2k}c_x\in O$ and its scaled reductions are multiples of the circuit. Indeed at the prime over 2 this follows by applying the inverse matrix after multiplying by $\pi^{2k}$; all lower-weight right hand sides vanish modulo $\pi$. Away from 2 Fourier inversion suffices.

The nonzero residue vector is attained globally: take the signed maximal minors of the lower-weight normalized rows, omitting the final row, and divide the resulting vector by $\pi^{2k}$. The lower-weight tests vanish exactly; every remaining unnormalized test has all its entries divisible by $\pi^{2k}$. This gives a genuine solution of (4), with nonzero residue by the invertible enlarged matrix. This basis extension and the additional weight-k test are important: a binary dependence alone need not lift or bound denominators.

### 4. Cyclic orders designed to fill the shadow

We now prove the following statement uniformly for a large m and $m\ll a/\log a$. For a choice of nonnegative shifts $q_i$ of total $O(\sqrt m)$, with all but $O(\log m\log\log m)$ zero, there is a k satisfying §2 whose forced residue support has size $H_m$ with

```math
H_m\,2^{-2k/M_*}\gg
                    \frac{\prod_i Z_{P_i}}{\sqrt m},
    \qquad Z_{2^v}=\sum_{x<2^v}2^{-2w_0(x)/2^{v-1}}.                        \tag{5}
```

This is a *single* central-limit loss for one entire block, independently of its digit length.

Put

```math
I=\lfloor\tfrac12\log_2 m\rfloor,\quad U=2^I,\qquad
 \rho_i=\lceil 2\log_2(i+2)\rceil,\quad
             Q_i=2^{I-i+\rho_i}\qquad(0\le i<I).
```

For each i give $n_i=\lceil 8\log_2(i+2)\rceil$ distinct coordinates the shift $Q_i$; use disjoint coordinates for distinct i. All remaining coordinates are full length. Since $Q_i\ll U(i+2)^2/2^i$, these choices give

```math
\sum q_i=O(\sqrt m),\qquad \sum q_i^2=O(m).
```

All shifts are even. Choose the switch in a full coordinate.

Set

```math
b_0=a-\lceil\log_2 a\rceil,\qquad H=\lceil2\log_2 m\rceil .
```

In a coordinate of shift q, label bit j by $b=j+q-b_0$. Those with $b\ge-H$ are called high. In **every** coordinate the high range is the same interval $[-H,a-1-b_0]$; the switch has smaller index, since $b_0-H-\max q_i>0$ for large m. For a subset x of bits other than the switch put

```math
A(x)=\sum_{\rm high,\ selected}2^b,\qquad
   B(x)=\sum_{\rm high,\ selected}(b-q)2^b .
```

The high weight is exactly $2^{b_0-1}[(b_0+2)A+B]$. Denote by $W_0$ the total of **all** low bit weights excluding the switch. The identity $w_0(2^h-1)=h2^h/2$ gives $W_0\ll ma\,2^{b_0-H}=O(P)$.

Use the Gibbs probability proportional to $2^{-2w(x)/M_*}$ on the other bits. Bits are independent. A high bit at b has selection probability at most both $1/2$ and $\exp(-c2^b)$, because $(b_0+2+b-q)2^{b_0}/P\asymp1$. Hence $\operatorname{Var}(A)+\operatorname{Var}(B)=O(m)$, by summing $4^b(1+b^2+q^2)\exp(-c2^b)$ and using $\sum q_i^2=O(m)$. Also $\mathbf E A+\mathbf E|B|=O(m)$.

Require the following reservoirs of unselected bits:
* At every $b=-H,\ldots,0$ there are at least 128 unselected full-coordinate bits.
* For each $0\le i<I$ at least one of the $n_i$ designated bits at $b=-\rho_i$ is unselected.

The first failure probability is $o(1)$ by the binomial tail and a union bound over $H+1$ levels. The second is at most $\sum_{i\ge0}(i+2)^{-8}<1/100$; all designated bits are in the high range. Thus, by Chebyshev and dividing a fixed multiple of the two standard-deviation scales into cells of widths 1 in A and $U/8$ in B, there is a cell of mass $\gg1/\sqrt m$ satisfying both reservoirs and $|A|+|B|=O(m)$. Fix integers $A_*,B_*$ such that throughout this cell

```math
50\le A_*-A\le52,\qquad U/2\le B-B_*\le U .
```

Set

```math
k-1=W_0+2^{b_0-1}[(b_0+2)A_*+B_*].                       \tag{6}
```

This is an integer of size $O(mP)$, less than the full other-bit weight $\asymp maP$ for large a.

Every x in the chosen cell extends to a point of weight $k-1$ by adding bits. First include all its missing low bits. Write $\Delta=A_*-A,\ \delta=B-B_*$. The remaining task is to increase A by $\Delta$ and decrease B by $\delta$.

1. Set $E=2\lfloor(\delta-22)/2\rfloor$. For large m this is an even integer in $[0,2U-2]$. Write it as a sum of distinct $2^{I-i},0\le i<I$. For each chosen index use an available designated bit. Its contribution to A is $2^{-\rho_i}$; to the decrease of B it contributes $2^{I-i}+\rho_i2^{-\rho_i}$. The total increase to A is less than one, and the decrease of B is between E and $E+8$, using $\sum_{i\ge0}(2\log_2(i+2)+1)/(i+2)^2<8$.
2. Fill the residual increase of A with full-coordinate bits. First reserve one bit at each $b=-1,\ldots,-H+1$. Their A cost is less than one. Fill the remaining amount using units at $b=0$ and the ordinary binary expansion of the fractional part down to $b=-H$. At least 24 units are used and available for splitting. The two groups of negative-level bits in this step add at most four to the decrease of B, since $\sum_{j\ge1}j2^{-j}=2$.
3. The missing decrease of B is now nonnegative and less than 24. It is a multiple of $2^{1-H}$: all q are even and $B+HA\equiv0\bmod 2^{1-H}$ for every bit pattern, and also for the integer target pair. Replacing an included full-coordinate bit at b by two at $b-1$ preserves A and decreases B by $2^b$. Use the integer part of the missing amount on the reserved units and its fractional binary digits on the reserved negative levels. All replacements are possible: even at the receiving level of the unit splits fewer than 128 available bits are needed.

This proves $\operatorname{cell}\subseteq\downarrow S$ and the hypotheses of §2. Moreover $k-w(x)\ll P$ throughout the cell by (6), the bound on $W_0$, and $\Delta\le52$. Its probability is $\gg1/\sqrt m$, and the partition sum is $(\prod Z_{P_i})/(1+2^{-2/M_*})$ after removing the switch. Thus $\#(\downarrow S)\,2^{-2k/M_*}\gg\prod Z_{P_i}/\sqrt m$. The switch lemma and §3 now prove (5).

### 5. The two blocks, the sign and the geometric examples

For ranks d below a sufficiently large absolute constant, (1) follows from [R] by changing its absolute constant. Otherwise take $n=\lfloor\log_2 D\rfloor,\ g=2^n$ and choose

```math
a=\lceil (n-3)/d\rceil+1,\qquad q=ad-(n-3)\in[d,2d),\qquad
       P=2^a,\quad M_*=P/2,\quad N=d-1.
```

Then $d\ll a/\log a$, $a\log2=T+O(1)$. Use $G=C_{16P}\times Y$, where Y has N cyclic factors of orders $P_i=P/2^{q_i}$ whose shifts sum to q. This gives $|G|=2g$.

Split Y into two blocks of size $m=\lfloor(N-2)/2\rfloor$, and two or three remaining singleton coordinates. Give the two blocks identical shift lists from §4. Their total $O(\sqrt m)$ is less than q; put the unused shift $q'$ on one of the singletons and keep the rest full. Label the dual coordinates as $2^{q_i}C_P$. In each large block use the node set $\mathcal A$ from §3 for the k of (6), multiplying the labels by $2^{q_i}$ in this embedding. Each $\mathcal A$ is a proper nonempty set: in particular more than one full-bit pattern has weight at least k, by the total-weight gap. Each block has more complementary tags than the total number of nodes in the dual of the block, since the other block has the same size and all the singletons are additional.

Put $b_1=a-\lceil\log_2(2a)\rceil,\ B_1=2^{b_1}$. On the short singleton take $2^{q'}\{0,\ldots,B_1/2^{q'}-1\}$; on the optional third singleton take $\{0,\ldots,B_1-1\}$. On the remaining full singleton take the even core $2\{0,\ldots,B_1-1\}$ together with s distinct odd points, $0\le s<M_*$. Just as in [R, §5], choose s to arrange

```math
R=2k+(b_1-q')B_1/2
                 +{\bf1}_{N-2m=3} b_1 B_1/2+b_1 B_1+s
                       \equiv1\pmod{M_*}.                                  \tag{7}
```

All the singleton sets are proper and nonempty. The extra odd points are used only to fix the congruence, not to claim they have small denominators. Each singleton embeds its even or consecutive core into the moment evaluation lattice by the simultaneous Lagrange residue. Explicitly, multiplication of a coordinate coefficient by the product of its nodal differences gives an integral element with residue common to all nodes, from testing the isolating polynomial and then omitting one further factor. Taking all these products equal to one is possible by leading-coefficient interpolation. The normalized denominator values $v_\pi/2$ at core points are exactly the singleton terms of (7), by counting differences at each 2-adic valuation. Their respective counts times $2^{-2r_0/M_*}$, with $r_0$ the indicated denominator value, are bounded below by a fixed multiple of $Z_{P_i}$: indeed $r_0=O(P)$ and the counts are $B_1/2^{q_i}\asymp P_i/a$.

Take the product $\mathcal D$ of all these allowed sets. In the moment lattice on that product, the simultaneous scaled residue $\pi^{2R}c_x\bmod\pi$ at the products of the forced labels and singleton cores is common and can be nonzero. This follows locally by tensoring the free row lattices and dualizing over the discrete valuation ring, and globally by taking products of the previously constructed witnesses. If H is the total number of those labels then (5) gives

```math
H 2^{-2R/M_*}\gg \frac1m\prod_{i=1}^N Z_{P_i}.     \tag{8}
```

Any integral generating set must hit the nonzero residue. At a forced label, $2^{\lceil R/M_*\rceil}c_x$ then has exact $\pi$-valuation $P-2$ and is integral everywhere. In the power basis of $\zeta^{-1}$ it has at least $P/2$ odd entries: modulo two it is a degree $<P$ polynomial with multiplicity $P-2$ at one. This follows by splitting a binary polynomial at half its length and inducting on the binary digits of the multiplicity, as in [R, §5].

The integral moment lattice identifies with the functions on $C_{2P}\times Y$ supported in Fourier space on

```math
\{(\alpha,\alpha x):\alpha\text{ odd},\ x\in\mathcal D\}
```

by the power-basis identity of [R, §5]. Orthogonality in Y and the odd first frequencies therefore forces a generator of squared sup norm $\gg H2^{-2R/M_*}$.

The sign argument of [R, §6] applies unchanged with these shifts: each dual factor still embeds in $C_P$, each of the two large blocks has enough complementary tags, and each singleton permits a binary residue-tree retraction. For emphasis, writing the first coordinate as $e+8t$ gives eight disjoint tests independent over $\mathbf Q(\zeta_{2P})$ at odd frequencies. In each large block the two maps from complementary tags to forbidden slopes are surjective with every value a singleton fibre for at least one of the two maps. On a singleton the forbidden slopes are the image of a 1-Lipschitz retraction $\lambda$ on $C_P$; the exponents $u+2\lambda(u)y$ permute basis residues modulo P. The other coordinates have order greater than two and admit the full-spectrum factor $1-2\mathbf1_{\{0\}}$. At most seven tests are needed; repeat one to fill the remaining classes. The antiperiodic convolution kernel is thus the direct sum on eight cosets of the indicated lattice. The sign has no nontrivial period, since at least two groups have nonempty forbidden sets.

As in [R, §7], internal conjugation is the central element $c=(8P,0)$. Realize G in a totally real extension split at p by [Fehm–Legrand, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1215.pdf#page=3), adjoin the square root of a negative fresh prime $-\eta\equiv1\bmod 8p$, then quotient the group by the diagonal generated by c and the quadratic involution. The CM field has group G split at p, with c both complex conjugation and a nontrivial inertia element at $\eta$. If $\mathfrak p^f=(\gamma)$ over p, multiply the translates of $\gamma$ on the positive half of the sign. This gives an ordinary $p^f$-Weil number all of whose powers generate the field, by the split valuation labels and the absence of periods. Convolution zero gives precisely the exact normalized relations, since the exponent of each translate of $\gamma$ is then half the total signed exponent and their full product is $p^f$. The [ordinary Honda–Tate correspondence](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) and [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) give the claimed principally polarized class. Its signed relation lattice, unchanged on every extension, therefore has the required width. Every geometric homomorphism preserves the labels since each is defined over some extension and the powered roots stay distinct.

Finally the uniform estimate $\log Z_{P_i}=\log P_i-\log(2\log P_i)+O(\log a/a)$ from [R, §2] gives

```math
\begin{split}
 \log\prod Z_{P_i}
       &= N a\log2 -q\log2 -N\log(2T)+O(1)\\
       &= L-T-(d-1)\log(2T)+O(1).
 \end{split}
```

Indeed $\sum q_i=O(d)$, $d\log a/a=O(1)$, and $a\log2=T+O(1)$. Combining with (8) and the signed exterior-count criterion [R, §2] proves (1). ∎

**Scope.** The polynomial rank factors in (1) are not asserted optimal. In particular the switch argument supplies a single central-limit price per large block; the sign realization currently uses two such blocks.

### Appendix. Exact binary tests

This JavaScript function body verifies the switch-circuit rank and the independent weight-k row by binary elimination on small examples. The outputs list total columns, lower-weight rows, shell size, shadow size, circuit support, rank before and after the additional row:

```
[[32,5,1,2,4,3,4],[2048,68,8,26,38,37,38],[8192,111,3,28,54,53,54]]
```

```js
function circuit(a,qs,k){
 const w=[];
 for(let q of qs)for(let j=0;j<a-q;j++)w.push((j+2)*2**(j+q-1));
 if(w.shift()!==1)throw "bad switch";
 const m=1<<w.length, W=Array(m).fill(0), I=[],J=[],S=[];
 for(let i=0;i<m;i++){
   for(let j=0;j<w.length;j++)if(i>>j&1)W[i]+=w[j];
   if(W[i]<k)I.push(i);if(W[i]<k-1)J.push(i);if(W[i]===k-1)S.push(i);
 }
 if(!S.length||W[m-1]<k)throw "bad shell";
 const f=Array(m).fill(0), shadow=Array(m).fill(0);
 function subsets(i,fun){for(let h=i;;h=(h-1)&i){fun(h);if(h===0)break}}
 for(let i of I)subsets(i,h=>f[h]^=1);
 f[m-1]=1;
 for(let i of S)subsets(i,h=>shadow[h]=1);
 const need=shadow.reduce((x,y)=>x+y),rows=I.concat(J.map(i=>m+i));
 let state=79, supp,ex;
 for(let trial=0;trial<10000;trial++){
   let b=Array(m).fill(0);ex=0;
   for(let i of S)if((state=(48271*state)%2147483647)&1){
     ex=m+i;subsets(i,h=>b[h]^=1)
   }
   supp=[];
   for(let i=0;i<m;i++){if(f[i]^b[i])supp.push(i);if(b[i])supp.push(i+m)}
   if(ex&&supp.length>=need)break;
 }
 const pivots=new Map();
 function adjoin(row){
   let r=0n;
   for(let i=0;i<supp.length;i++)if((row&~supp[i])===0)r|=1n<<BigInt(i);
   while(r){let p=r&-r;if(!pivots.has(p)){pivots.set(p,r);return}r^=pivots.get(p)}
 }
 rows.forEach(adjoin);let old=pivots.size;adjoin(ex);
 if(old+1!==supp.length||old+1!==pivots.size)throw "rank";
 return [2*m,rows.length,S.length,need,supp.length,old,pivots.size];
}
return [circuit(3,[0,1],4),circuit(4,[0,0,1],12),circuit(5,[0,0,2],19)]
```
