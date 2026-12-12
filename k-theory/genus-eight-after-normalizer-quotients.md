# Genus eight after taking quotients, and examples in every genus at least 25

> **导读**　把驯循环三点覆盖再对正规化覆盖群的子群取商，会发生什么？当取商群的阶与特征互素时，逐环相对 $K_0$ 漏检雅可比簇的几何 $p$ 阶群概形，第一次就出现在亏格 8，而非原来三点覆盖类的 16。最小特征仍是 619。这不是所有曲线中的最小性断言。
>
> 降维的关键是原来的两条超椭圆曲线都能沿一个反演分成两个彼此同构的商，而且分解仅损失 2 的幂。两个小商的支点又有特殊的对称性。利用这一点，可以在特征 619 的每一个亏格 $g\ge25$ 构造同类例子，保留所有异特征偏极化整 Tate 模和每个测试环各自的有限 étale 塔。本文是未经同行评议的研究稿。

## 1. The comparison and the enlarged class

Work over finite fields of characteristic $p$. The tests are the abstract groups
```math
           \ker\big(K_0(C_R)\longrightarrow K_0(C_{\kappa})\big)
```
for finite commutative local algebras $R$ with residue field $\kappa$, with no maps between different tests retained. All curves are smooth projective and geometrically connected. A **normalizer quotient** is a curve geometrically of the form $D/H$, where $D$ has a connected tame cyclic covering of the projective line with exactly three branch points and $H$ is any finite subgroup of the normalizer of the deck group in $\operatorname{Aut}(D)$ with $p\nmid |H|$. This class includes the original covers by taking $H=1$.

**Theorem 1.** Among normalizer quotients in the same characteristic, the least genus for which identical test outputs can coexist with nonisomorphic geometric $p$-torsion group schemes of the Jacobians is eight. The least characteristic at genus eight is 619. In smaller genus identical tests even imply isomorphic geometric $p$-divisible groups.

**Theorem 2.** For $g=8$ and every $g\ge25$ there is a finite field $k$ of characteristic 619 and a pair of curves of genus $g$ over $k$ with nonisomorphic geometric $p$-torsion group schemes of the Jacobians, but with the following agreements:

* For every $\ell\ne p$ their integral Tate modules agree as polarized Galois modules.
* For each fixed finite commutative $k$-algebra $R$ the absolute $K_0$ systems of the two curves on the finite étale $R$-algebras agree as $\lambda$-rings with restriction, additive transfer and conjugacy.

The second conclusion is not naturality across all $R$. At $R=k[T]/T^{p^2+1}$ the substitution $T\mapsto T^{p^2}$ already distinguishes the two relative systems: writing $H_R$ for the relative group, the two image orders from $H_R[p^2]$ to $H_R/pH_R$ via this substitution differ by a factor $|k|$.

The two statements concern different classes: no normalizer-quotient condition is imposed in the large-genus assertion. We use three earlier results:

1. [Point groups and one pullback](pointwise-k0-and-one-pullback.md), §§2–6: the tests are infinitesimal Jacobian points and measure the Smith elementary divisors of all Frobenius powers on the contravariant Dieudonné module. An isomorphism of reduced geometric point groups with Galois action and equality of the tests suffice for the stated finite étale systems once rational points have been chosen.
2. [Genus sixteen for cyclic three-point covers](genus-sixteen-three-point-minimum.md), §§1–3: the cyclic-word conventions, the splitting of a repeated word into copies of the primitive word, and the pair in characteristic 619.
3. [Two-primary gluing](every-large-genus-k0-and-two-primary-gluing.md), §§3–6: an integral comparison for four-group covers, including the simultaneous monodromy and specialization argument. We check the modified branch hypotheses in §4 below.

## 2. Halving both Jacobians

Over a finite extension containing the required scalars, take the two genus-sixteen curves of reference 2 in the forms
```math
             Y^2=z(z^{32}+1),\qquad Y^2=z^{34}+1 .
```
Indeed the original branch sets are projectively equivalent to $\{0,\infty\}\cup\mu_{32}$ and $\mu_{34}$. Use on both the involution
```math
               \tau:(z,Y)\longmapsto(1/z,-Y/z^{17}).
```
Write $\epsilon$ for the hyperelliptic involution. The two involutions $\tau,\epsilon\tau$ are conjugate by $z\mapsto-z$, scaling $Y$ by a square root of $-1$ in the first case and fixing $Y$ in the second. Let $A_8,B_8$ denote the respective quotients by $\tau$. Each has genus eight: the two points over $z=-1$ are fixed, the two over $z=1$ are exchanged, and there are no other fixed points.

The sum of the two quotient pullbacks gives, on each original Jacobian, an isogeny from the square of the respective quotient Jacobian, with adjoint composite $2I$. Indeed $\epsilon$ acts by $-1$ on the Jacobian, so the two images have opposite signs under $\tau$, their cross norms vanish, and the ranks add up. Since 2 is a unit at $p=619$, these are actual product decompositions on $p$-divisible groups, including after evaluation on infinitesimal tests and with their pullbacks.

Consequently equality of all the original Smith profiles passes to the two quotients by halving multiplicities. The original dimensions of $\ker F^2\cap\ker V^3$ on the geometric modules modulo $p$ were 18 and 16, hence are now 9 and 8. The normalized logarithms to base $|k|$ of the two substitution image orders were 4 and 2, hence are now 2 and 1. After extending constants as needed, Frobenius on the original pair acts by the same scalar (over $\mathbf F_{p^{32}}$ this is $p^{16}$ on their original models). This property passes to the quotients by pullback and norm. Thus the polarized prime-to-$p$ integral Tate modules agree, by lifting any symplectic bases. The $p$-primary reduced geometric point groups vanish. Taking a common field with rational points and using reference 1 proves Theorem 2 in genus eight.

**Which quotients normalize the deck group?** On the first curve the original order-64 deck generator acts by $(z,Y)\mapsto(\zeta^2 z,\zeta Y)$. Conjugation by $\tau$ raises it to the 31st power. Thus $A_8$ is a normalizer quotient. On the second curve the order-34 generator acts by $(\xi z,Y)$, and conjugation by $\tau$ gives $(\xi^{-1}z,-Y)$. One cannot invoke normalization of that deck group for $B_8$.

For Theorem 1 simply replace $B_8$ by the quotient of the second parent by $(z,Y)\mapsto(-z,Y)$, namely
```math
                         B_8^*:\quad Y^2=w^{17}+1.
```
It is itself a cyclic three-point cover, by projection to $Y$. Its module consists of the even labels of the second parent, one entire length-16 orbit. The odd labels supply the same word, so this quotient has exactly the same geometric Dieudonné module as $B_8$ for purposes of the comparison: alternatively one can just halve the Smith multiplicities and the simultaneous kernel dimension using the two identical words. To see the module assertion directly, $\tau$ interchanges the two character orbits $j\leftrightarrow17-j$, since the hyperelliptic involution acts by minus one. Projection of its invariant summand to either orbit is consequently an integral isomorphism, with inverse $x\mapsto x+\tau x$. Hence $A_8,B_8^*$ supply the upper example in Theorem 1.

## 3. Exhaustion of the normalizer quotients

We may discard genus zero. First divide the covering curve by the intersection of $H$ with the deck group. The result is still a cyclic cover of the line, of some degree $n$, with all three points ramified: fewer would give genus zero. The remaining group embeds in the permutations of the three branch points, since the kernel of descent to the base in the normalizer is exactly the deck group. Its conjugation action on the cyclic group takes values in the abelian group of units modulo $n$. If the permutation group is $S_3$, its three-cycles act trivially on the deck group, so all three branch exponents are equal and $n=3$, giving genus at most one. The same holds for a three-cycle acting trivially on the deck group. In positive genus the quotient then retains the whole rank-two module by the prime-to-$p$ norm identity, so it is covered by the cyclic enumeration.

For the remaining cases write $a,b,c$ for the three nonzero branch exponents modulo $n$, with sum zero and $\gcd(a,b,n)=1$. A base permutation acting on the deck group by the unit $t$ permutes the exponents by multiplication by $t$ (reverse the chosen three-cycle if necessary). This follows either from the local inertia generators or from the Kummer equation. The surviving group now has order $m=1,2$ or 3. On the Dieudonné module of the covering curve the quotient takes **integral invariants**, by the norm and pullback identities and $p\nmid m$.

Use the labels of reference 2. The active labels are $j\bmod n$ for which none of $aj,bj,cj$ vanishes. Frobenius carries $j$ to $pj$; the bit on this edge is one when $[aj]_n+[bj]_n>n$, where brackets denote least nonnegative residues. Multiplication by $t$ preserves the bit, since it is the sum of the three nonzero residues divided by $n$, minus one. On an orbit of size $m$ there is precisely one invariant line, and projection to any chosen label of the orbit identifies it integrally with that line. Thus we collapse these orbits and use the induced $p$-permutation with the original bits. A fixed label contributes according to the scalar of its stabilizer.

* **Transposition.** Normalize the exchanged exponents to $1,t$, possible since the two exponents generate the unit ideal together and differ by a unit multiplier. Here $t^2=1\bmod n,\ t\ne-1\bmod n$. Set $d_\pm=\gcd(n,t\pm1)$. Among fixed labels, the retained ones are either none, or all active odd multiples of $n/d_-$ when $d_-$ is even.
* **Three-cycle.** Normalize the exponents to $1,t,t^2$, so $t^2+t+1=0\bmod n$. At most two active labels are fixed, since $\gcd(t-1,n)\mid3$. If present they are opposite and are retained together or not at all by the perfect pairing. We allow both alternatives, even if this overcounts.

Here are details of the fixed-label rule for the transposition. Above its nonbranch fixed point choose a lift fixing a point of that fibre, by composing with a deck transformation. Its square is the identity, since a deck transformation fixing a point of an unramified fibre is trivial. On any fixed character line this lift acts by minus one. Indeed an eigendifferential generating a nonzero holomorphic line has no zeros away from the three branch fibres: in the equation $y^n=x^a(x-1)^b$ it can be written as
```math
          x^{\lfloor aj/n\rfloor}(x-1)^{\lfloor bj/n\rfloor}
                        \frac{dx}{y^j}
```
when $[aj]_n+[bj]_n>n$, by checking the three local orders. Its value at the fixed point transforms by the derivative $-1$ of the nontrivial involution on the base. The opposite sign convention for characters does not change this conclusion: the inverse character supplies the dual line if it is not itself holomorphic. Equivalently use the dual tangent and the pairing on the Dieudonné lines as in reference 1, §4. Along a Frobenius orbit the sign is unchanged. The two signs remain distinct modulo $p$. Composing the lift with a deck element to get the given involution changes the signs by a character of the fixed-label group of order $d_-$, with values in $\{\pm1\}$ because the composite has order two. This proves the stated rule, including the relabeling by a unit in reference 1.

The bounds for an enumeration are small. When $m=1$ reference 2 gives $n\le4g+2$. For $m=2,t=1$, all labels are fixed and at most one odd label is inactive, hence in positive genus $2g\ge n/2-1$. For $m=2,t\ne1$ both $d_\pm$ are proper divisors. Their product divides $2n$, and their sum is at most $n/2+4$: for $n\ge8$ maximize $x+2n/x$ on $[\sqrt{2n},n/2]$ or bound both by $\sqrt{2n}$; smaller $n$ are immediate. The nonfixed active labels alone give
```math
              4g\ge n-d_+-d_-+\gcd(d_+,d_-)\ge n/2-3,
```
so $n\le8g+6$. For $m=3$ all nonzero labels are active and $6g\ge n-3$.

The certificate in §5 uses only necessary tests: for each genus compare the histograms of all cyclic window sums of lengths one through $2g$. Equal tests require equal histograms. Equal multisets of primitive cyclic words suffice for geometric isomorphism of the $p$-divisible groups by reference 2. When the histograms agree but the words do not, the two recorded prime residues must agree modulo the greatest common divisor of the covering degrees. No such pair occurs below genus eight. At genus eight the test first permits a prime at 619, which §2 actually realizes. This proves Theorem 1.

## 4. All genera at least 25

We now use $A_8,B_8$, **not** the alternate second quotient $B_8^*$. The degree-two map on the quotient has base coordinate $x=z+1/z$. Each pair of original branch points interchanged by inversion gives a single branch point in the quotient. Away from them the only extra branch coordinate is $2$: above $z=1$ the two points are exchanged by $\tau$, while above $z=-1$ both are fixed. On the second quotient replace $x$ by $4/x$. Thus the two branch sets are
```math
 \begin{split}
  A&=\{\infty,2\}\cup\{z+1/z:z^{32}=-1\},\\
  B&=\{\infty,2\}\cup\{4/(z+1/z):z^{34}=-1,\ z^2\ne-1\}.
 \end{split}
```
The finite parts displayed after the unions have size 16 each, avoid $0,\pm2$, and are stable under negation. They are disjoint in characteristic 619. To verify this let $P_0=2,P_1=x,P_{j+1}=xP_j-P_{j-1}$, so $P_j(z+1/z)=z^j+z^{-j}$. Our two degree-16 polynomials are $P_{16}(x)$ and $x^{16}(P_{17}(T)/T)|_{T=4/x}$. In the variable $x^2$, the two coefficient lists in increasing order followed by the successive monic Euclidean remainders modulo 619 are
```math
\begin{array}{l}
(2,555,336,566,41,267,104,603,1)\\
(513,190,149,87,112,363,179,450,17)\\
(221,379,571,262,415,296,249,1)\\
(54,518,399,4,378,593,1)\\
(400,369,566,239,561,1)\\
(105,5,479,407,1)\\
(69,431,441,1)\\
(123,145,1)\\
(402,1)\\
(1).
\end{array}
```

Write the two sets as $\{\infty,2\}\cup\{\pm a_i\}$ and $\{\infty,2\}\cup\{\pm b_i\}$ with $1\le i\le8$. Write the target genus uniquely as
```math
                 g=23+2h+\delta,\qquad h\ge1,\quad\delta\in\{0,1\}.
```
Let $E$ consist of $h$ further pairs $\{\pm e_i\}$ away from all the given coordinates and their negatives and away from zero and infinity, with the last pair $\{\pm z\}$ moving. Let $P$ be empty for $\delta=0$ and $\{2,-2\}$ for $\delta=1$. Define
```math
 C=\{a_i,b_i\}\cup E\cup P,\quad S=A\mathbin{\triangle} C,\quad
 C'=B\mathbin{\triangle} S=-C.
```
In particular
```math
             S=\{\infty,(-1)^\delta2\}\cup\{-a_i,b_i\}\cup E.
```
The two four-group covers from the quadratic pairs $(A,S)$ and $(B,S)$ have quotient genera $8,8+h,7+h+\delta$, summing to $g$. The common infinity point causes no change: take monic equations in the displayed chart, using odd degree when infinity is branched. Removing the square factors in products gives the third equations, of even degree. Negation identifies the two third quotients.

Here are explicit checks that the proof of reference 3, §§3–6, applies.

1. In the three-set gluing description, match the common labels $\infty,2$, the labels in $E$, and also $-2$ when present, identically. Match $-a_i$ with $b_i$ in the first set, $a_i$ with $-b_i$ in the second, and $b_i$ with $-a_i$ in the third. These are indeed the corresponding sets: $\infty$ is in the first, $2$ in the first or second according as $\delta=0$ or 1, and $-2$ when present in the third. The induced maps on the two auxiliary label groups are involutions after identifying $C'$ with $C$ by negation. The two-torsion description is independent of the chart: for the divisor proof choose a fibre over any unbranched point instead of infinity.
2. For either $C$ or $S$, the two moving labels and the isolated finite fixed labels form the core of the collision graph. There are at least 16 isolated fixed labels. The simultaneous collisions at each remaining finite opposite pair give all missing alternating directions by the brackets of reference 3, §4.2. For $S$ the label $\infty$ need not move or collide: even subsets of the finite labels already span the quotient by the all-ones vector, since any representative containing infinity may be replaced by its complement. For the local cross-ratio proof of the mod-four inertia formula one may move infinity into an affine chart avoiding the specialization of all labels. The differences for the colliding pairs still have order one.
3. If the two auxiliary genera agree, the two collisions at $z=a_1,b_1$ have pair vectors intersecting once for $C$ and disjoint for $S$. Thus the trace obstruction to a graph of Lie algebras applies verbatim. Joint geometric monodromy is open. Reference 3, §§5–6, now gives a specialization where both required involutions lift to integral symplectic automorphisms commuting with Frobenius. On the first factors the same scalar Frobenius already permits every symplectic identification.

The gluing kernels therefore match, giving the full two-adic polarized comparison. The other prime-to-$p$ Tate comparisons follow without gluing. The isogenies are prime to $p$, so on $p$-divisible groups and infinitesimal tests we simply add the same two summands on both sides. In particular the difference of one in the simultaneous kernel dimension and the factor $|k|$ in the image-order comparison both persist. Taking rational points after a common finite extension and applying reference 1 finishes Theorem 2.

## 5. Certificate for Theorem 1

The four output columns are genus, number of records (including duplicates), number of distinct primitive-word multisets, and number of distinct histogram signatures. The flags for fixed characters may include superfluous cases; the computation only rules out pairs.

```javascript
function check(x){ if(!x) throw Error("check failed"); }
function gcd(i,j){ return j ? gcd(j,i%j) : i; }
function primitive(w){
  let d=1;
  while(w.length%d || w.slice(0,d).repeat(w.length/d)!=w) ++d;
  let a=w.slice(0,d);
  let b=Array.from(a,(_,i)=>a.slice(i)+a.slice(0,i)).sort()[0];
  return Array(w.length/d).fill(b);
}
function signature(W,g){
  let H=[];
  for(let r=1;r<=2*g;r++){
    let c=Array(r+1).fill(0);
    for(let w of W){
      let z=w.repeat(1+Math.ceil(r/w.length));
      for(let i=0;i<w.length;i++)
        c[z.slice(i,i+r).split("1").length-1]++;
    }
    H.push(c.join(","));
  }
  return H.join(";");
}
let rows=Array.from({length:9},()=>new Map());
function add(n,a,b,m,t,keep){
  let E=Array(n).fill(-1), J=[], F=[];
  for(let i=1;i<n;i++){
    if(E[i]>=0 || a*i%n==0 || b*i%n==0 || (a+b)*i%n==0) continue;
    if(m>1 && i*t%n==i){
      if(!keep) continue;
      if(m==2 && (i/(n/gcd(n,t-1)))%2==0) continue;
    }
    let j=i;
    do { E[j]=J.length; j=j*t%n; } while(j!=i);
    J.push(i); F.push(+(a*i%n+b*i%n>n));
  }
  let g=J.length/2;
  check(Number.isInteger(g));
  if(g<1 || g>8)return;
  for(let r=1;r<n;r++)if(gcd(r,n)==1){
    let seen=new Set(), W=[];
    for(let i=0;i<J.length;i++){
      if(seen.has(i))continue;
      let w="", j=i;
      do {
        check(j>=0 && !seen.has(j));
        seen.add(j); w+=F[j]; j=E[J[j]*r%n];
      }while(j!=i);
      W.push(...primitive(w));
    }
    let H=signature(W,g), V=W.sort().join("/");
    if(!rows[g].has(H))rows[g].set(H,new Map());
    let R=rows[g].get(H);
    if(!R.has(V))R.set(V,[]);
    R.get(V).push([n,r,m]);
  }
}
for(let n=3;n<=70;n++){
  if(n<=34)for(let a=1;3*a<=n;a++)
    for(let b=a;2*b<=n-a;b++)if(gcd(gcd(a,b),n)==1)
      add(n,a,b,1,1,0);
  for(let t=1;t<n-1;t++){
    let d=gcd(n,t-1);
    if((t*t-1)%n==0){
      add(n,1,t,2,t,0);
      if(d%2==0)add(n,1,t,2,t,1);
    }
    if(t>1 && (t*t+t+1)%n==0){
      add(n,1,t,3,t,0);
      if(d==3)add(n,1,t,3,t,1);
    }
  }
}
let X=[];
for(let g=1;g<=8;g++){
  let count=0,distinct=0;
  for(let R of rows[g].values()){
    let L=[...R.values()]; distinct+=L.length;
    for(let x of L)count+=x.length;
    for(let i=0;i<L.length;i++)for(let j=0;j<i;j++)
      for(let a of L[i])for(let b of L[j])
        if((a[1]-b[1])%gcd(a[0],b[0])==0){
          check(g==8); X.push([a,b]);
        }
  }
  console.log(g,count,distinct,rows[g].size);
}
function prime(p){
  for(let i=2;i*i<=p;i++)if(p%i==0)return false;
  return true;
}
for(let p=2;p<=619;p++)if(prime(p))
  check(X.some(pair=>pair.every(([n,r,m])=>
    p%n==r && m%p!=0))==(p==619));
```

```text
1 42 2 2
2 122 3 3
3 250 6 6
4 290 11 11
5 440 16 16
6 948 26 25
7 672 32 32
8 1172 50 45
```
