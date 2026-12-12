# The first useful transfer on the genus-five pair

> **导读**　有两条定义在五元域上的亏格五曲线。每次只看一个有限底环，即便把所有有限 étale 扩张上的整数 $K_0$ 连同推拉映射都留下，也分不出它们。允许任意换底以后，根理想的幂零界要到 26；再允许一张三次、四次、五次平坦推前，第一次分开的界依次是 **24、23、21**。
>
> 本文给出这三个数中后两个的证明，包括非单生成的四次和五次代数。若限于单生成代数，即使不限制秩，21 也已经最优。最后一个结论不延伸到任意秩的非单生成代数。附可直接复算的有限域行消元代码。本文为未经同行评议的研究稿。

## 1. Statement

Let $C,D'$ be the two curves of [*The first absolute genus-five pair*](genus-five-absolute-k0-minimum.md), denoted [A] below. To specify them without relying on names, they are the two smooth trigonal curves in the first Hirzebruch surface over $\mathbf F_5$ given on the chart of [A, §2] by $a(x)y^3+b(x)y^2+c(x)y+d(x)=0$, with low-coefficient-first strings

```math
\begin{array}{c|cccc}
      &a&b&c&d\\ \hline
   C   &301&1100&04221&101314\\
   D'  &010&1001&13011&132214 .
  \end{array}
```

Write $\mathcal A_D$ for the finite commutative $k$-algebras with $I_A^D=0,\ I_A=\operatorname{rad}A$. The bound $D$ applies to **both ends** of a transfer. Our input consists of $K_0(X_A)$ with all pullbacks on $\mathcal A_D$ and direct images for the specified finite locally free maps. One may keep the lambda-ring structures; pushforwards are additive. Equally one may just keep the additive groups with the arrows, or replace the groups throughout by the kernels of reduction.

**Theorem.** For $k=\mathbf F_5,\ X=C,D'$, the first bound $D$ at which the two diagrams are nonisomorphic is

```math
\begin{array}{c|c}
 \text{transfers allowed in addition to pullbacks} & D\\ \hline
 \text{none, or ranks at most two} &26\\
 \text{ranks at most three}&24\\
 \text{ranks at most four}&23\\
 \text{ranks at most five}&21\\
 \text{monogenic, no rank bound}&21 .
 \end{array}                                                   \tag{1}
```

In each of the last four rows a single transfer in addition to pullbacks suffices at the indicated bound. Monogenic means generated as an algebra by one element on each local base component. The last assertion also holds if one only requires the **local factors of the geometric special fibres** to be monogenic.

The first two rows are [*Cubic transfers*, Theorem A and §8](cubic-transfers-recover-frobenius.md), henceforth [T]. The rest of the proof is a small finite calculation, but only after reducing arbitrary families of finite flat maps, including the nonmonogenic cases, to the correct linear systems. We first explain a general criterion that also distinguishes a universal recovery statement from the one about two curves.

## 2. Exact criterion for a class of transfers

Temporarily $k$ is any finite field of characteristic $p$. Set $m=p^{r-1}<D\le N=p^r$. For a smooth commutative formal Lie group $G$ write $H_G(A)=G[I_A]$. Use covariant typical curves $M(G)$ and $M_r=M/V^rM$ with $V\gamma(T)=\gamma(T^p)$ and $VF=p$. By [T, §§1–3], the maps natural for all pullbacks are exactly $\operatorname{Hom}_{W(k),V}(M_r,M'_r)$. For $B/A$ finite free and $x\in I_B$, let $X$ be the multiplication matrix and $S_j(X)$ the $j$-th Witt coordinate of the sum of the Teichmüller vectors of its formal characteristic roots. Then

```math
\operatorname{Tr}_{B/A}\gamma(x)=\sum_{j\ge0}(F^j\gamma)(S_j(X)),
 \qquad
 S_1=\frac{\sum_i\alpha_i^p-(\sum_i\alpha_i)^p}{p},              \tag{2}
```

using integral symmetric polynomials before reduction. Commutation with $F$ in addition to $W,V$ suffices for all these arrows.

**Proposition.** Suppose a family of transfers includes extensions of its arrows by arbitrary finite extensions of the coefficient field. It forces commutation with $F$ for all $G,G'$ if and only if, on a local factor of some arrow in the family, there is an element with

```math
S_1(X)^m\ne0 .                    \tag{3}
```

In this case one transfer after a sufficiently large finite extension suffices.

For sufficiency, let $\delta$ be a typical lift of the image of $\gamma$. For every $j\ge1$ the discrepancy between the image of $F^j\gamma$ and $F^j\delta$ is in $V^{r-1}M'/V^rM'$ by $VF=p$. Its value in (2) is given by a curve at $S_j(X)^m$, whose tangent records the entire discrepancy. Replace $x$ by $a x$ with $a$ ranging over a large finite extension. Witt homogeneity multiplies this argument by $a^{p^j m}$. In formal coordinates the coefficient of $a^N$ in the total error is exactly the first discrepancy's tangent times $S_1(X)^m$. All terms have degree at most $d(D-1)$ in $a$, with $d$ the rank: any term of larger weight in the characteristic coefficients has at least $D$ radical factors, since $e_i$ has weight $i\le d$. Thus an extension with more than $d(D-1)$ elements suffices by polynomial interpolation. This argument works after taking any required base component; for a product use a point supported on the chosen component. When higher $S_j^m$ vanish we need no extension.

For necessity use the two-dimensional group with law

```math
(x,u)+(y,v)=(x+y,u+v+S_1(x,y)^m)
```

and the ordinary additive plane. The displayed carry is a symmetric cocycle by the integral formula in (2) and Frobenius. These are smooth formal groups. Their identity coordinate map is additive on the test category, since the carry has total degree $N$. For the first group the transfer in these coordinates is

```math
(x,u)\ \longmapsto\ 
                 (\operatorname{tr}x,\operatorname{tr}u+S_1(X)^m),
```

by telescoping the symmetric carry in the determinant construction of [T, §2]. Thus the identity respects the family when (3) never holds. It does not intertwine the two $F$'s: the curve $(T,0)$ is typical with $F(T,0)=(0,T^m)$ in the first group, whereas the additive plane has $F=0$. Indeed $(x,u)\mapsto(x,u^m)$ from the length-two Witt group is a homomorphism, so the image of its typical Teichmüller curve is typical. Since $[p](T,0)=(0,T^{pm})$ and $VF=p$, injectivity of $V$ gives the formula. This proves the proposition. Here and below $F$ on curves is the Cartier operator, not the coordinatewise $p$-power map of an algebra.

In particular, whether a family is sufficient in this universal sense is decided by **the first digit alone**. Mere failure of (3) need not a priori imply that every higher digit vanishes. We check the required higher-digit assertions separately for (1).

## 3. A finite decision test

For any given $p,r,D$, existence of (3) is decidable for monogenic transfers of **arbitrary rank**, and also for arbitrary transfers of **bounded rank**.

For the first statement, specialize to a local split factor on which the special fibre has length $d$ and is generated by one nilpotent. Write $\mathfrak n=I_A$. An element $t$ lifting a generator gives a basis $1,t,\ldots,t^{d-1}$ by Nakayama. Thus $d\le D$ and $\mathfrak n^{D-d+1}=0$ by testing on $t^{d-1}$. For (3) we must have $d\le D-m$. One may assume $x=t$: adding a scalar parameter times a generator makes $x$ a generator generically. Vanishing for all generators over finite extensions implies the original vanishing by polynomial specialization. These reductions are legitimate because extending a finite coefficient field preserves radical powers, residue factors split after a finite extension, and idempotents lift. In products of local factors the transfer is the sum of the component transfers. For (3) itself the additional Witt carry among the component traces has $m$-th power zero by total degree $N$.

Write

```math
P(z)=z^d+\sum_{i=1}^d(-1)^i e_i z^{d-i},\qquad
  \sum_{s\ge0}H_s z^s=\left(1+\sum_{i=1}^d(-1)^i e_i z^i\right)^{-1}.
```

Here $P$ is the characteristic polynomial of $x$ and $H_s$ is homogeneous of weight $s$ for $\operatorname{wt}(e_i)=i$. Test whether the weight-$N$ polynomial $S_1^m$ survives the following row span over $\mathbf F_p$:

```math
e_\lambda H_s,\qquad
    |\lambda|+s=N,\qquad \ell(\lambda)+s\ge D-d+1.             \tag{4}
```

Here $e_\lambda$ denotes a product with weight $|\lambda|$ and number of factors $\ell(\lambda)$. To see necessity of the rows apply the coefficient functional of $x^{d-1}$ to $e_\lambda x^{s+d-1}$. To see sufficiency, quotient the polynomial ring in the $e_i$ by the same relations in every weight and kill weights $>N$, and take the free extension by a root of $P$. The monic pairing argument of [*One finite flat transfer*, §4](finite-flat-transfer-and-nonliftable-rings.md) works unchanged when the variable $e_1$ is kept. In detail the coefficient-of-$x^{d-1}$ product pairing is perfect, so any element of radical degree at least $D$ vanishes by pairing against $1,\ldots,x^{d-1}$; all the resulting coefficients vanish by the imposed relations. The weight-$N$ relations are exactly (4), by absorbing additional factors in $\lambda$. The resulting $x$ realizes (3) and kills every $S_j^m$ for $j\ge2$ by weight. Thus there is an exact finite test.

For the second statement one may instead use structure constants. Here are details to clarify why arbitrarily large base rings cause no undecidability in this step. Work on a split local factor with basis $1,b_2,\ldots,b_d$ whose last vectors reduce to a basis of the special radical. Parameterize the special multiplication constants over an algebraic closure, with the unit fixed, all products of the last vectors having zero constant coordinate, and with their products of length $D$ zero. Include the special coordinates of $x$ with its constant coordinate zero. Impose commutativity and associativity. For each choice of these field parameters add independent variables $y$ to lift every non-fixed coordinate, including the coordinates with zero special value, over the universal truncated ring $k'[y]/(y)^D$ for the chosen coefficient field $k'$. Impose all coordinates of commutativity, associativity and of the products of length $D$ in the vectors $b_i,\ i>1$, and the $y$'s acting as scalars. These are polynomial relations on a free multiplication table; quotient **the base ring** by their coefficients. The extension is still free. It is local, since these generators give a nilpotent ideal with residue $k'$.

Every split local example is obtained, as regards its multiplication and chosen element, by a map from one such ring: use the coefficient field of its finite local base for the special values and the nilpotent differences for the $y$'s. Conversely a surviving $S_1^m$ constructs an example. For each special value the required membership test is a rank comparison in the finite monomial basis of $k'[y]/(y)^D$, including monomial multiples of the relations. Existence of field parameters with the required ranks is a finite union of polynomial equality and inequation systems over $\mathbf F_p$, decided for instance by the Nullstellensatz and ideal membership, adjoining inverses for the inequations. A point over the algebraic closure is defined over a finite field. We use this only as a decision procedure, not as a practical method for large rank.

## 4. Low-rank compression at $p=5,\ N=25$

Return to $m=p=5$. We will work through $D=22$ for rank four and $D=20$ for rank five. As in §3, always reduce to one local split component. These reductions are for vanishing, so allowing all finite extensions in a test does not restrict the conclusion.

For ranks prime to 5 one can set $e_1=0$. Indeed replace $x$ by $x-\operatorname{tr}(x)/d$. Shifting $x$ by **any** scalar $c\in\mathfrak n$ does not change $S_1^5$, as is seen by expanding (2). The changes are combinations of $c^5$, $c^{5-i}\operatorname{tr}(x^i)$ and $c^{5-i}(\operatorname{tr}x)^i$ for $1\le i<5$. Each fifth power vanishes: for the middle terms use the trace of $c^{5(5-i)}x^{5i}=0$. In rank five we do not assume the trace is zero.

Suppose now $d=4$ or 5 and the local special algebra $B_0$ is **not** monogenic. Let $h$ be the nilpotence index of its radical $\mathfrak b$. Then $2\le h\le d-1$, since a nonmonogenic algebra needs at least two tangent directions. By polarization at degree $h-1<5$, a generic $\bar x\in\mathfrak b$ has $\bar x^{h-1}\ne0$. As before we can take such $x$, and conclude for any $x$ by polynomial specialization.

If $h=2$, products of lifted radical basis vectors have coefficients in $\mathfrak n$ and their constant coefficients lie in $\mathfrak n^2$. For the latter, compare $(b_i b_j)b_l=b_i(b_j b_l)$ modulo $\mathfrak n^2$, with $i\ne l$. The two different special basis vectors force the constant coefficients to vanish to this order. Thus the multiplication matrix in blocks of sizes $1,d-1$ has entries respectively in

```math
\begin{pmatrix}\mathfrak n&\mathfrak n^2\\
                                 A&\mathfrak n\end{pmatrix}.
```

In each principal minor the possible unit is compensated by a factor in $\mathfrak n^2$, so $e_i\in\mathfrak n^i$. Consequently $S_1^5=0$.

For $h\ge3$, extend $1,x,\ldots,x^{h-1}$ to a basis with the remaining vectors reducing into $\mathfrak b$. Put $l=d-h$, either 1 or 2. We have

```math
\mathfrak n^{D-h+1}=0,\qquad e_i\in\mathfrak n^{w_i},\qquad
        w_i=\begin{cases}1&i<h,\\2&i\ge h.\end{cases}          \tag{5}
```

The first equality uses the basis element $x^{h-1}$. To prove the second, linearize $\det(1-zX)$ modulo $\mathfrak n^2$ about the special matrix $X_0$, lifting the special entries via the coefficient field. The linear term is $-\sum_{j=0}^{h-1}z^{j+1}\operatorname{tr}(X_0^j(X-X_0))$. The only nonzero entry of $X_0^{h-1}$ sends the unit to $\bar x^{h-1}$, since $\mathfrak b^h=0$. Thus it remains to check that the constant coefficient of $x^h$ is zero modulo $\mathfrak n^2$.

Choose a lift $y$ of a tangent direction independent of $\bar x$. In $\mathfrak n B/\mathfrak n^2 B=(\mathfrak n/\mathfrak n^2)\otimes B_0$, compare $x^h y=x(x^{h-1}y)$. Both $x^h$ and $x^{h-1}y$ lie in $\mathfrak nB$. Project the special radical modulo $\mathfrak b^2$: the left side is the desired constant coefficient times $\bar y$, the right side is a multiple of $\bar x$. This proves (5).

There is one more set of relations. Let $\rho$ be coefficient of $x^{h-1}$, and $U$ the lower-right $l$-by-$l$ submatrix of $X$. Then

```math
\sum_{s\ge0}\rho(x^{s+h-1})z^s
                     =\det(1-zU)\sum_{s\ge0}H_s z^s.        \tag{6}
```

Indeed in the cofactor for the $(h,1)$-entry of $(1-zX)^{-1}$, the first $h-1$ columns below row one are triangular with diagonal $-z$, and vanish in the last $l$ rows. The sign cancels and one divides by $z^{h-1}$. The reduction of $U$ is nilpotent, being the induced operator on the special quotient by the first chain.

If $l=1$, (6) gives $H_s+uH_{s-1}$ with $u\in\mathfrak n$. It follows by induction that

```math
\mathfrak n^i H_s=0\quad(i+s\ge D-h+1),
```

because this is already true of the left coefficients of (6), and multiplying by $u$ supplies one order. This includes $s=0$ by (5). If $l=2$, instead translate $x$ by $-\operatorname{tr}(U)/2\in\mathfrak n$. In the newly chosen power basis the first chain spans the same direct summand and the remaining vectors are unchanged, so the lower-right block changes by precisely that scalar. Now (6) gives the coefficients $H_s+z_2 H_{s-2}$ where $z_2=\det U\in\mathfrak n$, with the new block understood and negative subscripts zero.

Consequently the necessary weight-25 rows in these cases are

```math
a\, R_s,\qquad \operatorname{wt}(a)+s=25,\qquad
                     \operatorname{dep}(a)+s>D-h,
       \quad
 R_s=\begin{cases}H_s&l=1,\\H_s+z_2H_{s-2}&l=2.\end{cases}    \tag{7}
```

Here $a$ is any monomial in the available letters, with weights $i$ and depths $w_i$ on $e_i$, weight 2 and depth 1 on the extra letter $z_2$ when present. Discard columns of depth $>D-h$ by (5). Every such row vanishes under substitution; no sufficiency of these equations for an arbitrary multiplication table is asserted.

## 5. Reproducible calculation

The same code handles monogenic cases by $h=d$, all depths one, no extra letter. Dropping high-depth columns is then part of (4), at $s=0$. The vector to test is

```math
S_1^5=\sum_{\lambda\vdash5,\,\lambda\ne(1^5)}
   (-1)^{5-\ell(\lambda)}
       \frac{(\ell(\lambda)-1)!}{\prod_i m_i(\lambda)!}\ e_\lambda^5,
                                                               \tag{8}
```

using only available indices; $m_i$ denotes the multiplicity of $i$. Indeed take $-[z^5]\log(1+\sum(-1)^i e_i z^i)$ over the rationals, remove $e_1^5/5$, reduce and raise to the fifth power.

Here are the smaller-rank calculations. The last column reports whether (8) survives:

```math
\begin{array}{c|c|c|c|r|r|c}
 d&D&h&z_2&\text{columns}&\text{rank}&\text{survives}\\\hline
 4&22&4&-&16&15&0\\
 4&23&4&-&16&11&1\\
 4&22&3&-&16&16&0\\
 5&20&5&-&306&306&0\\
 5&21&5&-&324&319&1\\
 5&20&4&-&297&297&0\\
 5&20&3&+&1147&1054&0 .
 \end{array}                                                   \tag{9}
```

For monogenic split local factors at $D=21$, the successful ranks $3\le d\le16$ are exactly $5,7,8,9$. All fail at $D=20$; it suffices to test the four successful ranks again there by inclusion. Larger ranks do not arise by §3. These ranks refer to the **single local factor**, not to a product with redundant components.

The following plain JavaScript uses a zero-based column index for every monomial. The extra letter, if used, is encoded by $d+1$, not by the elementary coefficient 2.

```js
// Returns [number of columns, rank, does the obstruction survive?].
function test(d, D, h=d, extra=false) {
  const lo = d%5 ? 2 : 1, top = d+(extra?1:0);
  const wt = i => i>d ? 2 : i;
  const dep = i => i>d || h===d || i<h ? 1 : 2;
  const key = a => String.fromCharCode(...a);
  const merge = (a,b) => key([...a,...b].sort((x,y)=>y-x));
  function part(n,f,j=top,a=[],v=0) {
    if(!n) return f(a,v);
    for(let i=j;i>=lo;--i) if(wt(i)<=n)
      part(n-wt(i),f,i,[...a,i],v+dep(i));
  }
  const cols = new Map(), H=[[[[],1]]];
  part(25,(a,v)=>{if(v<=D-h) cols.set(key(a),cols.size)});
  for(let s=1;s<=25;++s) {
    const g = new Map();
    for(let i=lo;i<=Math.min(d,s);++i) for(const [a,c] of H[s-i]) {
      const k=merge(a,[i]);
      g.set(k, ((g.get(k)||0) + (i%2?c:5-c))%5);
    }
    H.push([...g].filter(([k,c])=>c).map(([k,c])=>[[...k].map(x=>x.charCodeAt()),c]));
  }
  const row=()=>new Uint8Array(cols.size), piv=[], inv=[0,1,3,2,4];
  let rank=0;
  function extend(v,save=true) {
    for(let i=0;i<v.length;++i) {
      const x=v[i]; if(!x) continue;
      if(!piv[i]) {
        if(save) {
          const w=piv[i]=[]; ++rank;
          for(let j=i;j<v.length;++j) if(v[j]) w.push(j,v[j]*inv[x]%5);
        }
        return true;
      }
      const w=piv[i];
      for(let j=0;j<w.length;j+=2) v[w[j]]=(v[w[j]]+(5-x)*w[j+1])%5;
    }
    return false;
  }
  for(let s=25;s>=0;--s) part(25-s,(a,v)=>{
    if(s+v<=D-h || v>D-h) return;
    const r=row();
    for(let t=0;t<=(extra?1:0);++t) for(const [b,c] of H[s-2*t]||[]) {
      const j=cols.get(merge(t?[...a,top]:a,b));
      if(j!==undefined) r[j]=c;
    }
    extend(r);
  });
  const fact=[1,1,2,1,4], S=row();
  part(5,a=>{
    if(a.length===5) return;
    let x=fact[a.length-1];
    for(const i of new Set(a)) x=x*inv[fact[a.filter(y=>y===i).length]]%5;
    const j=cols.get(key(a.flatMap(i=>Array(5).fill(i))));
    if(j!==undefined) S[j]=(5-a.length)%2?5-x:x;
  },d);
  return [cols.size,rank,extend(S,false)];
}
for(const a of [[4,22],[4,23],[4,22,3],[5,20],[5,21],[5,20,4],[5,20,3,true]])
  console.log(a,test(...a));
for(let d=3;d<=16;++d) if(test(d,21)[2])
  console.log("survives at 21",d,"also at 20?",test(d,20)[2]);
```

## 6. Returning to the curves

All higher digits vanish in the required lower tests. In rank at most five, $S_j^5$ for $j\ge2$ has weight at least 125, hence ordinary degree at least 25 in radical elements. In the monogenic case of rank $d$, it vanishes when

```math
5\lceil25/d\rceil>D-d,
```

since the base radical has power $D-d+1$ zero. This inequality holds for $D\le22$, as $d+125/d\ge2\sqrt{125}>22$. Thus in each negative case the transfer imposes **no** condition beyond pullbacks by [T, §3]. The isomorphism of order-24 buds for the two curves in [A] therefore works simultaneously on these diagrams. On the reduced part the Frobenius-equivariant point-group identification in [A] respects every constant transfer, by the local ranks and conjugate sums argument of [T, §8]. This gives the same conclusion on absolute lambda-rings.

Conversely the two surviving monogenic rows in (9) give actual transfers via §3. They force $F$ on $M/V^2M$ by (2)–(3). Such an intertwiner cannot be an isomorphism for $C,D'$: the two successive induced lines of $V^{-1}F^3$ on the tangent quotient give scalar 2 versus 3 relative to $H^2$, as computed in [A, §6] and applied in [T, §8]. This rules out even an additive relative isomorphism. A compatible absolute isomorphism would restrict to the relative kernels. The smaller ranks have already been treated in [T], so (1) follows.
