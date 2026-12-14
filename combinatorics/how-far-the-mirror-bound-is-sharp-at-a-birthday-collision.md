# How far the mirror bound is sharp at a birthday collision

## Flags on both colors

*内部候选证明，未经外部同行评议，未形式化。*

> **导读**　从一张红蓝地址表中抹去颜色，在抹去前可以把所有蓝地址同时平移任意一个二进制向量。每一次看到的都必须是独立均匀的地址。在这个条件下，恰有一对完整列重复的质量，能否达到投影给出的上限？颜色不平衡度在三分之一附近时，下面把质量算到第二项。方案是在两色上都放一个辅助标志；三元组只惩罚恰好一个标志亮的情形。证明需要防止一种罕见投影超额：为此先把三元组换成普通图，再只保留图上的森林。结果确定了离满额尚差多少的一阶轮廓，并不证明转折处能精确满额。

### 1. The profile

Let $`G=\mathbb F_2^d,\ q=2^d`$. There are b labelled columns $`(\epsilon_i,z_i)\in\mathbb F_2\times G`$, with colors red and blue corresponding to 0 and 1. Require

```math
(z_i+\epsilon_i D)_{i\le b}\ \text{ uniform on }G^b
                        \quad\text{for every } D\in G .                \tag{1}
```

Let X count pairs of identical full columns and let $`H=|\sum_i(-1)^{\epsilon_i}|/b`$. First let $`d\to\infty`$ with $`\binom b2/(2q)\to\lambda>0`$. As in [M, A mirror at the second birthday collision](a-mirror-at-the-second-birthday-collision.md), set

```math
a=(1+h)/2,\qquad c=(1-h)/2,\qquad m_h=2\lambda e^{-2\lambda(a^2+c^2)} .
```

Write $`P_\lambda(h)`$ for the largest possible mass at $`(1,h)`$ in a weak limit of $`(X,H)`$, divided by $`m_h`$. Subsequences are allowed.

**Theorem 1.** Uniformly in $`0.333\le h\le0.334`$, as $`\lambda\downarrow0`$,

```math
P_\lambda(h)=
 \min\left\{1,\frac1{3c}
          \left[1+\lambda\left(\frac1{2h}-1\right)\right]\right\}
                   +O(\lambda^2).                                      \tag{2}
```

In particular, for bounded real w,

```math
1-P_\lambda(1/3-w\lambda)=
                     \tfrac12(3w-1)_+\lambda+O(\lambda^2).
```

We do not deduce exact saturation from a vanishing linear term. The upper bound in (2) follows from [M, (4)] for $`h\le1/3`$ and $`P\le1`$ always. For $`h\ge1/3`$ the elementary lower bound of [M, §1] even gives equality to one. Here we construct the lower bound from the other side, uniformly up to the corner.

We use [S, The second coefficient at one birthday collision](the-second-coefficient-at-one-birthday-collision.md), §§1, 3, 5, 7–8, for the normalization, classification of small cores and cost of restrictions. Its signed sum on just one color is **not** used. All decimal constants below are exact rationals.

### 2. A rule on labelled triples

Take

```math
.333\le r\le R=.335,\qquad
  u=1+\frac{(1-3r)_+}{2r^2},\qquad \gamma=1-u,\qquad g=1-u/2.
```

Thus $`1\le u\le1.01`$, $`-.01\le\gamma\le0`$. We will obtain

```math
h=r e^{-u\lambda},\qquad K=1+r^2(u-1)=\max\{1,3(1-r)/2\},
        \qquad P_\lambda(h)\ge (1-O(\lambda^2))/K.                     \tag{3}
```

For each choice of a pair of anchors give mass $`1/q`$ to a uniform common red column. Give the other $`n=b-2`$ labels independent uniform addresses centered at the anchor. Sum over colors with the weights below; keep $`X=1`$ only. Use signs $`\sigma=+1,-1`$ for red and blue, respectively.

On the n indices take **all** triples summing to zero in centered addresses and having product of signs $`+1`$. Call them active. Reject if their bipartite incidence graph contains a cycle. At each index use a flag, 0 or 1, with weights $`1,r\sigma`$ respectively. On each active triple put factor $`\gamma`$ for exactly one flag 1, and factor 1 otherwise. Sum the products over flags, and multiply by $`2^{-n}`$ to obtain the weight of that coloring. The flags are algebraic variables, not extra randomness.

For fixed signs, on a forest this rule is positive even when the individual flag-1 weights are any $`x_i\in[-R,R]`$. Rooting a component at a vertex gives a positive weight at flag 0 and a ratio of weight at 1 to weight at 0 in $`[-R,R]`$. Indeed two children of ratios x and y contribute a positive multiple of

```math
\left(1+\gamma(x+y)+xy,\quad\gamma+x+y+xy\right).              \tag{4}
```

The second entry is less in absolute value than .8 times the first by checking the corners in $`x,y,\gamma`$. At an unmarked hanging tree, if **both** signs and flags are summed at the children, for each fixed parent sign the two factors are $`1,g`$, by averaging over the sign product. Thus d ordinary branches leave weights $`1,\sigma r g^d`$, and an unmarked tree has color mass exactly one. Its signed color mean at degree d is $`r g^d`$.

At a fixed projection a proposed anchor contributes just its color integral to the density relative to the uniform law. The other projected values, still centered, can contain one extra zero, necessarily blue. Omit it for now. Collapse double nonzero values, marking the site: one copy must be red and the other blue. Higher multiplicity is impossible. On the distinct nonzero values take the projected hypergraph of **all** zero-sum triples; to get the active triples take all lifts and test signs. In each connected component with v sites, binary rank $`\rho`$ of the triple rows, and s marks, put

```math
t=2\rho-v+1,\qquad D_*=t+s .
```

A basis of rows is connected and t is the cycle rank of its incidence graph, by [S, §3]. At **every** shift impose the restriction of [S, §3]: all $`D_*\le2`$, at most one is two, and none is two if there is an extra zero. All our operations are invariant under shifting the blue addresses together. For upper bounds on a fixed projection we may ignore the other shifts' restrictions, since the summed weight for each coloring is nonnegative.

Write Z for the color integral in a component with no extra zero, including both orders at each split and the active cycle rejection. We prove

```math
\begin{array}{c|ccc}
                 &s=0&s=1&s=2\\ \hline
 D_*=0           &1&&\\
 D_*=1           &\le1&\le K/2&\\
 D_*=2           &\le1&\le K/2&\le1/3 .
 \end{array}                                                           \tag{5}
```

In particular even an **unmarked** two-cycle core must cost no excess here.

### 3. Ordinary endpoints

For an unmarked projected component fix its signs and write F for its active subhypergraph. Every connected part of F has basis cycle rank at most two: extend its independent rows to a basis of the projected component. Its triples are closed under taking all weight-three words in their span since even blue parity is a linear condition.

For the moment do not reject cycles. Given the flags on F, put an ordinary graph on the vertices of flag 0, inserting an edge between the two such vertices of each triple with exactly one flag 1. Replace the product of the triple factors by

```math
\sum_{J\text{ forest in the ordinary graph}}(-u)^{|J|}.       \tag{6}
```

Call the flag sum with this replacement W, omitting the fair-sign normalization. On an incidence forest it agrees with the original sum, denoted by $`W_0`$. Averaged over independent fair signs W is exactly 1. Indeed for a nonempty set of flag-1 sites expand the activity indicators of the selected edges using $`(1+\sigma_i\sigma_j\sigma_k)/2`$. To survive, a subfamily must have odd support exactly that set. Its ordinary endpoints would all have even degree in a forest, so the subfamily would be empty, impossible. The empty flag set gives 1.

We will prove $`W\ge0`$ unless F contains a Fano plane. This proves the unmarked bound in (5) by dropping the cyclic assignments. If the **projected** component contains a Fano plane, it consists of that plane and hanging trees since the plane alone has basis rank four on seven sites. Use the direct forest-rejection test in §7 instead. The hanging trees first summed in signs and flags give amplitudes in $`[0,R]`$ on the seven sites.

For the positivity calculation strip trees at fixed signs using (4), leaving arbitrary signed amplitudes in $`[-R,R]`$. This works with (6) since no ordinary cycle extends through a hanging tree. We recall the small-core classification [S, §5]. In a basis an extra triple is a sum of three or five rows. Three form a loose triangle and the completing triple makes a Pasch (write P for the configuration). Five have intersection graph consisting of paths of lengths $`1,2,3`$ or $`2,2,2`$ between two nodes. Two touching basis triangles give three more finite lists. These closures, including the isolated Pasch, are tested in §7. In the absence of these double-cycle lists:

* A single cycle is a loose ring (each triple has a private site) or a Pasch. Two such blocks can share one site, or be connected by a loose path. The joining site can be a private site of a ring.
* With one basis triangle there can also be a loose path between two different sites of its Pasch. Its interior is disjoint from the Pasch.
* Otherwise the remaining two-cycle possibility is a theta in the incidence graph: two nodes joined by three internally disjoint paths. Either hub can be a site V or a triple E.

Indeed after pruning the incidence graph the sum of the degrees minus two per node is two in the bicyclic case. A degree-four node gives two rings meeting at a site; two degree-three nodes give the joined rings or theta. Equivalently after contracting one triangle's basis incidence tree of attachments together with its cycle, the one remaining cycle either lies outside or returns by one path. A return through the same site is already the shared-site case. All additional words are accounted for by the stated closures. Below, paths of triples carry one private site per step, excluding the two possible E hubs.

### 4. Path estimates and the two-cycle calculation

On a loose path of length $`l\ge1`$, omit the endpoint weights. Use the matrix

```math
T(z)=\begin{pmatrix}1+\gamma z&\gamma+z\\ \gamma+z&1+z\end{pmatrix},
 \quad B=T(z_1)\operatorname{diag}(1,x_1)T(z_2)\cdots T(z_l),
 \quad s=\prod_{i=1}^l(-u z_i),                                       \tag{7}
```

with the intermediate diagonal at every internal junction, and $`z_i`$ the private signed amplitudes. The scalar s is the contribution in which **every** step is selected through the path in (6): both junction flags have to be zero, the private one special. Divide B and s by the same positive $`B_{00}`$, retaining their names. Then

```math
|B_{01}|,|B_{10}|\le.6,\quad -.8\le B_{11}\le1.35,\quad |s|\le.34;
 \qquad l\ge2:\quad |B_{11}|\le.8,\quad |s|\le.13.                    \tag{8}
```

For the off-diagonal estimate append one step. If the old upper right entry is y, the new denominator is $`d=1+\gamma z+(\gamma+z)xy>.927`$ and the numerator is $`\gamma+z+(1+z)xy`$. Their ratio is bounded by .6 at the corners of the box, hence everywhere; reverse for the other entry. The first step is immediate. For length two the absolute lower right entry is at most $`(.345^2+1.335^2 R)/.927<.8`$ using the two bare matrices (their unnormalized upper left product entry is at least $`(1-.01R)^2-.345^2R>.927`$). For further steps use $`(.6\cdot.345+.8R\cdot1.335)/.927`$. The bounds for s follow by the same denominators.

For a ring of length at least three root at a junction or private site, excluding the root weight. At a junction the two coefficients of W are $`1-s,B_{11}`$ since a complete traversal is excluded. At a private site use the remaining path of length at least two with endpoint amplitudes x,y. The coefficients are

```math
1+\gamma(xB_{10}+yB_{01})+xy B_{11},\qquad
     \gamma+xB_{10}+yB_{01}+xy B_{11}+u s .
```

Both formulae have positive first entry and absolute ratio at most one by (8). The same holds for $`W_0`$ by setting the correction s to zero. On a Pasch the analogous bound for W is 1.4 by §7. Two blocks sharing one site therefore give positive W since $`R\cdot1.4^2<1`$. The forest test factors over blocks meeting at one vertex. For blocks joined by a path, each endpoint activity is bounded by $`1.4R`$; (4) has absolute ratio at most one for $`|x|\le1.4R, |y|\le R`$, so propagation gives positivity as well. For a Pasch with a return path between different sites the additional cycle exclusion is precisely to subtract s times the sum with the two sites ordinary and already connected in the selected forest. This is the chord test of §7.

For the theta, contract three matrices $`B_i`$ between the hubs. At a V hub the three flags coincide and the amplitude is used once. At an E hub the three endpoint amplitudes are absorbed in the three matrices on the corresponding sides (multiply the flag-1 row or column by that amplitude). The hub factor is $`\gamma`$ on singletons, 1 otherwise. An incident V,E with no intervening step uses the identity with no amplitude; two E hubs sharing a site use $`\operatorname{diag}(1,x)`$ where x is its amplitude. For such an empty path put $`s=1`$; at most one is empty, by linearity. The raw contraction must be corrected as follows, summing once over each pair i,j with k complementary; orient VE from V to E:

```math
\begin{array}{c|l}
 VV &-\sum s_i s_j+2s_1s_2s_3\\
 VE &+u\sum s_i s_j (B_k)_{01}\\
 EE &-u^2\sum s_i s_j (B_k)_{11}.
 \end{array}                                                          \tag{9}
```

Indeed a forbidden circuit traverses two whole paths. At each E it also selects that hub's triple with the third terminal special. Two different such circuits cannot both be selected if there is an E. In VV the three-path overlap accounts for the last term of inclusion-exclusion.

The all-zero contribution to the raw contraction is 1. For VV, VE, VE with an empty path, EE, EE with an empty path, the sums of absolute bounds for all other contributions are respectively at most

```math
.421,\quad .364,\quad .296,\quad .413,\quad .294.
```

To reproduce these five numbers use the entries $`1,.6,.6,1.35`$ for each nonempty path, the indicated empty matrix with $`x=R`$ when relevant, and the above hub rule with all amplitudes R and singleton factor .01. Sum over the two common-flag choices at each V and eight choices at each E, excluding the all-zero term. In (9) the corresponding bounds are $`.426,.071,.139,.054,.145`$, by (8). Thus W is positive. This completes the unmarked calculation subject to §7.

### 5. Splitting a site

Here all ordinary hanging branches are summed over **signs as well as flags**. An ordinary site carries weights $`1,z\sigma`$ with $`0\le z\le r`$, averaged over the fair sign. At a mark keep the red and blue flags in this order. Including the two orders of the split, the weights for $`00,10,01,11`$ after d hanging branches are

```math
\tfrac12(1,A,-A,U),\qquad A=r g^d,\qquad U=-r^2\gamma^d.   \tag{10}
```

In fact each branch selects just one copy according to the product of its two other signs and gives factors $`1,g,g,\gamma`$. Thus a tree with a single mark has $`Z=(1+U)/2\le K/2`$. In a tree with two marks no cycle arises from the lifts: when the marks share a triple, the two active lifts there have only their third site in common; otherwise each triple has at most one active lift. Splitting a site alone cannot create cycles.

For two marks sharing a triple with private amplitude z, direct summation over its two active lifts gives

```math
4Z=1+UU'+\gamma^2(U+U')-2uAA'z.                             \tag{11}
```

For instance, for a red private sign the lifts pair like colors and for blue unlike colors; only the singleton flags at both marks contribute the last term, from the difference between $`\gamma`$ and 1. This is less than $`4/3`$ since $`|U|,|U'|\le R^2`$.

For a path between ordinary sites of signs $`\sigma,\tau`$, integrating out an ordinary private site of amplitude z gives the matrix

```math
\begin{pmatrix}1-u z\sigma\tau/2&g\\g&1\end{pmatrix}.
```

Use coordinates $`(p,q,e,f)`$ for the total and the sign-weighted sum with flag 0 and then the same pair with flag 1. Traversal to an ordinary junction of amplitude a gives the transformation

```math
(p,q,e,f)\ \longmapsto\ (p+g e,-u z q/2,0,a(gp+e)).            \tag{12}
```

At the mark end, for fixed two flags i,j integrate the private site before reaching the ordinary neighbor of sign $`\sigma`$. The two resulting factors at that neighbor are

```math
1-u(i+j)/2+u z\sigma(i-j)/2,\qquad \gamma+u(i+j)/2 .
```

Summing against (10) with the overall $`1/2`$ removed gives

```math
L+\delta\sigma,\quad\gamma+U,\qquad
                     L=1+\gamma U,\quad\delta=u z A .                  \tag{13}
```

Consequently two marks separated by at least two edges of a tree have

```math
4Z=LL'+\delta\delta'\prod_{\rm interior}(-u z_i/2),
```

also when there is only one intervening junction and the product is empty. Again this is less than $`4/3`$. For later use, a mark arriving from a branch at an ordinary site gives the new weights, still averaged over that site's fair sign and still suppressing the overall $`1/2`$,

```math
L+\delta_*\sigma,\quad\eta\sigma,\qquad
    .998\le L\le1.002,\quad |\delta_*|\le.12,\quad|\eta|\le.17.          \tag{14}
```

Indeed in the first step $`\eta=a(\gamma+U)`$; each subsequent step multiplies the sign bias by $`-u z_i/2`$ and gives $`\eta=ag L`$.

### 6. A split on or near a cycle

Only one mark is possible. Its projected core is a Pasch or a loose ring of length $`l\ge4`$. In a projected unicycle with a mark, each triple in the projection has at most one active lift. The Pasch, with either (10) or (14) at one of its sites, is handled by direct summation in §7.

For a ring first use the **raw** color sum $`Z_0`$ without cycle rejection. The omitted assignments in passing from $`Z_0`$ to Z have nonnegative total: with signs fixed before any branch integration the active graph is a forest or has a single loose ring, and the $`W_0`$ calculation following (8) applies. If the mark is a junction, fix its flags i,j. By (12), the returning path has value

```math
(1-u(i+j)/2)^2+
          u^2 z z'(i-j)^2\prod_{\rm interior}(-u z_i/2)/4 ,
```

with the adjacent private amplitudes $`z,z'`$. The two singleton contributions cancel, so $`2Z_0=1+\gamma^2 U\le K`$.

There are three more cases. Suppress the same $`1/2`$ as in (13). For a mark on the private site of the exceptional edge $`*`$, the integrated matrix between its other two sites is

```math
\begin{pmatrix}
               L-uA\sigma\tau&\gamma+U+uA\sigma\tau\\
               \gamma+U+uA\sigma\tau&1+U
             \end{pmatrix}.
```

With (14) at a private site instead, the entries are
$`L-u\eta\sigma\tau/2,\ gL-u\delta_*\sigma\tau/2,\ gL-u\delta_*\sigma\tau/2,\ L`$.
Taking the trace with the remaining ordinary steps of (12) gives the first and third rows below. For (14) at a junction use (12) with that site's two weights changed. In detail an ordinary string of at least two steps has outputs $`p+ge,\ q\prod(-u z_i/2),0, a_{\rm last}g(p+ge)`$; this makes all three traces immediate:

```math
\begin{array}{c|l}
     &2Z_0\\ \hline
  \text{mark private}        &L-u A\prod_{i\ne *}(-u z_i/2)\\
  \text{off, to junction}    &L(1+\prod_i(-u z_i/2))\\
  \text{off, to private}     &L-u\eta\prod_{i\ne *}(-u z_i/2)/2 .
 \end{array}                                                          \tag{15}
```

Here $`L\le K`$; each correction is at most $`2\cdot .17^l`$ in absolute value.

We can more than pay for these corrections by discarding the full active ring. After the hanging integrations let the junction signs be arbitrary and require ordinary private signs to be the product of their adjacent signs. This costs a factor at least $`2^{-l}`$. In (14) the ordinary multiplier is at least .878 and the effective signed amplitude has modulus at most $`.17/.878<R`$. For a private mark the active copy is determined by the sign product $`\xi=\sigma\tau`$; summing over the inactive flag gives ordinary multiplier $`1-A\xi\ge.665`$ and signed amplitude

```math
\frac{A\xi+U}{1-A\xi}.
```

It is bounded in absolute value by R: if $`d=0`$ in (10) the ratio is $`r\xi`$; otherwise $`A\le r/2,\ |U|\le.01 R^2`$.

The resulting raw ring is the trace of a product of $`\operatorname{diag}(1,x)T(z)`$, with $`|x|,|z|\le R`$. In the basis $`(1,R),(1,-R)`$ each such matrix has entries at least .12 and column sums at least .88. Indeed the two entries in a column are half the first component of (4), plus and minus $`x/(2R)`$ times the second, with the inputs $`z,\pm R`$; check the corners. Thus the trace is at least $`.24\cdot .88^{l-1}`$, by extracting one factor. In the units of (15) the omitted mass is at least

```math
.665\cdot2^{-l}\cdot.24\cdot.88^{l-1}
                           > 2\cdot.17^l\qquad(l\ge4).
```

This proves the ring bound.

### 7. Small integral certificate

Here is a self-contained integer check of all the remaining estimates. The basis P uses three edges of a Pasch; F completes to the plane on seven vertices. All lists are closed by taking their weight-three span. The two other touching-triangle lists and the two five-edge lists are as in [S, §5]. The input m of the checker selects the following operations.

* For $`m=0`$ test positivity of W on signed amplitudes $`\pm R`$; for P also test the rooted ratio at site 0 in absolute value against 1.4. Corners suffice by separate affinity, including for the two linear inequalities on the rooted coefficients. The flag-1 endpoint still includes its factor $`\pm R`$, so the multiplier on the flag-0 term is $`1.4R=.469`$.
* For $`m=1,5`$ use P with a path from 0 to m. The two cases are pairs contained or not contained in a triple (the four triples of a Pasch can be arbitrarily permuted). Contract against the corners of (8) and use the negative of the connected contribution from §4 as the coefficient of s.
* For $`m=-1,-2,-3`$ test the projected integrals **with** cycle rejection. For $`-1`$ site 0 has (10), with $`0\le A\le R,\ -.113\le U\le.002`$; for $`-2`$ it has (14); both tests omit the outer $`1/2`$ and check against 1. In the first case a dummy sign at site 0 is counted twice to keep the denominator unchanged, the actual signs there being fixed on two copies. The last case is the unmarked plane. All ordinary amplitudes are tested at $`0,R`$.

In the positive-index part (including zero), sum over flags and ordinary forests, applying the Walsh transform to test all amplitude signs. In the negative-index part, sum over the sign assignments which pass the incidence test and then over flags, applying the subset sum to allow zero amplitudes. Use integer polynomials in $`t=u-1`$, scaling site factors by 200 and clearing the other small denominators separately. For a required positive polynomial $`f=\sum_{i=0}^M f_i t^i`$ the check is

```math
100^M f_0+\sum_{i=1}^M 100^{M-i}\min(f_i,0)>0,
```

sufficient on the entire interval. The program below (JavaScript with BigInt) checks all ten lists; the last column prints the smallest positive integer in this check for each list.

```javascript
const P=[[0,1,2],[0,3,4],[1,3,5]], F=[...P,[0,5,6]];
const ids=n=>Array.from({length:n},(_,i)=>i);
function theta(...ls){
  let b=[[],[]], w=0;
  for(let l of ls){
    let u=0;
    for(let i=1;i<=l;i++){
      let v=i==l?1:b.length;
      if(v==b.length) b.push([]);
      b[u].push(w); b[v].push(w++); u=v;
    }
  }
  for(let z of b) if(z.length==2) z.push(w++);
  return b;
}
function check(b,m){
  let n=1+Math.max(...b.flat()), E=[];
  for(let I=1;I<1<<b.length;I++){
    let X=0;
    b.forEach((e,i)=>{if(I>>i&1)for(let j of e)X^=1<<j});
    let e=ids(n).filter(i=>X>>i&1);
    if(e.length<3)throw Error("basis");
    if(e.length==3)E.push(e);
  }
  let M=E.length,N=1<<n,f=ids(n+1);
  function root(i){return f[i]==i?i:root(f[i])}
  const rows=(r,c)=>ids(r).map(()=>ids(c).map(()=>0n));
  const add=(x,y,a=1n)=>x.map((t,i)=>t+a*y[i]);
  const mul=(x,a)=>x.map(t=>BigInt(a)*t);
  const dot=(x,a)=>x.reduce((t,y,i)=>add(t,mul(y,a[i])),rows(1,M+1)[0]);
  const lo=x=>x.reduce((s,t,i)=>100n*s+(i&&t>0n?0n:t),0n);
  let low=null;
  function pos(x){
    let v=lo(x); if(v<=0n)throw Error("bound");
    if(low==null||v<low)low=v;
  }
  if(m>=0){
    let X=ids(N).map(()=>rows(5,M+1)),A=rows(M+1,M+1);
    A[0][0]=1n;
    for(let i=0;i<M;i++)A[i+1]=A[i].map((v,j)=>-v-(j?A[i][j-1]:0n));
    for(let I=0;I<N;I++){
      let t=i=>I>>i&1,d=E.map(e=>e.filter(i=>!t(i))).filter(e=>e.length==2);
      let w=ids(n).reduce((w,i)=>w*(t(i)?67n:200n),1n),k=2*t(0)+t(m);
      function dfs(j,h){
        if(j==d.length){
          X[I][k]=add(X[I][k],A[h],w);
          if(!k&&m&&root(0)==root(m))X[I][4]=add(X[I][4],A[h],-w);
          return;
        }
        dfs(j+1,h);
        let [x,y]=d[j].map(root);
        if(x!=y){f[x]=y;dfs(j+1,h+1);f[x]=x}
      }
      dfs(0,0);
    }
    for(let l=1;l<N;l*=2)for(let i=0;i<N;i++)if(!(i&l))
      for(let j=0;j<5;j++){
        let x=X[i][j],y=X[i+l][j];
        X[i][j]=add(x,y);X[i+l][j]=add(x,y,-1n);
      }
    for(let v of X){
      if(!m){
        pos(add(v[0],v[3]));
        if(b==P)for(let s of [-1n,1n])pos(add(mul(v[0],469),v[3],s*1000n));
      }else for(let a of [-60,60])for(let c of [-60,60])
        for(let e of [-80,135])for(let g of [-34,34])
          pos(dot(v,[100,a,c,e,g]));
    }
  }else{
    let on=m==-1,off=m==-2,L=on||off?1:0;
    let X=ids(N>>L).map(()=>rows(4,M+1));
    if(on)E=E.concat(E.filter(e=>e.includes(0)).map(e=>e.map(i=>i||n)));
    for(let H=0;H<N;H++){
      let s=i=>on&&i==n?1:on&&!i?0:H>>i&1;
      f=ids(n+1);
      let T=E.filter(e=>e.filter(s).length%2==0);
      if(!T.every(e=>{
        let [x,y,z]=e.map(root);
        if(x==y||y==z||x==z)return false;
        f[x]=f[y]=z;return true;
      }))continue;
      for(let I=0;I<(N<<Number(on));I++){
        let h=T.filter(e=>e.filter(i=>I>>i&1).length==1).length;
        let w=h%2?-1n:1n;
        for(let i=L;i<n;i++)w*=I>>i&1?(s(i)?-67n:67n):200n;
        let k=on?(I&1)+2*(I>>n):off?2*(I&1)+(H&1):0;
        X[(I&(N-1))>>L][k][h]+=w;
      }
    }
    for(let l=1;l<X.length;l*=2)for(let i=0;i<X.length;i++)if(i&l)
      for(let j=0;j<4;j++)X[i][j]=add(X[i][j],X[i-l][j]);
    function upper(v,a){
      let y=mul(dot(v,a),-1);
      y[0]+=BigInt(1000*N)*200n**BigInt(n-L);
      pos(y);
    }
    for(let v of X){
      if(on)for(let a of [0,335])for(let c of [-113,2])upper(v,[1000,a,-a,c]);
      else if(off)for(let g of [998,1002])for(let a of [-120,120])
        for(let c of [-170,170])upper(v,[g+a,g-a,c,-c]);
      else upper(v,[1000,0,0,0]);
    }
  }
  console.log(n,M,m,low.toString());
}
check(P,0);check(P,1);check(P,5);
check([...P,[0,6,7],[1,6,8]],0);
check([...P,[0,6,7],[0,8,9],[6,8,10]],0);
check(theta(1,2,3),0);check(theta(2,2,2),0);
check(P,-1);check(P,-2);check(F,-3);
```

### 8. Packing and the moving corner

For $`j+1`$ projected doubletons without a triple, any one can be the anchor; then j marks remain. By (5) the density contribution per proposal is at most $`(K/2)^j`$, except that two connected marks can instead cost $`(1/3)(K/2)^{j-2}`$. The latter exception occurs at most once per proposal. Multiplying by $`j+1`$ gives at most K in every case since $`1\le K\le1.002`$.

With one projected triple and j doubletons, the three anchor choices are within the triple. Every mark lies in its own tree by the restriction with an extra zero. That zero is forced blue; the added active triple through each mark uses both its copies. These new triples make no cycle, since within each marked tree the two copies were disconnected. Indeed each projected branch met only one copy. For an ordinary or special flag at the zero, summing against (10) contributes respectively $`(1+U_i)/2,(\gamma+U_i)/2`$ per mark. The resulting upper bound is

```math
3\cdot2^{-j-1}
            \left(\prod_i(1+U_i)-r\prod_i(\gamma+U_i)\right)\le K .
```

For $`j=0`$ this is $`3(1-r)/2`$; otherwise use $`1+U_i\le K`$ and $`|\gamma+U_i|<.123`$. No other projected patterns can carry the packing. Divide by K and fill the missing projected density by all-red columns. By shift invariance this gives (1) exactly.

Conditional on the one proposed doubleton with no further projected coincidence the n addresses are a uniform ordered sample of distinct nonzero values. By [S, §7] with probability $`1-O(\lambda^2)-o(1)`$ the projected graph consists of trees, and **every coloring** passes the restriction at all shifts. The integral is then exactly one. To see concentration of H use the tree means in §2. For a fixed site with value y the degree is the number of complete pairs of the form $`\{z,z+y\}`$ among the other $`n-1`$ values. These pairs partition $`G\setminus\{0,y\}`$, and the j-th falling factorial moment of the degree is

```math
((q-2)/2)_j \,(n-1)_{2j}/(q-2)_{2j}\longrightarrow(2\lambda)^j .
```

Thus the degree converges to $`{\rm Poi}(2\lambda)`$, giving the proposed center $`r e^{-u\lambda}`$. The empirical average of $`r g^{\deg}`$ converges to that same constant in probability: under iid sampling a single replacement changes a bounded multiple of one plus the old and new incident triple counts, whose second moments are bounded since distinct row equations are pairwise independent. Use the independent-coordinate variance bound and condition on distinct nonzero addresses, an event of probability bounded below. Here the statistic on iid samples uses triples of distinct **indices**, agreeing after conditioning.

As in [S, §§7–8], outside an event of vanishing probability all trees have size $`O(\log b)`$; on the local restriction the expected number of sites on non-tree components is bounded by summing [S, (11)] with one size factor. Thus these sites do not affect the center in probability. The tree components have product color laws before testing other shifts and total conditional variance $`O(b\log b)`$ for their signed sum. Non-tree components have mass at most one; other shifts only delete nonnegative weight. This gives concentration in mean of the packed mass, not merely outside the $`O(\lambda^2)`$ exceptional event. Applying [S, (3)] proves (3).

Finally $`r\mapsto r e^{-u(r)\lambda}`$ is strictly increasing over the specified interval and covers $`[.333,.334]`$ for all sufficiently small $`\lambda`$. At $`r=1/3`$ the image is $`h_*=\tfrac13e^{-\lambda}`$. For $`h<h_*`$ we have $`r=h+\lambda h u(h)+O(\lambda^2)`$ uniformly, and

```math
\frac{h u(h)}{1-h}=\frac1{2h}-1 .
```

Expand $`1/K=2/[3(1-r)]`$ in (3). For $`h\ge h_*`$, K is one, so the lower bound is $`1-O(\lambda^2)`$. These two estimates and the upper bound give (2). In particular the location to first order is the same as in the necessary condition [M, (3)]; this argument still leaves the possible second-order deficit there open. $`\square`$
