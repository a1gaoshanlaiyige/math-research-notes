# The two-block signed margin problem has minimum 36

*Research manuscript. A finite computation with a reproducible certificate.*

> **导读。** 把八个位分成两个四位块，每块任选两位、并指定这四个位的值，要求相符各行的带符号整数权重之和总是 1。若允许实权，总代价是 16；若只准整数，代价恰为 36。下界甚至只需模二的约束。由圆分长度的转移引理，八个大奇素数时得到普通长度与稳定长度之比趋于 $9/4$ 的例子。本文只解决两个块，不猜测任意块数的精确值。

## 1. Statement

Write $X=Y=\mathbf F_2^4$. On the 256 pairs $(x,y)$ give signed integer weights $w(x,y)$. Whenever two positions in x and two positions in y are fixed to arbitrary prescribed bits, require the sum of w on that fiber to equal one. Write $A_2$ for the least total absolute weight, as in [Exponential gaps between cyclotomic length and stable length](stable-gap.md), §5.

**Theorem.** Even if the fiber sums are required to equal one only modulo two, at least 36 entries are odd. In particular $A_2=36$.

Indeed for one block let b be $-1$ at the zero string, $+1$ at all four strings of weight one and at the string of weight four, and zero elsewhere. Fixing any two positions gives sum one, including when both fixed values are zero. The product $b(x)b(y)$ has cost 36. The real minimum is 16 by summing the 16 fibers of a fixed four-position choice and using the constant table $1/16$.

**Corollary.** Let N be a product of eight distinct odd primes whose minimum tends to infinity. There are cyclotomic integers $z\in\mathbf Z[\zeta_N]$ such that every positive power of z generates $\mathbf Q(\zeta_N)$, and

```math
\ell(z)\sim\frac{9N}{64},\qquad
            \ell_{\rm st}(z)\sim\frac{N}{16},\qquad
            \frac{\ell(z)}{\ell_{\rm st}(z)}\longrightarrow\frac94 .
```

Here $\ell$ counts the fewest roots of unity in a sum, and $\ell_{\rm st}(z)=\lim_j\ell(jz)/j$. This follows directly from the cited manuscript, Theorem 1 and (7), using $A_2/4^2=9/4$.

## 2. Row labels

All calculations for the lower bound are now binary. For $y\in Y$ form the eleven-bit column

```math
p(y)=(1,\ (y_i)_i,\ (y_i y_j)_{i>j}).
```

Write $s=(0,0^4,1^6)$, where superscripts denote repetitions. This is the sum of $p(y)$ for the six support points of b. For an eleven-bit vector u write $c(u)$ for the least number of distinct point columns with sum u. The columns span: the eleven squarefree monomials through degree two are independent as functions on the Boolean cube. The kernel on binary tables of the map taking the sum of their point columns is exactly the five-dimensional space of affine functions. In fact every affine function pairs to zero with every polynomial of degree at most two, since each monomial in the product misses a variable; dimensions give equality.

In particular $c(s)=6$. The indicated six points realize s. Their indicator is

```math
1+Q(y),\qquad Q(y)=\sum_{i>j} y_i y_j
```

over the binary field, by the five possible Hamming weights. Its distance to affine functions is six: the polar form $B(x,y)=Q(x+y)+Q(x)+Q(y)$ has matrix S with zero diagonal and ones off diagonal, satisfying $S^2=I$. Thus every linear term is $B(t,y)$ for some t, so adding an affine function to $1+Q$ gives a translate or its complement. In particular the triangle inequality gives $c(u)+c(u+s)\ge6$.

Put $q(x)=\sum_y w(x,y)p(y)$. The prescribed margins imply

```math
q(x)=b_0+Lx+sQ(x) \tag{1}
```

for some linear L and constant $b_0$ in the label space. Indeed, the product table already satisfies the constraints. For its difference from w every product of a degree-at-most-two monomial in x with such a monomial in y sums to zero against the difference: complete the two sets of positions to two each and sum the prescribed fibers. Thus each coordinate of the difference of the row labels is in the affine kernel just described. The number of odd entries is at least

```math
\sum_x c(q(x)). \tag{2}
```

This sum is even, since the parity of $c(q(x))$ is its constant-monomial coordinate, an affine function of x. Suppose for contradiction it is at most 34.

## 3. Rank reduction and short rows

If L modulo $\langle s\rangle$ has a nonzero kernel element a, pair x with $x+a$. Their labels differ by $s(B(x,a)+e)$ for a fixed bit e. Four pairs therefore contribute at least six each. In the other four pairs the two labels coincide. Their eight indices form a translate of $a^\perp$. Choose four representatives in a translate of a complement to $\langle a\rangle$ in $a^\perp$. The form B on this two-dimensional complement is nondegenerate, since the radical on $a^\perp$ is exactly $\langle a\rangle$. Summing (1) on the four representatives gives s, by polarization. Their doubled contribution is at least twelve, yielding 36 already.

Consequently all labels are distinct even modulo $\langle s\rangle$. Call labels of cost one **points** and those of cost two **edges**. They are the 16 point columns and the 120 sums of two different point columns. Two such edge sums cannot coincide, since a nonzero affine function has weight at least eight. There is at most one zero label.

If all costs are odd, at least seven rows have point labels. No four distinct such indices can sum to zero: by (1) their labels would sum to zero or s, impossible by the minimum affine weight and $c(s)=6$. Thus all pairwise sums of distinct such indices are distinct nonzero vectors, whereas $\binom72>15$.

If all costs are even, there are at least 13 edge labels: with at most one zero, having at most twelve edges would cost at least $12\cdot2+3\cdot4=36$. Some translate of the affine basis $0,e_1,e_2,e_3,e_4$ consists entirely of edge rows. Indeed each missing point spoils at most five of the sixteen translations. Translation preserves the quadratic part Q in (1).

In the mixed case there are eight odd and eight even rows on parallel affine hyperplanes. Let u be the number of point rows, v the number of edge rows, and z the number of zero rows. Then

```math
34\ge u+3(8-u)+2v+4(8-v-z), \qquad z\le1.
```

Thus $u+v+2z\ge11$. The pair-sum argument in the odd hyperplane gives $\binom u2\le7$, so $u\le4$. Since $v+z\le8$, one has $u\ge2$ and $v\ge5$.

* If $u\ge3$, choose three point rows and complete them to an affine basis with two edge rows. Indeed the initial plane lies in the odd hyperplane, and after adding an even point the new affine span has only four even points.
* If $u=2$ we must have $z=1$. Choose the zero row and the two point rows, and complete by two edge rows: the initial plane has just two even points, and the next span has four.

In either mixed case make the chosen ordered basis the new $0,e_1,\ldots,e_4$. The quadratic part in (1) can change, but is still an ordinary squarefree quadratic form with nondegenerate polarization after constant and linear terms are absorbed.

## 4. A finite check

One more normalization keeps the check small. Affine transformations of Y with symplectic linear part (relative to S) permute the point columns by an invertible linear operator on the label space, since affine substitution preserves polynomials through degree two. They preserve s: its first two sets of moments are zero, and the full second-moment matrix S transforms by $S\mapsto A S A^{\mathsf T}=S$. Hence they preserve c and (1).

We may take an ordered pair of distinct points to $0,e_1$, and an ordered triple of distinct points to $0,e_1,e_2$ or $0,e_1,e_2+e_3$. Indeed after translation the two difference vectors in a triple are independent. If their pairing is one they form a symplectic pair; otherwise they form a basis of a totally isotropic plane. Either choice extends to a symplectic basis, by taking the orthogonal complement in the first case, or choosing dual vectors and adjusting one by an original vector to make the duals pair to zero in the second.

In the all-even case we can therefore take the first edge to be the pair $0,e_1$. Choose the other four distinct edges in any sorted order, since Q is invariant under coordinate permutations. In the mixed cases choose the last two edges sorted, since we run through all nondegenerate quadratic parts. It is harmless not to check injectivity or any other conditions on the remaining labels: we minimize over a superset.

Here is the entire certificate in JavaScript. Bit positions numbered from zero encode the constant term first, then the four singletons, then the six pairs. Addition in a binary vector space is XOR. The distance update visits each unordered pair of indices $j,j\mathbin{\mathrm{xor}}a$ twice; a second relaxation across an edge of positive weight one does not change the result. Consequently each new point column computes the minimum with or without that column. The last of the 28 allowed quadratic parts has all six coefficients one. The recursion in each test fills the affine part on a vector x from the vector with its lowest bit removed, that bit, and the origin. The homogeneous squarefree quadratic part vanishes on these five basis points.

```javascript
const point = [], E = [], F = [], w = new Uint8Array(2048).fill(17);
const s = 2016;
for(let x=0; x<16; x++){
  let a=1+2*x, k=5;
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)
    a += ((x>>i)&(x>>j)&1)<<(k++);
  for(const b of point) E.push(a^b);
  point.push(a);
}
w[0]=0;
for(const a of point)for(let j=0;j<2048;j++)
  w[j]=Math.min(w[j],1+w[j^a]);
for(let b=0;b<64;b++){
  const f=point.map(t=>{
    let z=(t>>5)&b, c=0;
    while(z){c^=1; z&=z-1;}
    return c*s;
  });
  if(f.every((_,x)=>!x||f.some((u,y)=>f[x]^u^f[x^y]))) F.push(f);
}
const counts=[0,0,0,0], best=[100,100,100,100], v=new Uint16Array(16);
function test(i,f,a,b,c,d,e){
  counts[i]++;
  v[0]=a; v[1]=b; v[2]=c; v[4]=d; v[8]=e;
  let total=w[a]+w[b]+w[c]+w[d]+w[e];
  for(let x=3;x<16;x++)if(x!==4 && x!==8){
    v[x]=v[x&(x-1)]^v[x&-x]^a;
    total+=w[v[x]^f[x]];
  }
  if(total<best[i])best[i]=total;
}
for(let j=0;j<120;j++)for(let h=0;h<j;h++){
  for(let l=1;l<h;l++)for(let t=1;t<l;t++)
    test(0,F[F.length-1],E[0],E[t],E[l],E[h],E[j]);
  for(const f of F){
    test(1,f,point[0],point[1],point[2],E[h],E[j]);
    test(2,f,point[0],point[1],point[6],E[h],E[j]);
    test(3,f,0,point[0],point[1],E[h],E[j]);
  }
}
console.log(w[s],F.length,counts,best);
```

The output, in order, is the distance of s, the number of quadratic parts, the four case counts and the four minima:

```text
6 28 [7940751,199920,199920,199920] [36,36,38,36]
```

The counts are $\binom{119}{4}$ and three copies of $28\binom{120}{2}$. All minima contradict (2) being at most 34. This proves the theorem. The proof does not assert multiplicativity of the minima for three or more blocks.
