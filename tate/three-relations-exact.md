# The exact quadratic laws for three relations
## Why equality in a continuous bound can be one lattice step too expensive

> **导读**　三条角关系的两个二次档可以精算到常数项。关键是连续最优的叉积不一定本原：一个分支必须退两个单位，另一个分支两对数的偏移必须相差四的非零倍数。本文为研究稿，未经同行评议。

For ordinary geometrically simple abelian varieties with angle defect three, [Three relations](three-relations.md), here called [T], gives two different quadratic main terms for the geometric cost of generating Tate classes. We determine the lower terms exactly. On one branch the naive maximizing minor would have all three components equal, so that dividing out the common factor destroys its size. On the other branch two nearby pairs of entries must have **different** imbalances with a difference divisible by four.

### 1. Result and reduction

The convention of [T] is in force: use rational $\ell$-adic Tate classes for $\ell$ different from the characteristic, and take cup products, linear combinations, pullbacks and pushforwards along homomorphisms, with arbitrary intermediate powers. Write $J_{\rm geom}$ for the least positive source power sufficient over a base extension killing all phases. We maximize it over ordinary geometrically simple classes in dimension g with defect three, fixing the characteristic p but not the size of the field.

**Theorem.** For all sufficiently large multiples of twelve, with threshold independent of p, the maximum is

```math
\begin{array}{c|c}
 12\mid g,\ 24\nmid g &\displaystyle\left\lfloor
                      \frac{(g/6)^2-g/6+1}{3}\right\rfloor\\[6pt]
 24\mid g             &(g/8)(g/8-1)-4 .
 \end{array}                                                         \tag{1}
```

There is no change if one requires a principal polarization. Combined with [T, §3], this gives exact eventual geometric maxima throughout the possible dimensions. Our examples have no phases. In particular the same maxima hold arithmetically at extension degrees divisible by four. The first line also holds arithmetically at every degree if $p\not\equiv1\bmod4$. We make no assertion that all the other arithmetic maxima agree.

We recall what is needed from [T, §§4–7]. Only regular signed permutation groups in three variables can give quadratic growth. There are two, with underlying permutations cyclic or arbitrary. Denote them by type I and type II, respectively. The number of labels up to sign is $c=12,24$, respectively; put $b=g/c$. Use representatives with sign product one. The projected integer matrix M is a sum of these signed permutations with integer coefficients in $[0,b]$. It has rank two. Write $k$ for the gcd of its two-rowed minors and X,L for primitive integer columns in the right and left kernel. Then $\operatorname{adj} M=\pm kXL^\top$.

There are strict gaps at quadratic scale in [T]. More explicitly:

* In type I, only $k=1$ and L with all three entries $\pm1$ can approach $(2b)^2/3$. The other geometric bounds are at most $5(2b)^2/16$. Here the binary rank is two and X has all entries odd. We must maximize half the sum of the two largest absolute entries of X. The same gap holds for phases of order two.
* In type II, only $k=2$, L a signed coordinate vector, and X having just one odd entry can approach $9b^2$. Indeed the case $k\|L\|_\infty=1$ costs at most $13(4b)^2/24$ geometrically; a product at least three gives at most $5(4b)^2/12$. At product two only the largest-entry branch can exceed $(4b)^2/2$, by [T, (6), (8), (9)]. This branch needs one odd coordinate of X. Binary rank two is then impossible by the common row and column parity of M, so $k=2$. Two or three nonzero entries of L give a strict gap by [T, (10), (12)]. We must maximize the largest absolute entry of X.

Thus it will suffice to compute the exact maxima in these two residual cases. Other branches have strictly smaller leading bounds, also when comparing type I with type II at the same dimension.

### 2. Feasible triples and the unused representations

Let $u,v,w$ be the rows of M. The cyclic part is the sum of three signed-permutation families, whose triples of projected entries sit at the positions

```math
(u_1,v_2,w_3),\quad(u_2,v_3,w_1),\quad(u_3,v_1,w_2).
```

Type II adds the three anticyclic families at

```math
(u_1,v_3,w_2),\quad(u_2,v_1,w_3),\quad(u_3,v_2,w_1).
```

In type II each matrix entry is the sum of two contributions. For a triple $(x,y,z)$, write m for the sum of its four group ring coefficients minus $2b$. The four coefficients are exactly

```math
d_{\epsilon}=(2b+m+\epsilon_1 x+\epsilon_2 y+\epsilon_3 z)/4,
                           \qquad \epsilon_1\epsilon_2\epsilon_3=1 .   \tag{2}
```

Thus the entries in each triple have common parity, and any two absolute values sum to at most $2b$. Conversely one can check realizability simply by substituting a proposed m in (2).

For the lower bounds we must check not just M but also invertibility on the remaining factors of the signed group algebra, since the required defect is exactly three. We recall the test. The representatives form a group, the semidirect product of a Klein four-group with $C_3$ or $S_3$. The three nontrivial weight lines for the Klein subgroup in the natural representation are permuted transitively; this proves absolute irreducibility. In type II its twist by the permutation sign is a different irreducible, by the trace at a transposition. In either type these, together with the representations of the permutation quotient, exhaust the irreducibles: their squared dimensions sum to 12 or 24.

On the permutation quotient we use the means m, since summing $2d_{\epsilon}-b$ gives $2m$. In type I we need a nonzero total and a nonconstant triple of means. In type II the cyclic and anticyclic totals must be neither equal nor opposite. Also, denoting their triples in the displayed orders by $m^+,m^-$, we require

```math
|m^+_1+\omega m^+_2+\omega^2m^+_3|\ne
           |m^-_1+\omega m^-_2+\omega^2m^-_3|,\qquad
           \omega=\exp(2\pi i/3).
```

Indeed on the two-dimensional plane a sum of rotations and reflections acts by $z\mapsto az+b_0\bar z$, with the two displayed absolute values as coefficient moduli, up to order within each triple. Its real determinant is $|a|^2-|b_0|^2$. Finally the difference of the cyclic and anticyclic projected matrices must be invertible for the twisted representation. These checks and some coefficients strictly between 0 and b allow the phase-free principal-polarization construction of [T, §2] in every characteristic.

### 3. Type I: a compulsory defect of two in one triple

Put $N=2b$. By row signs assume $u+v+w=0$. The cross product $Y=u\times v$ is primitive and equals $\pm X$. Use cyclic column shifts and column signs so the sum of the two largest absolute entries is $|Y_1+Y_2|$. By a cyclic row shift and possibly a sign on the last column, write that column as $(-a,d,e)^\top$ with $d,e\ge0$ and $a=d+e$. The row sum zero makes the cross product unchanged under cyclic row shifts. The first two columns can be negated together to select the sign in

```math
|Y_1+Y_2|=-e(v_2-v_1)+d(w_2-w_1).
```

All the triple constraints of §2 are preserved.

Record the four nonnegative integral deficits i,j,k',l by

```math
v_1=N-a-i,\quad v_2=e-N+j,\qquad
 w_1=d-N+k',\quad w_2=N-a-l .
```

Then $u_1=e+i-k'$ and $u_2=d-j+l$. Triple parity makes **each deficit even** (compare with its entry in the last column). The inequalities $u_1-v_2\le N$ and $u_2-w_1\le N$ imply $i,l\le j+k'$. If $j=k'=0$, all four deficits vanish and direct multiplication gives

```math
Y=(d^2+de+e^2-Na)(1,1,1) .
```

Primitivity then forces cost one. Otherwise $j+k'\ge2$, whence

```math
\begin{aligned}
 J_{\rm geom}
    &=N(d+e)-d^2-de-e^2-\tfrac12[e(i+j)+d(k'+l)]\\
    &\le N(d+e)-d^2-de-e^2-\min(d,e)\\
    &\le (N^2-N+1)/3 .                                             \tag{3}
\end{aligned}
```

For the last step use symmetry and maximize the quadratic with the subtraction e at $d=(N+1)/3,\ e=(N-2)/3$.

For equality after rounding, put $t=\lfloor N/3\rfloor$ and take

```math
(d,e)=
 \begin{cases}
 (t,t-1),&N\equiv0\bmod3,\\
 (t,t),&N\equiv1\bmod3,\\
 (t+1,t),&N\equiv2\bmod3 .
 \end{cases}
```

Use $j=2,\ i=k'=l=0$. With $a=d+e$, the cyclic triples followed by their means are

```math
\begin{array}{rrr|r}
 e&e-N+2&e&e+2\\
 d-2&d&d-N&d-2\\
 -a&N-a&N-a&N-a
 \end{array}                                                        \tag{4}
```

For sufficiently large b these give integer coefficients in $[0,b]$ by (2), some strictly inside. For clarity the four coefficients in sign order $+++,+--,-+-,--+$ are

```math
\begin{array}{cccc}
 e+1 & b &1& b\\
 d-1 & b-1&b&0\\
 N-a & 0& b& b
 \end{array}
```

with the entries here read using (2). The three means have positive sum and are not all equal. The rows sum to zero. Writing $H=d^2+de+e^2-Na$, we find

```math
Y=(H+2e,\ H,\ H+2(N-d)).
```

At least one of d,e is odd, so H is odd. In each case $\gcd(e,N-d)=1$ (for $N=3t$ use t even). Thus Y is primitive. For large b all entries are negative, with the first two largest in absolute value. The cost is $-H-e=\lfloor(N^2-N+1)/3\rfloor$, by substitution. This proves the first line.

### 4. Type II: two different imbalances

Put $n=3b$. Permute rows and columns, and apply signs. We may arrange $w=0$ and the two-row minor of largest modulus in the first two columns. For a maximum near the leading bound this determinant must add the moduli of its two terms, since each term alone is at most $n^2$. Thus write

```math
u=(A,B,U),\qquad v=(C,-D,V),
                       \qquad A,B,C,D>0 .
```

These changes preserve the two systems of triples, possibly interchanging them. The primitive column is

```math
X=\tfrac12(BV+DU,\ CU-AV,\ -AD-BC)^\top,\qquad
                  J_{\rm geom}=(AD+BC)/2 .                           \tag{5}
```

From §2 put

```math
x=2n-A-D,\qquad y=2n-B-C .
```

Then

```math
x+y\ge |U|+|V|,\qquad x,y\ge0 .             \tag{6}
```

Indeed the cyclic triple containing $u_1,v_2$ pays at most $2b$ toward $A+D$. The other two contributions pay at most $4b$ less the absolute values of the anticyclic contributions to $u_3,v_3$, since each is paired with one of them. Reverse cyclic and anticyclic for $B+C$, then use the triangle inequality.

Modulo two the matrix has rank one since $k=2$. The zero last row and common row and column parity force identical nonzero binary first and second rows, of even weight. Consequently $x+y$ is even. If $x+y\ge4$, then

```math
J_{\rm geom}\le\big((2n-x)^2+(2n-y)^2\big)/8
                         \le n^2-2n+2 .
```

The second inequality uses the maximum at $(x,y)=(0,4)$ or its reverse on $0\le x,y\le2n,\ x+y\ge4$. This is already strictly less than the target for large b. If $U=V=0$, primitivity in (5) gives cost one.

We are left with $x+y=2$. If U,V are even, (6) forces one of them zero and the other of modulus two, with A,B,C,D all odd. Then the first two entries of X are both odd, impossible on this branch. Therefore $|U|=|V|=1$. We may interchange the first two columns and change signs to make A,C even and B,D odd, still with the sign pattern in (5). Then $x=y=1$. Write

```math
A=n-a,\quad D=n-1+a,\qquad
              B=n-1+c,\quad C=n-c .
```

Since $(1,0,0)^\top$ lies in the binary kernel and X has just one odd entry, that entry must be the first: the other two columns coincide and are nonzero modulo two. The second entry in (5) must thus be even. As A,C are even and U,V odd, this requires $A\equiv C\bmod4$, or $a\equiv c\bmod4$. Then $B\equiv D\bmod4$, so the first entry can be odd only if $U=V$. If $a=c$, (5) becomes $(\pm B,0,-AB)^\top$; primitivity forces $B=1$ and gives at most linear cost. Otherwise $|a-c|\ge4$, so

```math
J_{\rm geom}
          =n(n-1)-\tfrac12\{a(a-1)+c(c-1)\}
          \le n(n-1)-4 .                                            \tag{7}
```

Indeed the subtracted term is $((a+c-1)^2+(a-c)^2-1)/4$, with $a+c$ even.

For equality, take $\epsilon=b\bmod2$ in $\{0,1\}$, $a=\epsilon-2,\ c=\epsilon+2$, $U=V=1$. The cyclic triples followed by the anticyclic triples, with their means, are

```math
\begin{array}{rrr|r}
 b+1-a & -b+1-a &1&1\\
 2b&0&0&0\\
 1&2b-1&1&-1\\ \hline
 2b-1&1&-1&1\\
 b-1+c&b+1-c&-1&1\\
 0&-2b&0&0
 \end{array}                                                        \tag{8}
```

These give (5) with the prescribed entries. All the coefficients from (2) are integral in $[0,b]$ for large b, with strict interior values. The two totals of means are 0 and 2, and the squared moduli in the quotient test are 3 and 1. The difference of the projected matrices is

```math
\begin{pmatrix}
 -b+2-a & b+1-c &1\\
 b-2+c  & b+1-a &-1\\
 0 &2 &2
 \end{pmatrix}
```

of determinant $-4b^2+O(b)$. Thus the unused factors are all invertible. The resulting column

```math
(n-1+\epsilon,-2,-n(n-1)+4)^\top
```

is primitive with just one odd entry. This gives equality in (7) and proves the second line of (1).

### 5. A numerical check

For example $g=108$ on the first branch has $b=9,N=18$; (4) produces the column $(-97,-107,-83)^\top$ and geometric cost 102. At $g=144$ on the second branch, $b=6,n=18$, (8) gives $(17,-2,-302)^\top$ and cost 302. These are costs of the **constructed examples**; we have not needed any assertion about when the eventual global comparison first becomes exact.

Here is a direct integer check of the triples and minors. It does not use a computation of an isogeny class or of a class group.

```js
function test(b, type) {
  const N=2*b, t=Math.floor(N/3), d=t+(N%3===2), e=t-(N%3===0);
  const n=3*b, a=b%2-2, c=b%2+2;
  const triples = type===1 ? [
    [e,e-N+2,e,e+2], [d-2,d,d-N,d-2], [-d-e,N-d-e,N-d-e,N-d-e]
  ] : [
    [b+1-a,-b+1-a,1,1], [N,0,0,0], [1,N-1,1,-1],
    [N-1,1,-1,1], [b-1+c,b+1-c,-1,1], [0,-N,0,0]
  ];
  const M = [[0,0,0],[0,0,0],[0,0,0]];
  const T = M.map(r=>r.slice());
  let mixed=false;
  for (const [j,[x,y,z,m]] of triples.entries()) {
    const sign=j<3 ? 1 : -1;
    for (const r of [1,-1]) for (const s of [1,-1]) {
      const h=(N+m+r*x+s*y+r*s*z)/4;
      if (!Number.isInteger(h) || h<0 || h>b) throw Error("box");
      mixed ||= h>0 && h<b;
      for (const [i,f] of [r,s,r*s].entries()) {
        const k=(j+3+sign*i)%3;
        M[i][k]+=f*h;
        T[i][k]+=sign*f*h;
      }
    }
  }
  function cross([u,v]) {
    return [0,1,2].map(i=>{
      let j=(i+1)%3, k=(i+2)%3;
      return u[j]*v[k]-u[k]*v[j];
    });
  }
  const X=cross(M).map(x=>x/type);
  const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
  const abs=X.map(Math.abs).sort((a,b)=>b-a);
  const cost=type===1 ? (abs[0]+abs[1])/2 : abs[0];
  const target=type===1 ? Math.floor((N*N-N+1)/3) : n*(n-1)-4;
  if (!mixed || X.some(x=>!Number.isInteger(x)) || X.reduce(gcd)!==1 ||
      X.filter(x=>x%2).length!==(type===1?3:1) ||
      M.some(r=>r.reduce((s,x,j)=>s+x*X[j],0)!==0) ||
      (type===2 && !cross(T).reduce((s,x,j)=>s+x*T[2][j],0)) ||
      cost!==target) throw Error("matrix");
  return {X,cost};
}
for (let b=8;b<=1000;b++) for (const type of [1,2]) test(b,type);
console.log(test(9,1), test(6,2));
```
