# Genus sixteen is the first collision for tame cyclic three-point covers

> **导读**　对曲线的每个有限局部增厚，分别看一次相对 $K_0$，能不能恢复雅可比簇的几何 $p$ 阶群概形？在驯循环三点覆盖这个类内，第一次失败恰在亏格 16。本文给出特征 619 的两条显式曲线，也附上排除更低亏格的短程序。两个条件很重要：两条曲线必须在同一特征下比较，而且每次测试只保留抽象群，不要求不同测试之间的同构相容。本文是未经同行评议的研究稿。

## 1. Statement and scope

Let $k$ be finite of characteristic $p$. A test on a smooth projective geometrically connected curve $C/k$ is the abstract group

```math
\ker[K_0(C_R)\longrightarrow K_0(C_{\kappa})],
\qquad C_R=C\times_k\operatorname{Spec}R,
```

where $R$ is a finite commutative local $k$-algebra with residue field $\kappa$. The groups come without distinguished elements or maps between different tests. The class of curves under consideration consists of curves admitting, over $\bar k$, a connected tame cyclic covering of the projective line with exactly three branch points. Forms of such covers are allowed; the two covering degrees need not agree.

**Theorem.** If two such curves over a common finite field have isomorphic outputs on every test, then they have the same genus $g$. When $g\le15$ their Jacobians have geometrically isomorphic $p$-divisible groups. At $g=16$ the conclusion can fail even on $p$-torsion. The smallest possible characteristic for failure at this genus is $619$. In that example, after one finite extension of the ground field, the absolute $K_0$ groups are also isomorphic, even as $\lambda$-rings, separately for every finite commutative algebra over the enlarged field.

This is a minimum **within the indicated class**. For the upper bound we use explicit words; the lower bound is a finite enumeration, reproduced in §4. For the connection with point groups and the calculation of the words we use [the companion paper, §§2–4](pointwise-k0-and-one-pullback.md). We recall the precise inputs.

* The test measures the kernel of reduction on points of the Jacobian. In particular dual numbers recover the genus. For Jacobians of equal dimension the entire collection of tests is equivalent to the Smith data of all powers of Frobenius on the contravariant Dieudonné module. The unit factors here can be retained because the heights agree. This equivalence concerns **individual** group isomorphisms, not an isomorphism of functors.
* A cover in this class has an equation $y^n=x^a(x-1)^b$ over $\bar k$, with $a,b,c$ strictly positive, $a+b+c=n$, $\gcd(n,a,b)=1$, $p\nmid n$. Here exponents are read modulo $n$; simultaneous negation if necessary makes their sum $n$. Simultaneous multiplication by a unit modulo $n$ and permutation of the branch points preserve its geometric class.
* Let $j$ run over the nonzero residues modulo $n$ for which none of $ja,jb,jc$ vanish. Multiplication by $p$ permutes these labels. On each cycle, in that order, record a one when $[aj]_n+[bj]_n>n$ and zero otherwise, with brackets meaning least nonnegative residues. The label gives a line in the geometric Dieudonné module, and $F$ along its outgoing edge is $p$ to this recorded power times a unit, with the usual coefficient Frobenius. Equivalently one can take the complementary words throughout by changing the convention on characters: the label $-j$ supplies the complement of $j$. The Smith exponents of $F^r$ are the numbers of ones in the cyclic windows of length $r$, including one window for every starting position and counting repetitions.

We use one further elementary observation. Replacing a word $w^d$ by $d$ copies of $w$ does not change the geometric Dieudonné module. First remove the unit factors by rescaling along each cycle. Over $W(\bar k)$ the closing equation $\sigma^m u=a u$ for a unit $a$ and $m\ge1$ is soluble: solve modulo $p$ and lift one digit at a time by surjectivity of $x\mapsto x^{p^m}-x$ on $\bar k$. If $|w|=l$, on the $d$ copies of the first position, the normalized return around $w$ is the cyclic permutation composed with $\sigma^l$. A fixed basis is given by the vectors with successive coordinates $x,\sigma^l x,\ldots,\sigma^{(d-1)l}x$ for unramified lifts of an $\mathbf F_{p^l}$-basis of $\mathbf F_{p^{ld}}$. Its determinant is a unit by the Moore determinant. Transport this basis through the other positions by the normalized steps. This splits the cycle as claimed, for $V$ as well since $FV=p$. Consequently equal multisets of primitive cyclic words, with multiplicities, suffice to give isomorphic geometric $p$-divisible groups.

## 2. The pair

Let $p=619$ and take the smooth projective models

```math
 C_A:\ y^{64}=x(x-1)^{31},\qquad
 C_B:\ y^{34}=x(x-1).
```

Both have a rational point above zero and genus $16$. For $C_A$ the labels are the 32 odd residues modulo 64. For $C_B$ they are the 32 nonzero residues modulo 34 different from 17. The prime $619$ reduces to 43 and 7, respectively, both of order 16. For the second curve the odd and even labels each form one orbit. The resulting words, rotated to their lexicographically least starting position, are

| Curve | Word | Multiplicity |
|:--|:--|--:|
| $C_A$ | `0000011011111001` | 2 |
| $C_B$ | `0000010011111011` | 2 |

The two words are reversals up to rotation. All the window multisets therefore agree. In particular all the tests agree already over the prime field.

There is no need to appeal to uniqueness of word decompositions to distinguish the geometric groups. In a word written with a one for an $F$-edge divisible by $p$, a position is killed modulo $p$ by $F^2$ precisely if the next two edges contain a one, and by $V^3$ precisely if the preceding three edges contain a zero. Different surviving basis vectors have different images under either operator. Counting the positions satisfying both tests gives

```math
\dim(\ker F^2\cap\ker V^3)=18\quad\text{on }C_A,\qquad
\dim(\ker F^2\cap\ker V^3)=16\quad\text{on }C_B .
```

Hence the geometric finite group schemes $J_A[p]$ and $J_B[p]$ are not isomorphic.

There is even a single endomorphism distinguishing the outputs. With the indexing of [the companion paper, §5](pointwise-k0-and-one-pullback.md), put $R=k[T]/(T^{p^2+1})$ and $\tau(T)=T^{p^2}$. Denote the relative group by $H$. The image of $\tau^*:H[p^2]\to H/pH$ has order $|k|^4$ on $C_A$ and $|k|^2$ on $C_B$: the total numbers of cyclic occurrences of `110` are 4 on both curves, while the counts of `11000` are 0 and 2 respectively.

## 3. A common field for the absolute tests

Over $\mathbf F_{p^{16}}$ the sixteenth power of Frobenius is linear on the crystalline lines and has a single scalar on each orbit. Indeed these lines are defined there, and the linear extension of prime-field Frobenius permutes them by multiplication by $p$. Explicitly, if $\psi_c$ denotes the deck action on the Jacobian and $\phi$ the prime-field Frobenius endomorphism, then $\phi\psi_c=\psi_{c^p}\phi$. Contravariance gives $D(\psi_c)D(\phi)=D(\phi)D(\psi_{c^p})$. The sixteenth power of the linear extension equals the sixteenth semilinear iterate. On $C_A$ the automorphism

```math
     (x,y)\longmapsto(1-x,y^{31}/(x-1)^{15})
```

is defined over $\mathbf F_p$ and interchanges the two orbits: $31^2=1+15\cdot64$ and $31\notin\langle43\rangle$ modulo 64. Thus the two scalars coincide. Polarization pairs the lines indexed by $j$ and $-j$ and the sixteenth power multiplies this pairing by $p^{16}$. For $C_B$ the same paired lines already belong to a single orbit since $7^8=-1$ modulo 34. In both cases every scalar squares to $p^{16}$.

It follows that over $k'=\mathbf F_{p^{32}}$ the Frobenius endomorphism of each Jacobian is multiplication by $p^{16}$. Faithfulness here needs no isogeny classification: if an endomorphism acts as zero on the rational Dieudonné module then it acts as zero on the integral one, so it kills all $p^m$-torsion schemes. It factors through multiplication by $p^m$ for all $m$, impossible for a nonzero endomorphism by intersecting the pullback of a symmetric ample class with $g-1$ copies of that class: the positive intersection number would be divisible by $p^{2m}$ for every $m$.

Thus on its extension of degree $h$ each Jacobian has point group $(\mathbf Z/(p^{16h}-1))^{32}$. For a local test ring over $k'$, the unique finite coefficient field splits reduction. The rational points on the curves split the degree map. The rank and determinant description in the companion therefore gives isomorphic absolute $K_0$ groups and preserves the $\lambda$-structure: the reduced ideal has square zero and every class is an integer plus a difference of a line bundle and the trivial line. Products of local algebras give the general assertion.

## 4. Finite certificate for the lower bound

Put $d_i=\gcd(a_i,n)$ for $a_i=a,b,c$. These are pairwise coprime proper divisors of $n$. Riemann–Hurwitz gives $2g-2=n-\sum_i d_i$. Moreover $\sum d_i\le n/2+3$. In increasing order, if the middle divisor is one this follows directly; if the least is one and the middle is at least two, use $(d_2-2)(d_3-2)\ge0$ and $d_2d_3\mid n$. When all are at least two, their sum is at most half their product plus three, by monotonicity in each variable. Consequently

```math
                          n\le4g+2 .
```

It is enough to examine $3\le n\le66$. For each triple and unit $p\bmod n$ the program below records two lists:

1. the signature of window histograms at lengths 1 through $2g$;
2. the sorted multiset of primitive cyclic words, splitting every periodic word into repeated copies.

If records have the same signature but different multisets, they can come from a common characteristic only if their two residues agree modulo the greatest common divisor of their degrees. The program finds no compatible pair in genera below 16. At genus 16 it checks the actual prime characteristics at most 619. Testing these finitely many window lengths is a **necessary**, not an asserted sufficient, condition for collision. Sufficiency for our example follows separately from reversal.

The finite checks use only small integers and strings. To run the certificate use any ordinary JavaScript implementation. The reported columns are genus, number of records after symmetry reduction, number of different primitive multisets, number of different signatures, number of signatures with more than one multiset, and number of those admitting a congruence-compatible pair.

```javascript
function check(ok){ if(!ok) throw Error("certificate failed"); }
function gcd(a,b){ return b ? gcd(b,a%b) : a; }

function primitive(w){
  let d=1;
  while(w.length%d || w.slice(0,d).repeat(w.length/d)!=w) ++d;
  const u=w.slice(0,d);
  const v=Array.from(u,(_,j)=>u.slice(j)+u.slice(0,j)).sort()[0];
  return Array(w.length/d).fill(v);
}

function words(n,p,a,b,g){
  let W=[], seen=new Set();
  for(let i=1;i<n;i++){
    if(seen.has(i) || a*i%n==0 || b*i%n==0 || (a+b)*i%n==0) continue;
    let w="", j=i;
    do {
      w+=Number((a*j%n)+(b*j%n)>n);
      seen.add(j); j=j*p%n;
    } while(j!=i);
    W.push(...primitive(w));
  }
  check(seen.size==2*g);
  return W.sort();
}

function signature(W,g){
  let windows=[];
  for(let r=1;r<=2*g;r++){
    let counts=Array(r+1).fill(0);
    for(let w of W){
      const z=w.repeat(1+Math.ceil(r/w.length));
      for(let i=0;i<w.length;i++)
        counts[z.slice(i,i+r).split("1").length-1]++;
    }
    windows.push(counts.join("."));
  }
  return windows.join("|");
}

let results=Array.from({length:17},()=>new Map());
for(let n=3;n<=66;n++){
  let units=[];
  for(let u=1;u<n;u++) if(gcd(u,n)==1) units.push(u);
  for(let a=1;3*a<=n;a++) for(let b=a;2*b<=n-a;b++){
    let c=n-a-b, g=1+(n-gcd(a,n)-gcd(b,n)-gcd(c,n))/2;
    if(g>16 || gcd(gcd(n,a),b)!=1) continue;
    // Keep the least sorted triple among translates with sum n.
    if(units.some(u=>{
      let [x,y,z]=[a*u%n,b*u%n,c*u%n].sort((h,j)=>h-j);
      return x+y+z==n && (x<a || (x==a && y<b));
    })) continue;
    for(let p of units){
      let W=words(n,p,a,b,g), s=signature(W,g), t=W.join("/");
      if(!results[g].has(s)) results[g].set(s,new Map());
      let R=results[g].get(s);
      if(!R.has(t)) R.set(t,[]);
      R.get(t).push([n,p]);
    }
  }
}

let possible=[];
for(let g=1;g<=16;g++){
  let n=0,d=0,c=0,f=0;
  for(let R of results[g].values()){
    d+=R.size;
    for(let records of R.values()) n+=records.length;
    if(R.size==1) continue;
    c++;
    let lists=[...R.values()], ok=false;
    for(let i=0;i<lists.length;i++) for(let j=0;j<i;j++)
      for(let [m,r] of lists[i]) for(let [l,s] of lists[j])
        if((r-s)%gcd(m,l)==0){
          ok=true;
          check(g==16);
          possible.push([m,r,l,s]);
        }
    if(ok) f++;
  }
  console.log([g,n,d,results[g].size,c,f].join(" "));
}
function prime(p){
  for(let d=2;d*d<=p;d++) if(p%d==0) return false;
  return true;
}
for(let p=2;p<=619;p++) if(prime(p))
  check(possible.some(([m,r,l,s])=>p%m==r && p%l==s)==(p==619));

function both(w){
  let n=w.length, t=w.repeat(3);
  return Array.from(w,(_,i)=>
    +(t.slice(n+i,n+i+2).includes("1") &&
      t.slice(n+i-3,n+i).includes("0"))).reduce((a,b)=>a+b,0);
}
let A=words(64,619,1,31,16), B=words(34,619,1,1,16);
check(A.join("/")==Array(2).fill("0000011011111001").join("/"));
check(B.join("/")==Array(2).fill("0000010011111011").join("/"));
check((A[0]+A[0]).includes(B[0].split("").reverse().join("")));
check(2*both(A[0])==18 && 2*both(B[0])==16);
```

Output:

```text
1 6 2 2 0 0
2 14 3 3 0 0
3 40 6 6 0 0
4 44 9 9 0 0
5 50 12 12 0 0
6 124 20 19 1 0
7 92 18 18 0 0
8 116 27 23 4 0
9 216 58 52 6 0
10 214 62 50 12 0
11 174 56 46 10 0
12 370 94 78 16 0
13 186 52 46 6 0
14 316 123 85 38 0
15 618 182 150 32 0
16 420 136 108 28 4
```

The same pair of words works in infinitely many characteristics: take primes in the progression $619$ modulo $1088=\operatorname{lcm}(64,34)$, by Dirichlet's theorem. In that statement the common field for absolute tests is $\mathbf F_{p^{32}}$ with the chosen prime $p$.
