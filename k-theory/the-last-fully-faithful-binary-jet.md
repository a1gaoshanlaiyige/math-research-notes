# The last fully faithful binary jet, and the density of good orders

> **导读**　固定底域和变量数，只改变总截断阶数。哪些阶数能从一只盘的全部可逆换元读回所有形式群同态？二元域上答案是有限集合；最后一个好阶数约为 $n2^n$，下文给出精确值。别的有限域上好阶数有无穷多个，却始终只占零密度。其计数的增长率在固定底域后与变量数无关。
>
> 这里问的是同态全忠实性。即使在坏阶数上，同构类仍然可以恢复。本文是未经同行评议的研究稿。

## 1. A prefix test

Fix the field $k=\mathbf F_q$, $q=p^f$, and $n\ge2$. An order $N\ge1$ is **good** if, on the algebra

```math
R_N=k[X_1,\ldots,X_n]/(X_1,\ldots,X_n)^{N+1},
```

evaluation on the maximal ideal is fully faithful from order-$N$ buds of smooth commutative formal Lie groups to abelian groups with the action of every $k$-algebra automorphism of $R_N$. A bud retains the law through total degree $N$. Throughout we use [*All equivariant homomorphisms*, Theorem 1](all-equivariant-maps-on-a-jet-algebra.md), including its additive counterexample at every bad order.

Write

```math
S=\left\{\sum_{i=0}^{n-1} b_i(q^n-q^i): b_i\ge0\text{ integers},
                                          \ \sum b_i>0\right\},
 \qquad T=S+\{p^j:j\ge0\}.
```

Read the base-$p$ digits of $N$ from the most significant end. **The order is bad if and only if** some nonempty prefix $h=\lfloor N/p^a\rfloor$ satisfies

```math
h\in T,\quad\text{or}\quad h\in S
                         \text{ and }N\bmod p^a\ne0.           \tag{1}
```

In fact the interval criterion of the cited theorem reads $N=d+p^j+u$, where $d$ is a positive Dickson monomial degree and $0\le u<s$, with $s$ the greatest power of $p$ dividing all its monomial exponents. Divide by $s=p^a$. If $j\ge a$ the prefix belongs to $T$; otherwise either it belongs to $T$ by a carry of one, or it belongs to $S$ with nonzero suffix. Conversely for $h=d'+p^b$ take the $p^a$-th power of a monomial of degree $d'$ and the input power $p^{a+b}$. For $h\in S$ with nonzero suffix take the $p^a$-th power of a monomial of degree $h$ and input power one. This proves (1).

In particular every nonempty prefix of a good order is good.

## 2. The binary theorem

Suppose $q=2$. Put $d=2^n,\ D=d/2$. Write $w(t)$ for the number of ones and $\ell(t)$ for the longest run of ones in the ordinary binary expansion, with both zero at zero.

**Theorem A.** For $n=2,3$ the largest good order is $D$. For $n\ge4$ it is

```math
\begin{split}
   r&=n+2-\lceil2\sqrt{n+1}\rceil,\\
   t_*&=\min_{\substack{1\le l<n\\ n-l-\lfloor n/(l+1)\rfloor=r}}
               \sum_{i=0}^{r+l-1}2^{\,i+\lfloor i/l\rfloor},\\
   \Lambda_n&=r\,2^n-t_* .
 \end{split}                                                   \tag{2}
```

The first eleven values are as follows.

| Variables $n$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Last good order | 2 | 4 | 11 | 43 | 107 | 299 | 805 | 1829 | 4389 | 10533 | 22821 |

For example in four variables order nine fails and order eleven works. The first failure and the last success need not be consecutive.

To prove the theorem, for an integer $h>0$ write

```math
j=\lceil h/d\rceil,\qquad t=jd-h .
```

Then

```math
h\in S\quad\Longleftrightarrow\quad w(t)\le j .
                                                               \tag{3}
```

Indeed, using $j+b$ summands $d-2^i$ requires writing $t+bd$ as $j+b$ powers of two no greater than $d/2$, with $b\ge0$. The minimum number of such powers is $w(t)+2b$, by ordinary carrying up to the imposed ceiling. Every count from this minimum up to the integer being represented occurs, by splitting. Thus the inequality is necessary, and if it holds one takes $b=0$ when $t\ge j$. For $t<j$, take $b=1$: then $w(t)+2\le j+1$.

For $h>D$, subtracting $2^i,\ i<n$, adds $2^i$ to $t$, possibly with a carry beyond $n$ bits. That carry lowers both the new $j$ and the computed digit count by one. Before discarding it the least digit count is $w(t)+1-\ell(t)$, by choosing the bottom of a longest run. Subtracting larger powers cannot help if all the smaller ones fail: such powers are multiples of $d$, which itself belongs to $S$, and for $h>D$ condition (3) already implies $w(t)+1-\ell(t)\le j$, including $t=0$. Therefore

```math
h>D:\qquad h\notin T
               \quad\Longleftrightarrow\quad w(t)-\ell(t)\ge j.
                                                               \tag{4}
```

Moreover in this range the right side forces $h\notin S$. At $h=D$ the prefix is allowed exactly with zero suffix. Below $D$ there is no test.

## 3. Attaining the last candidate

In an $n$-bit string with all runs of ones of length at most $l$, the largest weight is $n-\lfloor n/(l+1)\rfloor$. Use blocks of $l$ ones followed by a zero, and fill the remainder with ones. Thus

```math
\max_{0\le t<d}\{w(t)-\ell(t)\}
      =\max_{1\le l<n}\{n-l-\lfloor n/(l+1)\rfloor\}=r.
```

For the last equality minimize $u+\lceil(n+1)/u\rceil$ with $u=l+1$. The least sum of positive integers with product at least $n+1$ is $\lceil2\sqrt{n+1}\rceil$, by taking the two as equal as possible at a fixed sum; one can use $2\le u\le n$. The all-ones string adds only zero to the maximum. With $l$ fixed, the smallest number of weight $r+l$ and maximum run $l$ packs its ones as far to the right as possible. Counting bit positions from zero this gives exactly the sum in (2): the $i+1$-st one requires at least $\lfloor i/l\rfloor$ preceding zeros.

By (4) no good order larger than $D$ exceeds $r d-t_*$, with an empty candidate range if $r=0$. This settles $n=2,3$, since $r=0$ for two variables and $r d-t_*=3$ for three; $D$ itself is good by (1).

We must check the shorter prefixes of $N=r d-t_*$; maximizing the last digit statistic alone is not sufficient. Write $t=t_*,\ l=\ell(t)$. For $n\ge36$ we have

```math
r\ge25,\qquad r\ge 2l+2 .
```

Indeed $l\le\lceil2\sqrt{n+1}\rceil-2$ and $n+1\ge6\sqrt{n+1}$. In particular $N>D$. Let $a\ge1$ and $h=\lfloor N/2^a\rfloor\ge D$. Then $a<\log_2(2r)$ and hence, using $r/4\ge\log_2 r$ and $l\le(r-2)/2$,

```math
n-a>l .
```

Thus $\lceil t/2^a\rceil<2^{n-a}$, since the retained string cannot consist entirely of ones. For $j=\lceil h/d\rceil$ we have $j\le\lceil r/2^a\rceil$; the low $n-a$ bits of $jd-h$ are precisely $\lceil t/2^a\rceil$.

Deleting $a$ low bits reduces $w-\ell$ by at most $a$. Rounding up after deletion reduces it by at most $l$ more: incrementing a string with a terminal run of $b$ ones costs $b-1$ in weight, and can increase its longest run by at most one. Prepending bits does not decrease the statistic. It follows that

```math
w(jd-h)-\ell(jd-h)\ge r-a-l
                     \ge\lceil r/2^a\rceil\ge j .             \tag{5}
```

The middle inequality for $a=1$ follows from $r\ge2l+2$; for $a\ge2$ use $r/4\ge\log_2 r>a-1$. This also excludes $h=D$, whose statistic is zero. Thus every prefix is allowed.

For $4\le n\le35$ the following short exhaustive check of (5)'s **required prefix conclusion** completes the proof. All integers in this JavaScript calculation are exact, below $2^{53}$; no signed 32-bit shifts are used.

```javascript
for (let n=4; n<=35; ++n) {
  const d=2**n, a=Array.from({length:n-1},(_,i)=>i+1);
  const f=l=>n-l-Math.floor(n/(l+1)), r=Math.max(...a.map(f));
  const t=Math.min(...a.filter(l=>f(l)===r).map(l=>
    Array.from({length:r+l},(_,i)=>2**(i+Math.floor(i/l)))
         .reduce((x,y)=>x+y,0)));
  if (r*d-t<=d/2) throw n;
  for(let h=r*d-t; h>=d/2; h=Math.floor(h/2)) {
    let j=Math.ceil(h/d), u=(j*d-h).toString(2).split('0');
    if(h===d/2 || u.join('').length-Math.max(...u.map(x=>x.length))<j)
        throw n;
  }
}
```

Since prefixes preserve goodness, a good order in the Frobenius interval $[2^a,2^{a+1})$ exists precisely when $\Lambda_n\ge2^a$, with $\Lambda_n=D$ for $n=2,3$. In particular the least usable number of variables on this interval is

```math
a-\log_2 a+O(1)
                         \qquad(a\longrightarrow\infty).
```

Indeed $\Lambda_n=(n-2\sqrt n+O(1))2^n$ by (2). This counts fully faithful tests in the stated family, not the number of variables needed solely to recognize isomorphism classes.

## 4. Nonbinary fields: a finite graph

Let $q>2$, put $g=q-1$, and consider the residues modulo $g$. Define

```math
\mathcal P=\{1,p,\ldots,p^{f-1}\}\bmod g,\qquad
    \mathcal R=(\mathbf Z/g)\setminus(\{0\}\cup\mathcal P).
```

On $\mathcal R$ form the nonnegative integer matrix

```math
W_{uv}=\#\{0\le b<p:pu+b\equiv v\bmod g\}.              \tag{6}
```

Let $A_l$ count the good positive integers with exactly $l$ base-$p$ digits.

**Theorem B.**
1. For $q=3,4$, $A_l$ is eventually a positive constant. Apart from finitely many orders, the good set consists of a finite nonempty union of rays $a p^b,\ b\ge0$.
2. For $q\ge5$, $W$ is primitive and its spectral radius $\rho_q$ satisfies $1<\rho_q<p$. For some $c_{n,q}>0$,

```math
A_l\sim c_{n,q}\rho_q^l.
```

   In particular for $q=p\ge5$, $\rho_q=p-2$; for $q=8$ it is the positive root greater than one of $z^3-z^2-1=0$.
3. In every case the generating series of $A_l$ is rational. For every finite field, including the binary field, the good orders have natural density zero.

Here is a cutoff that makes (6) exact after a finite initial part. The semigroup $S/g$, with zero adjoined, has generators

```math
a_i=(q^n-q^i)/(q-1)\quad (0\le i<n).
```

Every element has a unique expression with coefficients at $a_i$ for $i<n-1$ in $[0,q-1]$ and the final coefficient nonnegative. For existence use $q a_i=a_{i+1}+q a_{n-1}$. Uniqueness of the earlier coefficients modulo $a_{n-1}=q^{n-1}$ follows successively modulo $q,q^2,\ldots$, since $a_i/q^i\equiv1\bmod q$. Thus in each residue class the least nonnegative representative **in this semigroup** is the bounded sum omitting the last generator. The conductor is

```math
c=\sum_{i<n-1}(q-1)a_i-a_{n-1}+1
             =(n-1)q^n-(q^n-1)/(q-1)+1.
```

For every $h\ge H=gc+p^{f-1}$ we therefore have

```math
h\in S\ \Longleftrightarrow\ h\equiv0\bmod g,\qquad
       h\in T\ \Longleftrightarrow\ h\bmod g\in\mathcal P.
```

All tests on smaller prefixes are finite, using (1).

Choose a length $l_0$ with $p^{l_0-1}\ge H$. There are two types of good prefixes of this length:
* If the prefix or any earlier prefix belongs to $S$, only a string of zeros can be appended. Such extensions really are good: the current prefix is a multiple of $g$, remains so, and the earlier suffixes in question stay zero.
* All other good prefixes are **live**, in a residue of $\mathcal R$. From a live large prefix a digit leading into $\mathcal P$ is forbidden; one leading to zero allows only zeros thereafter; all other digits follow (6).

If $v$ counts live prefixes by residue as a row, $b$ counts the first type, $\mathbf1$ is the column of ones, and $w_u$ counts digits leading from $u$ to zero, this gives exactly

```math
A_{l_0+t}=b+v W^t\mathbf1+\sum_{i=0}^{t-1}v W^i w .
                                                               \tag{7}
```

In particular the generating series is rational. For $q=3,4$ the live set is empty; the constant is positive since $(q-1)p^j$ is always good by the interval criterion, as shown in [*All equivariant homomorphisms*, §8](all-equivariant-maps-on-a-jet-algebra.md).

For $q\ge5$, start with any live representative $1\le a<g$. No prefix yet reaches the smallest element of $S$. Append zeros, which rotate the residue by multiplication by $p$ and keep it live. This proves $v\ne0$ in (7).

To see primitivity, a path implementing $u\mapsto u+b p^j$ between two live residues is available for any $0\le b<p,\ 0\le j<f$: use $f$ digits, all zero except $b$ in the indicated position. Before that digit the residues are rotations of the starting value and afterwards rotations of the ending value. All stay live. In circular numerical order the live residues can therefore be traversed successively. For $p\ge5$ the forbidden set has runs of length at most two, so steps $1,2,3$ suffice. For $p=3,\ f\ge2$ use $1,2,3$ again, obtaining the last as $p$. For $p=2,\ f\ge3$, the only consecutive block of more than one forbidden residue is $0,1,2$; use $1,2,4$. This proves strong connectivity. The residue $-1$ is live and has a loop using digit $p-1$; some row has sum strictly below $p$, since a path to a forbidden residue exists in the unrestricted digit graph. Indeed any target residue can be reached there in $f$ steps. With at least two live residues, primitivity and the loop now give $1<\rho_q<p$. Perron–Frobenius applied to (7) proves the asymptotic with positive constant.

For a prime $q\ge5$, $W$ is the sum of the identity and the all-ones matrix of size $p-3$. For $q=8$ the live residues $3,5,6$ have the arrows $3\to6,\ 5\to3,\ 6\to5,\ 6\to6$. These give the two stated values. Summing the counts up to any digit length proves the density claim.
