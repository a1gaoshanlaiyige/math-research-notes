# Counting the fully faithful orders of binary jet algebras

> **导读**　固定二元域，令变量数为 $n$。有多少个正截断阶数能把一切可逆换元相容的加性同态都解释成截断形式群同态？主项由均匀二进串的最长连续 1 段给出。只查末层并不够，第一次误放是五变量的 37 阶。把误放按首次失败的较短前缀分层，每层有一个精确有理生成函数。第一层贡献给出总误差的主项和次项。
>
> 这是对多变量二元截断代数的计数，不是单变量盘延长后再取商的问题。本文为未经同行评议的研究稿。

## 1. Counts and the prefix test

Write $A_n$ for the number of good positive orders in [*The last fully faithful binary jet*, §§1–3](the-last-fully-faithful-binary-jet.md), for $n\ge2$. Thus the ring is
```math
 R_N=\mathbf F_2[X_1,\ldots,X_n]/(X_1,\ldots,X_n)^{N+1}.
```
Goodness means full faithfulness, for all smooth commutative formal Lie groups, of evaluation of order-$N$ buds on the maximal ideal with the action of all ring automorphisms over the field. This is stronger than determining isomorphism classes.

Write $w(t)$ for binary weight and $\ell(t)$ for the longest run of ones, both zero at zero. Put $f=w-\ell$. Let $L_n$ be the longest run of ones in a uniformly random word of length $n$, allowing leading zeros.

**Theorem.** Let $\rho\in(0,1)$ satisfy $\rho+\rho^3=1$, put $\alpha=\rho^{-1}$, and let $\alpha_2>1$ satisfy $\alpha_2^{-1}+\alpha_2^{-7}=1$. Then
```math
 A_n=n+2^n\left(\frac n2-\mathbf E L_n\right)
          -(C n+C_0)\alpha^n+O(n\alpha_2^n),                       \tag{1}
```
where
```math
 C=\frac{\rho^9}{(1-\rho)^2(1-\rho^2)(1+3\rho^2)^2}
       =0.1034801530\ldots,\quad C_0=0.1378851154\ldots .
```
An exact formula for $C_0$ is in §4. Here $\alpha=1.4655712318\ldots$ and $\alpha_2=1.2554228710\ldots$. In particular the error upon keeping only $2^n(n/2-\mathbf E L_n)$ is $O(2^{(1-\delta)n})$ for every $0<\delta<1-\log_2\alpha$, but not at the right endpoint.

Put $d=2^n$ and $D=d/2$. Recall the exact test. Let $S$ be the positive semigroup of sums of the $d-2^i$, $0\le i<n$, and $T=S+\{2^j:j\ge0\}$. By [*All equivariant homomorphisms*, Theorem 1](all-equivariant-maps-on-a-jet-algebra.md), failure at $N$ is equivalent to membership in at least one interval
```math
              sh+2^b\ \le N< sh+2^b+s,\qquad
              h\in S,\quad s=2^a,\quad a,b\ge0.                \tag{2}
```
Indeed each exact Dickson interval occurs, and for the converse the $s$-th power of a monomial of degree $h$ gives an interval at least as long. Equivalently some nonempty prefix $h=\lfloor N/2^a\rfloor$ belongs to $T$, or belongs to $S$ with nonzero deleted suffix. This follows by dividing (2) by $s$: when $b<a$ the prefix either stays in $S$ with positive suffix or gains one.

For any $h>0$ put $j=\lceil h/d\rceil,\ t=jd-h$, so $0\le t<d$. As in the cited prefix test,
```math
 h\in S\ \Longleftrightarrow\ w(t)\le j,\qquad
 h>D:\quad h\notin T\ \Longleftrightarrow\ f(t)\ge j .          \tag{3}
```
For the first equivalence, using $j+c$ summands, $c\ge0$, asks for $j+c$ powers at most $d/2$ summing to $t+cd$. Carrying up to the ceiling $d/2$ shows that at least $w(t)+2c$ powers are needed, hence $w(t)+2c\le j+c$ and $w(t)\le j$. Conversely, if $w(t)\le j$, take $c=j-w(t)$. The binary expansion of $t$ together with $2c$ copies of $d/2$ gives the required sum $t+cd$ with exactly $w(t)+2c=j+c$ powers. For the second, subtract a power below $d$ from $h$, adding it to $t$. A carry out reduces the new $j$ and weight together; the least weight before discarding a carry is $w(t)+1-\ell(t)$. Larger powers cannot help since $d\in S$ and $h\in S$, $h>D$, already implies $h\in T$. In this range passing $f(t)\ge j$ excludes membership in $S$ as well. A prefix equal to $D$ is allowed only with zero suffix. Smaller prefixes impose no restriction.

## 2. Which deletion length matters?

Write $N=jd-t$ with $0\le t<d$, $j\ge1$. The **raw terminal test** is $j\le f(t)$. Every $t$ is used for exactly $f(t)$ values of $j$, so the raw count is $2^n(n/2-\mathbf E L_n)$, with no rounding. All $1\le N\le D$ are good. Those missed here have $j=1$, $t\ge D$ and just one run of ones, hence $t=1^{n-i}0^i$ as a word, or $N=2^i$ for $0\le i<n$. Consequently
```math
               A_n=n+2^n(n/2-\mathbf E L_n)-M_n,                \tag{4}
```
where $M_n$ counts integers passing the raw test but rejected by some shorter prefix. For $n\ge5$ the smallest such integer is $d+5$. Indeed for $N\le d$ every proper prefix is at most $D$, with equality only at $N=d$ and zero suffix. For $1\le i\le4$ the word of $d-i$ has $f\le1$. At $i=5$ the word is $1^{n-3}011$, with $f=2$, but the next prefix is $D+2\in T$. The enumeration below, or §3, shows no such error for $n<5$.

Assign every error to the **least** $a\ge1$ for which the prefix after deleting $a$ bits fails. Put $q=2^a$ for this section; this is the deletion scale, not a field size. Write $t$ as an $n$-bit word. Since $0<t<d$ and $j\le f(t)\le n$, a relevant prefix must have
```math
               j>q/2,\qquad q<2n\le d,\qquad a<n.             \tag{5}
```
The case $h=\lfloor N/q\rfloor=D$ is impossible: then $j=q/2+1$ and the high $n-a$ bits of $t$ are all ones, so $f(t)\le a<j$. In fact the same argument excludes that high word in all cases here.

Let $y=t\bmod q$, a word of $a$ bits. The high word of $t$ therefore has a last zero, and we can write
```math
                     t=X\,0\,1^b\,y,\qquad b\ge0 .             \tag{6}
```
The notation permits an empty $X$ for now. Set $z=(-j)\bmod q$ written in $a$ bits. Because the high word is not all ones,
```math
 j'=\left\lceil\frac{h}{d}\right\rceil
       =\left\lceil\frac{j}{q}\right\rceil,\qquad
 t'=j'd-h=z\,2^{n-a}+\left\lceil\frac{t}{q}\right\rceil .       \tag{7}
```
If $y=0$ then $f(t')\ge f(t)$: deleting zeros changes nothing and prepending bits never decreases $f$. Thus $y>0$, and the new word is $t'=z\,X\,1\,0^b$. This lower-bit rounding is essential.

We claim that, given terminal passage and failure at $a$, the statement that this is the first failure is **exactly**
```math
                              1\le y\le q/2.                   \tag{8}
```
If $y>q/2$, then $a\ge2$ and $\lceil t/2^{a-1}\rceil=2\lceil t/q\rceil$. At deletion length $a-1$ the new word is obtained from $t'$ by removing its first bit and appending a zero. Its score cannot increase, and the required $j'$ cannot decrease. This is already a failure. Conversely if (8) holds, then for $1\le i<a$ the added $\lceil y/2^i\rceil$ fits strictly within $a-i$ bits, since it is at most $2^{a-i-1}$. The new word contains the unchanged block $X\,0\,1^b$. Its score is at least
```math
 f(t)-w(y)\ \ge\ j-(a-1)\ \ge\ \lceil j/2\rceil
                       \ \ge\ \lceil j/2^i\rceil .
```
Here $a\ge2$, $w(y)\le a-1$, and (5) gives $j\ge 2^{a-1}+1\ge2(a-1)$. Earlier prefixes therefore pass. For $a=1$ there is nothing to check.

## 3. A rational series for every first failure

Let $M_{n,a}$ count the errors assigned to $a$, and let $G_a(x)=\sum_{n\ge2}M_{n,a}x^n$. The following explicit formula has only finitely many terms contributing to any coefficient. For $q=2^a$ put
```math
 U_a(x)=\frac{x}{1-x-x^{2q-1}}.
```
For $1\le y\le q/2$, $0\le z<q$, $\epsilon,\delta\in\{0,1\}$ put
```math
 \begin{aligned}
 \eta&=\mathbf1_{y=q/2},& d_y&=w(y)-\eta,&
 c&=w(z)-\epsilon\,\operatorname{tail}(z),\\
 v_0&=\mathbf1_{\epsilon=\delta=1,\ z=q-1},&
 J&=q(2-\delta+c+v_0)-z,& B&=a+1-\eta+2(J-d_y),
 \end{aligned}
```
where $\operatorname{tail}(z)$ is the number of trailing ones, including $a$ for $z=q-1$. Then
```math
 G_a(x)=\frac{\displaystyle\sum_{y,z,\epsilon,\delta}
                x^{B} U_a(x)^{2-\epsilon-\delta}}
                    {(1-x)^2(1-x^{2q})}.                      \tag{9}
```

**Proof.** Put $l=\ell(X)$ and $s=f(X)$. Failure at $a$ means $j>q f(t')$ by (7). Hence $j\ge qs+1$ since $t'$ contains $X$. Also
```math
          j\le f(t)\le s+\min(l,b)+w(y).
```
For $a\ge2$ these inequalities give $l\ge s+a$ and $b\ge1$. Indeed for $s=0$ use $j-w(y)\ge2^{a-1}+1-(a-1)\ge a$; for $s\ge1$ use $j-s-w(y)\ge(q-1)s+1-(a-1)\ge s+a$. For $a=1$ the suffix equals 1, so $j\le s+\min(l,b+1)$ and $j\ge\max(2,2s+1)$ give the same conclusions.

Thus $X$ has a unique longest run, and we split
```math
              X=P\,1^l\,Q,\quad s=w(P)+w(Q).
```
If nonempty, $P$ ends with a zero and $Q$ begins with a zero. Let $\epsilon$ indicate empty $P$ and $\delta$ empty $Q$. The two scores are exactly
```math
 f(t)=s+d_y+\min(l,b+\eta),\qquad
 f(t')=s+1-\delta+c.                                          \tag{10}
```
For the first, $y$ starts with zero or is precisely $10^{a-1}$. For the second, only if $P$ is empty does the trailing run of $z$ attach to the distinguished run. The added 1 after $X$ attaches exactly when $Q$ is empty. No competing run can be longer: outside the distinguished run the two side words contain only $s$ ones altogether; a run there gains at most $a$ on the left or one on the right, and $l\ge s+a$.

With $z$ fixed the integers satisfying $j>q f(t')$ have the form
```math
           j=q(s+2-\delta+c+v)-z,\qquad v=0,1,2,\ldots .
```
To impose $j>q/2$, start instead at $v=v_0$. Indeed the only problem is $s=c=v=0$, $\delta=1$, $z\ge q/2$. This forces $\epsilon=1$ and $z=q-1$; conversely when both words are empty, $s=0$.

The terminal test now says
```math
                l\ge j-s-d_y,\qquad b\ge j-s-d_y-\eta .        \tag{11}
```
Conversely every choice of the words $P,Q$, of $y,z,\epsilon,\delta$ consistent with their definitions, and of these three nonnegative excesses (in $v,l,b$) gives a first failure. Indeed the same lower bounds via $j\ge\max(q/2+1,qs+1)$ guarantee $l\ge s+a$ and $b\ge1$, so both score identities hold; the zero before $1^b$ prevents overflow in (7), and $j>q/2$ makes $h=\lfloor N/q\rfloor>D$ for that prefix. Then (8) excludes earlier failures. The word and $j$ recover all choices uniquely.

Finally $n=|P|+|Q|+l+1+b+a$. The two excess run lengths sum freely; advancing $v$ by one costs $2q$. In either side word a zero costs one place and a one costs $1+2(q-1)$ by (11). Thus each nonempty side word contributes $U_a$ (including its compulsory zero). This proves (9).

The first nonzero term of $G_1$ is $x^5$. For $a\ge2$ the first is $x^{q+5-a}$, with coefficient one. Indeed $J\ge q/2+1$, and $2d_y+\eta\le2(a-1)$ with equality just for $y=q/2-1$. The minimum is attained with both side words empty and $z=q/2-1$. In particular very few layers are required for a given $n$.

## 4. Growth, including the first correction

At $a=1$ summing over the four choices of the end indicators and both choices of $z$ gives, with $F=1-x-x^3$ and $U=x/F$,
```math
 \begin{aligned}
 G_1(x)
 &=\frac{x^5+(x^5+x^7)U+x^9U^2}{(1-x)^2(1-x^2)}
   =\frac{x^5(F+x^6)}{(1-x)^2(1-x^2)F^2}.
 \end{aligned}                                                 \tag{12}
```
For any fixed $a$ the unique positive root $\rho_a$ of $1-x-x^{2q-1}$ lies in $(0,1)$ and is simple and strictly smaller in modulus than every other root, by the equality case of the triangle inequality. In (9) it gives a genuine double pole by the terms with both end indicators zero. These roots strictly increase to 1. Set $\alpha_a=\rho_a^{-1}$.

The sum $G=\sum_{a\ge1}G_a$ is meromorphic in $|x|<1$. In fact on $|x|\le R<1$ the denominators for all sufficiently large $a$ are bounded away from zero, and that tail is dominated by a constant times $\sum_a q^2 R^{q+5-a}$. In particular, for every fixed $b\ge1$,
```math
 M_n=\sum_{a=1}^b [x^n]G_a(x)+O_b(n\alpha_{b+1}^n).            \tag{13}
```
To see this, isolate $G_{b+1}$, whose coefficients are $O_b(n\alpha_{b+1}^n)$ by partial fractions, and bound the remaining analytic tail on a circle strictly between $\rho_{b+1}$ and $\rho_{b+2}$. This bound also proves that a randomly chosen false positive has its first failure at deletion length one with probability tending to one exponentially fast.

For $a=1$, $F$ has no further root in the unit disk: the other roots are conjugate with product $1/\rho$. Write $g(x)=x^5(F(x)+x^6)/((1-x)^2(1-x^2))$. Expanding (12) at $\rho=\rho_1$ gives
```math
 M_n=(C n+C_0)\alpha^n+O(n\alpha_2^n),\qquad
 C=\frac{g(\rho)}{\rho^2 F'(\rho)^2},\qquad
 C_0=C-\frac{g'(\rho)-g(\rho)F''(\rho)/F'(\rho)}
                       {\rho F'(\rho)^2}.
```
Together with (4) this proves (1). In particular $\lim M_n^{1/n}=\alpha$.

## 5. Longest runs and finite computation

Let $u_{m,b}$ count binary words of length $m$ avoiding $b$ consecutive ones. For $b\ge1$,
```math
 u_{m,b}=
 \begin{cases}2^m&0\le m<b,\\
 \sum_{i=1}^b u_{m-i,b}&m\ge b,\end{cases}
 \qquad
                  2^n\mathbf E L_n=\sum_{b=1}^n (2^n-u_{n,b}). \tag{14}
```
In the second case split by the length of the terminal run, which is followed towards the left by a zero. Thus (4), (9), (14) use only integer operations, and growing $n$ does not require listing $2^n$ strings.

There is also a distinction between each rational layer and the full sequences. **Neither $(M_n)$ nor $(A_n)$ satisfies a nonzero linear recurrence with polynomial coefficients**, even just for all sufficiently large $n$. Indeed $G$ has a true double pole at every $\rho_a$, since no other layer is singular there. For $(A_n)$, the longest-run series is
```math
 \sum_{n\ge0}2^n \mathbf E L_n\,x^n
  =\sum_{b\ge1}\left(\frac{1}{1-2x}
                     -\frac{1-x^b}{1-2x+x^{b+1}}\right)
  =\sum_{b\ge1}\frac{x^b(1-x)}{(1-2x)(1-2x+x^{b+1})}.
```
This follows from (14). The last sum is meromorphic on the unit disk punctured at $1/2$ by locally uniform geometric bounds for the tail. For $b\ge2$, the unique positive solution of $x+x^2+\cdots+x^b=1$ lies strictly between $1/2$ and 1 and is a genuine simple pole of just that summand. These poles decrease strictly to $1/2$; all sufficiently late ones are below $\rho_1$, and hence are not cancelled by $G$ or the elementary terms of (4). A polynomial-coefficient recurrence would give a linear differential equation with polynomial coefficients and polynomial right side, by multiplying by powers of $x$, summing and using $x\,d/dx$. The same equation holds on the meromorphic continuation; every pole must be a zero of the leading polynomial by pole order. This rules out both recurrences.

## 6. Independent interval check

For $2\le n\le15$ the count below is obtained independently from (2) by unbounded coin addition and interval differences, not by (9). The layer and longest-run formulae are then checked against those results. The range $1\le N\le n2^n$ suffices by (3). The first raw false positive for $n=5$ is $37$: $t=27$ gives $f=2=j$, whereas the prefix $18=16+2$ fails.

| $n$ | $A_n$ | last good | $M_n$ | $M_{n,1}$ | $M_{n,2}$ | $M_{n,3}$ |
|---:|---:|---:|---:|---:|---:|---:|
|2|2|2|0|0|0|0|
|3|4|4|0|0|0|0|
|4|9|11|0|0|0|0|
|5|22|43|1|1|0|0|
|6|57|107|3|3|0|0|
|7|147|299|8|7|1|0|
|8|372|805|17|14|3|0|
|9|918|1829|32|26|6|0|
|10|2207|4389|57|45|11|1|
|11|5190|10533|97|76|19|2|
|12|11979|22821|161|125|31|5|
|13|27232|51493|259|202|48|9|
|14|61127|117029|407|322|71|14|
|15|135765|264329|629|509|101|19|

```js
// Run as plain JavaScript (BigInt). M is only the check size.
const M=15;
const bit=k=>2**k, Z=()=>Array(M+1).fill(0n);
const ones=z=>z.toString(2).split('0').join('').length;
const tail=z=>z.toString(2).split('0').at(-1).length;
const score=z=>ones(z)-Math.max(...z.toString(2).split('0').map(s=>s.length));
function layer(a) {
  const q=bit(a), B=[Z(),Z(),Z()];
  for(let y=1;y<=q/2;++y) for(let z=0;z<q;++z)
    for(let e=0;e<=1;++e) for(let f=0;f<=1;++f) {
      const eta=+(y===q/2), c=ones(z)-e*tail(z);
      const v0=+(e===1&&f===1&&z===q-1), k=2-e-f;
      const b=a+1-eta+2*(q*(2-f+c+v0)-z-ones(y)+eta);
      if(b+k<=M) B[k][b+k]++;
    }
  for(let k=1;k<=2;k++) for(let j=0;j<k;j++)
    for(let i=1;i<=M;i++) B[k][i]+=B[k][i-1]+(B[k][i-2*q+1]||0n);
  const u=B[0].map((x,i)=>x+B[1][i]+B[2][i]);
  for(const k of [1,1,2*q]) for(let i=k;i<=M;i++) u[i]+=u[i-k];
  return u;
}
const G=[];
for(let a=1;bit(a)<2*M;++a) G.push(layer(a));
function longest(n) {
  let total=0n;
  for(let b=1;b<=n;++b) {
    const u=[1n];
    for(let m=1;m<=n;++m)
      u[m]=m<b ? (1n<<BigInt(m)) : u.slice(m-b,m).reduce((x,y)=>x+y,0n);
    total+=(1n<<BigInt(n))-u[n];
  }
  return total;
}
for(let n=2;n<=M;++n) {
  const d=bit(n), D=d/2, H=n*d;
  const S=new Uint8Array(H+1), diff=new Int32Array(H+2);
  S[0]=1;
  for(let i=0;i<n;++i)
    for(let v=d-bit(i),h=v;h<=H;++h) S[h]|=S[h-v];
  for(let h=D;h<=H;++h) if(S[h])
    for(let s=1;s*h<H;s*=2) for(let y=1;s*h+y<=H;y*=2) {
      const b=s*h+y;
      diff[b]++; diff[Math.min(H+1,b+s)]--;
    }
  let live=0, good=0, last=0, miss=0, first=0, layers=G.map(()=>0);
  for(let N=1;N<=H;++N) {
    live+=diff[N];
    if(!live) {++good; last=N;}
    const j=Math.ceil(N/d), pass=score(j*d-N)>=j;
    if(!live&&!pass&&(N>D||ones(N)!==1)) throw 'boundary';
    if(live&&pass) {
      ++miss; if(!first) first=N;
      for(let a=1;bit(a)*D<=N;++a) {
        const h=Math.floor(N/bit(a)), i=Math.ceil(h/d);
        if(h===D) throw 'unreachable endpoint';
        if(score(i*d-h)<i) {++layers[a-1];break;}
      }
    }
  }
  if(G.some((u,i)=>u[n]!==BigInt(layers[i]))) throw 'layer';
  if(miss!==layers.reduce((x,y)=>x+y,0)) throw 'total';
  if(BigInt(good+miss-n)!==BigInt(n*d/2)-longest(n)) throw 'expectation';
  console.log(n,good,last,miss,layers,first);
}
```
