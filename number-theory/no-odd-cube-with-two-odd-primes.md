# No odd cube in a primitive weird number with only two odd prime factors

> **导读**　原始怪数可以有奇素数的平方。能有立方吗？这里证明，若它只有两种不同的奇素因子，那么不管 2 的指数多大，奇数部分都无立方因子。关键不是搜到某个范围，而是把最难的两种指数搭配 3+2 和 3+1 的过剩量，分别直接写成真约数和。三种或更多奇素因子的情形未在这里解决。本文为研究稿，未经同行评议。

## 1. The obstruction

An integer is weird if it is abundant and cannot be written as a sum of distinct proper divisors. It is primitive weird if no proper divisor is weird. A question of [Melfi on MathOverflow][MO] asks whether a primitive weird number can be divisible by the cube of an odd prime. The search in [Amato, Hasler, Melfi and Parton, §§4–5][A] treats bounded numbers of prime factors **with** multiplicity; examples with odd squares are known. Here we leave all exponents unrestricted but limit the number of **different** odd primes.

**Theorem.** If a primitive weird number has at most two distinct odd prime factors, its odd part is cubefree.

Thus a positive answer to the question requires at least three distinct odd primes. The theorem does not address such numbers. The size of the power of two is arbitrary; the proof uses no search over primes.

Write $\sigma$ for the sum of divisors, $\Delta(n)=\sigma(n)-2n$ and $M=2^{k+1}-1,\ U=M+1$. Here are the observations we use.

* Every proper divisor of a primitive weird number is deficient. Indeed an abundant proper divisor would be weird or a sum of its distinct proper divisors, and a perfect divisor also gives such a sum. A sum can be multiplied up.
* To exclude an abundant integer n it suffices to write $\Delta(n)$ as a sum of distinct proper divisors: take the complement among the proper divisors.
* In $n=2^k x^a y^b$ with x and y distinct odd primes, every monomial $x^i y^j$ with $0\le i\le a,\ 0\le j\le b,\ (i,j)\ne(a,b)$ can be used with any integer coefficient in $[0,M]$. This is just binary expansion. **Each coefficient is checked separately** below.

There is no odd abundant integer with only two odd primes, since its divisor-sum ratio is less than $(3/2)(5/4)$. A power of two cannot be abundant. If the sole odd prime x is at most M then $2^k x$ is perfect or abundant with excess $M-x$ representable in binary, precluding weirdness of its multiples. For $x>M$, hence $x\ge U+1$, the divisor-sum ratio of $2^k x^a$ is less than $(2M/U)x/(x-1)\le(2M/U)(U+1)/U<2$. So suppose there is a primitive weird

```math
n=2^k x^a y^b,\qquad k\ge1,\quad a\ge3,\quad b\ge1.
```

We do not order the primes. Both exceed M by the same argument with $2^k x$ or $2^k y$.

## 2. Two distances and the excess

Introduce the positive odd distances $h=x-U,\ s=y-U$, and put

```math
D=UM-hs=U(x+y-1)-xy .
```

For $S_j(v)=1+v+\cdots+v^j$, direct expansion gives

```math
\begin{split}
 (x-1)(y-1)\Delta(2^kx^i y^j)
     &=x^iy^j\left[D-M\left(\frac{y}{x^i}+
                         \frac{x}{y^j}-\frac1{x^i y^j}\right)\right],\\
 \Delta(2^kx^i y^j)
     &=(D S_{j-1}(y)-h) S_{i-1}(x)-s S_{j-1}(y)-1
                                             \qquad(i,j\ge1).
 \end{split}                                                       \tag{1}
```

In particular $D\ge1$ and

```math
y<U(x-1)/h<x^2/h .                              \tag{2}
```

If $a,b\ge3$, order the primes temporarily as $x<y$. Deficiency after removing y gives

```math
1\le D<M(y/x^3+x/y^2)
                \le M(1/x+1/x^2)<1.
```

The middle inequality uses convexity on $[x,x^2]$, where the endpoint values agree. Hence $b=1$ or 2, always keeping x the cubed prime.

For these two possibilities write

```math
\begin{array}{c|cc}
       b & R & H\\ \hline
       1&D-h=Mx-hy&y-M\\
       2&D(y+1)-h&s(y+1)+1=y^2-M(y+1).
 \end{array}
```

Then $\Delta(n)=R S_{a-1}(x)-H$, and

```math
R>0,\qquad R S_{a-2}(x)<H                 \tag{3}
```

by deficiency on removing one x. The rest of the proof produces positive-digit representations, not signed relations.

## 3. The mixed powers $x^3y^2$

Take $b=2$. First $D<h$: if $D>h$, then removing one y leaves positive excess by (1), (2), since $S_{a-1}(x)>x^2$. Equality would give $Mx=hy$, impossible since the prime $y>M$ is different from x. In particular $h\ge3$. Also $a=3$. Otherwise (3) gives $R x^2<H<y^2$, impossible when $x>y$; when $x<y$ one has $h<U$ by $hs<UM$, hence $R\ge y+1-h> y/2$ and $y<x^2/3$ by (2), again impossible.

**If the cubed prime is larger** ($x>y$), then $s<U$, and $R\le M$ since
$R<H/(x+1)<s+1$. Moreover,

```math
D(y+1)=R+x-U\le R(x+1)-U<H-U<s(y+1).
```

The following identity now has all coefficients in $[0,M]$:

```math
\Delta(n)=(R-1)x^2+Dxy+(M-s+D)(x+y)+M.                \tag{4}
```

For example, insert $R=D(y+1)-x+U$ and $H=y^2-M(y+1)$ into $R(1+x+x^2)-H$, and use $sx=My+s-D$.

**If the cubed prime is smaller** ($x<y$), put $E=h-D\ge2$, since h and D are odd. We have $h\le M$. The digit identity this time is

```math
\Delta(n)=(Dh-1)y^2+
       (D(h+2)-h)xy+(M+D-DE)y+(M-E)(1+x^2).                          \tag{5}
```

Indeed start with $R=Dy-E$, replace $x^2 y$ by
$h y^2+(h+1)xy-Ey$, then replace h copies of $xy$ by
$Mx^2+Ex$. Both replacements follow from $hy=Mx+E$.

It suffices to prove $Dh<M$ and $D(h+2)-h\le M$. By (3),

```math
D(x+1)<s+\frac{h(x+1)+1}{y+1}.
```

Multiplying by h, using $hs=UM-D$ and $y>x$, gives

```math
M-Dh>
 \frac{M(h+1)+D-h^2-h/(x+1)}{x+1}>
                  \frac{M(h+1)-h^2}{x+1}>0.                       \tag{6}
```

If $h\ge2D$ this suffices. Otherwise $h^2<2M$ by (6), whence

```math
\frac{M(h+1)-h^2}{x+1}
        = h+1-\frac{2h^2+3h+2}{x+1}>h-3>2D-h ,
```

the final inequality using $h-D\ge2$. This proves both bounds and validates (5).

As an example, $k=2,\ (x,y)=(13,19)$ gives $M=7,D=1,h=5,R=15$ and the excess $2524=4\cdot19^2+2\cdot13\cdot19+4\cdot19+3(1+13^2)$. With the primes exchanged, (4) gives $1072=2\cdot19^2+19\cdot13+3(19+13)+7$.

## 4. The remaining powers $x^3 y$

Suppose $b=1$. By (2)–(3) we must have $a=3,\ x<y$. Here $R=Mx-hy$ is positive and even, and

```math
2\le R<\frac{MU}{h(x+1)+1}<\frac Mh .               \tag{7}
```

This follows by multiplying $R(x+1)<y-M$ by h. In particular $M>2h$.

For an integer $0\le m<h$ we have the useful expansion

```math
\Delta(n)=(R-1)x^2+(R+h+2)x+(2R-h-1+my)+(h-1-m)y .                 \tag{8}
```

Indeed it equals $R(1+x+x^2)+M-y$, using $hy=Mx-R$. We will carry from the parenthesized term into the coefficient of x, writing

```math
2R-h-1+my=cx+v,\qquad 0\le v<x .
```

We require $v\le M$ and $0\le R+h+2+c\le M$.

**The endpoint $h=1$.** Here $x=U+1$ is prime and exceeds 3, so $U\equiv1\bmod3$ and $3\mid M$. From (7), $R<M-3+12/(M+4)$. The choice $M=3$ gives $R<2$, and for $M\ge7$ evenness implies $R\le M-3$. Equality gives $y=Mx-(M-3)>3$ divisible by 3. Thus $R\le M-5$. Take $m=0$. The carry is 0 or 1 and v is at most M: the only inadmissible residue would be $x-1=M+1$, but $2R-2=x-1$ is impossible since $U$ is a multiple of 4 and $R$ is even. This proves the assertion in this case.

**A nonnegative last digit without a carry.** For $h\ge3$ we have $M\ge15$: when $M=7$ even $h=3$ gives $R<2$ by (7). If $2R\ge h+1$, take $m=0$. By $R<M/3$ the last digit is in $[0,M]$, and

```math
R+h+2<M/3+M/2+2\le M.
```

**Repairing a negative digit.** It remains to treat $2R<h+1$, so $h\ge5$. There exists $1\le m\le(h-1)/2$ with

```math
\frac13\le\left\{\frac{mM}{h}\right\}\le\frac23 .
```

Indeed $h\nmid M$, since otherwise $h\mid R$ and $0<R<h$. The additive order $j=h/\gcd(h,M)$ of this step is odd and at least three. Take the residue $(j-1)/(2j)$ and, by changing the sign if necessary, use its complement to take $m\le(j-1)/2$.

As $my=mMx/h-mR/h$, its residue modulo x lies between $x/3-R/2$ and $2x/3$. By $x>3h$ and $2R<h+1$ these endpoints lie within
$[h+1-2R,x-2R]$. Therefore the remainder v after adding $2R-h-1$ lies in $[0,M]$. The carry satisfies

```math
0\le c< mM/h\le M(h-1)/(2h).
```

If $R\ge4$, then $M>4h$ and $R+h+2<2h<M/2$. If $R=2$, (7) implies $M\ge2h+5$: indeed for $2h<M\le2h+3$ one has
$M(M+1)\le2h(M+h+2)+2$, by checking the upper endpoint of this increasing difference for $h\ge5$. Consequently $M(h+1)/(2h)>h+3$, and the strict carry bound gives $R+h+2+c<M+1$. All the integer coefficients in (8) after the carry are admissible.

This exhausts the possibilities and proves the theorem. $\square$

[MO]: https://mathoverflow.net/questions/506281/are-there-primitive-weird-numbers-that-are-multiple-of-a-cube-of-an-odd-prime
[A]: https://arxiv.org/pdf/1802.07178#page=14
