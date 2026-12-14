# How short can the measured billiard words be?
## A visit threshold with both individual and total collision limits

*Research draft. Proposed proof, not externally reviewed or formalized.*

> **导读**　两座已知的平面解析凸障碍和一座未知障碍。每个读数的绝对误差至多 $`e^{-H}`$，要让未知形状的误差也达到 $`e^{-cH}`$，若每条轨道不能太长，撞未知物体的次数要增加多少？
>
> 令 b 为单条长度限额与总限额除以 H 之中的较小者，再截到 H。主要代价是解出 $`D\log(b/D)=\log H`$ 的小根，再加上 $`\log_2\log(b/D)`$ 次。特别是 $`\log b\gtrsim\sqrt{\log H}`$ 时，得到相差有界次的门槛。总限额也适用同一公式，哪怕允许边测边选择新轨道。证明中最难的一段，是在很长的连续一串间隔都达到同一量级时，把它们塞进总长度内而不让解析延拓的损失相乘。我们让两个相邻间隔只差一个立方根尺度，在对数半径上选择增长率基本不变的窗口，再计局部零点。

### 1. The threshold

Two fixed disjoint compact convex plane bodies have analytic boundaries of positive curvature. A third such body lies in a fixed compact subset of the open region on no line meeting both known bodies, on a specified side of their line of closest points. Its support function h is holomorphic and uniformly bounded in a fixed strip about the real circle, with $`h+h''`$ on the circle bounded below by a fixed positive constant. Assume a strict member, with slack also in placement, for necessary conditions.

We use [U, How many visits to an analytic scatterer use the available precision?](how-many-visits-to-an-analytic-scatterer-use-the-available-precision.md) and [B, Paying for the collisions in a static billiard experiment](paying-for-the-collisions-in-a-static-billiard-experiment.md), with their geometric inputs. The unrestricted-length threshold in [U] has constants uniform in the number of visits. The four-budget estimates in [B] have constants depending on the fixed visit limit. Neither estimate can simply be inverted for the joint threshold here.

Read the perimeter of the periodic trajectory with a prescribed word on the three obstacle labels. Words are cyclic, consecutive labels distinct also at the join. Count every letter as a collision, including repetitions. The absolute error of each reading is at most $`e^{-H}`$, with H tending to infinity. The budgets are:
- at most s visits to label 3 in each word;
- at most B letters in each word and T letters in total;
- at most N readings.

Thus B as a number denotes a budget, [B] a reference. Allow infinite budgets except for s. Success at rate a means a worst compatible Hausdorff diameter at most $`e^{-aH}`$, uniformly over all transcripts, as in [B]. The procedure may be deterministic adaptive, respecting the budgets on every run. Set

```math
Y=\log H,\qquad b=\min(H,B,T/H).
```

Logs are natural unless marked otherwise. For b in the range below use the smaller positive solution and its associated scale

```math
D\log(b/D)=Y,\qquad L=\log(b/D),\qquad
                       S=D+\log_2 L .                              \tag{1}
```

**Theorem 1.** There are fixed positive constants $`C_0,C,c`$ such that for

```math
b\ge C_0 Y^{5/2}/\log Y
```

the following assertions hold for all sufficiently large H.

1. If $`s\ge S+C(1+D/L)`$ and $`N\ge C H`$, a list chosen in advance succeeds at rate c. Only concatenations of the blocks $`w_j=3(12)^{j-1}1`$ are needed.
2. For any fixed $`a>0`$, success at rate a requires

```math
s\ge S-C_a(1+D/L),\qquad
                       N\ge c_a H^2/(H+\log(2s)).                   \tag{2}
```

The visit bound allows arbitrarily many readings.

Constants depend only on the fixed geometric data, and on a when subscripted by a. Replacing letters by perimeter as a budget changes only constants, since flight lengths are bounded above and away from zero; a fixed factor change to b changes S by $`O(1+D/L)`$ by (1).

In particular when $`\log b\gtrsim \sqrt{\log H}`$, the visit threshold up to an additive constant is S, with linearly many measurements. The correction from D instead of $`Y/\log b`$ matters: at $`b=\exp(\sqrt Y)`$,

```math
S=\sqrt Y+\tfrac12\log Y
                                   +\tfrac12\log_2 Y+O(1).
```

Even at $`b=(\log H)^A`$, fixed $`A>5/2`$, the leading threshold is
$`\log H/((A-1)\log\log H)`$. With only $`\log_2\log H+O(1)`$ visits, any **fixed** positive power of H suffices as b (with a suitable additive constant), but no $`H^{o(1)}`$ does. For the latter use monotonicity to increase a smaller b to the stated range; there $`D-\log_2 D\to\infty`$ if $`b=H^{o(1)}`$.

### 2. Spending length on the last branches

We first justify (2). For a cutoff $`b'\ge s`$, consider all marked itineraries of words of length at most $`b'`$, marked at one visit to 3. Put $`h_*=\lceil H+\log(2s)\rceil`$. Use the kernel of [U, §2], the smaller of $`h_*`$ and one plus the two-sided radius of agreement at the mark. For two independent draws from any finitely supported probability its mean is at least

```math
c_1\exp\left(\frac{\log h_*-j\log(C_1 b'/j)}
                                      {2^{s-j}}\right),
                        \qquad 1\le j\le s .                       \tag{3}
```

Indeed expose the two initial outward letters and repeatedly reveal the shorter adjacent unrevealed gap, including its side and the next outward letter or closure. Equal lengths have a fixed tie rule. There are constantly many options per positive length in alternating letters. At any node after $`s-j`$ steps, all completions number at most
$`\sum_{i\le j}C^i\binom{\lfloor b'\rfloor}{i}\le (C_1 b'/j)^j`$:
the positive gap lengths sum to at most $`b'`$, even when the final gap is seen from both sides. On equal completions we get $`h_*`$. Each earlier step takes a child lower bound A to at least $`c\sqrt A`$, as in [U]: a median r of the next length truncated to $`h_*`$ gives $`r/4`$ by common alternation, and for $`r<h_*`$ equal children of length at most r give $`A/(Cr)`$. Closed nodes already give $`h_*`$. Iteration costs only a fixed factor, including the first split. For $`j=0`$ omit the logarithmic cost, in which case there need be no length cutoff.

If the mean is always at least M, [U, §2] constructs a product v with $`q\le C h_*/M`$ factors by selecting marks of low potential. Explicitly, add a mark whenever its kernel sum against previous choices is less than $`C' h_*`$. The ordered total for q choices is at most $`(2C'+1)q h_*`$, forcing termination. At a fixed strict member put

```math
v(\theta)=\epsilon_0\prod_{i=1}^q
                              \frac{1-\cos(\theta-\theta_i)}{C_2} ,
```

where the numerator product uses the selected normal angles. By exponential coding, with large fixed $`C_2,C'`$, v is at most $`e^{-2H}/(10s)`$ at every marked angle. Choose $`C_2`$ large enough for the strip bound as well. For any real trigonometric polynomial P with strip norm at most $`1/2`$, the increment $`v(1+P)`$ is admissible for fixed small $`\epsilon_0>0`$, by Cauchy and strictness. This nonnegative increment changes each short reading by less than $`e^{-H}`$: use inclusion and the supporting linear form of the old polygon, which bounds the change above by twice the sum at its old visits [B, §2].

Here is why total cost can be used with cutoff $`T/H`$, not $`sT/H`$. We can assume $`s\le H`$ for the visit obstruction. If $`q\le\delta_a H`$, sufficiently small, these increments give $`\exp(c_a H^2)`$ members separated by more than $`e^{-aH}`$. Take $`n=\lfloor\delta_a H\rfloor`$ and P a cosine polynomial of degree n with coefficients on a mesh $`e^{-aH/3}`$ in $`[0,e^{-C_3 n}]`$, with fixed large $`C_3`$ for the strip. The mean log modulus of v is at least $`-C(q+1)`$. For a difference of two polynomials, multiplying by $`z^n,\ z=e^{i\theta}`$, gives an ordinary polynomial of degree at most $`2n`$ with some coefficient of size $`\ge e^{-aH/3}/2`$. By factoring into roots, its largest coefficient is at most $`2^{2n}`$ times the exponential of its mean log modulus. Thus the sup of the product difference exceeds $`e^{-aH}`$, as claimed.

On short words always give the unperturbed response. For every other word the answers at this family vary over an interval of length $`O(s)`$, by the same supporting estimate with no smallness at the marks. Rounding to mesh $`e^{-H}`$ costs $`O(H+\log(2s))`$ nats per such reading. This bounds the log number of distinguishable transcripts by that cost times the maximum number of long readings, also for adaptive queries: all intervening short responses are deterministic given previous rounded ones. The same packing with $`q=0`$ and **all** readings rounded gives the N bound of (2) with no restriction on s.

When $`b<H`$ set $`b'=K_a b`$, for a large fixed $`K_a`$. Either no word is longer, or at most $`H/K_a`$ readings are longer. Thus (3) must be bounded by a constant depending only on a, else the packing contradicts success. We may restrict to $`s\le 2S`$, so $`b'\ge s`$. Take

```math
j_0=\max\{0,\lfloor Y/(L+C_a')\rfloor-1\}
```

with $`C_a'`$ large enough that $`j\log(C_1 b'/j)\le Y-cL`$ at $`j=j_0`$. Indeed if $`D\ge4`$ and $`j_0>0`$ then $`j_0\gtrsim D`$ and the log is at most $`L+O_a(1)`$; bounded D follows by the same estimate or $`j_0=0`$. The cost is increasing up to this j. Taking $`j=\min(s,j_0)`$ now forces $`s\ge j_0+\log_2 L-O_a(1)`$. This proves (2), since $`j_0\ge D-O_a(1+D/L)`$. When $`b=H`$ use $`j=0`$ without cutoff, as $`D=1`$.

### 3. Ranges for a common length limit

For the upper bound write $`\mu=e^{-\lambda}\in(0,1)`$ for the contracting multiplier per two collisions of the closest orbit for the known pair. Use the support difference u and the first body's free-arm minimizing angle $`\theta_*`$, as in [B, §3]. With u not identically zero put

```math
R(t)=-\log\max_{|z|\le\mu^t}|u(\theta_*+z)|.
```

This function is nondecreasing, concave, and bounded below on a fixed starting disk. Its right derivative is denoted by r. All centers below are relative to $`\theta_*`$.

Use $`g\ge1`$ early levels with widths

```math
L_{g+1}=d,\qquad L_i=\sqrt{K_0 L_{i+1}}
                               \quad(i=g,\ldots,1).                 \tag{4}
```

The next j levels, starting with $`g+1`$, have a common length scale d, with one shorter **range of choices**. Here $`j\ge2`$. Assume $`L_1`$ exceeds a large fixed cutoff (in particular all successive ratios through d exceed 20). Let

```math
\tau=d^{1/3},\quad Q=\lceil K_1 j d\rceil,\quad
                  P=\lceil\Lambda Q\rceil,\quad l=g+j.
```

Constants $`K_0,K_1,\Lambda`$ are large fixed numbers. We use $`d\to\infty`$ and

```math
\log H\le \delta\, d^{2/3}                  \tag{5}
```

for a sufficiently small fixed $`\delta>0`$.

For each $`i=1,\dots,g+1`$ take a list of words given by their successive gaps, in the notation of [U, (6)]:

```math
B_1\xrightarrow{m} A_1 \xrightarrow{k_{i+1}}C_{i+1}
       \longrightarrow\cdots\xrightarrow{k_l}C_l
                \xrightarrow{q} C_{l+1}\xrightarrow{p} B_1 .
```

An index v indicates the alternating string in $`w_v`$. Call m and the k's a prefix. Use:
- $`\lfloor c_m L_i\rfloor`$ choices $`m\in[L_i,2L_i]`$.
- For $`i< a\le g+1`$, take $`w(a)=\lfloor c_w L_a\rfloor`$ choices $`k_a\in[8 L_a,9L_a]`$.
- Take $`w(g+2)=\lfloor c_w\tau\rfloor`$ choices of $`k_{g+2}`$. For $`i=g+1`$ choose them in $`[m+4\tau,m+5\tau]`$. For $`i\le g`$ choose them in $`[8d,9d]`$.
- For $`g+2<a\le l`$ take $`w(a)=\lfloor c_w d\rfloor`$ choices $`k_a\in[8d,9d]`$.
- Take main q's in $`[Q,2Q]`$ at a fixed large spacing, numbering $`\asymp Q`$, and the three reserve values $`KQ,(K+1)Q,(K+2)Q`$. Take every integer $`p\in[P,2P]`$.

All prefix choices have a sufficiently large fixed minimum spacing in their own ranges; $`c_w`$ will be small even compared to $`c_m`$. We take $`K_1`$ so large that $`m+\sigma\le Q/100`$, where $`\sigma=\sum k_a`$, and $`\Lambda`$ large after K. Also include the two-visit list of [B, §3] with starting scale and cutoff both $`Q/5`$. This costs $`O(Q^2)`$ words. Write

```math
U_i=\lfloor c_m L_i\rfloor\prod_{a=i+1}^l w(a),\qquad
                        E_i=L_i U_i QP.                            \tag{6}
```

Thus $`U_i`$ counts prefixes. By (4), $`E_{i+1}/E_i\asymp1/(c_w K_0)`$ for $`i\le g`$, and we make these ratios $`\le 1/10`$. The whole list takes $`O(U_1 QP)`$ readings, $`O(Q)`$ letters per reading, at most $`g+j+2`$ visits to 3. We assume $`H\ge C E_1`$; in particular $`g+j=O(\log H)`$, and by (5), $`\log H=o(Q)`$.

**Proposition 2.** There is a fixed $`\epsilon>0`$ such that if discrepancies on this list are $`\le2e^{-H}`$, then

```math
R(3 L_i)\ge \min\{\eta_i H,\ R(L_i/2)+\epsilon E_i\},
             \qquad \eta_i=(1-2^{-i})/10,\quad 1\le i\le g+1.        \tag{7}
```

All constants, including the cutoff for $`L_1`$, are uniform in g and j.

We give the geometric and local analytic details first. Sections 6 and 7 will prove (7), starting with the common scale. This step is essential: moving every later gap to a successively more distant range would spend much more than $`O(jd)`$ letters.

### 4. Prefix geometry without lacunarity

At $`p=q=\infty`$ let $`a,b_0`$ be the angles at $`A_1,B_1`$. Write x,y for additional displacements from them; $`X_q,Y_q`$ for these displacements at $`p=\infty`$. Use $`\alpha=\mu^m`$. We have

```math
\begin{split}
    &|X_q|=D_{\rm pre}\mu^{q+\sigma}(1+o(1)),
                           \qquad |\log D_{\rm pre}|=O(g+j),\\
    &|Y_q|=\beta |X_q|(1+O(|X_q|/\alpha)),\qquad \beta\asymp\alpha,\\
    &x=g_q(y),\quad g_q(Y_q)=X_q,\quad c\alpha\le |g_q'|\le C\alpha,
                        \qquad \|g_q-g_\infty\|\le C\mu^q,\\
    &y=y_{qp}=Y_q+d_q\mu^p+O(p\mu^{2p}),\qquad c\le |d_q|\le C .
 \end{split}                                                       \tag{8}
```

The maps have a uniform complex disk; $`D_{\rm pre},\beta>0`$ do not depend on q. The two centers are each within $`C\mu^{k_{i+1}}`$ of the same

```math
c_D\mu^m+O(m\mu^{2m}),\quad |c_D|\asymp 1.
```

All C angles are of size at most $`C\mu^{\min k_a}`$. The analytic ratio W of the length-gradient magnitudes at $`A_1,B_1`$ is a bounded unit as a function of x,y, independent of p,q, and

```math
\alpha^{-1}(\partial_x\partial_y\log W)(g_q(y),y) \tag{9}
```

has a derivative through a fixed order of modulus bounded below at every $`y=o(1)`$.

These are [U, §4], except that later lengths do not always exceed sums of earlier lengths. We justify the change. At infinite gap use the decoupled arms. On the open path the Hessian in the normal angles is tridiagonal, a uniformly small perturbation of a positive diagonal, with mixed entries along an edge k of size comparable to $`\mu^k`$, also after motion in a small real neighborhood. Their first derivatives are $`O(\mu^k)`$. This follows from the uniform edge expansion in [U, §4], whose product coefficient has both factors and their boundary derivatives nonzero. The same row norm argument there gives complex implicit solutions on fixed disks and the estimates in (8) involving the free last-edge gradient parameter. The B equation at $`p=\infty`$ gives the second line of (8), and the derivative of y in x has fixed real sign and modulus comparable to $`\alpha`$ across the short interval. The proof of (9) in [U] uses only the uniform cutoff for m and convergence of the two centers to zero as that cutoff increases.

For a new edge v leading to a fresh vertex, the change at $`A_1`$ on the open path is, in absolute value,

```math
D'\mu^{v+\sigma'}(1+O(v\mu^v)),
                        \qquad |\log D'|\le C(k'+1),                \tag{10}
```

where $`k'`$ preceding edges **after m** have sum $`\sigma'`$; $`D'>0`$ depends only on the old path. To obtain a relative error, subtract the two stationarity systems on the old vertices. The old equations evaluated at the new positions have a residual only at the outgoing vertex: $`\mu^v`$ times a fixed old coefficient of modulus $`\asymp1`$, plus $`O(v\mu^{2v})`$. The displacement vector is the averaged old Hessian inverse applied to this residual. It has sum norm $`O(\mu^v)`$, since the column and row norms of the inverse are bounded by diagonal dominance. The entry from the outgoing vertex back to $`A_1`$ is, up to sign, the product of mixed entries traversed, times the complementary B diagonal entry divided by the determinant. Each matrix entry depends only on neighboring angles. Replacing the averaged matrix by the original one changes the product by a relative $`O(\mu^v)`$, by summing the relative changes. The same holds for the determinant: integrate its logarithmic derivative using the bounded inverse and the $`O(\mu^v)`$ sum of absolute entry changes. This proves (10). For consecutive attachments the D' ratio stays between fixed positive bounds, since adding one vertex changes the determinant by the Schur complement factor, and there is just one new mixed entry after taking out its power of $`\mu`$. In particular (10) gives the first line of (8).

For two different prefixes the a centers have separation at least $`c\mu^{\min(m,m')}`$ for different first indices. For a first difference later, at index h, they have separation at least

```math
\exp(-C(h-i))\,\mu^{\,\sum_{a=i+1}^{h-1}k_a
                                            +\min(k_h,k'_h)}.       \tag{11}
```

Indeed fixed large spacing separates the two new shifts with the same old coefficient, and all later shifts are smaller in geometric sum, by the bounded consecutive ratio in (10) and the fixed large lower cutoff for the gaps. For the same m the $`b_0`$ separations are at least $`c\alpha`$ times the a separations, by the B equation. Hence the disks of radius $`\mu^{Q/4}`$ about a are disjoint, as are those about $`b_0`$, **separately** at each stage, for sufficiently large $`K_1`$. No disjointness between the two families is needed.

### 5. Cost of a surviving prefix

Here is the local consequence of [B, §6] and [U, §§5–7] in the form we use. In any one stage suppose

```math
R(3L_i)-R(L_i/2)=A,\qquad R(3L_i)<H/10.
```

For some $`r_0\ge0`$ and $`G\ge C_4 P^2`$ assume

```math
\begin{split}
       &r_0+G\le H/3,\qquad R(L_i/2)\ge C_4 P^2,\\
       &\max_{|x|\le\mu^{6Q}}|u(\theta_*+a+x)|\ge e^{-r_0-G/4},\\
       &|u|+|u'|\le e^{-r_0-3G/4}\quad\text{at every C angle}.
 \end{split}                                                       \tag{12}
```

The C angles here refer to the first table on all the words having this prefix. Then the total root count of u in the two disks of §4 at this prefix, with multiplicities, is

```math
\ge c_2 QP .                      \tag{13}
```

Constants are uniform; in particular $`c_2`$ is independent of the densities of prefix choices and of the early scales.

We detail how to use those local arguments. Factor off the zeros up to radius $`\mu^{3L_i/4}`$ in the $`\mu^{L_i/2}`$ disk using Blaschke factors. There are at most $`CA/L_i`$ by evaluating at a maximizer on the $`3L_i`$ disk. The harmonic log deficit of the remaining factor from $`-R(L_i/2)`$ there is at most A, so its gradient on the smaller half disk of radius $`\mu^{3L_i/4}/2`$ is $`O(A\mu^{-3L_i/4})`$ by Harnack and the interior derivative bound. Use

```math
\begin{split}
     &F(x)=u(\theta_*+a+x),\qquad G_2(y)=u(\theta_*+b_0+y),\\
     &f_1(t)=\log\max_{|x|\le e^t}|F(x)|,\qquad
       f_2(t)=\log\max_{|y|\le\beta e^t}|G_2(y)|,\quad h=\max(f_1,f_2).
 \end{split}
```

On $`[-5\lambda Q,-\lambda Q/2]`$ these convex functions have slopes $`O(1+n_1+n_2)`$, where $`n_1,n_2`$ are the two local root counts. Indeed at a unit increase of log radius the nearby polynomial costs at most its degree; log variations of all remaining factors are $`o(1)`$, as in [B, §6]. Here $`\log H=o(Q),\ m\le Q/100`$, and the preceding gradient bound is used on the **local** disks. Assume $`n_1+n_2\le QP`$; thus the slopes are $`O(Q^2)`$. Throughout we have $`-r_0-G/4\le h\le-C_4P^2`$.

At the measured y's,

```math
|W(g_q(y),y) F(g_q(y))+G_2(y)|
 \ \le\ e^{-r_0-G/2}
       +C(|F|^2+|F'|^2+|G_2|^2+|G_2'|^2),                         \tag{14}
```

where the four terms are evaluated at their respective arguments. This is the supporting-plane and same-normal comparison [U, (14)], with the other visits and error absorbed using (12); the Hessian cost is a fixed multiple of the sum of squared displacements. On Cauchy disks of radii $`\ge e^{-CQ}`$ at the sample arguments with bounds $`C B_0`$, $`e^{-r_0-G/4-1}\le B_0\le 2e^{-C_4P^2}`$, the interpolant through the $`P+1`$ samples costs at most $`B_0e^{-C'P^2}`$ on bounded disks in y or $`w=y/Y_q-1`$, for any fixed required $`C'`$, by taking $`C_4`$ large. Indeed inverse separation products cost at most $`e^{O(P^2)}`$ by (8). The analytic remainder is bounded by a constant times the outer bound times $`(3r/r')^{P+1}`$ between concentric radii $`r\ll r'`$ with nodes at distance $`o(r)`$ from the center.

Apply the proof of [B, (18)] to get

```math
h'_+(-5\lambda Q/2)\ge c_3 P .             \tag{15}
```

For clarity the three reserve graphs use y radii $`\beta\mu^{3Q},\beta\mu^{7Q/2}`$ and $`B_0=\exp h(-5\lambda Q/2)`$, yielding error $`B_0 e^{-c QP}`$. Their values at zero are $`X_q+O(\alpha^2|X_q|)`$; the same prefactor in (8), now between $`e^{\pm O(g+j)}`$, still gives separation $`\ge\mu^{(K+3)Q}`$ at $`|y|\lesssim\alpha\mu^{4Q}`$, since $`\sigma\le Q/100,\ g+j=o(Q)`$ and pair differences vary by $`O(|y|\mu^{\min(q,q')})`$. The diameter is $`O(\mu^{KQ})`$. If (15) fails, the F maximum at radius $`\alpha^2\mu^{4Q}`$ is at least $`B_0 e^{-cQP/3}`$ by convexity and the first graph. First and second divided differences of $`WF`$, followed by differentiation along the first graph, bound (9) above by $`e^{-cQP/3}+e^{C Q}\mu^{KQ}`$ on a disk of radius $`\gtrsim \alpha\mu^{4Q}/Q^5`$ there in y, just as in [B]. The Cauchy costs here do not require K in C; $`m\le Q/100`$ suffices. This contradicts (9) for large K.

The main q's have disjoint intervals of width six about $`t_q=\log|X_q|`$, in $`[-5\lambda Q/2,-\lambda Q/2]`$. Put $`J_i'=1+(f_i)'_+(t_q+3)-(f_i)'_-(t_q-3)`$, $`i=1,2`$, using local subscripts. On at least a fixed fraction of these intervals $`\max J_i'\gtrsim P`$, as follows.

* If $`\alpha\le Q^{-100}`$, apply [B, (19)–(20) and following] with $`n=P`$. The outer disk $`|w|\le\alpha^{1/4}`$ costs a bounded factor by the slope bound; the smaller disk $`|w|\le\alpha^{1/2}`$ gives error relative to the larger amplitude at most $`e^{-\lambda mP/6}`$. The sample nodes are $`O(e^{-\lambda P+O(Q)})`$, adequate by fixed large $`\Lambda`$. The final Taylor subtraction there uses the smaller movement $`O(\alpha^2 |w|)`$ in the F argument after normalization by $`X_q`$; the propagation and derivative estimates cost the claimed slope change. The exceptional $`O(m+1)`$ intervals are a small fraction by enlarging $`K_1`$.
* Otherwise $`m=O(\log Q)`$. Use [U, §§6–7] with its R replaced by Q and the auxiliary large parameter called E there in the disk and logarithmic cutoffs replaced by $`Q^4`$. No floors are needed: the two slopes are already bounded, and the only sample bound needed is relative to the **larger** amplitude, supplied by (14). To specify the interfaces, the shift $`\log(|Y_q|/(\beta |X_q|))`$ costs $`o(1)`$, and the two functions divided by their amplitudes and nearest slope monomials have annular bound $`\exp(J_i'+1)`$. For log amplitude gap $`\ge P(m+4\log Q)`$ use the disk $`\alpha^2 Q^{-48}`$ after interpolation from $`Q^{-32}`$. Otherwise dyadic slope comparison there discards $`O(\log^2 Q)=o(Q)`$ intervals, using (15). At the remaining intervals the two rounded slopes are comparable within a factor three and the second, say D', is $`\gtrsim P`$. For $`D'/P\le\alpha^{-1/8}`$ use [U, (19)] with its normalized high derivative. For $`D'/P>\alpha^{-1/8}`$ the inner disk $`e^{-\lambda P/2}`$ gives [U, (20)], since $`e^{-\lambda P+O(Q)}=o(e^{-\lambda P/2})`$ and $`P\log Q=o(P^2)`$. Thus [U, (21)–(22)] apply with $`\log(D'/P)=O(\log Q)`$. The jet division, interpolation in the derivative number, and annular propagation there give the same charge. In these uses $`P/Q`$ need only be a sufficiently large constant: the interpolant has arbitrarily large decay constant in $`P^2`$, and $`P(m+\log Q)=o(P^2)`$.

Summing the changes gives $`O(Q+1+n_1+n_2)\ge c QP`$, proving (13).

### 6. One argument for all the repeated ranges

We prove (7) at $`i=g+1`$. Suppose on the contrary

```math
R(3d)<H/10,\qquad A=R(3d)-R(d/2)<\epsilon E_{g+1}.
```

By the terminal two-visit list, [B, (6)] gives
$`R(3Q/5)\ge\min((H-\log2)/4,R(Q/10)+c Q^3)`$.
Since $`Q/10>3d`$, (6) and concavity imply

```math
r(3d)\ge c Q^2,\qquad r(3d/4)\le C H,
                           \qquad R(d/2)\gtrsim d Q^2.             \tag{16}
```

In particular all the logarithms of slopes below are defined. We will choose a large fraction of **first** indices by inspecting the drop in $`r`$, not by comparing amplitudes at two fixed successive scales.

Fix a large constant h, so that the rescaled two centers $`a/\mu^m,b_0/\mu^m`$ are well inside
$`\mu^{h/2}<|z|<\mu^{-h/2}`$, bounded away from zero. With an arbitrarily small fixed $`\xi>0`$, at least half the listed m's satisfy

```math
r(m-h)\le 2r(m+2\tau),\qquad
   r(m-h)-r(m+h)\le (\xi/\tau)r(m+2\tau).                           \tag{17}
```

In fact $`\log r`$ has variation at most $`C+\log H`$ in the relevant range by (16). Bounded overlap for the h intervals and $`O(\tau)`$ overlap for the longer intervals show that the failures number at most $`C_\xi\tau(1+\log H)`$, using the first inequality when checking the second. Since $`\tau=d^{1/3}`$, (5) gives the assertion by taking $`\delta`$ sufficiently small. For such m write

```math
v=r(m+2\tau),\qquad r_0=R(m),\qquad G=\tau v .
```

Then $`r_0+2G\le R(m+2\tau)\le R(3d)`$. Thus the first and last conditions in (12) hold by (16) and the location of all C angles within $`C\mu^{m+4\tau}`$; Cauchy costs $`e^{O(d)}`$ there. We must test the second condition.

Normalize on the annulus by

```math
V(z)=e^{R(m)} z^{-n}u(\theta_*+\mu^m z),\qquad
                 n=\lfloor r(m)/\lambda\rfloor,\qquad
       J=1+r(m-h)-r(m+h).
```

The maximum modulus on the unit circle is one. Up to the two boundary circles $`|z|=\mu^{\pm h}`$ we have $`\log |V|\le C_h J`$, by integration of the slopes. On a fixed small disk about the rescaled m center (the exact center with no k's attached), including all the rescaled a centers well in its interior, one may bound from below by

```math
\log|V(z)|\ge -C J
                            -\sum_{\nu\le C J}\log^+\frac1{|z-z_\nu|}. \tag{18}
```

Here and below the number in a sum denotes an upper bound, and the $`z_\nu`$ are zeros counted with multiplicity. Indeed a fixed chain of three-circle estimates from a small concentric disk to the unit circle gives a point of modulus at least $`e^{-C J}`$ on the small disk. On a fixed larger disk remove by Blaschke factors the zeros up to an intermediate radius; evaluation at this point bounds their number by $`C J`$. Harnack on the remaining nonnegative log deficit proves (18) on a smaller disk. All radii and bounds may be chosen uniformly by the compact range of the rescaled m centers.

For the k choices conditional on this m and any fixed z' we claim

```math
\mathbb E\log^+\frac1{\max(\mu^{6Q-m},|a/\mu^m-z'|)}
                         \le C(\tau+d/\tau)\le C'\tau^2.            \tag{19}
```

Choose a nearest rescaled a center to z'. For a first difference in the first k, (11) gives cost $`O(\tau)`$ after rescaling, since $`k_{g+2}-m\le5\tau`$. If the first difference is in the hth k with $`h\ge2`$, the cost is $`O(hd)`$, with probability at most $`1/(\lfloor c_w\tau\rfloor\lfloor c_w d\rfloor^{h-2})`$. For exact coincidence with that prefix, use $`O(Q)`$ times the reciprocal of the number of k choices. This also works at $`j=2`$, when there is just one k and $`Q=O(d)`$. Summing proves (19), with constants allowed to depend on $`c_w,K_1`$.

Take the circle mean at each rescaled a center of radius $`\mu^{6Q-m}`$. Each term of (18) then costs in expectation $`O(\tau^2)`$ by (19) and the circle mean of the log distance (the positive-part convention costs at most a constant here). Reinstating the monomial costs at most $`C n`$ since the centers stay in a fixed compact annulus. Thus the expected positive log deficit of the maximum at radius $`\mu^{6Q}`$ about a compared with $`e^{-R(m)}`$ is bounded by

```math
C(v+J\tau^2)\le C(v+\tau^2+\xi v\tau)\le G/8
```

for sufficiently small $`\xi`$, using $`v\gtrsim Q^2`$. Half the k choices therefore meet (12). This is where shortening the **range** of the first additional gap, but keeping it next to m, pays: the factor $`d/\tau`$ in (19) is comparable to $`\tau^2`$, regardless of how many other gaps are used.

By (13) at least a quarter of all $`U_{g+1}`$ prefixes require $`\gtrsim QP`$ nearby roots each. The two families of disks are separately disjoint and all lie in the root disk of radius $`\mu^{3d/4}`$ of §5. Consequently

```math
CA/d\ge c U_{g+1} QP ,
```

contradicting the supposition for small fixed $`\epsilon`$. This proves the initial case.

### 7. Lifting through the early ranges

Fix $`i\le g`$, write $`M=L_i,\ M'=L_{i+1},\ E'=E_{i+1}`$, and assume (7) at $`i+1`$ but

```math
R(3M)<\eta_iH,\qquad A=R(3M)-R(M/2)<\epsilon E_i .
```

As $`M'/2>3M`$,

```math
R(3M')\ge R(3M)+\epsilon E',\qquad
           A\gtrsim\epsilon E' M/M',\qquad R(M/2)\gtrsim A-O(1).   \tag{20}
```

Here $`(\eta_{i+1}-\eta_i)H\ge \epsilon E'`$ by the decay following (6); use concavity twice. In particular $`A/P^2\to\infty`$ uniformly because
$`E' M/M'=M U_{i+1} QP`$ and $`U_{i+1}\to\infty`$ uniformly. With $`r_0=R(3M),\ G=\epsilon E'`$ the first and last conditions of (12) follow from (20), Cauchy, and the location of the C angles at distance $`O(\mu^{8M'})`$. To verify the middle condition for many prefixes we use the full radius comparison of [B, §5], with the following accounting.

Put $`W_i=\lfloor c_m M\rfloor`$. For a fixed zero z in the root disk from §5 and a maximizing point $`z_*`$ for $`R(3M)`$, we have

```math
\mathbb E\log^+\frac{|z-z_*|}{\max(\mu^{6Q},|z-a|)}
                         \le C(1+M'/W_i).                         \tag{21}
```

The constant here can be taken independent of $`c_w`$ for sufficiently large $`K_0`$ and initial width, with $`K_1`$ fixed. Indeed take a nearest center as in (19). If m differs use $`|z-z_*|\le|z-a|+C\mu^m`$ and m separation. First differences at $`h=i+1,\ldots,g+1`$ cost

```math
\frac{C L_h}{W_i\,\prod_{a=i+1}^{h-1}w(a)}
```

in expectation by (11). Their successive ratios are at most $`2/(c_w K_0)`$, by (4). For the remaining terms compare with the $`h=g+1`$ term. The next k costs $`O(d)`$ with an additional divisor $`w(g+1)`$, the one after costs $`O(d)`$ with another divisor $`\lfloor c_w\tau\rfloor`$, and the subsequent costs grow at most linearly in the index difference against geometric denominators. The last cost $`O(Q)=O(K_1jd)`$ has all these divisors for the k's present. Their total relative to the $`g+1`$ term is bounded, even tending to zero. This proves (21).

In the Blaschke decomposition of §5 the log variation of the remaining factor on the center disks and at $`z_*`$ is $`O(A\mu^{M/4})`$, and that of all the denominators combined obeys the same bound. By (21), the circle means used in §6, and the root bound $`CA/M`$, the expected positive deficit of the log maximum at radius $`\mu^{6Q}`$ about a compared to $`-R(3M)`$ is at most

```math
C A\left(\mu^{M/4}+\frac1M+\frac{M'}{MW_i}\right)
                            \le C'\epsilon E'\frac{c_w}{c_m}.     \tag{22}
```

Indeed $`E_i/E'=M W_i w(i+1)/(M'\lfloor c_m M'\rfloor)`$ and $`W_i\le M'`$. This accounts for the use of a **smaller** density for each k than for the first m of its own stage. We can take $`c_w/c_m`$ small enough to put (22) below $`G/8`$. Half the prefixes now meet (12), yielding $`C A/M\ge c U_i QP`$ as in §6. This contradicts the supposition for the same sufficiently small $`\epsilon`$. The downward induction proves Proposition 2.

To make the order of choices explicit, take the geometric cutoffs and spacings, $`c_m`$, the reserve K, $`K_1`$ and $`\Lambda`$ as in §§4–5, including the fixed constants of (12)–(15). Then take $`c_w`$ small by (22), $`K_0`$ large, and fix a sufficiently large initial cutoff. Take $`\epsilon`$ small using the two disjoint-root contradictions. The $`\xi`$ in §6 may depend on the prefix densities, followed by $`\delta`$ in (5). The estimates with lower cutoffs tending to infinity apply as d grows after these choices. In particular no smallness constant in (7) has been multiplied g times.

### 8. Fitting the two parts together

We choose $`d,g,j`$ so $`E_1\asymp H`$, with a sufficiently small fixed ratio to H. First ignore the floors in (6) and roundings in Q,P. The continuous proxy is

```math
\overline E_1=\Lambda K_1^2 c_m j^2 K_0^g
                        c_w^{g+j-1} d^{\,j+7/3}.                  \tag{23}
```

Indeed $`L_1\prod_{i=1}^g L_i=K_0^g d`$; the width $`\tau`$ instead of d loses the power $`2/3`$. The floors and roundings preserve comparability by fixed constants whenever the first width is above cutoff and $`j/d=o(1)`$, since $`\sum_{i\le g}L_i^{-1}=O(1)`$ and $`\tau\to\infty`$.

Choose a small fixed $`\rho>0`$, and use

```math
d_+=\rho b/D,\qquad g=\lfloor\log_2 L\rfloor-C_5 .
```

By (1), $`d_+=\rho e^L`$, and $`D\le C Y/\log Y`$ since $`b\ge C_0 Y^{5/2}/\log Y`$. Take $`C_5`$ a sufficiently large fixed integer. Throughout $`d_+^{1/20}\le d\le d_+`$,

```math
L_1=K_0(d/K_0)^{1/2^g}
```

then stays between the required cutoff and a fixed upper bound. Let j be the smallest integer at least 2 with $`\overline E_1(d_+)\ge\epsilon' H`$, for $`\epsilon'>0`$ small fixed. Since $`\log d_+=L+\log\rho`$ and $`g=O(\log L)`$, (23) gives

```math
j\le D+O_\rho(1+D/L),\qquad j\le 3D                \tag{24}
```

for sufficiently large H. The second inequality follows for bounded D too, since the extra exponent $`7/3`$ allows rounding. Thus $`Q\le 4 K_1\rho b`$ eventually. Take $`\rho`$ sufficiently small for the length bound in §3 to give at most b letters.

If $`D\le L`$, (23) and (24) put $`\overline E_1(d_+^{1/20})<\epsilon'H`$, since $`D\ge1`$ and $`Y=DL`$. Also $`d_+^{1/20}\gg Y^{3/2}`$ with ratio tending to infinity. If $`D>L`$, then $`j\ge D/2`$ by (23), and minimality gives $`\log\overline E_1(d_+)\le\log(\epsilon'H)+L+O(1)`$. In this case $`d_-=e^{-4}d_+`$ has $`\overline E_1(d_-)<\epsilon'H`$, and $`d_-\ge c\rho C_0 Y^{3/2}`$. Thus by choosing $`C_0`$ large we can in either case solve

```math
\overline E_1(d)=\epsilon' H
```

inside a range satisfying (5), with $`j/d=o(1)`$.

At sufficiently small fixed $`\epsilon'`$ the actual $`E_1`$ satisfies the hypothesis of Proposition 2, is bounded below by a fixed positive multiple of H, and the whole list costs at most H readings, using (6) and $`U_1 QP=E_1/L_1`$. Hence the total cost is at most $`Hb\le T`$; the per-word cost was already arranged. The visit count $`g+j+2`$ is within the asserted upper bound by (24). Now (7) at $`i=1`$ gives $`R(3L_1)\ge c H`$. Since $`L_1`$ is bounded, interpolation to a fixed disk and a bounded chain of three-circle estimates along the real circle give $`\|u\|_\infty\le e^{-c'H}`$, precisely the required Hausdorff bound. This proves Theorem 1. $`\square`$
