# Five prices for the positive first hole on a cone of nearby primes

*Research manuscript · 12 December 2026. Computer-assisted proof, not externally refereed. No priority claim is made.*

**中文导读。** 取三个充分大的奇素数 $p<q<r$，满足 $3r-q<4p$。单位根凸包第一次发生整数分解失败的次数，恰是五个显式价格中许可者的最小值。两价来自七条线，一对来自八条线，最后一价来自九条线。特别地，若把 $q,r$ 一起推向 $2p$，能用七条线解释的区域早已结束，仍有一个统一答案。证明只须对三条线与三或四条线之间的相等关系作一遍小规模整数消元，不枚举大素数的格子。

## 1. The formula

Let $C_m$ be the convex hull of the $m$th roots of unity in the realification of $\mathbb Z[\zeta_m]$. Let $\delta_m$ be the smallest positive integer $k$ for which some lattice point of $k C_m$ is not a sum of $k$ lattice points of $C_m$.

**Theorem.** Let $p<q<r$ be odd primes with $p$ sufficiently large and

$$
                                  3r-q<4p .                       \tag{1}
$$

For all positive $a,b,c$, the value of $\delta_{p^a q^b r^c}$ is the **least available price** in the following table. The threshold on $p$ is absolute and effective.

| Name | Price | Availability |
|:--|:--|:--|
| $7_p$ | $q+r+(3p-13)/2$ | $2(q+r)\le5p-3$ |
| $7_q$ | $p+r+(3q-13)/2$ | $4p\ge3q+3$ and $2(r-p)\le q-3$ |
| $8_q$ | $q+3(p+r)/2-9$ | $2q<p+r$ and $3r<5p$ |
| $8_p$ | $p+3(q+r)/2-9$ | always |
| $9$ | $q+r+(5p-17)/2$ | $5p+3\le 2(q+r)\le7p-3$ and neither $2q$ nor $2r$ is congruent to $\pm1$ modulo $p$ |

Here the sign is **positive**: adjoining the negatives gives a different problem. Condition (1) implies $q<r<2p$ and $r-q<2p/3$. In particular if $q/p,r/p\to2$ from within this cone, only $8_p$ survives and $\delta_{pqr}/p\to7$.

The first two prices occur in [J]. The further ranges involve two issues. First, the three directions can have different prices, so an odd circuit by itself need not give a genuine hole. Second, one must exclude nonbinary phases on supports not having a two-line direction. A short exact rank calculation in §5 handles the latter point. The only computer-assisted input there beyond the related manuscripts is the complete program in the appendix.

## 2. Line notation and the two-line test

Use coordinate axes of lengths $p,q,r$. A step is the product of the corresponding roots. A line always means a full coordinate line. We recall the sparse model of [F, §§1–2], [J, §§2–3] and [B, §2].

At the first degree every real optimal nonnegative table $T$ representing the point has entries below one. For arbitrary powers there are disjoint lattice copies; real and integral costs add. We may discard copies where the two costs agree. Every remaining copy costs at least $r$ over the reals. The upper bound $11r$ from [F] permits the use of [J, §2] with fixed parameters $R=2,C=22$, independently on each of at most eleven copies. Choose an extreme optimum on each. For a bounded number of selected lines with amplitudes $0<\theta_L<1$ we have

$$
      T=\sum_L\theta_L\mathbf1_L-d,\qquad
             d(v)=\left\lfloor\sum_{L\ni v}\theta_L\right\rfloor .
                                                                    \tag{2}
$$

Define $W=\sum_L n_L\theta_L$, with $n_L$ the line length. The cost is $s=W-|d|$, where $|d|=\sum_v d(v)=O(1)$. A contact has at least two selected lines. The point represented by (2) is the negative evaluation of $d$, since each full line evaluates to zero. Duality gives $U\ge0$ with each line sum the line's length and $UT=0$ entrywise. Consequently

$$
 W=\sum_{\text{contacts }v} U(v)\sum_{L\ni v}\theta_L
                      \ \ge\ \max_{i=p,q,r} i\,m_i,              \tag{3}
$$

where $m_i$ is the number of selected lines of length $i$. At a contact with $U(v)>0$, the sum of the amplitudes is one or two. The incidence rows of the contacts with integral amplitude sum have full column rank on the selected lines: a kernel vector gives a two-sided variation fixing all zero entries, contrary to extremality, since every line has a private position.

We also recall why the cycle rank test applies to any direction. Slice perpendicular to it. The lines in that direction give a sparse table $A$ of common phases on the perpendicular rectangle, modulo integer tables and row and column potentials. A zero phase class gives a lattice minimizing center, impossible in a strict copy. The simple alternating cycles pairing integrally with $A$ span the zero-row-sum, zero-column-sum space, as in [L, §2]: otherwise a common nonzero center motion annihilating these cycles preserves the maximizing polar faces in all slices for small increments of either sign. Equivalently, in each slice one may lift the center motion keeping zero entries fixed: its pairings on cycles of zero entries vanish, which is exactly the condition for completing by row and column potentials there. This gives a segment of optimum tables, contrary to the extreme choice. Restricting the integral cycle equations to the sparse positions of $A$ still gives full column rank, since no nonzero table on these positions is a sum of row and column functions (use unused row and column anchors).

In particular $m_i\ge2$ and its positions use at least two labels on either other axis: within a single row or column an integral pairing can only equate identical phases. With just two entries, both the sum and the difference must be integral, so these entries are halves in distinct rows and columns. The zero entries in each slice form a connected spanning bipartite graph. Indeed they contain the support of the dual transportation table $U$ in that slice, which has positive margins and is connected by coprimality of the two lengths. Propagating along the zero entries shows that if the amplitudes in one direction have denominator dividing $D$, all $T$ entries do as well. Read each other amplitude at a private position to draw the same conclusion for the entire array. Thus if any $m_i=2$, **all** the amplitudes are halves.

### A useful converse for constructions

For boundedly many lines and bounded demands, a nonnegative integral cover means a choice of nonnegative integer line multiples covering each $d(v)$. For a table as in (2) with bounded $W/p$, even without an optimality assumption, a cover of cost at most $\lceil W\rceil$ gives an integral word of length at most $\lceil W\rceil-|d|$. Conversely any such word supplies such a cover for large $p$, by [B, §2.3]: add $d$ to its nonnegative table. The result is an integral kernel table of mass $O(p)$, hence by averaging the three anchors it is a sum of integral line multiples of total absolute weighted cost at most seven times its mass. With only $O(1)$ lines every line has a private cell, so all multiples are nonnegative.

We will use a simple certificate for tables of halves with only pair contacts. At each contact put a strictly positive price. Require the prices on each selected line to sum to its length, and on each unselected line to sum to strictly less than its length. The total contact price is $W$. If $W$ is integral, a cover of cost at most $\lceil W\rceil$ can use only selected lines and must cover each contact exactly once. The same holds for half-integral $W$ when every price and every unselected-line slack is greater than $1/2$. A graph with lines as vertices and contacts as edges cannot have this exact integral cover if it contains an odd cycle. Subtracting the demands from the half-lines then exhibits a hole at degree $\lceil W\rceil-|d|$.

### Accounting with two marks

Suppose there are two lines of length $R$, the other two lengths being $P<Q$; $R$ need not be the largest. Their positions on the $P$-by-$Q$ rectangle are called marks $A,B$, in distinct rows and columns. Look separately at the slices along the $R$ axis. In one slice let $h$ be the number of selected $Q$-lines (rows), $t$ the number of selected $P$-lines (columns). At each mark $i$ put

$$
             \eta_i=\mathbf1_{\text{row chosen}}
                         -\mathbf1_{\text{column chosen}},
        \qquad u_i=U(i).
$$

At a mark with $\eta_i=0$ the amplitude sum is a half-integer and $u_i=0$. Outside the marks positive $U$ requires both or neither of the row and column to be chosen. Subtracting margins gives

$$
                         hQ-tP=\eta_Au_A+\eta_Bu_B .             \tag{4}
$$

A layer with $h>0$ is called special. Since $h$ is bounded it has a mismatch ($\eta_i\ne0$) by coprimality. On an ordinary layer ($h=0$), each selected column carries $P$ at its mark, and there are no others selected. Write $m_A',m_B'$ for the two counts of ordinary flips. Thus

$$
             R=P m_i'+\sum_{\rm special}u_i,\qquad
             m_P=m_A'+m_B'+\sum_{\rm special}t .                 \tag{5}
$$

There must be special layers with two mismatches of **both** types: opposite signs and equal signs. When there are exactly two special layers, each of their four masses must be strictly between $0$ and $P$ and must exceed $1/2$ in distance from either endpoint if $W$ is a strict half-integer. Indeed round the two $R$-lines to zero or one. On each special layer take all rows or all columns. On an ordinary layer choose each flipped column independently. At a mismatch the chosen row or column should be opposite to the rounding of its mark, to cover the contact exactly once. With no doubles of one type one can satisfy all mismatches. With one double of each type one can satisfy all but any specified one, and choose the direction of the violation by simultaneous complementation. Excess coverage there costs $u_i$; a missing unit is repaired with a $P$-line at net cost $P-u_i$. Other contacts cost nothing extra, including a triple where the row and column already contribute one and $U=0$. This is [S, §5] in line notation: the added cost is measured against $W$ by the line sums of $U$. It gives the claims at a first hole in a single strict copy.

Finally the demands on a layer have total

$$
                    ht+\#\{i:\eta_i\ne0\} .                      \tag{6}
$$

Indeed each row-column intersection contributes one, even at a triple, as does each mismatched mark.

## 3. Two equal counts and the eight-line prices

We first give the short calculations for the examples and for ruling out cheaper two-line supports. When deducing necessity from the rounding test we work in a single strict copy; §4 justifies this use after the constructions are available.

### Two of each longer family

Suppose $m_R=m_Q=2$. By the two types in §2 there are exactly two special layers, each with $h=1$. Their signs must be $(-,+)$ and $(-,-)$ after naming the marks. Call their masses $(u,v)$ and $(u',v')$ and their column counts $t_1,t_2$. The four equations are

$$
 v-u=Q-t_1P,\qquad u'+v'=t_2P-Q,\qquad
 u+u'=R-m_A'P,\quad v+v'=R-m_B'P .
$$

In this paragraph the designation $P<Q$ may be dropped: there is still at most one positive mismatch per layer. Thus the parity conclusion below applies to **any** choice of the two size-two families. Solving gives

$$
     2u'\equiv0\pmod P,\quad u'=P/2,\qquad
               v=Q+R-\frac{m_P P}{2}.                            \tag{7}
$$

In fact $2u'$ is an integral multiple of $P$ by the equations. All four masses are strict halves; $m_P$ is odd. By (6), $|d|=m_P+4$.

For $P=p,Q=q,R=r$ and $m_P=5$ this yields precisely the test and price $9$ in §1. To see both directions, $v=q+r-5p/2$ must be in $[3/2,p-3/2]$, while $u$ and $v'$ are the strict half-integer representatives in $(0,p)$ of $r-p/2$ and $-q-p/2$ modulo $p$. They must obey the same endpoint test, equivalent to the two excluded residue pairs. Conversely these choices give positive integers $t_1,t_2$ from the first equations, with $t_1\ge1,t_2\ge2$. The two ordinary counts are nonnegative integers since each prescribed sum is less than $2p$ and congruent to $r>p$. Their combined count with $t_1+t_2$ is five by (7).

Realize the first layer with row $B$ and column $A$, completing with fresh columns, and the second with a fresh row and both marked columns, again using fresh columns for the balance. On ordinary layers take one indicated column at a time. The masses at the marked contacts are the four specified ones, or $p$ on ordinary layers. In each special layer its row meets each chosen column; put the remaining column price there, namely $p-u_i$ for a negative mismatch in that column and $p$ otherwise. All selected totals are correct by the equations. Every unselected line meets at most one contact: the row-column intersections on the two layers use different rows, and within a layer there is at most one mark in any row or column. Each marked contact with a selected row leaves at least $3/2$ available in the missing column, and those with selected columns leave at least $q-p$ in the missing row. The other contacts leave at least $r-p$. All contact prices exceed $1/2$. The two layers give opposite parity paths between the marked $R$-lines, hence an odd cycle. This proves sufficiency by §2.

### Three of each remaining family

Now let $m_R=2,m_Q=m_P=3$, with $P<Q$. The possible signs and counts are very restricted. Three special layers would each have one row, and one would need two negative signs. This requires at least $1+1+2$ columns since $Q>P$ and (4) gives $t\ge1$ in each. Thus there are two special layers. If the mixed layer has two rows it needs at least two columns, and the one-row equal layer needs at least two. If the mixed layer has one row but the other has two negative signs, the latter requires at least three columns. Therefore the signs and sizes must be

$$
                (-,+),\ h=1;\qquad (+,+),\ h=2 .
$$

Write $A_0=Q-P>0$; it is even. Use the same notation for the two pairs of masses. Since
$v-u=Q-t_1P$, $u'+v'=2Q-t_2P$, and
$t_1+t_2+m_A'+m_B'=3$, eliminating $t_2$ gives

$$
                   u'=\tfrac32 A_0 + m_B' P,\qquad
                   v'=\tfrac12 A_0+(2-t_2-m_B')P .               \tag{8}
$$

For clarity, these identities follow by using $u'-v'=v-u+(m_B'-m_A')P$ in the sum and difference. Strict interiority forces $m_B'=0$, $t_2=2$, and hence $t_1=1,m_A'=0$. We obtain

$$
      u=R-3A_0/2,\qquad v=R-A_0/2,\qquad
      u'=3A_0/2,\qquad v'=A_0/2 .
$$

The choice $R=r$ is impossible since $v>P$. For $R=q,\ P=p,\ Q=r$, strict interiority requires $3r<5p$ and $2q<p+r$. For $R=p,\ P=q,\ Q=r$ all requirements follow from (1). In both retained cases

$$
                      2R>P+3A_0/2,\qquad 3A_0/2<P.               \tag{9}
$$

For $R=q$ the first inequality follows from $R>P$ and the second; for $R=p$ the first is (1), and implies both $3A_0/2<R$ and the second inequality. In particular all four displayed masses are positive and below $P$.

To realize the configuration take the row of $B$ and column of $A$ on the first layer, and both marked rows with two fresh columns on the second. There are nine contacts by (6). On the first layer the row-column meeting gets $P-u$. On the second, divide each residual row mass $Q-u'$ and $Q-v'$ equally between the two columns. This fills both column demands, with each price positive and strictly less than $R$ by (9). The first row-column price is likewise strictly below $R$. The contact masses at the marked positions leave positive slack on the respective missing lines: $P-v,P-u',P-v'$ and $Q-u$. Again every unselected line meets at most one contact and the two marked paths have opposite parity. Since $W=R+3(P+Q)/2$ is integral, §2 proves both eight-line upper bounds.

## 4. Reducing the lower bound to three or four lines in one direction

If either seven-line test holds then $q\le3p/2,\ r\le2p$, and the seven-line conclusion of [J, §1] applies. Those prices beat the other available ones for large $p$ by direct comparison. We can therefore suppose both tests fail. Then

$$
              r\ge5p/4,\qquad q+r\ge(5p-1)/2 .
$$

Set

$$
                    W_8=p+\tfrac32(q+r).
$$

The unconditional $8_p$ example gives $\delta_m\le W_8-9$. There cannot be two strict copies, since they would cost at least $4r-O(1)$ by (3), and $4r-W_8\ge r-p\ge p/4$. Thus the rounding tests of §2 apply.

### All binary arrays

If all amplitudes are halves, $W=(p m_p+q m_q+r m_r)/2$. Every count is at least two. If all are at least three then $W\ge W_8+p/2$, too large. A total of six lines is impossible by (7), and seven lines are excluded by [J, §§3–4]: the two count-two families force a seven-cycle, whose contact capacities give the two tests of §1. That necessity uses only the ordering, positivity and the two-label condition. In particular if the tripled length is $r$, the fourth contact requires $4p\ge3r+3$, implying the $7_q$ test. Eight lines with counts $4,2,2$ are impossible by the parity in (7), and $3,3,2$ was settled in §3.

Eleven or more lines cost at least $p+q+r+5p/2$ before subtracting demands, larger than $W_8$ by at least $p/2$. With ten lines a count pattern $6,2,2$ is impossible by (7); otherwise at least one of the four extra lines costs $q$ or more. Thus $W-W_8\ge(3p-r)/2>p/2$. These margins absorb the bounded $|d|$.

With nine lines and fewer than four of length $p$, at least two extra lines cost $q$ or more, so $W-W_8\ge(p+q-r)/2>p/6$. Five of length $p$ give exactly the price $9$ and its test from §3.

It remains to consider $m_P=4,\ m_Q=3,\ m_R=2$, with $P=p$ and the other lengths in either order. Now $W-W_8=p-R/2\ge1/2$, and $W$ is a strict half-integer. Consequently $|d|\le10$ suffices for $\lceil W\rceil-|d|\ge W_8-9$.

Three special layers give this bound by (6). With two special layers, let $t_2$ count the columns on the layer with two rows. Then $|d|=8+t_2$. If $t_2\ge3$, the other layer has exactly one column and there are no ordinary flips. That one-row layer must be mixed: equal signs there require two negatives. Write its signs as $(-,+)$ and use $(u,v)$ and $(u',v')$ as in §3. Then $v-u=u'-v'=A_0=Q-p$. Two positives on the two-row layer give $v'=(A_0-p)/2<0$, impossible. With two negatives $v'=(p-3A_0)/2$, so $R=v+v'<3p/2$. This time $W-W_8>p/4$ easily pays the extra contact. This finishes the binary cases.

### First bounds in the nonbinary case

By (3) and $4r-W_8\ge p/4$, the only possible remaining count in the longest direction is $m_r=3$. From (1) we have $W_8<3p+2q$. Thus $m_q\le5$ for large $p$.

For a row label $x$ on the $p$ axis let $a_x,b_x$ count the $r$- and $q$-lines at that label. Call $H$ the number of intersecting pairs of one $r$-line and one $q$-line whose two amplitudes sum to at most one. We have

$$
     W\ge3r+m_q q-J_0,\qquad
       J_0\le\min\left\{pH,\ \sum_x\min(a_x r,b_x q)\right\}.      \tag{10}
$$

Indeed at a cell with positive slack $U$ each incident selected $r$- or $q$-line charges one copy of $U$ in the first two terms. The amplitude sum in (3) pays these charges except possibly for one copy at an intersection with the two amplitudes summing to at most one. Take $J_0$ to be the total of those unpaid copies. Since $U\le p$ and the shared mass at each label cannot exceed either family's total there, (10) follows.

Suppose $m_q=5$. By (3) this is too costly for $q\ge1.01p$, or for $q<1.01p$ and $r\le1.6p$. Otherwise, if every $a_x r-b_x q$ were below $0.1p$, each singleton in the $r$ family would require at least two $q$-lines there, and each double at least four. The $r$-lines use at least two distinct labels, so this needs at least six $q$-lines. Thus (10) gives $W\ge5q+0.1p>W_8+0.1p$. We have reduced to $m_q=3,4$.

## 5. An integer rank sieve

Write $n=m_q$. We prove the following implications for nonbinary extreme arrays with $m_r=3$:

1. If $n=3$ and $H\ge3$, the common denominator is three. The sums of the amplitudes in the two families, multiplied by three, are at least four each and have combined total at least nine.
2. If $n=4$ and $H\ge4$, either the $r$ family uses three distinct $x$ labels or some $q$-line has an $x$ label not present in the $r$ family.

Here is the finite check. In the $r$ direction three independent projected cycle rows have entries in $\{0,1,-1\}$. Their nonzero determinant has absolute value at most four: the maximum over the cube occurs at sign matrices, where it is divisible by four and at most $3\sqrt3$ by Hadamard. Thus by Cramer's rule and the propagation in §2 we need only $D=3,4$. At $D=4$ the three $r$ entries must not all be halves.

Let $a_{xy}$ be the $r$ amplitudes, and $b_{xz}$ the $q$ amplitudes, using zero for absent lines. For each $(y,z)$ form the list

$$
                    0,\quad a_{xy}+b_{xz}\quad(x\text{ varying}). \tag{11}
$$

Use every equality modulo one among these values as a homogeneous equation on their variations. These equations must have full rank $3+n$ on the selected amplitudes. Otherwise take a nonzero motion satisfying them. Where the $p$-line is absent, integral sums stay fixed by comparison with zero in (11). Where the $p$-line is present, all cells at which the total is integral correspond to a common residue in (11), so choose the variation of that line to cancel their common motion. If there are no such cells choose zero motion there. This contradicts the full incidence rank in §2. It is harmless to take more equalities than the actual contact rows require.

The appendix checks the two implications. A family is an ordered pair of strings of fixed labels with distinct ordered pairs, considered up to relabelling and permutation of lines. The common $x$ labels are given by all partial identifications between the families. One unused $y$ and $z$ suffice for all missing labels; the explicit zero in (11) handles unused $x$. The retained lists in the program are a relaxation, so no existence claim is made for them.

### Finishing the lower bound

For $n=3$ and $H\le2$, (10) gives $W\ge3(q+r)-2p$, exceeding $W_8$ by order $p$. Otherwise use item 1. The remaining number $m_p$ must be at least four: with three lines in every direction the nine-line minor bound [N, §§5–6] and full contact rank force halves. Hence

$$
                W\ge (4r+5q+4p)/3,\qquad
                W-W_8\ge(2p+q-r)/6>p/6 .
$$

For $n=4$ and $H\le3$, (10) gives $W\ge3r+4q-3p$, exceeding $W_8$ by order $p$. In item 2, a $q$-line at an absent label gives $W\ge3r+q$, also enough. In the remaining case four $q$-lines use the three distinct labels of the $r$-lines. Two of them must share a label and can together overlap at most $r$ units of mass there. The other two each overlap at most $p$, since there is only one $r$-line at their label. Thus

$$
                    W\ge 2r+4q-2p,\qquad
                    W-W_8\ge(r+5q-6p)/2 .
$$

The last difference is at least $p/8$ since $r\ge5p/4$. All these margins absorb the bounded demand. This completes the proof.

## Appendix. Reproducing the rank sieve

The following Python program uses only the standard library. It prints, in order, the surviving triples (number of eligible overlaps, scaled $r$ sum, scaled $q$ sum) and their multiplicities. For $(n,D)=(3,3)$ the result is $(3,4,5)$ and $(3,5,4)$, twice each; all three other lists are empty. Elimination uses integer row operations over the rationals.

```python
from itertools import product, permutations
from functools import lru_cache
from collections import Counter

def names(u):
    g={}
    return tuple(g.setdefault(i,len(g)) for i in u)

@lru_cache(None)
def graphs(n):
    words={names(u) for u in product(range(n),repeat=n)}
    return {min((names(a[i] for i in P),names(b[i] for i in P))
                for P in permutations(range(n)))
            for a,b in product(words,repeat=2)
            if max(a) and max(b) and len(set(zip(a,b)))==n}

def identify(a,c):
    def visit(j,used,w):
        if j>max(c):
            yield tuple(w[i] for i in c)
            return
        for l in sorted(set(a)-used)+[len(a)+j]:
            yield from visit(j+1,used|{l},w+[l])
    return visit(0,set(),[])

def rows(a,b,c,d):
    out=set()
    for y,z in product(set(b)|{-1},set(d)|{-1}):
        cols=[set()]
        for x in set(a+c):
            el={i for i,u in enumerate(zip(a,b)) if u==(x,y)}
            el|={3+i for i,u in enumerate(zip(c,d)) if u==(x,z)}
            for t in cols:
                if len(el)+len(t)>=2:
                    out.add(tuple(int(i in el)-int(i in t)
                                  for i in range(3+len(c))))
            cols.append(el)
    return out

def full(L,n):
    piv={}
    for v in L:
        for i in range(n):
            if not v[i]:continue
            if i not in piv:
                piv[i]=v
                break
            u=piv[i]
            v=[x*u[i]-y*v[i] for x,y in zip(v,u)]
    return len(piv)==n

def check(n,D):
    count=Counter()
    for (a,b),(c0,d) in product(graphs(3),graphs(n)):
        for c in identify(a,c0):
            if n==4 and (max(a)==2 or not set(c)<=set(a)):continue
            J=[(i,3+j) for i,u in enumerate(a)
               for j,v in enumerate(c) if v==u]
            if len(J)<n:continue
            L=rows(a,b,c,d)
            if not full(L,n+3):continue
            for w in product(range(1,D),repeat=n+3):
                if D==4 and all(v==2 for v in w[:3]):continue
                h=sum(w[i]+w[j]<=D for i,j in J)
                if h<n:continue
                F=[l for l in L if sum(v*t for v,t in zip(l,w))%D==0]
                if not full(F,n+3):continue
                key=(h,sum(w[:3]),sum(w[3:]))
                count[key]+=1
    print(n,D,sorted(count.items()))
    assert all(n==3 and D==3 and h==3 and min(i,j)>=4
               and i+j>=9 for h,i,j in count)

for n,D in product((3,4),(3,4)):
    check(n,D)
```

### Related manuscripts

[F] [*The first hole of a three-prime cyclotomic polytope*](first-hole.md), §§1–2.

[J] [*Seven lines and a jump in the positive first hole*](seven-lines-positive.md), §§1–4.

[B] [*An absolute finite rule for the first hole with three odd prime divisors*](finite-cover-rule.md), §2.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §2.

[S] [*A bounded formula for the first hole at three separated odd primes*](separated-first-hole.md), §5.

[N] [*At most ten lines: the signed first hole without prime separation*](ten-lines-signed.md), §§5–6 for the nine-line unsigned minors.