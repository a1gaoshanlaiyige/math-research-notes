# Removing the congruence exceptions from the two-mark rule

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 两条标记线的小表，连同两幅九线图，对所有充分大的可比素数都够用。原来保留的三类同余例外不再需要另查大表。关键是把两个方向相反的混合切片放在一起：它们的总余量可以跨过半个周期，而下一格的价格还要取整。这个不到半格的改进排除了最后几类大支撑。本文不增加新的计算机枚举；对非二值情形仍沿用前文已列出程序的小秩检验。

## 1. Statement

For $m=p^a q^b r^c$ with $p<q<r$ odd primes and $a,b,c\ge1$, write $C_m$ for the convex hull of the $m$th roots of unity in the realification of $\mathbb Z[\zeta_m]$. The first hole degree $\delta_m$ is the least positive integer $k$ for which some lattice point in $kC_m$ is not a sum of $k$ lattice points of $C_m$. We use positive steps, not a signed generating set.

**Theorem.** For every fixed $D$ and $p$ sufficiently large in terms of $D$, assume

$$
                         r\le Dp,\qquad 3r-q\ge4p.                  \tag{1}
$$

Then $\delta_m$ is the least available price among the **two-mark lists with at most six rows in total**, in the three orientations, and the **two nine-line patterns I, II**, exactly as in [M, §2]. The reserve in [M, Theorem 2] may be omitted. On every first hole, every extreme optimal real array has entries in $\{0,1/2\}$, and there is only one nonzero lattice copy.

For the complementary cone $3r-q<4p$, one can use the five explicit prices in [V]. Consequently, for all sufficiently large $p$, the positive first degree at **any** two larger primes has a short rule: use [L] for $q\ge256p$, [C] for $q<256p,\ r\ge10^6q$, and otherwise [V] or this theorem with $D=256\cdot10^6$. The conclusion concerns the first degree only, not the integrality of all real optima.

### Vocabulary and inputs

We recall the relevant parts of [M, §§2–4] so the additional argument is precise. For labels $(x,y,z)$ on the axes of lengths $p,q,r$, a line is a full coordinate line. A first hole has just one strict copy at prime powers, and no other nonzero copy. Fix an extreme real array minimizing the sum of its nonnegative entries. It is given by a bounded number (depending on $D$) of lines, with amplitudes $0<\theta_i<1$:

$$
       T(v)=\sum_{i\ni v}\theta_i-d(v),\qquad
       d(v)=\left\lfloor\sum_{i\ni v}\theta_i\right\rfloor ,
       \qquad W=\sum_i \theta_i\,\mathrm{length}(i).
$$

The degree is $\lceil W\rceil-|d|$, where $|d|=\sum_v d(v)=O_D(1)$. There is a dual array $U\ge0$ of line sums equal to the lengths, with $UT=0$ entrywise. Thus $U\le p$. The contacts of integral total amplitude on at least two selected lines have full incidence rank. In the half-amplitude case only pairs, never triples, can carry positive mass on a selected line. In particular the graph whose vertices are selected lines and whose edges are pair contacts cannot be bipartite. Every selected line in either longer direction needs at least two pair contacts.

Let $m_1,n,k$ be the numbers of lines of lengths $r,q,p$, in that order. Each family has at least two members and uses at least two labels on either other axis. If any count is two then all amplitudes are halves, and [M, §§3–4] already prove the two-mark rule suffices for the minimum, even at resonance. If all counts are at least three we have $m_1\le4,\ n\le6$. For any proposed list its availability means that the minimum integral line-cover cost of the demands $d$ is strictly greater than $\lceil W\rceil$. A line costs its length. A successful test supplies a genuine hole, with no optimality assumption on the proposed list [M, (4)].

By [M, Theorem 1], it remains only to treat **resonance**: one of $2q,2r,2(q+r)$ equals $\pm1\bmod p$. We argue by subsequences. If the assertions fail for arbitrarily large $p$, fix the bounded counts and all label coincidences, take a fixed resonant congruence, and pass to limits

$$
 Q=\lim q/p,\quad R=\lim r/p,\quad S=R+Q,\quad
 M=\lim W/p,\qquad \Delta=2R+3Q-M .
$$

Every available competing list of bounded size therefore gives an upper bound on $M$ by its limiting raw price divided by $p$. At least one of $Q,R,S$ is a **strict half-integer**, since the multiplier of the odd $p$ in the congruence is odd. We have

$$
 R\ge Q\ge1,\quad 3R-Q\ge4,\quad R\ge11/6,\quad S\ge10/3.          \tag{2}
$$

Indeed if $R<2$ the only possibilities are $Q=3/2$ or $S=7/2$, with $3/2\le Q\le13/8$ in either case. At $R\ge2$ the bound on $S$ follows immediately from the strict half-integer condition and $R+Q\ge3$.

We use [M, (6),(12)]:

$$
 M\ge\max\{m_1R,nQ,k\},\qquad
 M\ge\sum_x [a_xR+b_xQ-\min(a_xR,b_xQ,H_x)] .                    \tag{3}
$$

The second bound applies also to **arbitrary subfamilies** of the longer lines. Their respective counts at label $x$ are $a_x,b_x$; $H_x$ counts pairs there with amplitude sum at most one, omitting triples in the half-amplitude case. Indeed charging the line sums in $U$ can double-count at most one unit after division by $p$ per such pair. For the full families let $H=\sum_x H_x$. Then

$$
                      H\ge(m_1-2)R+(n-3)Q+\Delta .                \tag{4}
$$

## 2. A saving with a discrete remainder

Separate two branches along the subsequence:

* **Strong:** $q\not\equiv\pm1\bmod p$. Then $\Delta\ge3/2$, and for some integer $j$,
$$
          3\le 2R+3Q-j\le4,\qquad M\le R+3Q/2+j/2 .               \tag{5}
$$
* **Weak:** $q\equiv\pm1\bmod p$. Then $\Delta\ge1$, $Q$ is an even integer at least two, and $R$ is a strict half-integer.

The assertion on $Q,R$ in the weak branch is by parity and resonance. We prove the savings. Choose two $r$-marks on distinct rows and columns of the $p$-by-$q$ rectangle. Put $a_0=q\bmod p$, $1\le a_0\le p-1$. Take two mixed layers with **opposite orientations**, and one layer with two negative signs, all with one selected row. A positive sign means a mark in a selected row only, a negative sign in a selected column only. Complete the prescribed row and column counts with fresh labels as in [M, §2].

In the negative layer take total mismatch mass $B=p-a_0$ or $2p-a_0$, shared equally, requiring $2\le B\le2p-2$. The column count there is $(q+B)/p\ge2$. In each mixed layer let the positive mismatch have mass $v_i$ and the negative mismatch $v_i-D_i$, where $D_i=a_0$ or $a_0-p$. The column count is $(q-D_i)/p\ge1$. The interval for $v_i$ is $[a_0,p]$ or $[0,a_0]$, respectively. For $X=v_1+v_2$ we need

$$
               X\equiv r+a_0-B/2\pmod p.                          \tag{6}
$$

This is congruence in $\mathbb R/p\mathbb Z$. Choose the largest solution at most $2p-1$, allowing both $B$'s when possible. In the strong branch the solutions interlace at spacing $p/2$, so $X>3p/2-1$. In the weak branch $X>p-1$.

We can take $X$ at distance at least one from the ends of the chosen sum interval. Use $[2a_0,2p]$ when $X\ge2a_0+1$, $[0,2a_0]$ when $X\le2a_0-1$, and $[a_0,p+a_0]$ otherwise. The middle choice has the required slack for $2\le a_0\le p-2$; at $a_0=1,p-1$ the chosen $X$ is integral, so in the middle case it is exactly $2a_0$.

The special total at a mark is $X-D_i+B/2$ for one of the two indices. It is congruent to $r$ and does not exceed $r$. To see this it suffices to be strictly below $r+p$. In the first interval it is bounded by $3p-3a_0/2$, in the second by $2p+a_0/2$, and in the middle by $2p+a_0/2+1$. These suffice for $R>2$. For $R=2$, $Q$ cannot be integral by resonance, so the first bound also has a fixed proportional saving below $3p$. For $R<2$, use $3/2\le Q\le13/8$ and (2). Fill in the remaining mass at each mark by ordinary layers of one column each, of price $p$.

The cover certificate [M, (8)] applies. In detail, complete the row-column meetings on each special layer with its nonnegative remaining margins. A missing line receives no more than its price: the opposite orientations use different cross positions, and all other unmarked positions are private to a single meeting. Varying the two mixed masses together in total gives equal increments to the two marked sums, and shifting the split in the negative layer gives opposite increments. Both kinds have at least one unit of slack in each direction. According as an integral cover chooses both marked lines or neither, or exactly one, one of the two variations therefore raises its price lower bound by at least one above $W_{\rm new}$. Thus the list is available.

By [M, (9)] the new raw price is $2r+3q-X$. Since $2X\equiv2r+3q\bmod p$, it is also $r+3q/2+jp/2$ with $j$ an integer. Passing to a subsequence of constant $j$ proves (5) and both savings.

In particular, **if** $m_1=3$ and the amplitudes are halves, then $2M=3R+nQ+k$. In the strong branch (5) gives

$$
       k\ \le\ 2R+3Q-3-\lceil R+(n-3)Q\rceil .                    \tag{7}
$$

Indeed $k+R+(n-3)Q\le j$ before rounding. It is important not to drop the ceiling even though we have passed to limits.

### A sharper comparison at $(Q,R)=(2,5/2)$

At this one pair of limits use two marks of length $q$, with a mixed layer $(h,t)=(1,2)$ and a double-positive layer $(2,4)$, and one ordinary column at each mark. For the double-positive masses take

$$
       u'=(3r-6p)/2,\qquad v'=(r-2p)/2 .
$$

For the mixed layer use $u=q-p-u'$ on the negative mark, $v=q-p-v'$ on the positive one. These have $v-u=r-2p$, and all four masses divided by $p$ tend to $1/4$ or $3/4$. Thus [M, (8)] applies. The competitor has

$$
                  W_0=q+3r/2+4p,\qquad |d_0|=16,                 \tag{8}
$$

so $M\le39/4<10$.

## 3. Removing four $r$-lines and all nonbinary phases

From now on all counts are at least three. Call the $r$-lines the first family, the $q$-lines the second. We use the two conclusions of the short integer rank sieve in [V, §5]:

* In a $3+3$ pair of families a nonbinary array has at most three eligible overlapping pairs.
* In a $3+4$ pair of families, with at least four eligible overlaps, a nonbinary array requires either three distinct $x$ labels in the size-three family or a label of the size-four family outside them.

Here a nonbinary array means one not all of whose amplitudes are halves. These are rank statements about the zero contacts, so apply in either orientation, independently of the ordering of $q,r$. No new rank computation is needed.

### Four in the first family

Suppose $m_1=4$. Use all four and any three in the second family meeting at least two $x$ labels. There are at most seven eligible overlaps, so

$$
                         2R+\Delta\le\min(7,3Q).
$$

In the weak branch this forces $Q=2,R=5/2$, contradicting $4R\le M$ and (8).

In the strong branch the displayed bounds give

$$
                 Q\ge25/14,\quad R\ge27/14,\quad R\le11/4 .
$$

If $n\ge5$ then $R\ge Q+\Delta/2$, so $Q\ge2\Delta\ge3$, impossible.

When $n=4$ in the strong branch, (4) gives $H\ge8$. A label used by only one family would give $M\ge4R+Q$ or $4Q+R$, both impossible. Thus both partitions of four have the same support, of size two by $H\ge8$. If both are $3,1$, the triples must align and the single second-family line gives $M\ge4R+Q-1$, impossible. If the counts are $3,1$ and $2,2$ in either order, taking the triple and the pair elsewhere gives $M\ge3R+2Q$ or $2R+3Q$, impossible. For $2,2$ on both sides we get $2R+Q\le6.5$, hence $R\le33/14,\ Q\le13/6$ and $S\le13/3$. None of $R,Q,S$ can be a strict half-integer since also $S\ge26/7$.

When $n=3$ in the strong branch, $H\ge6$. Thus the second family has counts $2,1$. For first counts $3,1$ the second singleton has at most one overlap, again giving $M\ge4R+Q-1$. The only remaining possibility is $2,2$ aligned with $2,1$, and $H=6$. Hence $R\le9/4$ and resonance forces $S=9/2$, $R=Q=9/4$. Then (3) forces $M=39/4$. The $3+4$ rank test forces halves; the equation $2M=4R+3Q+k$ would give $k=15/4$.

### Three in the first family

Now $m_1=3$. At any singleton label of the first family let $b$ be the number in the second family. Taking the singleton and the entire second family, then all three first lines and just those $b$ other lines, gives

$$
         (n-3)Q+\Delta-b\le R\le(3-b)Q+b-\Delta .                 \tag{9}
$$

Thus $b\le2$, since even three would give $R\le3-\Delta$, contrary to (2) in the strong branch or $R\ge5/2$ in the weak one. Also

$$
                       (n+b-6)Q+2\Delta\le2b.
$$

This excludes $n=6$ directly. For $n=5$, $b=0$ would require $Q\ge2\Delta$ and $R\ge2Q+\Delta$, giving $H\ge4Q+2\Delta>9$, impossible. With $b=1$ or $2$ in the strong branch, only $b=2,Q=1$ could work, but then $R\le3/2$. In the weak branch $b=2$ requires $Q=2,R=3$, impossible. For $b=1$ we would need $R=2Q,\Delta=1$, again impossible.

For $n=4$, $H\ge R+Q+\Delta>4$. The first family therefore has counts $2,1$. Two or more second-family lines at labels not used by the first give $M\ge3R+2Q$, impossible. Even one such line together with a second-family line at the singleton gives $M\ge3R+2Q-1$, impossible since $R-Q+\Delta>1$. If there is one outside line and $b=0$, then $H\le6$, $R\ge Q+\Delta$ and $R\le2Q-\Delta$. Hence $2\Delta\le Q\le3-\Delta$, leaving only $Q=2,R=3$ on the weak branch, again impossible. The labels are thus the same on both sides, and the $3+4$ test forces halves.

For $n=3$, $H\ge R+\Delta>3$; the $3+3$ test forces halves. We have now proved the half-integrality assertion.

## 4. The $3+4$ case

Here $2M=3R+4Q+k$ and $H\le7$. The two families use the same labels $0,1$, with $2,1$ in the first. Each $p$-line therefore creates at most two pair contacts. A triple demands one unit just as the corresponding long-long pair would have done.

In the strong branch combine (3) and (7):

$$
         3R+4Q-2H\le k\le 2R+3Q-3-\lceil S\rceil,\qquad
                          S+\lceil S\rceil\le2H-3 .              \tag{10}
$$

If $H\le6$, then $S\le4$ and $k\le S+Q-3\le3$. Equality would require $Q=R=2$, not resonant. So $H=7$, and $S\le5$. The second family has counts $3,1$ with the triple at $0$. All seven potential pair contacts are present without triples. From $k\ge3$ and (10), $S>4$, and now

$$
                  k\le 2S+Q-8\le4.5 .
$$

The long-long contacts are a complete $2$-by-$3$ rectangle and a separate edge between the two singletons. All remaining mass on the long lines must come from the $k$ short lines. In particular

$$
                   k\ge S-2+|2R-3Q|.                            \tag{11}
$$

Indeed the singletons receive at most one unit each from their common edge, and the rectangle can meet only equal total mass from its two sides.

If $k=3$, then $2S+Q\ge11$, whence $Q\le2$: for $Q>2$ each of the four second-family lines would need at least one further meeting, and one $p$-line cannot meet both singleton and rectangle members of this family unless their $z$ label repeats. In that case those two lines together need at least $2Q-3>1$ units of short-line mass; the two other members each need a separate short line, so at least four are again necessary. Thus $S\ge4.5,\ R\ge2.5$. By (9), $R\le2Q-1/2$. Resonance leaves only $Q=2,R=5/2$: indeed $Q=1.5$ gives $R\le2.5$ and $S\le4$, $R=3.5$ forces $Q\le1.5$, and if $S=4.5$ then $2S+Q\ge11$ forces $Q=2$. The remaining value violates (11).

If $k=4$, then $2S+Q\ge12$ and $Q>2$ (equality at two would give $S=5,R=3$, not resonant). Each second-family line again needs extra mass. We use a parity argument to account for repetitions on either side.

**Link observation.** When both families have a group at label $0$ and a singleton at $1$, with every long-long meeting present and no triples, exactly one family repeats the other fixed label of its singleton among its group. Indeed a short line meeting two long lines imposes equality of their colours in a bipartite colouring, and they are necessarily at different $x$ labels. With neither repetition, colour by family with colours exchanged at label $1$. With both repetitions, a short line joining different families would make a triple, so colour simply by family. In both cases the colouring extends to every short line, contradicting full rank. When just one family repeats, a link joining the two members with the repeated label is necessary (otherwise the first colouring works), as is a link between different families (otherwise the second works).

If the first family repeats, a same-family link between its own two members uses one short line without meeting any second-family member. That is impossible since the four distinct $z$ labels need four meetings. Thus the second family repeats. Its repeated pair needs at least two short lines, as above, and those cannot meet the first family. The two remaining short lines must supply $R-1$ or more to the first singleton and at least $Q-2$ to each of the two unpaired second-family members. Hence $R+2Q\le7$, contradicting $2S+Q\ge12,\ S\le5,\ Q>2$.

### Weak branch

By $R+Q+\Delta\le H\le7$ we have $Q=2$ and $R=5/2$ or $7/2$. When $R=5/2$ we have $k\le4$ by (8). For $k=3$, (10)'s lower bound forces $H=7$; now (11) is impossible. For $k=4$ the demand total is at most $7+2k=15$; we will compare prices in §6.

When $R=7/2$, $H=7$ and $k=5$ by (3) and $\Delta\ge1$. Use the link observation. If the second family repeats, each first-family group member needs at least one short line since $R>3$, and its singleton needs at least three. These require distinct short lines since the first family has no repetition. The required same-family link in the second family is additional, impossible.

If the first family repeats, call its repeated pair $A_0,A_2$ at labels $0,1$ respectively, the other member $A_1$. A short line incident to $A_0$ or $A_2$ must meet both: a triple would otherwise be necessary. They need at least $2R-4=3$ such links. The remaining lines must supply at least $R-3=1/2$ to $A_1$ and $Q-1=1$ to the second singleton, so exactly two remain. One is the required link from $A_1$ to that singleton; there can be only one since the two fixed labels determine the short line. Of the other line, the unit of mass must also go to $A_1$ or the second singleton, since they need at least $1.5$ together. Thus all three second-family rectangle members are supplied entirely by the rectangle, requiring six units. But the three links at $A_0,A_2$ force the common singleton edge to have mass one and the rectangle at $A_0$ to have mass three (their total is four). The two remaining short lines then supply one to $A_1$ and one to the second singleton, so the first-family rectangle sum is $3+2.5<6$. This contradiction finishes the case.

## 5. The $3+3$ case

Here $2M=3S+k$ and $4\le H\le5$. Both families have counts $2,1$. Under $H=5$ their labels coincide with the doubles at $0$, and there is no triple.

### At most four eligible overlaps

In the strong branch, as in (10),

$$
     3S-2H\le k\le 2R+3Q-3-\lceil R\rceil,\qquad
                         R+\lceil R\rceil\le 2H-3.               \tag{12}
$$

For $H=4$ this gives $R\le2$. At $R=2$ the same resonance alternatives as for $R<2$ give $Q=1.5$. So $Q\le13/8$ for $R\le2$ and $k\le 4+3(13/8)-5<4$. With $k=3$ we have $M<2S$ by (2), so the labels of both doubles and both singletons must coincide, respectively: if the doubles differ, take the two doubles in (3), and if the singleton labels differ take the three first lines and the isolated second line. Thus one of the five potential meetings is lost at a triple.

Such a loss is impossible by the argument of [M, §6], which we recall. With no repeated singleton labels or with two repetitions the bipartite colourings of the link observation still work: a triple at one label cannot serve as a pair there. With exactly one repetition, both required links must occur, leaving just the third short line to make the triple. It must have a pair elsewhere. This is possible only on the repeated label, with that pair incident to the repeating family. If the triple is on the square, the corresponding member of the nonrepeating family then has only one pair contact; if it is on the singleton edge, that family's singleton has only its cross-family link. One pair never suffices on a line longer than $p$.

In the weak branch $R+\Delta\le H\le5$ gives $Q=2$ and $R=5/2$ or $7/2$ (if $Q\ge4$ then $R\ge9/2$). For $H=4$ this requires $R=5/2$, and $k=6$ by $3S-8\le k$ and (8). Here $|d|\le16$:

* If only two $x$ labels are present, a lost pair at a triple leaves at most one other pair on the short line involved. Thus at most $4+2k$ demands occur, including any triple.
* With more labels, $H=4$ requires a shared double and distinct singleton labels, without any triple. If neither family repeats the singleton's other label, each short line again meets at most two long lines. If a family repeats, a bipartite colouring is possible. Indeed if just one repeats, the two group members of the opposite family cannot meet any short line incident to the repeating family, since a triple would be created at $0$. Colour these two members alike and the other four long lines with the other colour. If both repeat, no short line can meet both families, and we colour by family.

### Five eligible overlaps

Name the repeating family $A$ and the other family $B$, as permitted by the link observation. Their normalized lengths tend to $a,b$ respectively, with $\{a,b\}=\{R,Q\}$. Use the labels

$$
      A_0,A_1,A_2:(0,0),(0,1),(1,0),\qquad
      B_0,B_1,B_2:(0,0),(0,1),(1,2)
$$

on their two fixed axes. The short lines with two pair contacts are $e\ge1$ links between $A_0,A_2$, and one link between $A_1,B_2$. The other short lines meet only $A_1,B_0,B_1,B_2$, in counts $\alpha,\beta,\gamma,\delta$, respectively. Put $\nu=\beta+\gamma$; $k=e+1+\alpha+\nu+\delta$.

Let $Y$ be the limiting normalized mass of the $e$ links on $A_0$, $x_*$ that of the unique cross-family link on $A_1$ and $z_*$ that of the singleton edge. Equations [M, (17)–(18)] give

$$
 \begin{aligned}
  2Y&=a-b+2e-k+2\nu,\\
  2x_*&=3(a-b)+2-k+2\nu+2\delta,\\
  2z_*&=S+2(a-b)-k+2\nu,\\
  0\le x_*,z_*&\le1,\qquad
                  a-Y,\ a-\alpha-x_*,\ b-\beta,\ b-\gamma\le2 .
 \end{aligned}                                                    \tag{13}
$$

In particular

$$
             k\ge3a-b+2\nu-2,\qquad
             e\ge(S+k-4)/2-\nu .                                  \tag{14}
$$

If $k=3$, the last argument of [M, §6] applies verbatim to the **actual** normalized lengths before taking limits. It uses $3r-q\ge4p$ and $r-q\ne p$, not nonresonance. Only patterns I and II survive, up to making single-contact labels fresh without lowering the integral cover cost.

### Strong branch: excluding $k\ge4$

By (12), $R\le7/2$. We saw already that $R\le2$ gives $k\le3$. For $2<R\le7/2$ combine (12) and (14):

$$
 \begin{array}{ll}
 a=R: &4Q\ge R+1+\lceil R\rceil+2\nu,\\
 b=R: &3R\ge1+\lceil R\rceil+2\nu .
 \end{array}                                                       \tag{15}
$$

For $b>2$ each of $\beta,\gamma,\delta$ is at least one, and for $b>3$ each is at least two, since at most two meetings per $B$-line are not private. In particular $R>3$ is impossible. If $b=R$, (15) gives $3R\ge13$; if $a=R$, first $Q>2$, then $Q>3$, and finally $4Q>16$.

Thus $2<R\le3$. Suppose $Q\le2$.

* If $b=R$, (15) forces $R\ge8/3$ and $k\ge5$. Resonance requires $Q=1.5$ or $S=4.5$, but $k\le2R+3Q-6<5$ in both cases.
* If $a=R$, then (15) forces $\nu=0$ and $4Q\ge R+4>6$. Thus $R=2.5$ or $S=4.5$. In either case $S>4,\ k\le5$. For $k=4$, (14) requires $e=3$, giving $\alpha=\delta=0$. Then $a-x_*\le2$ and $z_*\le1$ respectively demand $S-2(a-b)\le2$ and $S+2(a-b)\le6$, impossible. For $k=5$ the upper bound requires $R=2.5,Q=2$. Now $e\ge3$ and $x_*=\delta-3/4\ge0$, so $\delta=1,\alpha=0$. But $a-x_*>2$.

Suppose instead $Q>2$. Then $\nu\ge2$, (15) gives $R\ge8/3$, and resonance requires $Q=2.5$ or $S=5.5$. In both cases $k\le7$ by (12). If $a=R$ then $Q=2.5$ fails (15), and $S=5.5$ gives $k\ge4R-3.5\ge7.5$ by (14). If $b=R$, the same estimates give $\nu=2$ and $k\ge3Q-R+2\ge6.5$, so $k=7$. By (14), $e\ge3$, hence $\delta=1,\alpha=0$. Consequently $2x_*=1+3(Q-R)\le1$. Since $Q\ge2.5$, the condition $Q-x_*\le2$ would require equality throughout and $R=Q=2.5$, impossible.

### Weak branch: the last two limits

We have $Q=2$. If $R=7/2$ then $3S-10\le k\le R+3Q-2$ gives $k=7$. With $b=R$, $\nu\ge4$ contradicts (14). With $a=R$, (13) gives $2z_*=1.5+2\nu$, $2x_*=-0.5+2\nu+2\delta$, so $\nu=0,\delta=1$. Then $e\ge5$ by (14), $\alpha=0$, and $a-x_*>2$.

If $R=5/2$, (8) gives $k\le6$. With $b=R$, (14) and $\nu\ge2$ give $k\ge5.5$. With $a=R$, (14) gives $k\ge3.5+2\nu$. The cases $k=4,5$ would have $\nu=0$, and the corresponding two contradictions in the strong branch used only $S>4$ for four and $(R,Q)=(2.5,2)$ for five. Hence $k=6$. Now $|d|=5+k+e+1$. We have $e\le4$, since $e=5$ would give $\nu=\delta=0$ and $2x_*\le1.5+2-6<0$. Thus $|d|\le16$.

## 6. Comparing the actual degrees

All that is left besides the stated rules is on the weak branch with $Q=2,R=5/2$:

* $(n,k)=(3,6)$ with $|d|\le16$, or
* $(n,k)=(4,4)$ with $|d|\le15$.

Here $q=2p\pm1$ exactly. If $q=2p+1$, the competitor (8) has $W_0-W=-1/2$ in the first case and $-1$ in the second, so its actual degree is no larger in either case.

For $q=2p-1$ use two $r$-marks, opposite mixed layers $(h,t)=(1,1),(1,2)$ and a two-positive layer $(2,2)$, with one ordinary column on the first mark. In order of the marks the signs and mismatch masses are

$$
 \begin{array}{c|cc}
 (-,+)& \lambda& \lambda+p-1\\
 (+,-)& v& v+1\\
 (+,+)& p-1& p-1 .
 \end{array}
$$

Here $0\le\lambda\le1,\ 0\le v\le p-1$ and $\lambda+v=r-2p+1$; that total divided by $p$ tends to $1/2$. All selected sums are correct, and the mixed and equal types have aggregate slack at least one. The same certificate as in §2 gives availability. The new raw price is $r+2q+3p$, tending after normalization to $9.5$, below $39/4$ for either remaining possibility.

This proves the theorem. The only computer-assisted input to the new elimination beyond [M] is the same $3+3$ and $3+4$ rank test already used there; no enlarged residue search is needed.

### Related manuscripts

[M] [*Two marked lines and the exceptional nine-line patterns*](two-marks.md), §§1–6.

[V] [*Five prices for the positive first hole on a cone of nearby primes*](five-prices.md), §§2, 5 and appendix.

[C] [*The positive first hole with two neighboring primes*](close-primes-first-hole.md), §1.

[L] [*The positive first hole with two large primes*](two-large-primes.md), §1.
