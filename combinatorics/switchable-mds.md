# Independently switchable embeddings in MDS codes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 把每个已指定的字做成一个独立开关。所有开关装在同一个线性码上，打开其中任意一批，原字母表上出现的恰是这一批字。每个开关只改动与原字母表大小无关的一小块。固定距离时，放大倍数对码长也是多项式；固定码长时，安装全部开关有确定性多项式时间算法。单说线性阶的存在性，已可从 Keevash 的分解定理推出。

## 1. Statement and context

Let $1\le t<d$. Write $[n]=\{1,\ldots,n\}$. A partial code $C\subseteq[n]^d$ has minimum Hamming distance at least $t+1$; equivalently its projection on any $d-t$ coordinates is injective. An MDS code here has all those projections bijective onto the full products. The case $t=1$ includes partial Latin hypercubes.

**Theorem.** Put $s=t(t+2)$. For every partial code as above one can find:

* a prime power $Q\le (2d)^{2000s^2+s+1} n$ and a linear MDS code $B_*$ over the field of order $Q$;
* an injection of the old alphabet into the new one in each coordinate, together denoted by $\iota$;
* for every $x\in C$, a pair of sets $R_x\subseteq B_*$ and $P_x$ disjoint from $B_*$, with the $R_x$ pairwise disjoint and the $P_x$ pairwise disjoint.

Each pair has the same projections, with multiplicities, on every $d-t$ coordinates. The pairs are copies under coordinatewise injections of **one** template depending only on $d,t$. In particular

$$
 |R_x|=|P_x|\le (2d)^{s(d-t)}.
$$

For every $D\subseteq C$, the code

$$
 B_D=\left(B_*\setminus\bigcup_{x\in D}R_x\right)\cup\bigcup_{x\in D}P_x
 \quad\text{is MDS},\qquad B_D\cap\iota([n]^d)=\iota(D).            \tag{1}
$$

For fixed $d,t$ a deterministic algorithm constructs the system in time polynomial in $n$. Toggling a word then changes at most $2(2d)^{s(d-t)}$ entries in the code's indicator. The large exponent in the order bound is only a convenient uniform choice. For all sufficiently large $n$ depending on $d,t$, one can instead take

$$
              Q\le 16d^{t+1}(2d)^{2s+1} n,
$$

and for $t=1$ in this last regime one can take $Q\le512d^2(d+1)^2 n$.

The adjective *linear* applies to the starting code, not generally to $B_D$. Coordinatewise permutations bring the copies of $[n]$ back to standard positions, if desired.

### Why mere linear size is not the issue

Potapov [P, Theorems 1 and 3] gives embeddings for general $t$ and an explicit bound $n^{d-1}$ for $t=1$. We use the subcode switching idea of [P, pp. 3–4] for a finite template.

For fixed $d,t$, existence of an embedding of order $O_d(n)$ already follows from Keevash [K, Definition 1.6 and Theorem 1.7]. Indeed set $k=d-t$ and take the complete $k$-graph on $d$ labelled vertices. In its complete blowup with parts of size $N$, delete the copy corresponding to every word of $C$. No $k$-edge is deleted twice. Balance is preserved: at a given partial transversal each deleted copy containing it contributes equally to every relevant extension count. Each edge type has density at least $1-(n/N)^k$. A common neighbourhood with $a$ tests in a part loses at most $an$ vertices. Thus for $N/n$ sufficiently large depending only on $d$ this is typical with the required fixed parameters and density, say, above $1/2$. A partite decomposition of the remainder together with the prescribed words suffices. For $k=1$ use matchings directly. This argument even allows arbitrary sufficiently large orders in that range. Our point is the common linear starting code, independent local changes, explicit dependence on both parameters and elementary algorithm.

The construction works in two stages. A small switch ensures that only patterns of high enough rank can cause trouble. In the large alphabet, random relabelling controls how many competitors remain for each pattern. For the bound uniform in $d$ we also keep low-rank coincidences away from large sets of coordinates.

## 2. A finite template

Let $F$ be the field of the least power of two $f\ge d$. Fix a $t$-by-$d$ matrix $A$ over $F$ with every $t$ columns independent, using Vandermonde columns. Symbols are row vectors. In $V=F^s$ let $E$ be the first $t$ coordinate subspace, and set $J=[I_t\mid0]$. The baseline template is

$$
           B=\{c\in V^d:Ac=-J\}.
$$

Here and below a word of vectors is a matrix with $d$ rows. Every $c\in B$ has row space containing $E$. Call it pure if all its rows lie in $E$; this is equivalent to rank $t$.

**Template lemma.** There is an MDS code $B'$ on $V$ containing the zero word and all pure words of $B$ with more than $t$ nonzero rows.

*Proof.* These required words, considered just on the alphabet $E$, form a partial code. Identify $E$ as a set with the degree-$t$ extension $K$ of $F$. Identify $V$ with $F^t\oplus K^{t+1}$ as an $F$-space. Choose rows $\nu_i\in F^t$ with $A\nu=I_t$, and vectors $\ell_i\in K^{t+1}$ any $t+1$ of which are independent over $K$. Encode a symbol $v$ in coordinate $i$ by $(\nu_i,v\ell_i)$. For an encoded required word $x$, the syndrome $G_x=Ax$ has first block $I_t$. In the linear code $Az=0$ the part in the box with rows belonging to $x_i+\operatorname{rowspan} G_x$ is exactly

$$
             x+C G_x,\qquad AC=-I_t,\quad C\in F^{d\times t}.
$$

Replace this set by the words with $AC=0$. The old and new local sets project bijectively onto the same products in any $d-t$ positions. Old sets for different words are disjoint: equality $x+C G_x=y+C'G_y$ first forces $C=C'$ by the first block, then $\operatorname{rank}_F(x-y)\le t$. This contradicts independence of any $t+1$ changed rows, which holds even over $K$ in their last block. Disjoint old sets in a code with injective projections have disjoint projected sets for each projection. Thus all replacements can be made simultaneously. Undo the symbol injections on their images, extending each inverse to a permutation of $V$. This proves the lemma. $\square$

We use the difference $(B\setminus B',B'\setminus B)$, not the two full codes. Each removed pure word has exactly $t$ nonzero rows: fewer are impossible since $Ac$ has rank $t$.

For $t=1$ one may alternatively use $F=\mathbb F_2$, $A=(1,\ldots,1)$ and $s=1+\lceil\log_2(d+1)\rceil$. In the same proof take $\ell_i$ to be distinct nonzero binary vectors of length $s-1$; each pair is independent. We use this variant only for the last asymptotic estimate.

## 3. Putting a switch at a word

Let $G$ be a vector space over $F$ of size $M$. In each coordinate take an injection $L_i:[n]\to G$, to be chosen below, and write $L(x)$ for the resulting array. Fix $\lambda\in V^d$ with $A\lambda=J$. The original symbols are embedded as $(\lambda_i,L_i(x_i))$. Use the linear MDS code $Az=0$ over $V\oplus G$ as $B_*$, identifying that alphabet with a field extension of $F$.

For every $x\in C$ form an $s$-by-$\dim G$ matrix $D_x$. Its first $t$ rows are $A L(x)$; the remaining $s-t$ rows will be chosen separately for each word. Use the coordinate injections

$$
              c_i\longmapsto (\lambda_i+c_i,\ L_i(x_i)+c_i D_x).       \tag{2}
$$

The baseline in this box is exactly the image of $B$: the first block forces $Ac=-J$ and then the second block satisfies its equation automatically. The image of $B\setminus B'$ is to be $R_x$, and that of $B'\setminus B$ is to be $P_x$.

If the removed sets are disjoint we are done. Indeed projections of the removed and inserted parts agree by subtraction, and the second parts are outside the baseline. The first blocks show that only the zero template word can give an old-alphabet word, and this gives exactly $\iota(x)$. This proves (1), including the assertion for the empty subset.

For two removed entries to coincide the same template word $c$ must occur, by the first blocks in (2). We would need

$$
               \Delta=L(y)-L(x)=c(D_x-D_y).                           \tag{3}
$$

If $c$ is pure this is impossible by distance. Otherwise set $k=\operatorname{rank}c\ge t+1$, and let $T$ be the set of coordinates where $y$ differs from $x$, of size $m\ge t+1$. Record a **profile**

$$
             T,\quad (c_i:i\in T),\quad U=\langle c_i:i\notin T\rangle
                     \ \subseteq V .
$$

We need only profiles arising from removed words with $c_i\notin U$ on $T$; otherwise (3) is impossible. The profile determines $k=\dim(U+\langle c_i:i\in T\rangle)$; put $k'=k-\dim U$.

We count $y$ with this exact set of differences as candidates if $\Delta_i$ for $i\in T$ are the images of the rows $c_i$ under some linear map $V\to G$ vanishing on $U$. This is necessary, not sufficient, for (3). Denote their number for this profile and $x$ by $N_x$.

For any fixed earlier choice of $D_y$, at most the fraction $M^{-(k-t)}$ of the choices of free rows of $D_x$ cause a collision with $y$ for this profile. Indeed, the equations outside $T$ say precisely that $D_x-D_y$ kills $U$. All equations together prescribe the map on a space of dimension $k$ containing $E$. On $E$ it was already fixed. This reasoning counts **one** forbidden set for all words having the profile, not one per possible list of rows outside $T$. Consequently a greedy choice in any order works if for every $x$

$$
                \sum_{\rm profiles} N_x M^{-(k-t)}<1.                \tag{4}
$$

## 4. Centred counting with injections

In each coordinate choose an $F$-subspace $W_i\subseteq G$ of the same order $N\ge n$, and take the $L_i$ independently uniform among injections into $W_i$. The following estimate is uniform in the subspaces. Put $j=4d$ and assume $N\ge2d(j+1)^2$.

Fix $x$ and a profile and condition on all $L_i(x_i)$. For each eligible $y$ (before testing candidacy) define $p_y$ by using **independent uniform** labels in $W_i$ for its changed symbols, permitting a hit on the conditioned label. Write $\mu=\sum_y p_y$. Then

$$
 \mu\le n^{m-t} N^{k'-m},\qquad
 \mathbb E (N_x-\mu)^j
 \le 2^{j+1}(j+1)^{3jm} N^{j(k-t)-j/2}.                             \tag{5}
$$

In fact $p_y$ is independent of the conditioned labels, by translation within each subspace. There are at most $n^{m-t}$ choices for $y$ since specifying all but $t$ symbols determines a word. A basis from among the $m$ rows modulo $U$ has at most $N^{k'}$ possible images; these determine all the images. This proves the first bound.

For the second bound expand the moment in ordered $j$-tuples of eligible words, allowing repetitions. The summand is the expectation of a product of centred indicators $I_y-p_y$. In each coordinate partition the $j$ slots according to equality of input symbols. There are at most $(j+1)^{jm}$ resulting patterns. The fixed symbol of $x$ can be added as a separate vertex labelled 0.

For each fixed pattern start with independent labels for distinct symbols, and impose distinctness from one another and from the fixed label. Its probability is at least $1/2$ by the union bound, so its normalizing denominator costs at most 2. Expand distinctness in each coordinate as

$$
        \sum_\pi \prod_{B_0\in\pi}(-1)^{|B_0|-1}(|B_0|-1)!
          \ \mathbf 1_{\text{labels equal inside every block of }\pi},
$$

where the partition is on the distinct input symbols including 0. This identity follows by grouping permutations according to cycles and summing signs within equality classes. The sum of absolute coefficients in all coordinates is at most $((j+1)!)^m$.

For one term draw a graph on the slots and 0, joining slots with a shared symbol or with an imposed label equality in any coordinate, also including imposed ties to 0. An isolated slot makes the term vanish by centring. Otherwise order the slots by exploring the component of 0 first, then each remaining component from one initial slot. At most $j/2$ slots are initial. Every other slot has an edge backwards.

Here are the bounds for summing over words and exposing their labels in this order. They hold for every history, so one can apply them backwards to bound the nested sums. Take absolute values after discarding vanishing terms, using $|I_y-p_y|\le I_y+p_y$. Test imposed equalities as their labels are revealed; dropping some tests only enlarges this bound.

* An initial slot costs at most $2n^{m-t}N^{k'-m}\le2N^{k-t}$.
* If a slot reuses an input symbol in some changed coordinate, let $b$ be the number of fresh symbols. For $b\ge t$ there are at most $n^{b-t}$ choices of the word, and the fresh labels satisfy candidacy with probability at most $N^{k'-1-b}$. Indeed the reused row is nonzero modulo $U$, so it can be included in a basis with its image already fixed. The centring term $p_y\le N^{k'-m}$ is no larger than this bound. For $b<t$ there is at most one choice and the cost is at most 2. In either case the slot costs at most $2N^{k-t-1}$.
* If all input symbols are fresh but a label is tied backwards, one prescribed image is fixed. There are at most $N^{k'-1}$ assignments compatible with it and with candidacy. The centring term also incurs probability $1/N$ for the tie. The same bound $2N^{k-t-1}$ follows.

A backward tie here can equally well be to 0. Multiplying, summing over patterns and partitions, and using $((j+1)!)^m\le(j+1)^{2jm}$ proves (5).

This estimate admits deterministic use. For the retained profiles form the potential

$$
      \sum_{x,\ {\rm profiles}}
              \left(\frac{N_x-\mu}{N^{k-t-1/8}}\right)^j .           \tag{6}
$$

For exact comparisons factor out the common factor $N^{j/8}$ and compare rationals. If the expectation is less than 1, assign the injections symbol by symbol without increasing conditional expectation. Each comparison can be done exactly in polynomial time for fixed $d$: expand the moment, enumerate at most $j$ words besides $x$ and enumerate just the as yet unspecified labels in those words and $x$ with their uniform without-replacement probabilities. Computing $p_y$ uses only a constant number of label variables as well. Here $M=O_d(n)$. The resulting inequalities are strict in (6) at every summand.

## 5. Uniform choices, including short alphabets

Use the original $s=t(t+2)$ and $d\le f<2d$. Take

$$
        c_0=1000s^2,\qquad N=f^h,\quad h=c_0+\lceil\log_f n\rceil,
        \qquad M=f^{h+c_0}.
$$

We can choose the subspaces $W_i$ so that every subspace of $G$ of dimension at most $s$ meets at most $m_0=\lfloor h/(100s)\rfloor$ of them nontrivially. For a random $h$-space and a fixed subspace of dimension at most $s$ the probability of a nontrivial intersection is at most $(f^s-1)(N-1)/(M-1)\le f^{s-c_0}$, by counting nonzero vectors. There are at most $f^{s(h+c_0)}$ test subspaces by listing $s$ generators. For independent choices a union bound is at most

$$
        f^{2sh-(m_0+1)(c_0-s-1)}<1
$$

if $m_0<d$; otherwise the assertion is automatic. One can deterministically minimize conditional expectation of the number of failures: list the test subspaces by generators and the $W_i$ as kernels of full rank $c_0$-by-$(h+c_0)$ matrices. Each kernel occurs equally often. Even exhaustive search over the latter matrices for all $d$ positions is polynomial in $n$ for fixed $d$.

In any candidate the changed differences lie in one image space of dimension at most $s$ and are nonzero, so $m\le m_0$. Thus the number of retained profiles is at most

$$
 f^{s^2}\sum_{m\le m_0}f^{(s+1)m}
       \le f^{s^2+1+(s+1)m_0}\le N^{0.02}.                         \tag{7}
$$

Here the first factor lists subspaces $U$. Since $j+1\le f^4$, we have
$2(j+1)^{3m}N^{-3/8}\le N^{-0.32}$ by $s\ge3$ and $h\ge1000s^2$. By (5)–(7) the expectation of (6) is at most $2n^d N^{0.02-0.32j}<1$.

For the injections thus chosen, replace $M$ in (4) by the smaller $N$ for an upper bound. The total error from (6) is at most $N^{0.02-1/8}$. The centre terms contribute at most

$$
     f^{s^2}\sum_{m\ge t+1}f^{(s+1)m}(n/N)^{m-t}
           \le 2 f^{s^2+(s+1)(t+1)-c_0}.
$$

Their sum with the error is less than 1. Greedy search over the free rows now gives (4) and hence (1). Finally $Q=f^s M\le f^{2000s^2+s+1} n$, as claimed.

## 6. A smaller factor for large alphabets

Fix $d,t$. Set $N=M$ equal to the least power of $f$ at least $16d^{t+1}f^s n$ and take $W_i=G$. Keep **all** profiles. Their number is bounded in terms of $d,t$ alone. Thus (5) makes the expectation of (6) tend to zero, and the total error in (4) is $o(1)$. For any profile with $U\ne0$, the centre contributes at most $N^{-1}(n/N)^{m-t}$, by (5). For $U=0$, all rows outside $T$ vanish and the equation $Ac=-J$ leaves precisely $m-t$ free rows in $T$. Thus the remaining contribution is at most

$$
       \sum_{\ell\ge1}\binom d{t+\ell}(f^s n/N)^\ell
       \le d^t\sum_{\ell\ge1}(d f^s n/N)^\ell\le 1/15.
$$

This proves (4) for sufficiently large $n$. The field rounding gives $Q\le16d^{t+1}f^{2s+1}n$. With the binary template of §2, $f^s\le4(d+1)$, giving $512d^2(d+1)^2 n$.

In particular all the original prescribed entries can be installed simultaneously, but the construction also keeps the option of removing any of them later, without affecting any other prescribed entry. This is stronger control of the trace on the original box than simply finding a code containing $C$.

## References

* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900#page=4), Definition 1.6 and Theorem 1.7, pp. 4–5.
* [P] V. N. Potapov, [Embedding in MDS codes and Latin cubes](https://arxiv.org/pdf/2109.14962), Theorems 1 and 3, Propositions 4 and 5.
