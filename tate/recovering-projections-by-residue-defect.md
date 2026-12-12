# Recovering a projection from cuts, one residue defect at a time
## Nonfree charts and an adaptive bound over a prime power

*Research manuscript. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 在模素数幂的切秩里，目标和补集各占多少通常看不出来。这里对每一个有 $r$ 个标号的目标单独计费：把它的行先在剩余域上看，若只掉 $k$ 维，则用 $g^{O(k+1)}$ 次切就能算出该目标在原模数上的精确投影阶。无需预先给出一张基，甚至不必先告诉算法 $k$。证明的要点是允许图表里的行只生成一个非自由子模，而换行时两侧的子模都只会扩大。指数仍依赖 $k$，因此不是全部投影的统一多项式算法。

### 1. Input and statement

Let $O=\mathbf Z/\ell^e$ with $\ell$ prime and $e\ge1$. There are $g$ labels $E$, with unknown rows $a_i$ jointly generating $V=O^r$. For $S\subseteq E$ write
$$
 P_S=\sum_{i\in S}Oa_i,\qquad v(S)=\log_\ell|V/P_S|,\qquad
 F(S)=v(S)+v(E\setminus S).
$$
We are given $r,e$ and the oracle $F$. Write $m(S)$ for the rank of these rows **in** $V/\ell V$ and set
$$
    k(S)=\min(r,|S|)-m(S).
$$
Assume throughout
$$
  1\le r<g/2,\qquad 2m(D)>|D|-(g-2r)
                  \quad(D\subsetneq E).                           \tag{1}
$$
In particular $m(D)\ge r|D|/g$ suffices, as holds for transitive row matroids by averaging a basis.

**Theorem.** The following bounds count adaptive queries to $F$ on arbitrary subsets of the original labels.

1. For an $r$-element target $S$, we can find $v(S)$ with $g^{O(k(S)+1)}$ queries. No starting basis, rank oracle or defect bound is required.
2. Given one basis of rows, the same bound holds for a target $S$ of **any** size. In either assertion the bound may also be applied to the complement if it satisfies the input requirements, since $F(S)$ is available.
3. The exponent is uniform in $e$. Except for oracle calls we need at most $g^{O(k(S)+1)}$ elementary list operations and arithmetic operations on integers of $O(\log(eg+1))$ bits.

For the image code of the row matrix the projection order is $\ell^{er-v(S)}$ by Smith reduction. By [the strict half-rank exchange lemma, §2](the-strict-half-rank-exchange-lemma.md), the ordinary cut rank gives $F(S)$ after subtracting its prime valuation from $er$, even if $\ell^e$ is one exact prime power in a larger modulus. The result is local at this prime; it does not charge just once for all the primes of a large modulus.

We use [Computing ranks from a connectivity oracle](computing-ranks-from-connectivity.md) [B]. By its Theorem 2, with any starting basis we can compute $m$ at any set in polynomially many queries. Here a basis of rows means an $O$-basis of $V$; equivalently its reductions form a basis modulo $\ell$. We first prove assertion 2, treating this rank subroutine as available. At the end we remove the initialization for an $r$-element target.

### 2. Reducing to square requests

We induct on the permitted defect $k$. At defect zero, $v(S)=e(r-\min(r,|S|))$. For fixed $k>0$ we first solve $r$-element requests using answers at lower defect, and then requests of all sizes at defect at most $k$ using only polynomially many such square requests. We give the latter reductions now.

Every span $P$ in $V$ needs at most $r$ generators, since in Smith coordinates it is a product of at most $r$ nonzero cyclic ideals. In a given generating list, a basis of $P/\ell P$ lifts to a generating sublist: iterate $P=U+\ell P$ for its span $U$. Write $s(P)=\dim_{\mathbf F_\ell}P/\ell P$. Equivalently $s(P)$ is the dimension of $P[\ell]$ in $V[\ell]$, so this number cannot decrease on enlargement.

* If $|S|>r$, begin with an $r$-subset $B$ of residue rank $m(S)$, found greedily with padding. For each remaining label $x$ replace $B$ by an $r$-subset of $B+x$ of that same residue rank minimizing $v$. The minimum is achieved at the entire span $P_{B+x}$, by the generating-sublist observation; any minimizer has that span by equality of lengths. Hence the final span is $P_S$. All calls have defect $k(S)$.
* If $|S|<r$, complete it by $r-|S|$ auxiliary labels $J$ such that $m(S\cup J)=m(S)+|J|$, again greedily. Visit the auxiliary positions once each. On visiting $j$ put $D=S\cup(J-j)$ and replace $j$ by a label $z\notin D$ of residue rank gain one at $D$ minimizing $v(D+z)$. A gain of **length** $e$ is possible: $|D|=r-1$ implies $P_D[\ell]\ne V[\ell]$, so some $\ell^{e-1}a_z$ lies outside $P_D$. This also implies residue rank gain one. Thus every chosen $z$ adds its full length over all the remaining rows. Previously secured auxiliary positions keep that property: if $i$ is one, then adjoining $i,z$ to $D-i$ adds $2e$ in that order and therefore also in reverse. At the end $v(S)=v(S\cup J)+e|J|$. Again all square requests have defect $k(S)$.

We used the convention $D+z=D\cup\{z\}$, $D-z=D\setminus\{z\}$. The two procedures need $O(g^2)$ square requests and polynomially many calls to $m$.

### 3. A chart one layer lower

Let $S$ have size $r$ and defect $k>0$. Pick $i$ outside the residue span of $S$. Among $x\in S$ with $m(S-x)=m(S)$ minimize $v(S-x+i)$ using the lower layer. Then
$$
     B=S-x+i,\qquad P_B=P_{S+i},\qquad a_x\in P_B .                \tag{2}
$$
Indeed $S+i$ has $r+1$ labels and $i$ cannot be omitted from a generating list; some other label can. Such a deletion necessarily preserves $m(S)$ on $S$. Equality in the minimum implies equality of the spans. In particular $k(B)=k-1$.

If $s(P_B)<r$, detectable by whether $v(B-j)=v(B)$ for any $j\in B$, then $s(P_S)<r$ too. Some $z\in S$ is redundant in $S$, and
$$
         v(S)=\min_{z:\,m(S-z)=m(S)} v(S-z).
$$
All these calls, and those on $B-j$, have defect at most $k-1$. Henceforth $s(P_B)=r$.

Our moving chart consists of $B$ with $r$ labels and $T=E\setminus B$. Its two spans $P=P_B$ and $Q=P_T$ will only increase by inclusion, so $s(P)=r$, $k(B)\le k-1$ and $a_x\in P$ persist. We carry the same labels $i\in B,\ x\in T$ as long as the answer is unresolved. At every such chart the following data are accessible:
$$
 \begin{aligned}
  &v(B),\quad v(B-j)\ (j\in B),\quad v(B+Z)\ (Z\subseteq T),\\
  &v(T+j)=F(B-j)-v(B-j),\qquad v(J)=F(J)-v(B+(T\setminus J))
                                      \quad(J\subseteq T).
 \end{aligned}                                                     \tag{3}
$$
Each entry requires at most one lower-layer call, not a table of all subsets. Indeed $m(B-j)\ge m(B)-1$ and $m(B+Z)\ge m(B)$.

### 4. A two-row probe in a nonfree chart

The sought number at a chart is
$$
                  a=v(B-i+x)-v(B).
$$
In (2) its addition to $v(B)$ gives $v(S)$. Call $y\in T$ loose if $P_{T-y}=Q$, detectable by (3). For any loose $y$ and $j\in B$ we can read
$$
    d_j(y)=v(B-j+y)-v(B+y)
          =F(B-j+y)-v(T+j)-v(B+y).                                \tag{4}
$$
In particular if $x$ is loose then $a=d_i(x)$ and we stop. Otherwise, for a loose $y$ put
$$
 \begin{aligned}
  d&=d_i(y), &\beta&=v(T-x)-v(T),\\
  D&=F(B-i+x)-v(T+i)-v(B),&
  G&=F(B-i+x+y)-v(T+i)-v(B+y).
 \end{aligned}
$$
For $b=v(T-x-y+i)-v(T+i)$ we have
$$
                 D=a+\min(\beta,b),\qquad G=\min(a,d)+b.            \tag{5}
$$
The second-side identity is the cyclic-quotient calculation of [B, §2]: $Q/P_{T-x-y}$ is generated by $x$ because $y$ is loose. The subgroup generated by $y$ has index $\ell^\beta$, which becomes $\ell^{\min(\beta,b)}$ on taking the quotient of length $b$ induced by adjoining $i$. For the first side, work in $P_{B+y}/P_{B-i+y}$, cyclic generated by $i$ and of length $d$. It is a quotient of $P_B/P_{B-i}$; adjoining the class of $x\in P_B$ therefore leaves length $\min(a,d)$. Neither argument assumes $P$ free or $a_y\in P$.

As in [B], put $K=D-\min(\beta,G-d)$. If $a\ge d$ then $K=a$. If $a\le d$ then $a\le K\le d$ by monotonicity and the $1$-Lipschitz property of truncation. Thus $K>d$ or $d=0$ resolves the value, and otherwise we know $a\le d$.

Suppose now that $d_j(y)=0$. Replace $B$ by $B'=B-j+y$, sending $j$ to $T$. Then $P_{B'}=P_{B+y}$ and $P_{T'}=P_{T+j}$ by (4) and looseness. Both spans are preserved or enlarged. When the pair is unresolved $j\ne i$. Writing $a'=v(B'-i+x)-v(B')$, we have
$$
                              a=\min(a',d).                          \tag{6}
$$
Indeed $P_{B'}/P_{B'-i}$ is cyclic generated by $i$ and maps onto $P_{B+y}/P_{B-i+y}$; the quotient by the class of $x$ in the latter has length both $\min(a',d)$ and $\min(a,d)$. This proves (6) even at a step **increasing** the first span. It suffices to retain a scalar truncation for the same pair; no list of alternative answers is generated.

### 5. Two possible exits

Here are the changes to the moving-basis search of [B, §3]. At the start of a search choose $C\subseteq T$ minimal generating $Q$ by successive deletion using (3). Its size is $s(Q)\le r$. The slots $B,C$ give bases of $P/\ell P,Q/\ell Q$, respectively. Free labels $U=E\setminus(B\cup C)$ are loose; $U\ne\varnothing$.

In the initial state draw arrows from every label $z$ outside a slot to every member of that slot which it can replace as a basis in the corresponding vector space. This is done **only if** $a_z$ belongs to the corresponding span $P$ or $Q$. Search from $U$ for the first reachable label outside either span.

If no exit is reached, the reached labels $D$ belong to both spans. Their classes in $P/\ell P$ lie in the span of $B\cap D$ by the arrows; likewise for $C\cap D$ in $Q/\ell Q$. Mapping to $V/\ell V$, without assuming either map injective, gives
$$
      2m(D)\le|B\cap D|+|C\cap D|=|D|-(g-r-s(Q)).
$$
Thus (1) gives $D=E$, and both spans equal $V$. In that case just use a shortest path to the label $i$.

An arrow is realized on a shortest path by putting the current free label into the indicated slot, freeing the next label. A replacement in $C$ changes neither $B$ nor $T$. A replacement in $B$ uses (4) with value zero. At all steps before any exit both spans stay fixed: in particular $C$ is retained on the opposite side of a replacement in $B$, and the released label still belongs to $Q$. To verify a later arrow into either slot, note that earlier incoming rows to that slot had zero coefficient at this later target in the original slot basis; otherwise the path shortens. Thus those replacements preserve the original hyperplane omitting this target. This proves the validity of the whole path by induction.

Breadth-first search needs only data in (3)–(4). For each reached label take the state at the end of its shortest path so far, where it is free. Incoming tests into $B$ use (4), into $C$ use $v(C-j+z)=v(T)$. Against any undiscovered target these are the initial arrow tests by the same hyperplane argument, since all earlier sources on the path have already had their shorter layers processed. Membership in $P$ or $Q$ is decided by (3) or is automatic for the slot containing the label. Test for exits when discovering labels, before using one as a source. The two kinds of exit are as follows.

* A label outside $Q$ is released from $B$, so the last exchange already strictly enlarges $Q$ while preserving $P$.
* A label $y$ outside $P$ is free initially or released from $C$. It is now loose. Since $B+y$ has $r+1$ labels and $y$ is indispensable there, some $j\in B$ satisfies $d_j(y)=0$. Execute this extra exchange. It strictly enlarges $P$ and cannot shrink $Q$.

At either exit start again. There are at most $2g$ strict enlargements: at least one more label enters one of the spans each time and none is lost. If a value has not been resolved sooner, the final path to $i$ resolves it by $d_i(y)=0$ on the releasing step. At any point $x$ becoming loose resolves it immediately. Apply (6) backwards. This completes the square request.

Each search takes polynomially many lower-layer calls: $O(g)$ for selecting $C$, $O(g^2)$ comparisons in exploring the two-slot graph, and $O(g)$ steps in the retained path with a bounded number of probes per step. Only that retained path needs to propagate the requested pair. Including §2 and the rank subroutine, each defect layer thus multiplies the preceding cost by at most a fixed polynomial in $g$, independent of the ring. This proves assertion 2.

### 6. Starting without a basis

At an $r$-element target $S$ there is a basis obtainable by $k(S)$ row replacements: retain a residue basis of its rows and extend. Try the $r$-sets in successive shells of distance $j=|B\setminus S|$ beginning at $j=0$. A proposed basis $B$ can be used for the polynomial-length search of [B, §3], **as if** it were known to be a basis. Stop this trial at the stated polynomial bound or on any inconsistent operation. Accept only upon finding an $r$-set $B_*$ with
$$
                             F(B_*)=0.
$$
This is a certificate with no hypothesis on the trial: both spans are full and $B_*$ is a basis. When the proposed $B$ really is a basis, [B, §3] reaches such a state by enlarging the opposite span, using (1). In particular the trial can run with a fixed cutoff of $g+1$ searches, each on at most $g$ labels with simple paths of length at most $g$. An invalid trial is never allowed to initiate further unsupervised recursion.

The number of trials is at most $\sum_{j\le k(S)}\binom rj\binom{g-r}j$. Use the certified basis for assertion 2. All tests are comparisons, additions, subtractions and minima on lengths or bounded sums of lengths, together with polynomial-size list operations at each call. The recursion descends by one defect at a time. This proves assertions 1 and 3.

In particular the result handles any bounded number of residue defects at a cost polynomial in $g$ even when the Smith exponents at those positions are unbounded. It recovers the length, not a complete Smith list. Neither a uniform polynomial bound as the defect grows nor a polynomial initialization from an arbitrary target of unknown large defect is asserted. $\square$
