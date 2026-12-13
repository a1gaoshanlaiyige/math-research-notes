# Finite certificates for essential triangles on a surface

## Pumping marked lifts, and twenty rows for the Klein bottle

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 给定一张闭曲面，问至少要多少个顶点，才能让几种非零伦三角圈同时各达到指定数目。答案由有限表决定，表的大小与指定数目无关。关键是给三角圈作标记并往回追：每次有效增加都能沿生成史往前挪。只要一种颜色能保留两份，就能以每顶点一份的速度继续复制。环面上的本质三角圈最多 $`\max(21,n+11)`$ 个，克莱因瓶上最多 $`n+12`$ 个。克莱因瓶若同时要求单侧、双侧不分离和分离三类，只需二十行。文末附可独立复算的面表和程序。

## 1. The problem

Take a finite simplicial triangulation of a closed connected surface of positive Euler genus. An **essential triangle** is a simple three-cycle not null-homotopic in the surface. Faces are not counted. Use unoriented circuits and count each once. We may distinguish any fixed finite number of types of essential triangles invariant under homeomorphisms of pairs. For example the types may distinguish the homeomorphism types of the cut surface, or just one-sided, two-sided nonseparating, and separating. Use a partition; an extra ignored type with demand zero is harmless.

Write $`N_{\ge}(q)`$ for the minimum number of vertices required to attain at least $`q_j`$ triangles of each type $`j`$, with infinity allowed, and $`(x)_+=\max(0,x)`$. The attainable orders are all integers at or above this minimum if it is finite, since inserting a vertex in a face changes none of the counts.

**Theorem 1.** For every surface and type system as above there is a finite list of triples $`(i,b,R)`$, consisting of a positive integer, a vector of nonnegative integers and a subset of the types, such that

```math
 N_{\ge}(q)=\min_{(i,b,R):\ q_j\le b_j\ (j\notin R)}
                    \left(i+\sum_{j\in R}(q_j-b_j)_+\right).       \tag{1}
```

The list is effective given the rule classifying a triangle. From each irreducible triangulation one need use at most one split per type and only at a corner of an essential triangle. The types to split can be processed in a prescribed order.

There is also a version distinguishing each individual ancestral triangle. It gives the following scalar optimization. Fix a base triangulation $`I`$, not necessarily irreducible. Over all sequences of $`L`$ vertex splits, count each eventual essential triangle with a nonnegative weight $`w_t`$ attached to its ancestor $`t`$ in $`I`$. For a corner $`v`$ of $`t=vpq`$, let $`C_v(t)`$ comprise essential triangles $`vxy`$ for which $`p,x,q,y`$ alternate around the link of $`v`$; either cyclic sense is allowed and all four neighbours must be distinct.

**Theorem 2.** The maximum total weight is

```math
 \sum_{t}w_t+\max\left(\{0\}\cup
          \left\{Lw_t-\sum_{s\in C_v(t)}w_s:\ v\in t\right\}\right). \tag{2}
```

In particular the function is given by one corner or no corner, without a recursion in $`L`$.

We use the classical generation by vertex splits, but not an extremal assumption that one can preserve all old triangles at each split. This distinction matters even for the seven-vertex torus. For the different problem of counting all cliques in graphs on a surface compare [Dujmović et al.](https://users.monash.edu.au/~davidwo/papers/Dujmovic-etal-EuJC.pdf). For an enumerative treatment of one-sided triangles on the projective plane see [The projective triangle polynomial](the-projective-triangle-polynomial.md). Neither result is used below.

## 2. Splits and the interchange rule

An edge is contractible if its simplicial contraction gives a triangulation of the same surface. Equivalently its endpoints have only the two common neighbours arising from its two incident faces; the tetrahedral sphere exception does not arise here. See [Sulanke, p. 1](https://arxiv.org/pdf/math/0407008#page=1). A contraction removes one vertex, three edges and two faces. An irreducible triangulation is one with no such edge. By [Joret and Wood, Theorem 1](https://arxiv.org/pdf/0907.1421#page=2), at Euler genus $`g\ge1`$ each irreducible triangulation has at most $`13g-4`$ vertices. Thus one can enumerate them by checking finitely many face sets; each triangulation arises from one by reversing a contraction sequence.

The inverse, a split of $`w`$ between two distinct neighbours $`p,q`$, assigns the two closed link arcs between them to two new copies of $`w`$. Join the copies by the **split edge** and add its two faces at $`p,q`$. The copies have only $`p,q`$ in common among their neighbours. Adjacent anchors $`p,q`$ are allowed. This operation replaces a triangulated disc by another with the same rim. Under the reverse contraction an essential triangle cannot use the split edge; it projects to a triangle of the same topological type. In fact the arc through a copy in the replaced disc is taken to the corresponding arc through $`w`$, with the same ends on the rim. Such arcs are isotopic rel rim. A triangle missing both copies is unchanged.

Consequently, for a given old essential triangle the possible lifts number zero, one or two. It is lost precisely in the alternating case of §1, and doubles precisely when it is $`wpq`$. In particular a split increases the full count by at most one. Every triangle can be traced back along the whole sequence, giving its **colour**, an individual original triangle. There is no assertion that the colour is intrinsic to the final triangulation.

**Interchange lemma.** Suppose a split with edge $`e`$ is immediately followed by a split with edge $`f`$ doubling an essential triangle $`t`$. The second operation can be moved first, now doubling the projection of $`t`$ at the projected corner. The two contractions commute as quotient maps to the initial triangulation.

**Proof.** Write the triangulations in order $`T_0,T_1,T_2`$. No edge of $`t`$ is $`e`$, since the latter lies on no nonfacial triangle. Thus $`e`$ has a unique edge lift $`e'`$ after the second split. Indeed if the second centre is an endpoint of $`e`$, its other endpoint is not an anchor. The other copy of the centre is then not a common neighbour of the lifted endpoints. If neither endpoint is split, a common neighbour can double only if the endpoints are the two anchors, again impossible. Hence $`e'`$ has at most two common neighbours and is contractible.

After contracting $`e'`$, the image $`f'`$ of $`f`$ still has distinct endpoints. Identifying those endpoints gives $`T_0`$, since the two vertex identifications generate the same equivalence relation in either order and the simplicial quotient just takes images of faces and their subsets. This last contraction drops three edges, so $`f'`$ has exactly two common neighbours and is contractible. Its incident faces project from the two at $`f`$, since the three vertices of $`t`$ remain distinct on projection to $`T_0`$. This gives the stated corner. The terminal triangulation is unchanged, with the same composite map on all vertices. $`\square`$

## 3. Sorting and pumping

Mark any subset of the final essential triangles. At every earlier stage mark precisely their images, not counting duplicates. At each split the marked count increases by zero or one. Call the latter step **productive**. Then the split doubles one marked triangle, both copies are marked, and every other marked triangle has one marked lift. At a nonproductive step even a double lift of an essential triangle has at most one marked copy.

A productive step may be moved over the preceding step by the interchange lemma. In the new first step both lifts of the projected triangle are still marked: in the terminal map of this two-step segment, the two marked lifts through the copies created at $`f`$ stay distinct after contracting $`e'`$, since they differ by the endpoints of $`f`$, which do not merge. Markings outside the middle stage do not change. Thus productivity moves first and the new second step has the productivity of the old first step. If both are productive, the colours of the increments are interchanged: the new first colour is given by the projected triangle, and net marked increments per colour are fixed. This reasoning also covers equal colours.

We can therefore sort all productive steps to the front and arrange them there in any desired colour order. In particular, we can discard the subsequent steps if only the marked lower bounds are to be met. All retained marked triangles then have their prescribed original colours, regardless of unmarked triangles which might remain.

At the end of a productive sequence, the last split, with copies $`u,v`$ and anchors $`p,q`$, can be continued by splitting $`u`$ between $`p,q`$. Their short link arc at $`u`$ has just $`v`$ in its interior. A triangle lost by alternation would therefore use the edge $`uv`$, which is impossible for an essential triangle. We gain another copy of the same colour with no losses. By sorting, any colour already doubled can be moved last and pumped in this way, repeatedly, preserving all marked counts of the other colours.

Here is the individual-colour test. For requested lower bounds $`r_t`$ on the descendants of the triangles of $`I`$, write

```math
 A=\{t:r_t>0\},\quad R'=\{t:r_t>1\},\qquad
 B=\sum_t(r_t-1)_+ .                                              \tag{3}
```

**Lemma 3.** Exactly $`L`$ splits suffice if and only if $`B\le L`$ and the following finite test succeeds. Start with $`A`$ marked. In any prescribed order double each member of $`R'`$ once by a corner split, retaining all marked lifts of every member of $`A`$. The test is existential over the corners, with at most $`3^{|R'|}`$ branches.

**Proof.** Marking the requested numbers of triangles shows $`B\le L`$. Marking just one or two of each, as appropriate, and sorting gives the test, since until its one split each requested colour has a unique marked lift and has never been doubled in the sorted prefix. Conversely the test followed by pumping realizes all the required counts in $`B`$ splits. Pad by insertions in faces. $`\square`$

For (2), keeping the original weight by padding is possible. A corner split and continued pumping realize each positive improvement shown there. Conversely if a colour is repeated, pick a repeated colour $`t`$ of largest weight among repeated ones. Mark all terminal triangles and put a duplication of that colour first. At this first corner $`v`$ none of $`C_v(t)`$ can survive. All repetitions together contribute at most $`Lw_t`$, since projecting all marks back to $`I`$ subtracts at most $`L`$ from their number. With no repeated colour the bound is immediate. This proves Theorem 2.

## 4. From colours to types

For each irreducible $`I`$ on $`i`$ vertices, pick a subset $`R`$ of the types and process it in a fixed order. At a type in $`R`$, select a currently present triangle of that type and a corner to double it. Reject the path if a triangle previously doubled loses either of its two copies. Other triangles are allowed to disappear. Record $`b_j`$ as the number of *distinct original colours* of type $`j`$ still present at the end, and output the row $`(i,b,R)`$. Include the empty sequence.

To see that a row suffices at its cost in (1), mark one per surviving colour, and also the second copy of every doubled colour for which $`q_j>b_j`$. Sort, discard unproductive steps, then pump each retained double to provide $`q_j-b_j`$ extra copies of its colour. This costs exactly the displayed number of vertices. The sorting is why one need not pay even one split for a type in $`R`$ below its threshold.

Conversely, take any feasible triangulation and a history from an irreducible $`I`$. Mark all its essential triangles. Write $`c_j`$ for the number of surviving colours of type $`j`$. For each type where $`q_j>c_j`$, choose one repeated surviving colour. Now mark only one per surviving colour and one further lift of each chosen colour. Sorting and discarding the suffix gives one of the paths in the algorithm, with $`R`$ exactly these types and $`b_j\ge c_j`$. The original history had at least $`\sum_j(q_j-c_j)_+`$ steps by counting the marked increments with all triangles marked. Hence this certificate costs no more. This proves (1).

In particular the total extremum on a fixed surface, as soon as some triangle can be pumped and $`n`$ is sufficiently large, is $`n`$ plus a constant. Formula (2) computes this constant by inspection of single corners, even if types are not distinguished. More generally a nonnegative type weight gives the maximum of finitely many affine functions of $`n`$, each restricted to the orders at or above the order of its base.

## 5. Three small surfaces

Use indices 0 for one-sided, 1 for two-sided nonseparating, 2 for essential separating. The order is $`n`$, not the number of faces. Here are the rows for (1). Write strings of digits for sets of indices and a dash for the empty set. Pairwise dominated rows were discarded; there is no claim of global irredundancy of the table.

| Surface | $`i`$ | $`b`$ | $`R`$ |
|:--|--:|:--|:--|
| Projective plane |6|8,0,0|0|
| |6|10,0,0|–|
| Torus |7|0,18,0|1|
| |7|0,21,0|–|
| Klein bottle |8|10,7,0|01|
| |8|11,6,0|01|
| |8|11,8,0|1|
| |8|12,7,0|0|
| |8|12,8,0|–|
| |8|13,4,0|01|
| |8|13,5,0|0|
| |8|13,6,0|–|
| |8|14,2,0|01|
| |8|14,4,0|0|
| |8|14,4,0|1|
| |8|15,3,0|0|
| |8|16,2,0|0|
| |8|16,4,0|–|
| |9|11,8,0|0|
| |9|15,3,0|1|
| |9|15,5,0|–|
| |9|17,3,0|–|
| |9|18,0,1|02|
| |9|20,0,1|2|

For all feasible orders the maximum number of essential triangles is respectively

```math
 \max(10,n+2),\qquad \max(21,n+11),\qquad n+12.                    \tag{4}
```

Indeed at a given order each row gives $`\sum b_j`$ with a further $`n-i`$ available exactly when $`R\ne\varnothing`$. On the Klein bottle the one-sided maximum alone is 16 at eight vertices, then $`\max(20,n+9)`$; the separate maxima of the other two types are $`n`$ and $`n-8`$. A positive separating demand rules out a positive demand of type 1. For example the minimum order for at least $`a`$ one-sided and $`d>0`$ separating triangles is

```math
 8+d+\begin{cases}0&a\le20,\\a-18&a>20.\end{cases}
```

One cannot simply add the deficits relative to the separate maxima.

**Certificate and provenance.** The only classification input is the *number* of irreducible triangulations on each surface: two, 21 and 29 respectively. See [Sulanke, Table 1 and p. 1](https://arxiv.org/pdf/math/0606690#page=3) and the correction for the Klein bottle in [Sulanke, Theorem 1](https://arxiv.org/pdf/math/0407008#page=2). The face lists below are witnesses generated independently; the search that found them need not be reproduced. Every three hexadecimal digits form a face, in increasing order, with a new triangulation at each line.

The verifier checks the links, Euler characteristic, orientation and edge criterion. Naming by transport from each ordered face gives a complete invariant: it is canonical after minimizing, and equality gives a relabelling. Thus the three counts imply exhaustion. For a candidate triangle, removing the three dual adjacencies tests separation. A side with $`v`$ vertices and $`f`$ faces has Euler characteristic $`v-(f+3)/2`$, hence is a disc just when $`2v-f=5`$. To test orientation choose a sense of rotation at each vertex; equality of the next opposite vertices at the ends of an edge records a reversal of local orientation. The parity on a circuit tests sidedness. In the split search, previously doubled types $`j`$ are tracked on their two specific copies by the label $`-j-1`$. No triangle from those types other than the chosen pair gets that label.

A row $`(i,b,R)`$ suffices to replace $`(k,c,S)`$ when

```math
 S\subseteq R,\qquad b_j\ge c_j\ (j\notin R),\qquad
 i+\sum_{j\in R}(c_j-b_j)_+\le k.
```

This follows from subadditivity of the positive part. The relation is transitive, with mutual domination only for equality.

## 6. Reproduction

Running the following as Python 3 without optimization prints, in order, the torus, projective and Klein rows above. The header lines (number of irreducibles, distinct certificates, survivors) are respectively (21, 37, 2), (2, 5, 2), (29, 315, 20).

```python
from itertools import combinations as C, permutations as P
from collections import Counter
def read(w):
    x = [int(i,16) for i in w]
    return set(zip(*[iter(x)]*3))
def canon(F):
    # Mark a directed face; name everything by transport across edges.
    def key(q):
        seen, lab = set(), dict(zip(q[0], range(3)))
        for a,b,c in q:
            t = frozenset((a,b,c))
            if t in seen: continue
            seen.add(t)
            for i,j,k in ((a,b,c),(b,c,a),(c,a,b)):
                h, = (x for u in F if i in u and j in u
                      and k not in u for x in u if x not in (i,j))
                lab.setdefault(h,len(lab))
                q.append((i,h,j))
        assert len(seen)==len(F)
        return sorted(tuple(sorted(map(lab.get,u))) for u in F)
    return tuple(min(key([z]) for t in F for z in P(t)))

def links(F):
    V = set().union(*F)
    assert V == set(range(len(V)))
    L = []
    for a in range(len(V)):
        G = [set(t)-{a} for t in F if a in t]
        H = set().union(*G)
        assert len(G)==len(H)>=3
        s = [min(H)]
        while len(s)<len(H):
            T = [next(iter(x-{s[-1]})) for x in G if s[-1] in x]
            assert len(T)==2
            s.append(next(v for v in T if v not in s))
        assert {s[-1],s[0]} in G
        L.append(s)
    return L

def base(F,L,orient,chi):
    n = len(L)
    assert 2*(n-chi)==len(F)
    assert all(tuple(sorted(t))==t for t in F)
    def turn(a,b):
        s = L[a]
        return s[(s.index(b)+1)%len(s)]
    E = {(a,b): turn(a,b)==turn(b,a) for a,b in C(range(n),2) if b in L[a]}
    assert all(len(set(L[a])&set(L[b]))>=3 for a,b in E)
    signs = {0:0}
    for _ in L:
        for (a,b),z in E.items():
            if a in signs: signs.setdefault(b,signs[a]^z)
            if b in signs: signs.setdefault(a,signs[b]^z)
    assert len(signs)==n and orient==all(signs[a]^signs[b]==z
                                          for (a,b),z in E.items())
    A = []
    for t in C(range(n),3):
        if t in F or not all(e in E for e in C(t,2)): continue
        G = set()
        def side(f):
            if f in G:return
            G.add(f)
            for a,b in C(f,2):
                if a not in t or b not in t:
                    for h in F:
                        if a in h and b in h: side(h)
        side(next(iter(F)))
        if len(G)<len(F):
            if any(2*len(set().union(*H))-len(H)==5 for H in (G,F-G)):continue
            j = 2
        else:j = 0 if sum(E[e] for e in C(t,2))%2 else 1
        A.append((j,t))
    return A

def children(F,L,A,r):
    n = len(L)
    for a in A:
        j,t = a
        if j!=r:continue
        for v in t:
            p,q = sorted(set(t)-{v},key=L[v].index)
            M = L[v][L[v].index(p):L[v].index(q)+1]
            def lift(x):
                if v not in x:
                    yield x;return
                D = set(x)-{v}
                if not D.intersection(M[1:-1]):yield x
                if D.issubset(M): yield tuple(sorted(D|{n}))
            G = {y for f in F for y in lift(f)} | {(v,p,n),(v,q,n)}
            B = [(-l-1 if x==t else l,y) for l,x in A for y in lift(x)]
            if sum(l<0 for l,x in B)==2+sum(l<0 for l,x in A):yield G,B

def certificates(i,F,A,R=()):
    b = Counter(l if l>=0 else -l-1 for l,x in A)
    yield i,tuple(b[t]-(t in R) for t in range(3)),R
    if not any(l>(R[-1] if R else -1) for l,x in A):return
    L = links(F)
    for r in range(R[-1]+1 if R else 0,3):
        for G,B in children(F,L,A,r):
            yield from certificates(i,G,B,R+(r,))
def better(x,y):
    i,b,R = x
    k,c,S = y
    return (set(S) <= set(R) and all(t in R or b[t]>=c[t] for t in range(3))
            and i+sum(max(0,c[t]-b[t]) for t in R)<=k)
def audit(raw,orient,chi,N):
    Fs = [read(w) for w in raw.split()]
    assert len({canon(F) for F in Fs})==len(Fs)==N
    Y = set()
    for F in Fs:
        L = links(F)
        A = base(F,L,orient,chi)
        Y.update(certificates(len(L),F,A))
    X = sorted(y for y in Y if not any(x!=y and better(x,y) for x in Y))
    print(N, len(Y), len(X))
    print(*X,sep='\n')
    return X
X0 = audit("""
012013025034046056124136145156235236246345
012013025034045124135146156247256267346357367457
012013025034047057124135146156247256267346357367
012013025035124136145157167234237256267346357456
012013025036056124137145157235237246267345346567
012013025034045124136146235236247268278348357378457468
012013025034045124136146247256267348356358457468578678
012013025034045124136146247256268278348356357378457468
012013025034045124136147167248256268347356357458578678
012013025034048058124136147167248256268347356357578678
012013025035124136145156234237257346358378457467568678
012013025035124136145156234237257346358378457468478568
012013025035124136145156234238257267268347358367457568
012013025035124136145156234238257278346358457467568678
012013025035124136145156234238257278346358457468478568
012013025035124136145156236237246257347348358457468568
012013025035124136145158168234238257278346358457468478
012013025035124136145158168236237246257347348358457468
012013025035124136145158168236237246257358378457467678
012013025036058068124137148178246257267345346357458678
012013025035124136145159167179236238247258267359378379457578
""",True,0,21)
X1 = audit("""
012013025034045124135145234235
012013025035124136145156234236256345
""",False,1,2)
X2 = audit("""
012013025034045124135145236237246257347356467567
012013025034045124136146234237256267356357457467
012013025034045124136146235236247267347357456567
012013025034045124136147167246257267347356357456
012013025035124136145156234237256267346357457467
012013025036056124135146156234237257345367457467
012013025034045124135145234238256267278357367368568578
012013025034045124135145246257268278346358367378567568
012013025034045124136146247258267268348357358367457468
012013025034045124136147167248256268347357358368458567
012013025034047057124136147167248256268348356358578678
012013025035124136145156234236257267348358457467468568
012013025035124136145156234236257267348358457478568678
012013025035124136145156234236257268278347358378457568
012013025035124136145156234237256268278348357368458578
012013025035124136145156234237257346358378458467478567
012013025035124136145156234238257267268345367378568578
012013025035124136145156237238246257268346347358457568
012013025035124136145156237238247256268345348367467468
012013025035124136145156237238247256268345348367478678
012013025035124136145156237238247258346348357458467567
012013025035124136145156237238247258357368458467468567
012013025035124136145157167234238257278346358456568678
012013025035124136147156157236238246258347348357456458
012013025035124136147156157236238248256345347378458578
012013025035124136145156234236256349357378389458478479579589
012013025035124136145156236237247256348349358379459478578579
01201302503512413614515623423625634935737838a39a45848957958a59a789
01201302503512413614515623423625634935737945847847a49a57a58959a789
""",False,0,29)
```
