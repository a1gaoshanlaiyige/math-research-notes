# The exact nilpotency-class threshold for the Ingleton inequality
## Two quadratic maps, a cyclic identity and one large fiber

*Research draft. Proposed proof, not externally reviewed or formally verified. No priority claim.*

> **导读**　有限幂零群里，违反 Ingleton 不等式的最小可能幂零类恰为四。四类例子来自配套稿的增广理想构造。本文的主结果是下界：**所有**类至多三的有限群都满足不等式，包括任意指数的二群、三群。
>
> 难处在于不能用半个交换子定义加法，这对二群尤其明显。我们直接记录五个交集里的群元。先在交换化里解两个线性方程，原群里的两个余项虽都是二次的，但按另外两条边检验后，二次部分相同，而且满足一个循环恒等式。每次只取中心的一个字符，用两次同样大小的指数消去一层。最后不用让余项都等于零，只须它们各自固定，并且有一个交换子消失。这个差别让余量与次数完全配平。

### 1. Statement

For subgroups $`H_1=A,H_2=B,H_3=C,H_4=D`$ of a finite group $`G`$, write $`H_{ij}`$ and $`H_{ijk}`$ for intersections. Set
$$
 R=H_{12},\qquad X=H_{13},\qquad Y=H_{14},\qquad
 S=H_{23},\qquad T=H_{24}.
$$
The group form of the Ingleton inequality is
$$
 |R|\,|X|\,|Y|\,|S|\,|T|
       \le |A|\,|B|\,|H_{34}|\,|H_{123}|\,|H_{124}|.                 \tag{1}
$$
Call the quotient of the left by the right side the ratio.

**Theorem.** Every finite group of nilpotency class at most three satisfies (1) for every four subgroups. The bound is sharp: there is a group of class four and order $`2^{21}`$ with ratio two.

There is no restriction on the order, the exponent or the center in the first assertion. The second asserts a least **class**, not a least order. The class-four example is the specialization at two of [*Finite p-groups violating the Ingleton inequality*, §5](finite-p-groups-violating-the-ingleton-inequality.md). We give a direct verification in §7. The proof of the lower bound in §§2–6 is independent of that construction.

For background, [Paajanen, Corollary 2.13](https://arxiv.org/pdf/1308.2069#page=8) covers finite $`p`$-groups of class strictly less than $`p`$. [Craven, §5 of the preprint](https://arxiv.org/pdf/2505.22565#page=12) asks about nilpotent offenders. Our argument works at the small primes directly. It neither requires an additive group law on the ambient set nor uses a division by two or three.

### 2. Minimality and the count in the abelianization

Suppose the first assertion fails and take a counterexample of least group order among those with class at most three. We need the following elementary reductions, cf. [Craven, §3 and Proposition 5.3](https://arxiv.org/pdf/2505.22565):
$$
 H_i\cap Z(G)=1,\qquad \langle H_i,H_j\rangle=G\quad(i\ne j).          \tag{2}
$$

For the first, let a nontrivial central subgroup $`N`$ lie in **one of the four subgroups**. Enlarge them one at a time by $`N`$, starting with $`A,B`$. In the step $`A\to AN`$, if $`N\le B`$, the order of $`R`$ grows by the full factor $`[AN:A]`$ and the growth factors of $`X,Y`$ dominate those of the two triple intersections, respectively. If instead $`N\le C`$, the full factor is supplied by $`X`$ and $`R,Y`$ pay for the triples; the case $`N\le D`$ is symmetric. If $`N\le A`$ the step does nothing. These comparisons use $`[V\cap K:U\cap K]\le[V:U]`$ for $`U\le V`$, by injection of cosets. Likewise for $`B`$. Now enlarging $`C`$ by $`N`$ grows each of $`X,S,H_{123}`$ by $`[CN:C]`$, and $`H_{34}`$ by at most that factor; likewise for $`D`$. A strict violation persists. Quotienting by $`N`$ now divides each side of (1) by $`|N|^5`$, a contradiction.

For the second, intersect all four subgroups with $`M=\langle H_i,H_j\rangle`$. If $`A,B`$ are in $`M`$, no numerator factor shrinks. If $`A,C`$ are in $`M`$, only $`T`$ can shrink there and its loss factor is at most that of $`B`$ on the right. If $`C,D`$ are in $`M`$, only $`R`$ can shrink there, by a factor at most that of $`A`$. The other cases follow by symmetry. Again strict violation persists. Both operations preserve the class bound.

Use the convention $`[u,v]=uvu^{-1}v^{-1}`$. Put
$$
 W=[G,G],\qquad Z=[W,G]\le Z(G),\qquad W_i=W\cap H_i .
$$
For $`w\in W`$, the function $`g\mapsto[w,g]`$ is a homomorphism into the center, so $`W`$ is abelian. Furthermore,
$$
          [W_i,H_i]=1,\qquad W_i\cap W_j Z=1\quad(i\ne j).             \tag{3}
$$
Indeed the first commutator lies in $`H_i\cap Z`$. An element in the stated intersection centralizes both $`H_i,H_j`$, hence is central and by (2) trivial. Each $`H_i`$ has class at most two. Each edge group $`H_{ij}`$ injects into $`G/W`$ and is abelian.

Define the following finite abelian groups, using bars for images in $`G/W`$:
$$
 \begin{split}
 E&=R\oplus X\oplus S\oplus Y\oplus T,\\
 L&=\{f=(x,y,z,t,k)\in E:
         \ \bar t=\bar x+\bar y,\ \bar k=\bar x-\bar z\}.
 \end{split}
$$
Here $`z`$ is an edge entry, not a central coordinate. Addition in $`E`$ means componentwise group multiplication. Since the two equations take values in $`A/W_1`$ and $`B/W_2`$, we have
$$
          |L|\ge\frac{|E|}{|A|\,|B|}\,|W_1|\,|W_2|.                    \tag{4}
$$
The actual discrepancies in the two vertex groups, **with the order as written**, are
$$
               a_f=x_f y_f t_f^{-1}\in W_1,\qquad
               b_f=x_f z_f^{-1} k_f^{-1}\in W_2 .                    \tag{5}
$$
We will find at least $`|L|/(|W_1|\,|W_2|)`$ tuples on which $`a_f,b_f`$ are fixed and $`[a_f,z_f]=1`$. They need not form a subgroup.


### 3. The cyclic identity

Write the abelian groups $`W,Z`$ additively when computing commutators or polarizations. For $`f,g\in L`$ put
$$
 P_{fg}=[x_f,y_g],\qquad Q_{fg}=[x_f,z_g],\qquad
 M_{fg}=[y_f,z_g],\qquad N_{fg}=[t_f,k_g].
$$
Each is biadditive into its own $`W_i`$, in the displayed order: both entries lie in the corresponding vertex, where commutators are central.

**Lemma 1.** All four maps are symmetric, and
$$
 a_{f+g}-a_f-a_g=P_{fg},\qquad b_{f+g}-b_f-b_g=-Q_{fg}.               \tag{6}
$$
There is a triadditive map $`u:L^3\to Z`$ with
$$
 u(f,g,h)=[P_{fg},z_h]=-[Q_{fg},y_h]=[M_{fg},x_h]                  \tag{7}
$$
satisfying
$$
                   u(f,g,h)+u(g,h,f)+u(h,f,g)=0.                   \tag{8}
$$

*Proof.* We have
$$
             t_f=x_f y_f a_f^{-1},\qquad k_f=x_f z_f^{-1} b_f^{-1}
$$
by (3) and (5). Since the $`t`$ entries commute with one another, expanding $`[t_f,t_g]`$ in $`A`$ gives $`P_{fg}-P_{gf}=0`$. Similarly $`[k_f,k_g]=0`$ gives symmetry of $`Q`$. Moving $`x_g`$ past $`y_f`$ or $`z_f^{-1}`$ in the discrepancies for $`f+g`$ gives (6).

Modulo $`Z`$ we can expand the entire commutator $`N_{fg}`$ bilinearly:
$$
                N_{fg}+P_{fg}+Q_{fg}+M_{fg}\equiv0\pmod Z .         \tag{9}
$$
Exchange $`f,g`$ and subtract. By (3), $`N_{fg}-N_{gf}\in W_4\cap W_3Z`$ is zero. Then $`M_{fg}-M_{gf}\in W_3\cap Z`$ is also zero. This proves exact symmetry, not just symmetry modulo the center.

Bracket (9) with $`t_h`$, then with $`k_h`$. There is no error in either identity since $`Z`$ is central. The $`N`$ term vanishes both times. By (3) we can use $`x_h y_h`$ and $`x_h z_h^{-1}`$ for the last arguments, since $`W`$ is abelian. The remaining equations are
$$
        [Q_{fg},y_h]+[M_{fg},x_h]=0,\qquad
       -[P_{fg},z_h]+[M_{fg},x_h]=0.
$$
These give (7) and triadditivity. For the commutator convention here, the class-three Jacobi identity is
$$
             [[v,w],r]+[[w,r],v]+[[r,v],w]=0.
$$
Indeed, reorder $`vwr`$ into $`rwv`$, starting with the left or the right adjacent pair. Besides the same three commuting pair commutators moved to the front, the first procedure gives $`[w,[v,r]]`$ and the second gives $`[v,[w,r]]+[r,[v,w]]`$. Equality gives the identity. Apply it to $`x_f,y_g,z_h`$ and use (7) and symmetry in the first two arguments. This proves (8). $`\square`$

### 4. The linear difference and its symmetry

Use the two homomorphisms into the **same** group of functions
$$
 \begin{split}
 \phi_1: W_1\longrightarrow\operatorname{Hom}(L,Z),&\qquad
                      \phi_1(w)(g)=[w,z_g],\\
 \phi_2: W_2\longrightarrow\operatorname{Hom}(L,Z),&\qquad
                      \phi_2(w)(g)=[w,y_g].
 \end{split}
$$
Put $`V_i=\operatorname{im}\phi_i`$ and
$$
                 \alpha_f=\phi_1(a_f),\qquad \beta_f=\phi_2(b_f).
$$
They vanish at zero. By (6) and (7) they have the same biadditive polarization:
$$
 \alpha_{f+g}-\alpha_f-\alpha_g
 =\beta_{f+g}-\beta_f-\beta_g=U(f,g),\qquad U(f,g)(h)=u(f,g,h).        \tag{10}
$$
In particular $`\Delta(f)=\alpha_f-\beta_f`$ is additive.

**Lemma 2.** One has
$$
                            \Delta(f)(g)=\Delta(g)(f).              \tag{11}
$$

*Proof.* We compute the central quantity on the left of (9), this time without passing to a quotient. With outputs written additively in $`W`$, the exact product identities are
$$
 [vw,r]=[v,r]+[w,r]+[v,[w,r]],\qquad
 [v,wr]=[v,w]+[v,r]+[w,[v,r]].
$$
Consequently appending $`a_f^{-1}`$ and $`b_g^{-1}`$ respectively to $`x_f y_f`$ and $`x_g z_g^{-1}`$ adds to their commutator just
$$
 -[a_f,x_g z_g^{-1}]-[x_f y_f,b_g]=\alpha_f(g)+\beta_g(f).
$$
Indeed each added term is central and $`[W,W]=1`$. To compute the uncorrected commutator, first
$$
 [x_f y_f,x_g]=-P_{fg},\qquad
 [x_f y_f,z_g^{-1}]=-Q_{fg}-M_{fg}+u(f,g,f).
$$
Here the brackets with $`z_g^{-1}`$ of the two individual factors are calculated in $`B,C`$ respectively; the extra term is $`[x_f,-M_{fg}]`$. Combining the two formulas adds
$`[x_g,-Q_{fg}-M_{fg}]=u(f,g,g)`$. We have proved
$$
 N_{fg}+P_{fg}+Q_{fg}+M_{fg}
     =\alpha_f(g)+\beta_g(f)+u(f,g,f)+u(f,g,g).
$$
All four terms on the left are symmetric, and so is the sum of the last two on the right. This gives (11). $`\square`$

### 5. Descent by a central character

The following counting lemma uses only finite abelian groups. It does not suppose that a polar map determines the quadratic map, or even that a quadratic map is homogeneous.

**Lemma 3.** Let $`L,Z`$ be finite abelian groups and $`V_1,V_2`$ subgroups of $`\operatorname{Hom}(L,Z)`$. Suppose $`\alpha:L\to V_1,\ \beta:L\to V_2`$ vanish at zero and satisfy (10) with $`U`$ biadditive, the cyclic identity (8), and (11). For some fixed $`v\in V_1\cap V_2`$, at least
$$
                             \frac{|L|}{|V_1|\,|V_2|}
$$
elements $`f\in L`$ satisfy **both**
$$
                        \alpha_f=\beta_f=v,\qquad v(f)=0.           \tag{12}
$$

*Proof.* Put $`I=V_1\cap V_2`$, $`M=\Delta(L)`$, $`L_0=\ker\Delta`$ and
$$
                     I_0=\{w\in I:w(L_0)=0\}.
$$
By (11), $`M\cap I\subseteq I_0`$, since $`\Delta(x)(f)=\Delta(f)(x)=0`$ for $`f\in L_0`$. The index calculation to be used at the end is
$$
 |V_1|\,|V_2|=|I|\,|V_1+V_2|
 \ \ge\ |I|\,|I+M|
 \ \ge\ \frac{|M|\,|I|^2}{|I_0|}.                                 \tag{13}
$$

Start with $`F=L_0,J=I`$. Maintain subgroups
$$
 F\le L_0,\qquad I_0\le J\le I,\qquad
             \alpha_f=\beta_f\in J\quad(f\in F).                   \tag{14}
$$
In particular $`U(F,F)\subseteq J`$ by (10). The members of $`J`$ remain maps on **all** of $`L`$, not their restrictions modulo maps invisible on $`F`$.

If every element of $`J`$ vanishes on $`F`$, stop. Otherwise choose a character $`\chi:Z\to\mathbb Q/\mathbb Z`$ nonzero on some $`w(f)`$ with $`w\in J,f\in F`$. This is possible by the decomposition of a finite abelian group into cyclic groups. Set
$$
 \begin{split}
 J'&=\{w\in J: \chi(w(h))=0\text{ for all }h\in F\},\\
 F'&=\{f\in F: \chi(w(f))=0\text{ for all }w\in J\}.
 \end{split}
$$
We have $`r=[J:J']>1`$, $`I_0\le J'`$ and $`[F:F']\le r`$. Indeed the last quotient injects by evaluation into $`\operatorname{Hom}(J/J',\mathbb Q/\mathbb Z)`$ of order $`r`$. This is the first index loss.

For $`f,g\in F'`$ and **every** $`h\in F`$, (8) gives
$$
     \chi(U(f,g)(h))=-\chi(U(g,h)(f))-\chi(U(h,f)(g))=0,
$$
because $`U(g,h),U(h,f)`$ belong to $`J`$. Hence $`U(F',F')\subseteq J'`$. On $`F'`$ the function $`f\mapsto\alpha_f+J'`$ into $`J/J'`$ is now additive by (10). Its kernel $`F''`$ has index at most $`r`$ in $`F'`$. This is the second index loss. Replace $`(F,J)`$ by $`(F'',J')`$; (14) holds again.

We used the character and the quotient only to obtain two subgroups. On them the unmodified $`\alpha,\beta,U`$ still satisfy the original identities: evaluating (8) on three elements of the new $`F`$ is literally evaluating the old identity on those elements. In particular no choice of lifts, polarization by division, or exponent assumption enters a subsequent step.

The orders of the $`J`$ groups strictly decrease. At termination, retaining the notation $`F,J`$ for the final pair, multiplication of the indices gives
$$
                    [L_0:F]\le (|I|/|J|)^2.
$$
Pigeonhole the value of $`\alpha_f=\beta_f`$ on $`F`$. At least $`|F|/|J|`$ elements have one common value $`v\in J`$ and $`v`$ vanishes on all of $`F`$. The full cost is
$$
 [L:F]\,|J|\le \frac{|M|\,|I|^2}{|J|}
       \le \frac{|M|\,|I|^2}{|I_0|}\le |V_1|\,|V_2|                \tag{15}
$$
by (13) and (14). This proves (12). $`\square`$

### 6. The last fiber

Apply Lemma 3 to the two functions in §4. Over the chosen $`v`$, at most $`|\ker\phi_1|\,|\ker\phi_2|`$ different pairs $`(a_f,b_f)`$ can occur. Pigeonhole once more. On some set $`\mathcal F`$ they have fixed values $`a,b`$, and
$$
 |\mathcal F|\ \ge\ \frac{|L|}{|V_1|\,|V_2|\,|\ker\phi_1|\,|\ker\phi_2|}
       =\frac{|L|}{|W_1|\,|W_2|}\ \ge\ \frac{|E|}{|A|\,|B|}.        \tag{16}
$$
Also $`[a,z_f]=v(f)=0`$ additively in $`Z`$, so $`a`$ commutes with $`z_f`$ for each such tuple.

Return to multiplicative notation. Form
$$
                     c_f=z_f y_f\in C,\qquad e_f=k_f^{-1}t_f\in D.
$$
The order in these expressions matters. On $`\mathcal F`$ we have
$$
         e_f=b z_f x_f^{-1}x_f y_f a^{-1}=b a^{-1} c_f,             \tag{17}
$$
since $`a`$ commutes with $`z_f`$ and, by (3), with $`y_f`$. Thus the possible values of $`c_f`$ lie in the intersection of $`C`$ with a single left coset of $`D`$. This intersection, if nonempty, is a left coset of $`H_{34}`$.

Given such a value, there are at most $`|S\cap X|=|H_{123}|`$ ways to factor it as $`z_f y_f`$: two choices give $`z_f'^{-1}z_f=y_f'y_f^{-1}\in S\cap X`$. Now $`e_f`$ is already fixed by (17) and has at most $`|T\cap Y|=|H_{124}|`$ factorizations as $`k_f^{-1}t_f`$ by the same argument. Finally $`x_f=a t_f y_f^{-1}`$ is determined. Hence
$$
              |\mathcal F|\le |H_{34}|\,|H_{123}|\,|H_{124}|.
$$
Together with (16) this contradicts the strict violation. This finishes the proof for class at most three.

### 7. The first possible class

For completeness, specialize the augmentation-ideal example cited in §1. Let $`P=\mathbb F_2^3`$, let $`e_i`$ denote the basis of the group algebra $`\mathbb F_2[P]`$ indexed by $`i\in P`$, and let $`J`$ be the augmentation ideal (coefficient sum zero). Put $`V=\mathbb F_2\oplus P`$, $`v_i=(1,i)`$. On $`J\times J\times V`$ use
$$
 (x,y,z)(x',y',z')=(x+x',y+y',z+z'+\textstyle\sum_i x_i y'_i v_i).
$$
Bilinearity gives associativity and the inverse is $`(x,y,z+\sum_i x_i y_i v_i)`$. A shift $`k\in P`$ translates both arrays by $`e_i\mapsto e_{i+k}`$ and acts on $`V`$ by $`(c,w)\mapsto(c,w+ck)`$. These are automorphisms since $`v_i\mapsto v_{i+k}`$. The semidirect product by this action has order $`2^{7+7+4+3}=2^{21}`$.

At shift $`k`$ take the following four sets of base components, with $`x,y`$ ranging over $`J`$:
$$
 \begin{array}{c|l}
 A&(x,0,0)\\
 B&(0,y,0)\\
 C&(e_0+e_k,y,y_0 v_0)\\
 D&(x,e_0+e_k,x_k v_k).
 \end{array}
$$
The first two give subgroups. The last two result by conjugating $`B`$ by $`(e_0,0,0)`$ and $`A`$ by $`(0,e_0,0)`$ respectively, in the larger construction with the entire group algebra in place of $`J`$. Indeed the right conjugating element is translated by $`k`$ in the product; the displayed third coordinates are exactly the bilinear cross terms. The conjugates lie in the smaller group.

Each subgroup has order $`2^{10}`$. The intersections $`R,X,T`$ have one element per shift. The intersections $`Y,S`$ require shift zero and a zero at the origin of the remaining free array, giving $`2^6`$ choices each. Both triples in (1) are trivial. For $`C\cap D`$ a nonzero shift would require $`v_0=v_k`$; at zero shift only the identity works. Thus the ratio is $`2^{9+12-20}=2`$.

Finally $`J^4=0`$ and $`J^3`$ is the line spanned by the constant array $`\mathbf1=\sum_i e_i`$. Indeed the algebra is generated by the three $`e_{b_j}-1`$ for a basis $`(b_j)`$ of $`P`$, with their squares zero, and the product of all three is $`\mathbf1`$. Modulo the normal subgroup $`V`$, the second and third lower central terms are respectively $`J^2\times J^2`$ and $`J^3\times J^3`$, with zero shift: the base becomes abelian, and commutation with translations multiplies each array by the generators of $`J`$. Thus a third-term element has constant arrays. Commuting it with the base has output in $`0\oplus P\le V`$, by the coefficient-sum condition on $`J`$; commuting it with any translation has output there too, by the shear on $`V`$. This subgroup is central. The fourth term is nonzero: commute a third-term lift of $`(\mathbf1,0)`$ with the second axis at $`e_i+e_0`$ for $`i\ne0`$. The result is $`v_i+v_0\ne0`$. This proves class exactly four and completes the theorem. $`\square`$
