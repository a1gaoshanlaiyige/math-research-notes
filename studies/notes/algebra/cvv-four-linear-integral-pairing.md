# Four generic linear polynomials: integral first-power pairing certificate
Internal, reproducible special-case check of the earlier draft. No priority claim. The previous four-linear-factor check sampled F₂/F₃/F₅, computing length 3000 and top rank 1; it did not certify the integral full pairing. The previously proposed residue-class ranks 24 were already part of the draft's general count. This certificate establishes those ranks in this special case over every field, not as a new formula or an independent verification of the general proof.

Let f_i=x_i+y_i T (i=1,…,4) over ℤ and C_W=c(∏_{i∈W}f_i) for nonempty W. The ideal under test is the prescribed deepest component Q=Σ_W C_W^(5−|W|), not the entire coefficient ideal C_{1234}. Regard all Q generators as ordinary powers. Since x_i,y_i generate the i-th singleton content and its fourth power is in Q, all surviving multidegrees are in [0,3]^4. It suffices to build the multiplication pairings in these 256 multidegrees against the respective complement in (3,3,3,3).

Define the top integral trace on a monomial with y-exponents (t₁,…,t₄) to be the permutation sign if t permutes (0,1,2,3), and 0 otherwise. Conceptual vanishing: substitute the monic f_i=T−z_i, then the trace is, up to a common sign, the signed coefficient of the Vandermonde monomial after alternating over the four roots. For a product of 5−|W| coefficient generators, the substituted product is symmetric among the z_i with i∈W. The remaining multiplier has block degree at most |W|−2 there. Its partial alternating sum is identically zero, by repeated exponents among |W| variables with bounds 0,…,|W|−2 (or no allowed degree when |W|=1); the full trace vanishes. The script independently checks annihilation exactly without assuming this derivation.

For every multidegree, expand the ordinary generator products and all monomial multiples, collect the integer relation rows, and build the raw monomial pairing matrix by tracing products. Reduce each matrix by integer row and column permutations and row subtractions using unit (±1) pivots. Verify no nonzero unprocessed block remains. This proves all nonzero Smith factors are 1: the pivot block is integral unimodular, and remaining entries in its pivot rows can be cleared by integral column operations. Consequently each relation quotient is free over ℤ. All relations are killed by the trace; applying the check at the complementary multidegree supplies right-side annihilation as well. The raw pairing rank agrees with both quotient ranks, and the pairing shares the raw matrix's nonzero Smith factors because relation subgroups split. Thus each induced pairing is perfect over ℤ and remains perfect over every field. The quotients over fields are finite graded local Artin algebras: the positive-degree ideal is nilpotent and its quotient is the field. Their only socle is the rank-one top because every nonzero homogeneous class below the top has a nonzero product with a positive-degree class. This is Gorenstein in every characteristic.

Actual run: all 256 multidegrees have nonzero rank; 23,280 relation rows (count includes dependencies); total length and total trace rank 3000. Total-degree Hilbert vector [1,8,36,120,305,608,844,608,305,120,36,8,1]. The 125 relative residues modulo 5, where d_i−d_1 (i=2,3,4) are retained, each contribute rank 24. Re-running n=3 gives the known sanity check rank 96. This verifies the designated quotient, and does not independently verify its position in a primary decomposition.

## Reproducer
Copy and run with Node.js; no dependencies or external files. Arithmetic on entries is BigInt.
```javascript
const check = (n=4,s=1)=>{
if(!Number.isInteger(n)||n<1||n>4||s!==1) throw Error("This checker covers 1<= n <= 4 linear factors, first power only.");
const D=n-1, same=x=>Array(n).fill(x);
const box=b=>b.reduce((out,x)=>out.flatMap(a=>Array.from({length:x+1},(_,i)=>[...a,i])),[[]]);
const sum=a=>a.reduce((x,y)=>x+y,0), key=a=>a.join(","), add=(a,b)=>a.map((x,i)=>x+b[i]), sub=(a,b)=>a.map((x,i)=>x-b[i]);
const zero=()=>same(0);
let coeff=[];
for(let m=1;m<1<<n;m++){
  const S=zero().map((_,i)=>(m>>i)&1), u=sum(S), h=s+n-u;
  const G=Array.from({length:u+1},(_,i)=>box(S).filter(t=>sum(t)===i));
  const grow=(p,i,k)=>{
    if(!k){coeff.push([S.map(x=>x*h),p]);return}
    for(let j=i;j<G.length;j++)grow(p.flatMap(a=>G[j].map(b=>add(a,b))),j,k-1);
  };
  grow([zero()],0,h);
}
function unitRank(A, context) {
  let piv=0;
  const n=A.length,c=A[0]?.length??0;
  while(piv<Math.min(n,c)){
    let I=-1,J=-1;
    outer: for(let i=piv;i<n;i++) for(let j=piv;j<c;j++) if(A[i][j]===1n||A[i][j]===-1n){I=i;J=j;break outer;}
    if(I<0)break;
    [A[I],A[piv]]=[A[piv],A[I]];
    for(const row of A)[row[J],row[piv]]=[row[piv],row[J]];
    const p=A[piv][piv];
    for(let i=piv+1;i<n;i++)if(A[i][piv]!==0n){
      const q=A[i][piv]/p;
      for(let j=piv;j<c;j++)A[i][j]-=q*A[piv][j];
    }
    piv++;
  }
  if(A.slice(piv).some(row=>row.slice(piv).some(x=>x!==0n)))throw Error("Unit pivots did not settle "+context);
  return piv;
}
function trace(t){
  if(t.some(x=>x<0||x>D)||new Set(t).size!==n)return 0n;
  let z=1n;
  for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(t[j]>t[i])z=-z;
  return z;
}
const degrees=box(same(D)), W=new Map(), hist=Array(n*D+1).fill(0), fiber=new Map();
let rawRelations=0, length=0, traceRank=0, nonzeroPerDegree=0;
for(const d of degrees){
  const X=box(d), ind=new Map(X.map((x,i)=>[key(x),i])), rel=[];
  for(const [dd,P] of coeff){
    const dif=sub(d,dd);
    if(dif.some(a=>a<0))continue;
    for(const f of box(dif)){
      const v=Array(X.length).fill(0n);
      for(const t of P)v[ind.get(key(add(t,f)))]++;
      rel.push(v);
    }
  }
  const h=X.length-unitRank(rel.map(r=>r.slice()),"relations "+key(d));
  W.set(key(d),{d,X,rel,h});
  rawRelations+=rel.length; hist[sum(d)]+=h; length+=h;
  const residue=key(d.slice(1).map(x=>(x-d[0]+n+1)%(n+1)));
  fiber.set(residue,(fiber.get(residue)??0)+h);
}
for(const {d,X,rel,h} of W.values()){
  const other=W.get(key(sub(same(D),d))),Y=other.X;
  const G=X.map(x=>Y.map(y=>trace(add(x,y))));
  for(const r of rel)for(let i=0;i<Y.length;i++){
    let v=0n;
    for(let j=0;j<X.length;j++)if(r[j]&&G[j][i])v+=r[j]*G[j][i];
    if(v!==0n)throw Error("Left relation not killed at "+key(d));
  }
  const g=unitRank(G,"pairing "+key(d));
  if(g!==h||g!==other.h)throw Error("Pairing rank mismatch at "+key(d));
  traceRank+=g; if(g>0)nonzeroPerDegree++;
}
return {n,s,length,multidegrees:degrees.length,nonzeroMultidegrees:nonzeroPerDegree,rawRelations,traceRank,hilbertByTotal:hist,circularResidueClasses:fiber.size,circularRanks:[...new Set(fiber.values())].sort((a,b)=>a-b)};
};
for (const n of [3,4]) console.log(JSON.stringify(check(n)));
```


复核状态：整系数 BigInt 证书由独立一席复跑，四因子 256 格、23,280 条关系、长度及配对秩 3000 均吻合；没有验证该指定商在一般主分解中的位置。未外审。
