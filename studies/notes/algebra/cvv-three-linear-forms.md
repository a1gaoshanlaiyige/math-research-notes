# Independent full socle test, three universal linear forms over F₂
Internal audit. No external review or priority claim. Fresh script, different from the archived paper's dimension-only checker.

Scope: R=F₂[x₀,x₁,y₀,y₁,z₀,z₁], the three blocks are coefficients of degree-one forms. Take the specific component Qₛ=Σ_{∅≠W⊆{1,2,3}} c(∏_{i∈W}fᵢ)^(s+3−|W|). Do not replace Qₛ by the whole Gaussian ideal or its power. At a singleton, Qₛ contains all monomials of block degree s+2. Consequently all multidegrees outside [0,s+1]³ vanish exactly. In a fixed multidegree d in this box, code a monomial by its three exponents of the degree-one coefficients; the degree-zero coefficient's exponent in each block is dᵢ minus this exponent. Expand all ordinary products of coefficient generators of each nonempty subset; multiply each product by every monomial complementary to d. F₂ row echelon with highest pivot gives both the quotient's normal form and nonpivot representatives. Stack the six normal-form images obtained by multiplying by each of the six coefficient variables, with different codomands given disjoint bit ranges; subtract stacked rank from source quotient dimension for socle. Images landing outside the box are exactly zero. Row echelon rank and the multiplications in the code are exact GF(2), not random tests. Each block of output reserves 256 bits; for s≤3 the largest quotient-presentation monomial count per target is 125. The monomial key base 16 cannot carry in this range. Output lengths/socles: 96/(2,2,2):1; 660/(3,3,3):4; 2610/(4,4,4):10. All other socle components zero. The old historical checker had total lengths 96/660, top 1/4/10, not absence of lower socle or s=3 full length in this run. These tests do not establish a general decomposition, arbitrary degrees/characteristic or any new theorem.

Run with node; no dependencies:

```javascript
const check = s=>{
const triples=b=>{const l=[];for(let i=0;i<=b[0];i++)for(let j=0;j<=b[1];j++)for(let k=0;k<=b[2];k++)l.push([i,j,k]);return l};
const code=(i,j,k)=>i*256+j*16+k, uncode=t=>[t>>8,(t>>4)&15,t&15];
const plus=(a,b)=>a.map((x,i)=>x+b[i]);
const ix=(a,d)=>(a[0]*(1+d[1])+a[1])*(1+d[2])+a[2];
function mult(a,b){let ans=new Set();for(const x of a)for(const y of b){const z=x+y;if(ans.has(z))ans.delete(z);else ans.add(z)}return [...ans]}
let gens=[];
for(let m=1;m<8;m++){const D=[m&1,(m>>1)&1,(m>>2)&1],r=D.reduce((a,b)=>a+b),h=s+3-r,p=Array.from({length:r+1},()=>[]);for(const a of triples(D))p[a.reduce((a,b)=>a+b)].push(code(...a));const add=(i,k,A)=>{if(k===0){gens.push([D.map(x=>x*h),A.map(uncode)]);return}for(let j=i;j<p.length;j++)add(j,k-1,mult(A,p[j]))};add(0,h,[0])}
function reduce(a,B){for(let j=B.length-1;j>=0;j--)if(B[j]&&(a>>BigInt(j)&1n))a^=B[j];return a}
function insert(a,B){a=reduce(a,B);if(a===0n)return false;B[a.toString(2).length-1]=a;return true}
let W={},L=0,sh=[s+1,s+1,s+1];
for(const d of triples(sh)){const mon=triples(d),B=[]; for(const [g,pol] of gens){const r=d.map((x,i)=>x-g[i]);if(r.some(x=>x<0))continue;for(const a of triples(r)){let rel=0n;for(const b of pol)rel^=1n<<BigInt(ix(plus(a,b),d));insert(rel,B)}}const free=mon.filter((_,i)=>!B[i]);W[d]={d,mon,B,free};L+=free.length}
let soc=[];
for(const {d,mon,free} of Object.values(W)){const M=[];for(const a of free){let v=0n;for(let j=0;j<3;j++){let D=d.slice();D[j]++;if(D[j]>sh[j])continue;const T=W[D];for(let h=0;h<=1;h++){const z=a.slice();z[j]+=h;const y=reduce(1n<<BigInt(ix(z,D)),T.B);v^=y<<BigInt((2*j+h)*256)}}insert(v,M)}const nullity=free.length-M.filter(Boolean).length;if(nullity)soc.push([d,nullity])}
return {s,L,soc}
};
for (const s of [1,2,3]) console.log(JSON.stringify(check(s)));
```

## Integral refinement for s=1
The following *separate* calculation checks the full pairing, not just socle, simultaneously in every characteristic for the three linear factors. In top tridegree (2,2,2), define an integral trace: on the monomial with exponents (t₁,t₂,t₃) on the degree-one coefficients of the three linear polynomials, set the value to the permutation sign for permutations of (0,1,2), zero otherwise. Sign convention globally arbitrary. For each of 27 complementary pairs of multidegrees make the raw monomial pairing matrix G by tracing the product. Expand generators of Q₁ integrally and their multiples; verify every relation is killed by G. Reduce relation matrices and G by unit (±1) elementary pivots, requiring the entire remaining block to be exactly zero; hence every nonzero invariant factor is 1 (and integer safety is checked). Verify rank of G is rank of the free quotient after subtracting unit rank of relations from monomial count. The complementary check gives both radicals and proves all induced quotient pairings unimodular. Hence the example is Gorenstein over every field, without extrapolating from a list of primes; total integral free rank 96. Hilbert ranks lex in [0,2]^3: [1,2,3,2,4,6,3,6,3,2,4,6,4,4,4,6,4,2,3,6,3,6,4,2,3,2,1]. Not the general three-polynomial theorem.

```javascript
const checkIntegral = ()=>{
const box=d=>{let v=[[]];for(const a of d)v=v.flatMap(t=>Array.from({length:a+1},(_,i)=>[...t,i]));return v};
const sum=v=>v.reduce((a,b)=>a+b,0), key=a=>a.join(","), add=(a,b)=>a.map((x,i)=>x+b[i]);
const coeff=[];
for(let m=1;m<8;m++){const D=[m&1,m>>1&1,m>>2&1],u=sum(D),h=4-u;
const G=Array.from({length:u+1},(_,i)=>box(D).filter(x=>sum(x)===i));
const grow=(p,i,k)=>{if(!k){coeff.push([D.map(a=>a*h),p]);return}for(let j=i;j<G.length;j++)grow(p.flatMap(a=>G[j].map(b=>add(a,b))),j,k-1)};grow([[0,0,0]],0,h)}
function unitRank(A){let piv=0;const n=A.length,c=A[0]?.length??0;while(piv<Math.min(n,c)){let I=-1,J=-1;outer:for(let i=piv;i<n;i++)for(let j=piv;j<c;j++)if(Math.abs(A[i][j])===1){I=i;J=j;break outer}
if(I<0)break;[A[I],A[piv]]=[A[piv],A[I]];for(const row of A)[row[J],row[piv]]=[row[piv],row[J]];
const p=A[piv][piv];for(let i=piv+1;i<n;i++){const q=A[i][piv]/p;for(let j=piv;j<c;j++){A[i][j]-=q*A[piv][j];if(!Number.isSafeInteger(A[i][j]))throw 'integer overflow'}}piv++}
if(A.slice(piv).some(row=>row.slice(piv).some(Boolean)))throw 'unit pivots insufficient';return piv}
function trace(t){if(new Set(t).size!==3)return 0;let z=1;for(let i=0;i<3;i++)for(let j=0;j<i;j++)if(t[j]>t[i])z=-z;return z}
const stats=[];
for(const d of box([2,2,2])){const E=d.map(x=>2-x),X=box(d),Y=box(E),ind=new Map(X.map((x,i)=>[key(x),i]));
const rel=[];for(const [dd,P] of coeff){const dif=d.map((a,i)=>a-dd[i]);if(dif.some(a=>a<0))continue;for(const f of box(dif)){const v=Array(X.length).fill(0);for(const t of P)v[ind.get(key(add(t,f)))]++;rel.push(v)}}
const G=X.map(x=>Y.map(y=>trace(add(x,y))));
for(const r of rel)for(let i=0;i<Y.length;i++)if(sum(r.map((v,j)=>v*G[j][i]))!==0)throw 'relation not killed';
const h=X.length-unitRank(rel), g=unitRank(G);if(h!==g)throw 'trace rank mismatch';stats.push([d,h])}
return {length:sum(stats.map(t=>t[1])),pieces:stats.length,hilbert:stats.map(x=>x[1])}
};
console.log(JSON.stringify(checkIntegral()));
```
