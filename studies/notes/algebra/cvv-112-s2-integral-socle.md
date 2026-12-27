# Degrees (1,1,2), ordinary s=2: integral socle certificate
**内部算例，未外审。** 两个一次因子、一个二次因子，取普通幂参数 s=2：在任意域上，商的维数为 2280，socle 仅在最高多重次数，维数为 5。下附整数证书；协调者和根分别检查，根复跑脚本得到相同输出。仅针对这个指定的商，不主张一般准素分解或优先权。

## Definition
For positive degrees and nonempty U, the designated ideal is L_U(s)=Σ_{∅≠W⊆U} C_W^(s+d_{U\W}), with tacking on variables as needed, and D_i=s+d_U−1−m_i. Thus for the full set {1,2,3}, taking m=(1,1,2), d=4, and s=2 gives
Q=C_1^5 + C_2^5 + C_3^4 + C_{12}^4 + C_{13}^3 + C_{23}^3 + C_{123}^2.
Here C_W means the ideal of the coefficients of the product of the specified generic factors, and every power is ordinary. For three linear factors, the same definition becomes Σ_W C_W^(s+3−|W|); that latter exponent must not be used for the mixed degrees. The singleton ideals annihilate all pieces outside the exact box [0,4]×[0,4]×[0,3].

## Exact computation
In one fixed block multidegree a, a coefficient monomial is encoded by the exponents on the nonconstant coefficient variables; the exponents on constant coefficients follow from a. The code expands each coefficient of the subproduct for W, all multiset products of the designated number of generators for C_W's power, and every monomial multiple reaching a. Integer multiplicities are accumulated exactly. Unit row/column pivoting gives the integral quotient basis formed by nonpivot monomials. For each source basis monomial in a, multiply it by each of the seven variables and reduce to the target quotient's integral coordinates; the block degree advances in only the corresponding factor. Concatenate these seven outputs and apply the same integer pivot routine. If any nonzero row/column block remains without a unit pivot, execution throws and the result is not accepted.

In the actual run all residual blocks were zero. Hence both relation matrices and stacked multiplication maps are integrally equivalent to identity blocks plus zeros. Relation quotients are free over ℤ, and the kernels of multiplication by all variables (collectively) are split and commute with arbitrary base change. Over a field the quotient is local Artinian, so the annihilator of all variables is its socle. There is no low-degree socle over any field: the sole nonzero multidegree is (4,4,3), with rank 5; total quotient rank is 2280. Thus every field gives a level algebra in this special case, not a Gorenstein one. No finite-prime extrapolation and no conclusion about ordinary primary decomposition.

## Exact printed output
```text
{"m":[1,1,2],"s":2,"d":4,"D":[4,4,3],"subsetInfo":[{"blocks":"1","exp":5,"generatorProducts":6},{"blocks":"2","exp":5,"generatorProducts":6},{"blocks":"12","exp":4,"generatorProducts":15},{"blocks":"3","exp":4,"generatorProducts":15},{"blocks":"13","exp":3,"generatorProducts":20},{"blocks":"23","exp":3,"generatorProducts":20},{"blocks":"123","exp":2,"generatorProducts":15}],"boxes":100,"ambientRows":4500,"relationRows":4260,"relationRank":2220,"quotientRank":2280,"stackRank":2275,"nonzeroStacks":99,"socle":[{"multidegree":[4,4,3],"rank":5}],"hilbertByTotal":[1,7,28,84,195,369,533,527,356,140,35,5]}
```

In the output, generatorProducts and relationRows count input products and rows, not ranks. stackRank sums the 100 local ranks. The ordinary total-degree Hilbert vector has degrees 0 through 11.

## Standalone reproducer
Save as a .js file and run with Node.js. No dependencies.
```javascript
function certify112s2(){
  const m=[1,1,2],s=2,d=m.reduce((a,b)=>a+b,0), n=m.length;
  const D=m.map(a=>s+d-1-a), off=m.map((_,i)=>m.slice(0,i).reduce((a,b)=>a+b,0));
  const z=()=>Array(d).fill(0), sum=a=>a.reduce((x,y)=>x+y,0), key=a=>a.join(",");
  const add=(a,b)=>a.map((x,i)=>x+b[i]), sub=(a,b)=>a.map((x,i)=>x-b[i]);
  const box = b=>b.reduce((v,a)=>v.flatMap(t=>Array.from({length:a+1},(_,i)=>[...t,i])),[[]]);
  function simplex(a,r){
    if(!r)return [[]];
    return Array.from({length:a+1},(_,j)=>simplex(a-j,r-1).map(t=>[j,...t])).flat();
  }
  const mons=a=>a.reduce((v,b,i)=>v.flatMap(u=>simplex(b,m[i]).map(t=>[...u,...t])),[[]]);
  function varVec(i,j){const b=z(); if(j)b[off[i]+j-1]=1; return b}
  const gens=[], subsetInfo=[];
  for(let mask=1;mask<1<<n;mask++){
    const S=m.map((_,i)=>(mask>>i)&1),dW=sum(m.map((u,i)=>u*S[i])),h=s+d-dW;
    const G=Array.from({length:dW+1},()=>[]);
    for(const t of box(m.map((u,i)=>u*S[i])))G[sum(t)].push(t.reduce((v,j,i)=>add(v,varVec(i,j)),z()));
    let old=gens.length;
    function grow(p,j,hLeft){
       if(!hLeft){gens.push([S.map(a=>a*h),p]);return}
       for(let k=j;k<G.length;k++)grow(p.flatMap(a=>G[k].map(b=>add(a,b))),k,hLeft-1);
    }
    grow([z()],0,h);
    subsetInfo.push({blocks:S.map((b,i)=>b?i+1:0).filter(Boolean).join(""),exp:h,generatorProducts:gens.length-old});
  }
  function echelon(A,cols,context){
    const p=Array.from({length:cols},(_,i)=>i); let r=0;
    while(r<Math.min(A.length,cols)){
      let ii=-1,jj=-1;
      seek: for(let i=r;i<A.length;i++) for(let j=r;j<cols;j++){
        if(A[i][j]===1n||A[i][j]===-1n){ii=i;jj=j;break seek}
      }
      if(ii<0)break;
      [A[r],A[ii]]=[A[ii],A[r]]; [p[r],p[jj]]=[p[jj],p[r]];
      for(const row of A)[row[r],row[jj]]=[row[jj],row[r]];
      const a=A[r][r];
      for(let i=r+1;i<A.length;i++)if(A[i][r]!==0n){
        const q=A[i][r]/a; for(let j=r;j<cols;j++)A[i][j]-=q*A[r][j];
      }
      r++;
    }
    for(let i=r;i<A.length;i++)for(let j=r;j<cols;j++)if(A[i][j]!==0n)
      throw Error("No unit pivot: "+context+" at residual ("+i+","+j+")="+A[i][j]);
    return {p,r,A};
  }
  const B=box(D),W=new Map(),stats={m,s,d,D,subsetInfo,boxes:B.length,ambientRows:0,relationRows:0,
    relationRank:0,quotientRank:0,stackRank:0,nonzeroStacks:0,socle:[],hilbertByTotal:Array(sum(D)+1).fill(0)};
  for(const a of B){
    const M=mons(a), I=new Map(M.map((u,i)=>[key(u),i])), rows=[];
    for(const [g,pol] of gens){
      const c=sub(a,g); if(c.some(x=>x<0))continue;
      for(const f of mons(c)){
        const row=Array(M.length).fill(0n);
        for(const u of pol){
          const j=I.get(key(add(f,u)));
          if(j===undefined)throw Error("invalid relation monomial");
          row[j]++;
        }
        rows.push(row);
      }
    }
    const {p,r,A}=echelon(rows,M.length,"relations "+key(a)); 
    const free=p.slice(r).map(i=>M[i]),inv=new Map(p.map((x,i)=>[x,i])),cache=new Map();
    function project(u){
      const j=I.get(key(u)); if(j===undefined)throw Error("invalid multiplied target monomial");
      if(cache.has(j))return cache.get(j);
      const v=Array(M.length).fill(0n); v[inv.get(j)]=1n;
      for(let i=0;i<r;i++)if(v[i]!==0n){
        const f=v[i]/A[i][i]; for(let k=i;k<v.length;k++)v[k]-=f*A[i][k];
      }
      const img=v.slice(r);cache.set(j,img);return img;
    }
    W.set(key(a),{free,project});
    stats.ambientRows+=M.length;stats.relationRows+=rows.length;stats.relationRank+=r;
    stats.quotientRank+=free.length;stats.hilbertByTotal[sum(a)]+=free.length;
  }
  for(const a of B){
    const {free}=W.get(key(a)), adj=[];
    for(let i=0;i<n;i++){
      const b=a.slice();b[i]++;
      const T=W.get(key(b));if(T)for(let j=0;j<=m[i];j++)adj.push({T,e:varVec(i,j)});
    }
    const cols=adj.reduce((v,{T})=>v+T.free.length,0);
    const rows=free.map(u=>adj.flatMap(({T,e})=>T.project(add(u,e))));
    const {r}=echelon(rows,cols,"stack "+key(a));
    stats.stackRank+=r;if(r)stats.nonzeroStacks++;
    if(r!==free.length)stats.socle.push({multidegree:a,rank:free.length-r});
  }
  return stats;
}
console.log(JSON.stringify(certify112s2()));
```
