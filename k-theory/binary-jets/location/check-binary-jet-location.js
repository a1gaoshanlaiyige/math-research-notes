// Node 18+, no dependencies, verifies equations (7) and (9).
{
// Node 18+, plain integer arithmetic. No packages.
'use strict';
function must(ok,msg){if(!ok)throw Error(msg);}
function inc(row,h,k,c){let i=h*128+k;row.set(i,(row.get(i)||0)+c);}
function choose(n,k){if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n+1-j)/j;return x;}
// Direct from the two positive-semigroup tests, with no digit statistics.
function coins(n){
  const d=2**n, H=n*d, S=new Uint8Array(H+1),T=new Uint8Array(H+1);
  const rows=Array.from({length:n+1},()=>new Map());
  for(let h=1;h<=H;h++) {
    for(let t=1;t<d;t*=2)if(h===d-t||(h>d-t&&S[h-(d-t)])){S[h]=1;break;}
    for(let t=1;t<h;t*=2)if(S[h-t]){T[h]=1;break;}
  }
  for(let h=d/2+1;2*h+1<=H;h++)if(T[h]&&!T[2*h+1]){
    const N=2*h+1,j=Math.ceil(N/d);
    let V=0;for(let r=N-1;r%2===0;r/=2)V++;
    const W=2*V-j;
    must(2<=W&&W<128,'W');
    for(let k=0;k<=n&&(N%d)*2**k<=d;k++)inc(rows[k],j,W,1);
  }
  return rows;
}
// The nested dyadic events, marking BOTH j and W.
function series(n,k) {
  let ans=new Map();
  for(let e=0;e<2;e++)for(let f=0;f<2;f++)for(let z=0;z<2;z++){
    const r=2*(2-f+(1-e)*z+e*f*z)-z,m=2-e-f;
    const lead=e?0:k;
    // Mandatory zeros, offset, and leading ones in a nonempty left word.
    const start=1+2*r+m+3*lead;
    for(let v=0;start+4*v<=n;v++)
      for(let s=0;start+4*v+3*s<=n&&(m||s===0);s++) {
        let h=r+2*(v+s+lead),L=e?Math.max(0,k-(r+2*v+s)):0;
        for(let b=0;b+L+start+4*v+3*s<=n;b++){
          const a=n-b-L-start-4*v-3*s;
          const c=(m?choose(s+m-1,m-1):1)*choose(s+m+a,a);
          inc(ans,h,r+2*(v+b),c);
        }
      }
  }
  return ans;
}
let cells=0;
for(let n=2;n<=17;n++){
  const rows=coins(n); let totals=[];
  for(let k=0;k<=n;k++) {
    const truth=rows[k], calc=series(n,k);
    must(truth.size===calc.size,[n,k]);
    for(const [i,c] of truth){must(c===calc.get(i),[n,k,i,c,calc.get(i)]);cells++;}
    totals.push([...truth.values()].reduce((u,v)=>u+v,0));
  }
  console.log(n,totals.join(' '));
}
console.log('Verified nonzero joint cells:',cells);
}
{
// Direct bracket of the digit comparison at all dyadic endpoints.
'use strict';
// Compare all cuts i/2^m of every depth m=0..n and n=2..17.
// a[n][L] counts words of length n with P empty and initial run >= L.
// b[n][L] does the same for P a single forced zero, with no free digits.
// s[n] counts all P nonempty. The lower/upper bounds add
//   (i) A1 H_y; (ii) empty P; (iii) the exact-match candidates (9).
// For the lower bound an exact-match word at digit j needs only
// L >= m-j after the matching zero; w earlier ones shift L by w.
function GF(N,e){
  let t=Array.from({length:N+1},()=>Array(N+1).fill(0));
  // Returns A0 for e=1 and (1-x-x^3 w) A1 for e=0; v=u=1.
  function base(d){
    let k=2-e-d;
    for(let z=0;z<2;z++){
      let j=2*(2-d+(1-e)*z+e*d*z)-z, n=1+2*j+k;
      if(n<=N)t[n][j]++;
    }
  }
  function step(h,u){for(let n=h;n<=N;n++)for(let i=u;i<=n;i++)t[n][i]+=t[n-h][i-u]}
  base(0);
  for(let n=1;n<=N;n++)for(let i=0;i<=n;i++) t[n][i]+=t[n-1][i]+(n>=3&&i?t[n-3][i-1]:0);
  base(1);step(1,0);step(1,1);step(4,2);
  for(let n=0;n<=N;n++)for(let i=N-1;i>=0;i--)t[n][i]+=t[n][i+1];
  return t;
}
let N=17,a=GF(N,1),b=GF(N,0),s=b.map(r=>r[0]),checks=0,eq=0;
for(let n=1;n<=N;n++) s[n]+=s[n-1]+(s[n-3]||0);
for(let n=2;n<=N;n++){
 let d=2**n,top=d*n,R=new Int32Array(d+1),S=new Uint8Array(top+1),T=new Uint8Array(top+1);
 S[0]=1;
 for(let i=1;i<d;i*=2)for(let j=d-i;j<=top;j++)S[j]|=S[j-d+i];
 for(let i=1;i<=top;i*=2)for(let j=d/2;j+i<=top;j++)T[j+i]|=S[j];
 for(let j=d/2+1;2*j+1<=top;j++)if(T[j]&&!T[2*j+1])R[(2*j+1)%d]++;
 for(let j=1;j<=d;j++)R[j]+=R[j-1];
 if(a[n][0]+s[n]!==R[d])throw n;
 for(let m=0;m<=n;m++)for(let i=1;i<=2**m;i++){
   let truth=R[i*2**(n-m)],lt=a[n][m],ht=a[n][0],z=2**m-i,w=0;
   for(let j=1;j<=n+1;j++){
     let r=n-(j-1+2*w);
     if(r<0)break;
     if(j<=m&&(z>>(m-j)&1)){w++;continue;}
     let x=s[r-3]||0;
     lt+=x+b[r][Math.max(0,m-j-w)];
     ht+=x+b[r][0];
   }
   if(truth<lt||truth>ht)throw [n,m,i,truth,lt,ht];
   if(lt===ht)eq++;
   checks++;
 }
}
console.log('All exact dyadic brackets',checks,'of which forced equalities',eq);
}
