// Node 18+, no dependency or network. Run: node check-binary-jet-counts-v2.js
'use strict';
{
// Independent regression for the two equivalences. Plain JS; no packages.
// D is the largest allowed power, H strictly exceeds the enumeration bound.
function check(ok, why) { if (!ok) throw Error(why); }
let tested=0, witness=0, rejectedOld=0, first=0;
for(let n=2;n<=15;++n) {
  const d=2**n, D=d/2, H=32*d;
  const coin=Array.from({length:n},(_,i)=>d-2**i);
  const S=new Uint8Array(H+1), T=new Uint8Array(H+1);
  // Positive semigroup; S[0] stays zero. No digit test is used here.
  for(let h=1;h<=H;++h) {
    for(const v of coin) if(h===v || (h>v && S[h-v])) {
      S[h]=1; break;
    }
    for(let k=1;k<h;k*=2) if(S[h-k]) { T[h]=1; break; }
    const j=Math.ceil(h/d), t=j*d-h;
    let w=0, l=0, run=0, sum=0;
    for(let u=t,i=0;u>0;u=Math.floor(u/2),++i) {
      if(u%2) { ++w; ++run; sum+=coin[i]; }
      else run=0;
      if(run>l) l=run;
    }
    check(!!S[h]===(w<=j),'S at '+[n,h]);
    if(h>D) check(!T[h]===(w-l>=j),'T at '+[n,h]);
    if(w<=j) {
      const c=j-w;
      check(w+2*c===j+c && sum+2*c*D===h,'witness at '+[n,h]);
      ++witness;
      if(t<j && j+1>t+d) { ++rejectedOld; if(!first) first=h; }
    }
    ++tested;
  }
}
check(first===16,'smallest overflow at n=2');
// At d=4, h=40 the old construction would need 11 positive powers
// summing to 4. The new one uses 20 copies of 2 as the missing powers.
check(11>4 && 20*(4-2)===40,'reported counterexample');
console.log({tested,witness,rejectedOld,first});
}
{
// Supplementary check: the candidate last order passes all prefix tests.
for (let n=4; n<=35; ++n) {
  const d=2**n, a=Array.from({length:n-1},(_,i)=>i+1);
  const f=l=>n-l-Math.floor(n/(l+1)), r=Math.max(...a.map(f));
  const t=Math.min(...a.filter(l=>f(l)===r).map(l=>
    Array.from({length:r+l},(_,i)=>2**(i+Math.floor(i/l)))
         .reduce((x,y)=>x+y,0)));
  if (r*d-t<=d/2) throw n;
  for(let h=r*d-t; h>=d/2; h=Math.floor(h/2)) {
    let j=Math.ceil(h/d), u=(j*d-h).toString(2).split('0');
    if(h===d/2 || u.join('').length-Math.max(...u.map(x=>x.length))<j)
        throw n;
  }
}
console.log("Last-order prefix assertions passed for n=4..35.");
}
{
// Direct interval count and exact-layer comparison.
// Run as plain JavaScript (BigInt). M is only the check size.
const M=15;
const bit=k=>2**k, Z=()=>Array(M+1).fill(0n);
const ones=z=>z.toString(2).split('0').join('').length;
const tail=z=>z.toString(2).split('0').at(-1).length;
const score=z=>ones(z)-Math.max(...z.toString(2).split('0').map(s=>s.length));
function layer(a) {
  const q=bit(a), B=[Z(),Z(),Z()];
  for(let y=1;y<=q/2;++y) for(let z=0;z<q;++z)
    for(let e=0;e<=1;++e) for(let f=0;f<=1;++f) {
      const eta=+(y===q/2), c=ones(z)-e*tail(z);
      const v0=+(e===1&&f===1&&z===q-1), k=2-e-f;
      const b=a+1-eta+2*(q*(2-f+c+v0)-z-ones(y)+eta);
      if(b+k<=M) B[k][b+k]++;
    }
  for(let k=1;k<=2;k++) for(let j=0;j<k;j++)
    for(let i=1;i<=M;i++) B[k][i]+=B[k][i-1]+(B[k][i-2*q+1]||0n);
  const u=B[0].map((x,i)=>x+B[1][i]+B[2][i]);
  for(const k of [1,1,2*q]) for(let i=k;i<=M;i++) u[i]+=u[i-k];
  return u;
}
const G=[];
for(let a=1;bit(a)<2*M;++a) G.push(layer(a));
function longest(n) {
  let total=0n;
  for(let b=1;b<=n;++b) {
    const u=[1n];
    for(let m=1;m<=n;++m)
      u[m]=m<b ? (1n<<BigInt(m)) : u.slice(m-b,m).reduce((x,y)=>x+y,0n);
    total+=(1n<<BigInt(n))-u[n];
  }
  return total;
}
for(let n=2;n<=M;++n) {
  const d=bit(n), D=d/2, H=n*d;
  const S=new Uint8Array(H+1), diff=new Int32Array(H+2);
  S[0]=1;
  for(let i=0;i<n;++i)
    for(let v=d-bit(i),h=v;h<=H;++h) S[h]|=S[h-v];
  for(let h=D;h<=H;++h) if(S[h])
    for(let s=1;s*h<H;s*=2) for(let y=1;s*h+y<=H;y*=2) {
      const b=s*h+y;
      diff[b]++; diff[Math.min(H+1,b+s)]--;
    }
  let live=0, good=0, last=0, miss=0, first=0, layers=G.map(()=>0);
  for(let N=1;N<=H;++N) {
    live+=diff[N];
    if(!live) {++good; last=N;}
    const j=Math.ceil(N/d), pass=score(j*d-N)>=j;
    if(!live&&!pass&&(N>D||ones(N)!==1)) throw 'boundary';
    if(live&&pass) {
      ++miss; if(!first) first=N;
      for(let a=1;bit(a)*D<=N;++a) {
        const h=Math.floor(N/bit(a)), i=Math.ceil(h/d);
        if(h===D) throw 'unreachable endpoint';
        if(score(i*d-h)<i) {++layers[a-1];break;}
      }
    }
  }
  if(G.some((u,i)=>u[n]!==BigInt(layers[i]))) throw 'layer';
  if(miss!==layers.reduce((x,y)=>x+y,0)) throw 'total';
  if(BigInt(good+miss-n)!==BigInt(n*d/2)-longest(n)) throw 'expectation';
  if(first!==(n>=5?d+5:0)) throw "first misclassification";
  const expected=[2,4,9,22,57,147,372,918,2207,5190,11979,27232,61127,135765];
  if(good!==expected[n-2]) throw 'table';
  console.log(n,good,last,miss,layers,first);
}
}
