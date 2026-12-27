/* Exact counts in the uniform binary symplectic switching model.
 * The classification of all minimizers is an input from CLASSIFICATION.md.
 * Source and assumptions are documented in Cliques.md. No dependencies. */
const CliqueCounts = (() => {
  "use strict";
  const power = n => 1n << BigInt(n);
  function fraction(a,b) {
    if (b <= 0n || a < 0n) throw Error("bad probability");
    let x=a, y=b;
    while (y) [x,y]=[y,x%y];
    return [a/x,b/x];
  }
  function ratio([a,b]) {return b===1n ? String(a) : a+"/"+b;}
  function decimal([a,b],digits=7) {
    if(a===0n||b===1n)return String(a);
    if(!Number.isInteger(digits)||digits<2||digits>20)throw RangeError("digits");
    let e=String(a).length-String(b).length;
    if(e<0 && a*10n**BigInt(-e)<b || e===0 && a<b)e--;
    const scale=10n**BigInt(digits-1-e);
    let mantissa=String((2n*a*scale+b)/(2n*b));
    if(mantissa.length>digits){e++;mantissa=mantissa.slice(0,digits);}
    if(e>=0)return mantissa.slice(0,e+1)+"."+mantissa.slice(e+1);
    if(e>=-3)return "0."+"0".repeat(-e-1)+mantissa;
    return mantissa[0]+"."+mantissa.slice(1)+"e"+e;
  }
  // Extend a rank-r totally isotropic span. For the elliptic rule
  // also require Q=0. The quotient U^perp/U is elliptic in dimension 2(d-r).
  function red(n,d,elliptic) {
    const end=elliptic ? d-1 : d;
    let count=Array(end+1).fill(0n);
    count[0]=1n;
    for(let j=0;j<n;j++){
      const next=Array(end+1).fill(0n);
      for(let r=0;r<=Math.min(j,end);r++){
        const size=power(r), t=power(d-r);
        const allowed=elliptic ? (t*t-t)/2n : t*t;
        next[r]+=count[r]*size;
        if(r<end)next[r+1]+=count[r]*size*(allowed-1n);
      }
      count=next;
    }
    return count.reduce((a,b)=>a+b,0n);
  }
  // The Gram matrix of 2m vectors with all off-diagonal entries 1
  // is nonsingular. An odd final vector has a free component in the complement.
  function fairBlue(n,d) {
    const m=Math.floor(n/2);
    if (m>d) return 0n;
    let ways=1n;
    for(let j=0;j<m;j++){
      const w=power(2*(d-j));
      ways*=(w-1n)*(w/2n);
    }
    return n%2 ? ways*power(2*(d-m)) : ways;
  }
  // SECOND.md, section 4. In each two-step extension the first
  // residual vector must be nonzero. There is no such restriction at a last step.
  function ellipticBlue(n,d) {
    if (n>2*d+1)return 0n;
    let ways=1n;
    for(let m=0;2*m<n && m<d;m++){
      const t=power(d-m);
      const g=[-t,t,t,-t][m%4], b=(m+1)%2;
      const u=(t*t+(b?-g:g))/2n;
      if(n===2*m+1)return ways*u;
      const v=(t*t/2n-(b?g:0n))/2n;
      ways*=(u-(b?0n:1n))*v;
    }
    if(n===2*d+1 && d%2===0)return 0n;
    return ways;
  }
  function pair(r,b,den) {
    if(r<0n||b<0n||r+b>den)throw Error("count invariant");
    return {red:r,blue:b,den,prob: fraction(r+b,den)};
  }
  function evaluate(k,d) {
    if(!Number.isInteger(k)||!Number.isInteger(d)||k<2||k>64||d<1||d>16)
      throw RangeError("2 <= k <= 64, 1 <= d <= 16");
    const n=k-1,N=power(2*d),den=power(2*d*n);
    const fair=pair(red(n,d,false),fairBlue(n,d),den*power(n));
    const elliptic=pair(red(n,d,true),ellipticBlue(n,d),den);
    const a=fair.red+fair.blue, b=(elliptic.red+elliptic.blue)*power(n);
    const lower=a===b?"any":a<b?"fair":"elliptic";
    // This checks the two displayed candidates only. The full theorem,
    // including all other conditional distributions, is a separate argument.
    const rule=k===2?"any":k===3||(k===4&&d<=3)?"fair":"elliptic";
    if (rule!==lower)throw Error("candidate comparison failed");
    const best=rule==="elliptic"?elliptic:fair;
    const gap=fraction(a>b?a-b:b-a,fair.den);
    return {k,d,N,fair,elliptic,gap,rule,best:best.prob};
  }
  return Object.freeze({evaluate,ratio,decimal});
})();
if(typeof module!=="undefined" && module.exports)module.exports=CliqueCounts;
