const U=10n**120n, err=[-1n,1n];
const C=n=>[U*BigInt(n),U*BigInt(n)], A=(x,y)=>[x[0]+y[0],x[1]+y[1]],
  N=x=>[-x[1],-x[0]], B=(x,y)=>A(x,N(y)), Z=C(0), O=C(1);
const low=(a,b)=>a/b-(a%b<0n?1n:0n), hi=(a,b)=>-low(-a,b);
function op(x,y,div){
  if(div&&y[0]<=0n)throw Error('den');
  let l,h;
  for(const a of x) for(const b of y){
   let n=div?a*U:a*b,d=div?b:U;
   let p=low(n,d),q=hi(n,d);
   if(l===undefined||p<l)l=p;if(h===undefined||q>h)h=q;
  }
  return [l,h];
}
const M=(x,y)=>op(x,y,false), D=(x,y)=>op(x,y,true),
  T=(x,n)=>[x[0]*BigInt(n),x[1]*BigInt(n)],
  V=(x,n)=>[low(x[0],BigInt(n)),hi(x[1],BigInt(n))],
  pow=(x,n)=>n?M(x,pow(x,n-1)):O;
function R(i){
  let t=i<0?O:V(C(10**(i+1)),i+1),s=t;
  for(let j=1;j<=1500;j++){t=V(T(t,1000),3*j+i+1);s=A(s,t)}
  return [s[0],s[1]+t[1]];
}
const ex=R(-1),r=i=>A(D(R(i),ex),D(O,ex).map((x,j)=>j?x:0n));
const nu=D(r(1),r(0)), h=12, L=28, n=260;
function inv(t){
  let u=pow(t,3),a=Z,b=Z;
  for(let j=0;j<2;j++){
   let y=j?N(M(t,nu)):O;
   for(let i=0;i<=300;i++){
     let m=j+3*i;
     if(i)y=V(M(y,u),m*(m-1));
     let z=(m%4<2)?y:N(y);
     if(m%2)b=A(b,z);else a=A(a,z);
   }
  }
  a=A(a,err);b=A(b,err);
  let d=A(M(a,a),M(b,b));
  return [D(a,d),N(D(b,d))];
}
const fit=(a,b)=>a[0]>=-b&&a[1]<=b;
function check(z){if(!z)throw Error('bound')}
check(nu[0]*10n>7n*U&&nu[1]*4n<3n*U);
let f=Array(n+5).fill(Z),r0=Z;
const ab=x=>-x[0]>x[1]?-x[0]:x[1];
for(let p=0;p<=h*L;p++){
  let t=V(C(p),h),[a,b]=inv(t),q=V(C(p?2:1),h);
  if(p===h*L)check([a,b].every(x=>fit(x,10n**91n)));
  let z=ab(a)+ab(b);
  r0=A(r0,M(M(q,[z,z]),A(O,pow(t,4))));
  for(let i=0;i<=n+4;i++){
   f[i]=A(f[i],M(q,[a,b,N(a),N(b)][i%4]));
   q=V(T(M(q,t),8),3*(i+1));
  }
}
check(r0[1]<103n*U);
let H=[];
for(let k=0;k<=4;k++){
  H.push(f.slice(0,n+1));
  f=f.slice(1).map((x,j)=>V(T(x,3*(j+1)),8));
}
function mul(P,Q){
  let R=Array(P.length+Q.length-1).fill(Z);
  for(let [i,x] of P.entries())for(let [j,y] of Q.entries())
   R[i+j]=A(R[i+j],M(x,y));
  return R;
}
let P=Array(4*n+1).fill(Z);
for(let [k,i,j,l,m] of [[-1,0,0,0,4],[4,0,0,1,3],[3,0,0,2,2],
                          [-12,0,1,1,2],[6,1,1,1,1]]){
  let Q=mul(mul(H[i],H[j]),mul(H[l],H[m]));
  P=P.map((x,r)=>A(x,k<0?N(T(Q[r],-k)):T(Q[r],k)));
}
let a2=mul(H[0],H[0]),a4=mul(a2,a2);
for(let small of [false,true])for(let sign of [-1,1]){
  let bs=Array(P.length).fill(0n),G=1n,E=1n;
  for(let [i,x] of P.entries()){
   if(small)x=B(x,V(T(a4[i],3),10));
   let a=low(G*(sign<0&&i%2?-x[1]:x[0]),E),b=1n;
   if(small){G*=27n;E*=64n}
   for(let j=i;j<=4*n;j++){
     bs[j]+=a*b;
     b=b*BigInt(4*n-j)/BigInt(j-i+1);
   }
  }
  let b=1n,m=10n**130n;
  for(let j=0;j<=4*n;j++){
   let y=low(bs[j],b);
   if(y<m)m=y;
   b=b*BigInt(4*n-j)/BigInt(j+1);
  }
  console.log(String(low(m*(small?10n**6n:10n**14n),U)));
}
let [a,b,c]=H.map(p=>A(p[0],T(err,10n**101n)));
let v=D(B(M(b,b),M(a,c)),M(a,a)),s=D(O,T(pow(v,3),32));
for(let x of [v,s])
  console.log(String(low(x[0],10n**103n)),String(hi(x[1],10n**103n)));
