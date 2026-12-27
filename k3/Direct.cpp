// Direct enumeration for the quartic pencil. C++17. No trace file is read.
// Compile with c++ -O3 -std=c++17 Direct.cpp -o direct
// ./direct for all q <= 400000, or ./direct 3000 for a quick check.
// Output: p, extension degree, residue t, primitive trace.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U = std::uint32_t;
using L = std::int64_t;
using Byte = std::uint8_t;
using Hist = std::vector<Byte>;
void require(bool ok) {
    if (!ok) throw std::logic_error("finite field count invariant failed");
}
template<U P>
U plus(U x, U y) {
    U s=0;
    for (U base=1; x || y; x/=P,y/=P,base*=P)
        s += base*((x%P + y%P)%P);
    return s;
}
template<U P>
U scale(U x, U k) {
    U s=0;
    for(U base=1; x; x/=P,base*=P) s += base*((x%P * k)%P);
    return s;
}
template<U P>
void count(U a, U q) {
    // Find a basis by exhaustive testing of g^a = f(g). The orbit of 1
    // must run exactly once through all nonzero vectors. Hence every
    // nonzero element of this quotient ring is invertible.
    const U N=q-1, R=q/P;
    std::vector<U> powg(N), exponent(q), cell(N);
    std::vector<bool> hit(q);
    U f=1;
    for(;f<q;++f) {
        if (f%P==0) continue;
        std::fill(hit.begin(),hit.end(),false);
        std::array<U,P> s{};
        for(U j=0;j<P;++j) s[j]=scale<P>(f,j);
        U v=1,i=0;
        for(;i<N && v && !hit[v];++i){
            hit[v]=true;powg[i]=v;exponent[v]=i;
            v=plus<P>((v%R)*P,s[v/R]);
        }
        if(i==N && v==1)break;
    }
    require(f<q);
    const auto mult=[&](U x,U y)->U {
        return (x && y)?powg[(exponent[x]+exponent[y])%N]:0;
    };
    const auto cube=[&](U x)->U {return mult(x,mult(x,x));};
    U c=1;
    while(256*c%P!=27%P)++c;
    U c7=mult(c,cube(mult(c,c)));
    Hist A(q),B[2]={Hist(q),Hist(q)},D(q),E(q);
    // y = g^(2m+r). Substitute x=yu and z=g^(3m)v.
    // The left side becomes y^4 u^3(1-u)+g^(9m)(v^3+g^(3r)v).
    for(U u=0;u<q;++u){
        U h=cube(u);
        ++A[mult(h,plus<P>(1,scale<P>(u,P-1)))];
        for(U r=0;r<2;++r)++B[r][plus<P>(h,mult(powg[3*r%N],u))];
        // y=0 separately, so the two summands are -x^4 and z^3.
        ++D[scale<P>(mult(u,h),P-1)];
        ++E[h];
    }
    // Store the constant coefficient first for cyclic shifts by c^7 t.
    for(U i=0;i<N;++i)cell[i]=(powg[i]%P)*R+powg[i]/P;
    Hist left(q),right(q),ars(2*N),brs[2]={Hist(2*N),Hist(2*N)};
    for(U i=0;i<2*N;++i) {
        const U u=powg[i%N];
        ars[i]=A[u];
        for(U r=0;r<2;++r)brs[r][i]=B[r][u];
    }
    // Store right at the NEGATIVE of its field argument. Then the
    // required right entry has the same higher digits as the left.
    for(U u=0;u<q;++u){
        const U pos=u%P*R+u/P;
        left[pos]=D[u];right[pos]=E[scale<P>(u,P-1)];
    }
    std::array<L,P> sums{};
    auto tally=[&](U weight){
        for(U t=2;t<P;++t){
            U tmp=0;
            const U shift=c7*t%P;
            for(U b=0;b<P;++b) {
                auto x=left.data()+b*R;
                auto y=right.data()+((b+P-shift)%P)*R;
                for(U k=0;k<R;++k) tmp+=U(x[k])*U(y[k]);
            }
            require(tmp<=3*q);
            sums[t]+=L(weight)*tmp;
        }
    };
    tally(1);
    left[0]=A[0];
    U total=0;
    for(U i=0;i<N;++i){
        // Parameters lie in the prime field. A whole Frobenius orbit
        // of y contributes the same number of pairs, including short orbits.
        U j=i*P%N, len=1;
        while(j>i){j=j*P%N;++len;}
        if(j<i)continue;
        require(a%len==0);
        total+=len;
        const U r=i%2, m=i/2;
        const auto l=ars.data()+N-(4*i)%N;
        const auto h=brs[r].data()+N-((9*m+N/2)%N);
        right[0]=B[r][0];
        for(U k=0;k<N;++k) {
            left[cell[k]]=l[k];right[cell[k]]=h[k];
        }
        tally(len);
    }
    require(total==N);
    // The curve at w=0 contributes q+1 points.
    for(U t=2;t<P;++t) {
        const L tr=sums[t]-L(q)*q;
        require(-21*L(q)<=tr && tr<=21*L(q));
        std::cout<<P<<' '<<a<<' '<<t<<' '<<tr<<'\n';
    }
    std::cout.flush();
}
template<U P>
void run(U limit){
    for(U a=1,q=P;q<=limit;q*=P,++a)count<P>(a,q);
}
int main(int argc,char**argv) {
    U limit=argc==2?U(std::stoul(argv[1])):400000;
    require(argc<=2 && limit>=13 && limit<=400000);
    run<5>(limit);run<7>(limit);run<11>(limit);run<13>(limit);
}
