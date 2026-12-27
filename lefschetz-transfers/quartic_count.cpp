// Point counts for the chain quartic (see quartic-certificate.md).
// C++17 with unsigned __int128. Fixed domain p=5,7 and 1<=n<=10.
// Output rows: p n t trace_on_primitive_H2.  All arithmetic is exact.
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using U = std::uint64_t;
using I = std::int64_t;
using W = unsigned __int128;
void check(bool ok) { if (!ok) throw std::logic_error("count invariant"); }
U powi(U p, int n) { U a=1; while (n--) a*=p; return a; }
U mul(U a, U b, U m) {
    if (m <= 0xffffffffULL) return (a*b)%m; // arguments reduced modulo m
    return U((W(a)*b)%m);
}
U power(U a, U n, U m) {
    U b=1;
    for (a%=m; n; n>>=1, a=mul(a,a,m))
        if (n&1) b=mul(b,a,m);
    return b;
}

struct Counter {
    const int p,n,s;
    const U q,Q,M,B,invQ;
    std::vector<U> g,step;
    std::vector<int> ds;
    Counter(int prime, int degree):
        p(prime), n(degree), s(n+(p==5 ? 3 : 2)), q(powi(p,n)), Q(q-1),
        M(powi(p,s)), B(powi(p,(s+1)/2)), invQ(power(Q,M-M/p-1,M)),
        g(B+1),step(B+1),ds(B+1) {
        check(W(Q)*invQ < (W(1)<<64) && mul(Q,invQ,M)==1 && M>42*q);
        // g[j]=Gamma_p(j), step initially stores the harmonic prefix modulo B.
        g[0]=1;
        for (U j=0;j<B;j++) {
            g[j+1]=M-mul(g[j],j%p ? j : 1,M);
            step[j+1]=(step[j]+(j%p ? power(j,B-B/p-1,B) : 0))%B;
            ds[j+1]=ds[(j+1)/p]+int((j+1)%p);
        }
        check(step[B]==0 && g[B]%B==1);
        for (U j=0;j<B;j++)
            step[j]=mul(g[j],(g[B]-1+B*step[j])%M,M);
    }
    U gamma(U z) const {
        // Argument z/Q in Z_p. Gamma_p(j+B*y) is affine in y modulo M.
        U x=(z*invQ)%M, j=x%B;
        return (g[j]+step[j]*(x/B))%M;
    }
    U lift(U c) const { return power(c,M/p,M); }
    U neg(U a) const { return a ? M-a : 0; }
    U res(I x) const { return U((x%I(Q)+I(Q))%I(Q)); }

    template<std::size_t k> U gauss(const std::array<U,k>& a) const {
        // Product of k Gauss sums divided by q; indices sum to 0 mod Q.
        int w=0;
        for (U z:a) w+=ds[z%B]+ds[z/B];
        check(w%(p-1)==0);
        w/=p-1;
        int e=w-n;
        check(e>=0);
        if (e>=s) return 0;
        U f=powi(p,e), m=M/f, val=1;
        for (U z:a) for (int j=0;j<n;j++,z=z*p%Q)
            val=mul(val,gamma(z)%m,m);
        val*=f;
        return (k+w)%2 ? neg(val) : val;
    }

    U pair_count(int i, U c) const {
        // i=0,1,2 means x,y,z respectively is the unique zero coordinate.
        U total=Q-1; // two nonzero summands, trivial character
        auto add=[&](U a,U b) {
            if (!a && !b) return;
            U d=res(-I(a+b));
            check(d!=0);
            U t=mul(gauss<3>({a,b,d}),power(neg(lift(c)),d,M),M);
            if (i!=0 && a%2) t=neg(t);
            total=(total+t)%M;
        };
        if (i==0) {
            for (U b=0;b<Q;b+=Q/std::gcd<U>(Q,9)) add(res(-3*I(b)),b);
        } else {
            for (U a=0;a<Q;a+=Q/std::gcd<U>(Q,4))
                for (U b=0;b<Q;b+=Q/std::gcd<U>(Q,i==1 ? 3 : 1)) add(a,b);
        }
        return total;
    }
    U axis(U c,int d) const {
        U r=std::gcd<U>(d,Q);
        return power(c,Q/r,p)==1 ? r : 0;
    }
    void run() const {
        // Collect simultaneously for all c in F_p^*.
        std::array<U,7> sums{};
        U accounted=0;
        for (U a=1;a<Q;a++) {
            U b=a*p%Q, len=1;
            while (b>a) { b=b*p%Q; ++len; }
            if (b<a) continue; // only the smallest rotation
            accounted+=len;
            U term=gauss<5>({27*a%Q,res(-36*I(a)),12*a%Q,res(-4*I(a)),a});
            U &bucket=sums[a%(p-1)];
            bucket=(bucket+len*term)%M;
        }
        check(accounted==Q-1);
        for (int t=2;t<p;t++) {
            U c=power(27*power(256,p-2,p),7,p)*t%p;
            // (Q^4-1)/q = q^3 - 4q^2 + 6q - 4, computed before reduction.
            U torus=U((W(q)*q*q+4*W(q)*(M-q)+6*q-4)%M);
            for (int j=0;j<p-1;j++)
                torus=(torus+mul(sums[j],power(lift(c),j,M),M))%M;
            U count=q+1+axis(p-c,4)+axis(c,3)+mul(torus,invQ,M);
            for (int i=0;i<3;i++) count+=pair_count(i,c);
            I trace=I((count+M-(1+q+q*q)%M)%M);
            if (trace>I(M/2)) trace-=I(M);
            check(-21*I(q)<=trace && trace<=21*I(q));
            std::cout<<p<<" "<<n<<" "<<t<<" "<<trace<<"\n";
        }
        std::cout.flush();
    }
};
int main() {
    for (int p:{5,7}) for (int n=1;n<=10;n++) Counter(p,n).run();
}
