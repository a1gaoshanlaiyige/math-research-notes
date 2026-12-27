// Exact point counts for Zheng's quartic pencil at 5, 7, 11 and 13. See zheng-residues.md.
// g++ -std=c++17 -O3 -fopenmp zheng_count.cpp -o /tmp/qcount && /tmp/qcount
// Columns: p, extension degree, parameter residue, primitive H^2 trace.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <vector>
using U = std::uint64_t;
using W = __uint128_t;
U powmod(U x, U n, U m) {
    U y = 1;
    for (; n; n >>= 1, x = W(x)*x % m)
        if (n & 1) y = W(x)*y % m;
    return y;
}
U inv(U x, U p, U m) {
    assert(x%p);
    return powmod(x, m-m/p-1, m);
}
template<unsigned p, unsigned a> void traces() {
    std::array<U, 16> pp{1};
    for (unsigned i = 1; i < pp.size(); ++i) pp[i] = p*pp[i-1];
    constexpr unsigned prec = a+(p>=11 ? 2 : 3);
    const U q = pp[a], Q = q-1, M = pp[prec], iq = inv(Q,p,M);
    assert(M>42*q);
    const U B = pp[(prec+1)/2];
    // Morita gamma on one block, and its linear correction on later blocks.
    std::vector<U> G(B+1,1), H(B+1,0);
    for (U j = 0; j < B; ++j) {
        G[j+1] = M - U(W(G[j])*(j%p ? j : 1)%M);
        H[j+1] = (H[j] + (j%p ? inv(j,p,B) : 0)) % B;
    }
    assert(G[B]%B==1 && H[B]==0);
    for (U j = 0; j < B; ++j) H[j] = (H[j]*B + G[B]-1)%M;
    const U D = pp[5];
    std::vector<unsigned char> digits(D);
    for (U j = 1; j < D; ++j) digits[j] = digits[j/p]+j%p;
    // Every thread reduces its own sums modulo M. Their final sum fits in U.
    U sums[13]{};
    U accounted = 0;
    // One representative per orbit under s -> ps mod Q.
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic,65536) reduction(+:sums[:13], accounted)
    #endif
    for (U s = 1; s < Q; ++s) {
        unsigned mult = 1;
        U l = s*p%Q;
        while (l > s) { l = l*p%Q; ++mult; }
        if (l < s) continue;
        accounted += mult;
        const std::array<U,5> r{27*s%Q,36*(Q-s)%Q,12*s%Q,4*(Q-s)%Q,s};
        unsigned digit_sum = 0;
        for (U x:r) digit_sum += digits[x/D]+digits[x%D];
        assert(digit_sum%(p-1)==0);
        unsigned v = digit_sum/(p-1);
        assert(v >= a);
        unsigned shift = v-a+((r[2]==0 || 9*s%Q==0) ? a : 0);
        if (shift >= prec) continue;
        U mod = pp[prec-shift], prod = mult%mod;
        for (U x:r) {
            for (unsigned i=0; i<a; ++i, x=x*p%Q) {
                if (mod<=B) {
                    prod = (prod*(G[(x*(iq%mod))%mod]%mod))%mod;
                } else {
                    U y = W(x)*iq%M, j = y%B;
                    U correction = W(y/B)*H[j]%M;
                    U val = W(G[j])*(1+correction)%M;
                    prod = W(prod)*val%mod;
                }
            }
        }
        U term = pp[shift]*prod;
        U &sum = sums[s%(p-1)];
        sum = (sum + (v%2 ? M-term : term))%M;
    }
    assert(accounted==Q-1);
    for (U t=2; t<p; ++t) {
        U c = powmod(27*inv(256,p,p)%p,7,p);
        U teich = powmod(c*t%p, M/p, M);
        assert(powmod(teich,p-1,M)==1);
        U sum = q;
        for (unsigned j=0; j<p-1; ++j)
            sum = (sum + W(sums[j])*powmod(teich,j,M))%M;
        U z = W(M-sum)*iq%M;
        auto trace = std::int64_t(z) - (z>M/2 ? std::int64_t(M) : 0);
        assert(std::abs(trace)<=std::int64_t(21*q));
        std::cout << p << ' ' << a << ' ' << t << ' ' << trace << '\n';
    }
    std::cout << std::flush;
}
template<unsigned p, unsigned a=1> void extensions() {
    traces<p,a>();
    if constexpr (a<10) extensions<p,a+1>();
}
int main() {
    extensions<5>();
    extensions<7>();
    extensions<11>();
    extensions<13>();
}
