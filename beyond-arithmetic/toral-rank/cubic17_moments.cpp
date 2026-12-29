// Reproduce the closed-walk table in CUBIC17.md using C++17, no external libraries.
// Vertices and edges are numbered on their first appearance in the walk.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Int = std::int64_t;
using Graph = std::string; // sorted pairs of endpoints u<v, encoded as letters
using Shape = std::vector<int>;
using Table = std::map<Graph, Int>;
constexpr int n = 11; // a connected graph with at most 10 edges
using Vec = std::array<int, n>;
using Bits = std::array<int, 1 << 10>;

void require(bool good) {
    if (!good) throw std::logic_error("walk or arithmetic invariant failed");
}

void add(Int &dest, Int term, int factor=1) {
    const Int lim = std::numeric_limits<Int>::max();
    require(factor >= -1 && factor <= 3);
    if (!factor) return;
    require(term <= lim/std::abs(factor) && term >= -lim/std::abs(factor));
    term *= factor;
    require(term >= 0 ? dest <= lim-term : dest >= -lim-term);
    dest += term;
}

class Enumeration {
    Vec side{}, deg{}, from{}, to{};
    std::array<Vec, n> index{}; // one plus edge index, or zero
    std::array<Int, n> coeff{}, closed{};
    Bits ones{};
    std::array<Table, n+1> terms;
    std::map<Shape, Int> result;

    void visit(int length, int v, int vertices, int edges, int odd, int sign) {
        if (!odd) {
            require(v == 0 && length%2 == 0);
            ++closed[length/2];
            Graph code;
            for (int a=0; a<vertices; ++a)
                for (int b=a+1; b<vertices; ++b)
                    if (index[a][b]) {
                        code += char('A'+a);
                        code += char('A'+b);
                    }
            require(int(code.size()) == 2*edges);
            add(terms[vertices][code], sign*coeff[length/2]*(1024>>edges));
        }
        if (length == 20) return;
        auto step = [&](int i, int w, int nv, int ne) {
            int after = odd ^ (1<<i);
            if (ones[after] > 19-length) return;
            // Commutations with currently odd edges of larger index.
            int parity = ones[odd>>(i+1)]%2;
            visit(length+1, w, nv, ne, after, parity ? -sign : sign);
        };
        // An old edge must alternate its direction at each occurrence.
        for (int w=0; w<vertices; ++w) if (index[v][w]) {
            int i = index[v][w]-1;
            if ((from[i] == v) != bool(odd & (1<<i)))
                step(i, w, vertices, edges);
        }
        if (deg[v]==3 || edges==10 || ones[odd]>18-length) return;
        // A new edge either joins two old vertices or introduces one new one.
        require(vertices < n);
        for (int w=0; w<=vertices; ++w) {
            if (w==vertices) side[w]=1-side[v];
            if (side[w]==side[v] || deg[w]==3 || index[v][w]) continue;
            from[edges]=v;
            to[edges]=w;
            index[v][w]=index[w][v]=edges+1;
            ++deg[v]; ++deg[w];
            step(edges, w, vertices+(w==vertices), edges+1);
            --deg[v]; --deg[w];
            index[v][w]=index[w][v]=0;
        }
    }

    // Canonicalize a connected leafless bipartite graph. Number the smaller
    // side in every possible order, sorting the masks of the other side.
    static Shape canonical(const Vec &adj, const Vec &colour, int vertices) {
        std::vector<int> a,b;
        for (int i=0; i<vertices; ++i) (colour[i] ? a : b).push_back(i);
        if (a.size()>b.size()) a.swap(b);
        require(!a.empty() && a.size()<=5 && b.size()<=5);
        Shape best;
        const int choices = (a.size()==b.size() ? 2 : 1);
        for (int c=0; c<choices; ++c) {
            do {
                Shape masks;
                for (int w:b) {
                    int z=0;
                    for (size_t j=0; j<a.size(); ++j)
                        if (adj[w] & (1<<a[j])) z |= 1<<j;
                    masks.push_back(z);
                }
                std::sort(masks.begin(), masks.end());
                if (best.empty() || masks<best) best=masks;
            } while (std::next_permutation(a.begin(), a.end()));
            a.swap(b);
        }
        return best;
    }

    void reduce(const Graph &g, Int z, int vertices) {
        if (z==0) return;
        if (vertices==1) {
            require(g.empty());
            add(result[{}],z);
            return;
        }
        Vec adj{}, degree{}, colour{};
        for (size_t j=0; j<g.size(); j+=2) {
            int u=g[j]-'A', v=g[j+1]-'A';
            require(0<=u && u<v && v<vertices && !(adj[u]&(1<<v)));
            adj[u]|=1<<v; adj[v]|=1<<u;
            ++degree[u]; ++degree[v];
        }
        colour[0]=1;
        for (int pass=0; pass<vertices; ++pass)
            for (int i=0; i<vertices; ++i) if (colour[i])
                for (int j=0; j<vertices; ++j) if (adj[i] & (1<<j)) {
                    require(!colour[j] || colour[j]==-colour[i]);
                    colour[j]=-colour[i];
                }
        int leaf=-1;
        for (int i=0; i<vertices; ++i) {
            require(degree[i]>=1 && degree[i]<=3 && colour[i]!=0);
            if (degree[i]==1) leaf=i;
            colour[i]=(colour[i]+1)/2;
        }
        if (leaf<0) {
            add(result[canonical(adj,colour,vertices)],z);
            return;
        }
        int u=0;
        while (!(adj[leaf]&(1<<u))) ++u;
        adj[u]^=1<<leaf;
        // Delete the leaf, optionally joining its parent to an old vertex.
        auto code = [&](int extra) {
            Graph out;
            for (int i=0; i<vertices; ++i) if (i!=leaf)
                for (int j=i+1; j<vertices; ++j) if (j!=leaf) {
                    if ((adj[i]&(1<<j)) || (i==u && j==extra) || (j==u && i==extra)) {
                        out+=char('A'+i-(i>leaf));
                        out+=char('A'+j-(j>leaf));
                    }
                }
            return out;
        };
        add(terms[vertices-1][code(-1)],z,4-degree[u]);
        for (int w=0; w<vertices; ++w)
            if (w!=leaf && colour[w]!=colour[u] && degree[w]<3 && !(adj[u]&(1<<w)))
                add(terms[vertices-1][code(w)],z,-1);
    }
public:
    void run() {
        coeff[0]=1;
        for (int j=1; j<=5; ++j) for (int rep=0; rep<2; ++rep)
            for (int i=10; i>=0; --i) coeff[i]=j*coeff[i]-(i ? coeff[i-1] : 0);
        for (int i=1; i<1024; ++i) ones[i]=ones[i/2]+i%2;
        visit(0,0,1,0,0,1);
        for (int v=n; v>=1; --v) {
            for (const auto &p:terms[v]) reduce(p.first,p.second,v);
            terms[v].clear();
        }
        std::cout<<"walks";
        for (Int count:closed) std::cout<<' '<<count;
        std::cout<<'\n';
        for (const auto &p:result) if (p.second) {
            if (p.first.empty()) std::cout<<"root ";
            else for (int v:p.first) std::cout<<v<<' ';
            std::cout<<p.second<<'\n';
        }
    }
};

int main() {
    Enumeration().run();
}
