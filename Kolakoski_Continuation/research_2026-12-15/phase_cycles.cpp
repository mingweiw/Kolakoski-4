// Exact maximum cost / length on phase cycles.  The final pass checks
// both a potential and an attaining cycle for every ratio, with integers.
// ./phase_cycles 16 >cycles.csv
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <string>

namespace {
using namespace kola;
using i64 = std::int64_t;
using i128 = __int128;

struct Arc {
    u32 target;
    int delta;
    u32 length;
};
using Graph = std::vector<std::array<Arc,4>>;

Graph make_graph(int h) {
    Table t(h), u(h+1);
    u32 n=1u<<h;
    Graph g(n);
    for (u32 v=0; v<n; ++v) for (int j=0; j<2; ++j) {
        u32 e=(v<<1)+j;
        auto a=t.lookup(e);
        int delta=2*int(u.lookup(e).length)-3*int(a.length);
        u32 w=a.next>>1;
        g[v][j]={w,delta,a.length};
        g[w][j+2]={v,-delta,a.length};
    }
    for (u32 v=0; v<n; ++v) for (int j=0; j<4; ++j) {
        const auto e=g[v][j];
        assert(e.length && std::abs(e.delta)<=int(e.length));
        assert(g[e.target][j^2].target==v);
    }
    return g;
}

struct Solution {
    i64 num=-1, den=1;
    u32 source=0;
    std::string word;

    bool improve(i64 a,i64 b) const {
        return i128(a)*den>i128(num)*b;
    }
};

// Inspect the graph of last strict improvements, and keep the best
// cycle. Each vertex has at most one successor in this graph.
bool update(const Graph& g,const std::vector<int>& choice,Solution& best) {
    u32 n=g.size();
    std::vector<u32> seen(n,n);
    bool changed=false;
    for (u32 v=0; v<n; ++v) {
        if (seen[v]!=n) continue;
        u32 x=v;
        while (seen[x]==n && choice[x]>=0) {
            seen[x]=v;
            x=g[x][choice[x]].target;
        }
        if (seen[x]!=v) continue;
        u32 y=x;
        i64 a=0,b=0;
        do {
            auto e=g[y][choice[y]];
            a+=e.delta;
            b+=e.length;
            y=e.target;
        } while (y!=x);
        if (best.improve(a,b)) {
            i64 d=std::gcd(a,b);
            best.num=a/d;
            best.den=b/d;
            best.source=x;
            best.word.clear();
            do {
                best.word.push_back("12AB"[choice[y]]);
                y=g[y][choice[y]].target;
            } while (y!=x);
            changed=true;
        }
    }
    return changed;
}

Solution solve(const Graph& g,int degree) {
    u32 n=g.size();
    Solution best;
    std::vector<i128> f(n);
    std::vector<int> choice(n);
    for (;;) {
        std::fill(f.begin(),f.end(),0);
        std::fill(choice.begin(),choice.end(),-1);
        for (u32 pass=1; ; ++pass) {
            assert(pass<=n+16);
            bool improved=false;
            for (u32 v=0; v<n; ++v) for (int j=0; j<degree; ++j) {
                const auto e=g[v][j];
                i128 value=f[e.target]+i128(best.den)*e.delta-i128(best.num)*e.length;
                if (value>f[v]) {
                    f[v]=value;
                    choice[v]=j;
                    improved=true;
                }
            }
            if (!improved) {
                // Verify an upper bound for each edge separately.
                for (u32 v=0; v<n; ++v) for (int j=0; j<degree; ++j) {
                    const auto e=g[v][j];
                    assert(f[v]-f[e.target]>=i128(best.den)*e.delta-i128(best.num)*e.length);
                }
                // Verify a witness for the lower bound.
                assert(!best.word.empty() && best.num>=0 && best.den>0);
                u32 v=best.source;
                i64 a=0,b=0;
                for (char c : best.word) {
                    auto j=std::string("12AB").find(c);
                    assert(j<size_t(degree));
                    auto e=g[v][j];
                    a+=e.delta;
                    b+=e.length;
                    v=e.target;
                }
                assert(v==best.source && a* i128(best.den)==b* i128(best.num));
                return best;
            }
            if ((pass<=4 || pass%8==0) && update(g,choice,best)) break;
        }
    }
}
} // namespace

int main(int argc,char** argv) {
    assert(argc==2);
    int top=std::stoi(argv[1]);
    assert(0<=top && top<=20);
    std::cout<<"h,backwards,numerator,denominator,initial_phase,walk\n";
    Solution previous[2];
    for (int h=0; h<=top; ++h) {
        auto g=make_graph(h);
        for (int i=0; i<2; ++i) {
            auto b=solve(g,2+2*i);
            if (h) assert(!previous[i].improve(b.num,b.den));
            if (i) assert(!b.improve(previous[0].num,previous[0].den));
            std::cout<<h<<','<<i<<','<<b.num<<','<<b.den<<','<<b.source<<','
                     <<b.word<<'\n'<<std::flush;
            previous[i]=b;
        }
    }
}
