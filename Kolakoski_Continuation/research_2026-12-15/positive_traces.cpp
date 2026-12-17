// Even return traces and a Hilbert--Schmidt norm for positive digit inputs.
// ./positive_traces height steps    (a step here reads two digits)
#include "tile.hpp"
#include <array>
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <string>

using namespace kola;
using Four = std::array<u32,4>;

static std::vector<Four> pairs(const Table& t, bool backwards) {
    // Restore the root bit (fixed here at 0). A vertex is just the suffix.
    const u32 n=1u<<(t.depth-1);
    std::vector<Four> moves(n);
    for (u32 x=0; x<n; ++x) for (u32 a=0; a<4; ++a) {
        const auto first=t.lookup(4*x+(a&1));
        const auto second=t.lookup(first.next+(a>>1));
        assert(!(second.next&3));
        const u32 y=second.next>>2;
        if (backwards) moves[y][a]=x;
        else moves[x][a]=y;
    }
    return moves;
}

int main(int argc,char**argv) {
    if (argc!=3) return 2;
    const int h=std::stoi(argv[1]), k=std::stoi(argv[2]);
    if (h<1 || h>23 || k<1 || k>11 || h-1+4*k>=64) return 2;
    const Table t(h);
    const u32 n=1u<<(h-1), m=1u<<(2*k);
    const auto f=pairs(t,false), b=pairs(t,true);
    for (u32 x=0; x<n; ++x)
        for (u32 a=0; a<4; ++a) assert(b[f[x][a]][a]==x);
    std::vector<u64> counts(2*k+1,0);
    std::vector<u32> bin(n), current(m), next(m);
    u64 collisions=0;
    for (u32 x=0; x<n; ++x) {
        current[0]=x;
        for (int i=1; i<=k; ++i) {
            const u32 length=1u<<(2*i-2);
            u32 walks=0;
            for (u32 j=0; j<length; ++j) {
                auto u=f[current[j]];
                for (u32 a=0; a<4; ++a) {
                    next[4*j+a]=u[a];
                    walks+=(u[a]==x);
                }
            }
            counts[i]+=walks;
            current.swap(next);
        }
        u64 pairs=0;
        for (u32 y:current) pairs+=bin[y]++;
        collisions+=m+2*pairs;
        current[0]=x;
        for (int i=1; i<=k; ++i) {
            const u32 length=1u<<(2*i-2);
            u64 walks=0;
            for (u32 j=0; j<length; ++j) {
                auto u=b[current[j]];
                for (u32 a=0; a<4; ++a) {
                    next[4*j+a]=u[a];
                    walks+=bin[u[a]];
                }
            }
            counts[k+i]+=walks;
            current.swap(next);
        }
        std::fill(bin.begin(),bin.end(),0);
        if ((x&8191)==8191)
            std::fprintf(stderr,"%u/%u CPU %.3f\n",x+1,n,double(std::clock())/CLOCKS_PER_SEC);
    }
    std::puts("height,pairs,paths,returns,collisions");
    for (int i=1; i<=2*k; ++i) {
        std::printf("%d,%d,%lu,%lu,",h,i,u64(n)<<(2*i),counts[i]);
        if (i==2*k) std::printf("%lu",collisions);
        std::puts("");
    }
}
