// Distinct projections of infinite maximal-period sets at all rotations
// of w_j. Encode each binary decision tree through 7 pairs by 127 bits.
// See rotation_trees.md. Usage: rotation_trees max_j
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cinttypes>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif
namespace {
using kola::u32;
using kola::u64;
using Word=std::vector<unsigned char>;
using Key=std::pair<u64,u64>;
constexpr int R=7,H=2*R;
constexpr unsigned P=1u<<H, N=1u<<(R-1);
using State=std::array<u32,N>;
// First word in a key has 1+2+4+8+16+32 bits, left aligned.
// The second one has the remaining 64. A bit at address u is the
// xor of the two new colors after the earlier free bits u.
u32 step[2][P];
u64 add[R][P];

void init() {
    kola::Table tab(H);
    for (u32 v=0;v<P;++v) {
        for (u32 x=0;x<2;++x) step[x][v]=tab.lookup(2*v+x).next>>1;
        unsigned free=0;
        for (unsigned s=0;s<R;++s) {
            const unsigned width=1u<<s;
            const unsigned first=(s==R-1 ? 0 : width-1);
            u64 flag=((v^(v>>1))>>(2*s))&1;
            add[s][v]=flag<<(63-first-free);
            if ((v>>(2*s))&1) free+=width;
        }
    }
}

Word lift(const Word& w,unsigned times) {
    Word v;
    v.reserve(w.size()*times*2);
    unsigned c=0;
    for (unsigned t=0;t<times;++t) for (auto x:w) {
        v.push_back(c);
        if (x) v.push_back(c);
        c^=1;
    }
    assert(c==0);
    return v;
}

Key key(const State& rays) {
    Key k{};
    for (unsigned s=0;s<R;++s) {
        u64& t=(s==R-1 ? k.second : k.first);
        for (unsigned i=0;i<(1u<<s);++i) t|=add[s][rays[i]];
    }
    return k;
}
void run(int j,const Word& w) {
    // The all-1 ray lies in the maximal-period set at the original seam.
    // Its first 2^(s-1) iterates cover all earlier free bits at pair s.
    State rays;
    u32 v=0;
    for (unsigned i=0;i<2*N;++i) {
        if (i<N) rays[i]=v;
        else assert((v^rays[i-N])==(3u<<(H-2)));
        for (auto x:w) v=step[x][v];
    }
    assert(v==0);
    for (unsigned s=0;s<R;++s) {
        u64 seen=0;
        for (unsigned i=0;i<(1u<<s);++i) {
            unsigned u=0;
            for (unsigned k=0;k<s;++k) u|=((rays[i]>>(2*k))&1)<<k;
            assert(!(seen&(1ull<<u)));
            seen|=1ull<<u;
        }
    }
    std::vector<Key> codes;
    codes.reserve(w.size());
    for (auto x:w) {
        codes.push_back(key(rays));
        for (auto& a:rays) a=step[x][a];
    }
    assert(key(rays)==codes[0]);
    std::sort(codes.begin(),codes.end());
    for (int s=1;s<=R;++s) {
        const u64 mask=~0ull<<(64-((1u<<std::min(s,R-1))-1));
        u64 classes=0,peak=0,single=0,square=0;
        for (size_t lo=0,hi;lo<codes.size();lo=hi) {
            const auto k=codes[lo];
            hi=lo+1;
            while (hi<codes.size() && !((codes[hi].first^k.first)&mask)
                   && (s<R || codes[hi].second==k.second)) ++hi;
            const u64 count=hi-lo;
            peak=std::max(peak,count);
            ++classes;
            single+=count==1;
            square+=count*count;
        }
        std::printf("%d,%d,%zu,%" PRIu64 ",%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",
            j,s,w.size(),classes,peak,single,square);
    }
    std::fflush(stdout);
    std::fprintf(stderr,"j %d CPU %.3f\n",j,double(std::clock())/CLOCKS_PER_SEC);
}
}
int main(int argc,char** argv) {
    if (argc!=2 || std::stoi(argv[1])<0 || std::stoi(argv[1])>12) {
        std::fprintf(stderr,"usage: rotation_trees max_j (0..12)\n");
        return 2;
    }
    int last=std::stoi(argv[1]);
    init();
    std::puts("j,pairs,length,trees,max_fibre,singletons,squares");
    Word w{0};
    for (int j=0;j<=last;++j) {
        if (j) w=lift(lift(w,2),1);
        run(j,w);
    }
}
