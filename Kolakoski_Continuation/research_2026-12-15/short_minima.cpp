// Enumerate short minimum representatives of height h for terminals
// 0 and 2. The two cases share exactly the same padded interiors.
// Usage: ./short_minima h last_length [full]. Limits are inclusive.
// Check every length count against an independent complete histogram.
#include <array>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <algorithm>
#include <cassert>
#include <cstdint>
#ifdef NDEBUG
#error Preserve assertions
#endif
namespace {
using u32=std::uint32_t;
using u64=std::uint64_t;
using Word=std::vector<u64>;

// For a letter bit x the corresponding run length is 1+x. An image of
// 16 input letters has at most 32 bits. Every full chunk starts at 2.
struct Chunk {u32 bits,length;};
std::array<Chunk,65536> table;

inline u32 prefix(const Word& a,u32 n,bool flip) {
    u32 count=0,i=0;
    while(i+64<=n) {
        count+=__builtin_popcountll(a[i/64]);
        i+=64;
    }
    if(n!=i) count+=__builtin_popcountll(a[i/64]&((1ull<<(n-i))-1));
    return flip?n-count:count;
}
inline void padded(const Word& a,u32 n,bool flip,Word& next,u32 end) {
    next.assign(end/64+2,0);
    u32 p=1; // first letter is 1
    const u32 all=flip?65535:0;
    for(u32 i=0;i<n;i+=16) {
        const u32 x=(u32(a[i/64]>>(i%64))&65535)^all;
        const auto z=table[x];
        const u32 len=(n-i>=16)?z.length:n-i+__builtin_popcount(x&((1u<<(n-i))-1));
        const u64 y=z.bits&((1ull<<len)-1);
        next[p/64]|=y<<(p%64);
        if((p%64)+len>64) next[p/64+1]|=y>>(64-p%64);
        p+=len;
    }
    assert(p+1==end);
    next[p/64]|=u64((n+1)&1)<<(p%64);
}
struct Point {u64 phase;u32 gap,first;};
using State=std::array<Point,4>;

struct Search {
    int H;
    u32 bottom;
    std::array<Word,32> buf;
    std::array<u32,33> cap{};
    std::array<u64,33> counts{};
    Search(int h,u32 m,bool full):H(h),bottom(m) {
        for(u32 x=0;x<table.size();++x) {
            u32 t=0,b=0;
            for(u32 i=0;i<16;++i) {
                u32 r=1+((x>>i)&1);
                if(!(i&1)) b|=((1u<<r)-1)<<t;
                t+=r;
            }
            table[x]={b,t};
        }
        cap[H]=m>=2?m-2:0;
        for(int i=H-1;i>=1;--i) {
            if(full) {cap[i]=bottom;continue;}
            const u64 v=cap[i+1]>=2?cap[i+1]-2:0;
            // Universal digit inequalities, applied before the two guards.
            cap[i]=std::min((v*480+23971)/719,(v*16384+25151710)/24575);
        }
    }

    void visit(int i,u32 n,bool flip,const State& v) {
        assert(1<=i && i<H && n<=cap[i]);
        ++counts[i];
        const auto& word=buf[i];
        const u32 len=n+prefix(word,n,flip)+2;
        if(len>cap[i+1])return;
        if(i+1<H) padded(word,n,flip,buf[i+1],len);
        State base;
        for(int z=0;z<4;++z) {
            auto [p,g,a]=v[z];
            assert(g<=n+1);
            u32 gap=(!g)?(1-a):(g+1+prefix(word,g-1,flip));
            base[z]={p|(u64(g&1u)<<(i+1)),gap,1-a};
        }
        for(u32 f:{0u,1u}) {
            State out;
            for(int z=0;z<4;++z) {
                auto [p,g,a]=base[z];
                out[z]={p^(u64(f)<<(i+1)),g,a^f};
            }
            if(i+1==H) {
                ++counts[H];
                for(int z=0;z<4;++z) {
                    auto [p,g,a]=out[z];
                    assert(len+2<=bottom);
                    std::printf("%d,%lu,%d,%u,%u\n",H,p,z<2?0:2,len+2,g);
                }
            } else visit(i+1,len,f,out);
        }
    }
    void run() {
        State initial{{{0,1,1},{2,1,0},{0,0,0},{2,0,1}}};
        std::puts("height,phase,seed,minimum,margin");
        visit(1,0,false,initial);
        for(int i=1;i<=H;++i)
            std::fprintf(stderr,"%d,%u,%lu\n",i,cap[i],counts[i]);
        std::fprintf(stderr,"%lu codes, CPU %.3f\n",4*counts[H],double(std::clock())/CLOCKS_PER_SEC);
    }
};
}
int main(int argc,char** argv) {
    if(argc<3 || argc>4 || (argc==4 && std::strcmp(argv[3],"full")))return 2;
    int h=std::atoi(argv[1]),m=std::atoi(argv[2]);
    if(h<2 || h>32 || m<2 || m>(1<<24))return 2;
    Search(h,m,argc==4).run();
}
