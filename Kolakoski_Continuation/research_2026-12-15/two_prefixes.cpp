// Exact interior omissions for one or more physical prefixes of W.
// Usage: two_prefixes word_index.bin height length [larger_length ...]
// All listed left and right boundary keys must have earlier interior hits
// to use the output directly as the omission set for W and K.
#include "directory.hpp"
#include "stream.hpp"
#include "driver_phase.hpp"
#include <array>
#include <ctime>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
constexpr int lanes=48;

struct Target {
    u64 n,limit;
    u32 after;
    std::vector<u32> edge;
    Target(directory::Index& ix,int h,u64 sites):n(sites) {
        // Locate the final cut at height h by promoting n-1 to
        // height 31. Use the smaller common right endpoint of W and K.
        u64 y=n-1;
        for(int j=h;j<ix.h;j++) y=ix.sum(y);
        assert(y<ix.cap);
        const size_t b=directory::before(ix.table,y);
        auto e=ix.image(ix.table[b].t,h);
        assert(e.x<=n-1);
        bool last=false;
        for(Byte d:ix.driver(e.t,ix.table[b+1].t)) {
            auto z=ix.dec.step(h,e.phase|d);
            if(e.x+z.first>=n) { last=true; break; }
            e.x+=z.first;
            e.phase=z.second;
            ++e.t;
        }
        assert(last && e.t>=8);
        limit=e.t-4;
        auto side=[&](u64 p,u64 q) {
            auto r=ix.image(p,h);
            for(Byte d:ix.driver(p,q)) {
                edge.push_back(r.phase|d);
                auto z=ix.dec.step(h,r.phase|d);
                r.x+=z.first;
                r.phase=z.second;
            }
            return r.x;
        };
        side(0,3);
        assert(side(limit,e.t+1)>=n);
        after=ix.image(limit,h).phase;
        std::fprintf(stderr,"%llu sites, interior [3,%llu), last full end %llu\n",
            (unsigned long long)n,(unsigned long long)limit,(unsigned long long)e.x);
    }
};

struct Scan {
    const int h;
    const u32 mask;
    const DriverPhase action;
    directory::Index& ix;
    ByteStream stream;
    LargeTable<u64> seen;
    size_t cursor=0;
    explicit Scan(int height,directory::Index& x):
        h(height),mask((2u<<height)-2),action(height),ix(x),seen((2u<<height)/64) {}
    void mark(u32 k) { seen[k>>6]|=1ull<<(k&63); }
    bool has(u32 k) const { return (seen[k>>6]>>(k&63))&1; }
    u32 start(size_t i) const { return ix.table[i].phase&mask; }

    void run(const Target& t) {
        const auto width=ix.step;
        assert(width%64==0 && !ix.irregular);
        const size_t last=t.limit/width;
        std::vector<u64> buf(lanes*(width/64));
        while(cursor<last) {
            int m=std::min<size_t>(lanes,last-cursor);
            u32 phase[lanes];
            for(int i=0;i<m;i++) {
                phase[i]=start(cursor+i);
                const auto base=(cursor+i)*width;
                for(u64 j=0;j<width;j+=64)
                    buf[(j/64)*lanes+i]=stream.chunk(base+j);
            }
            for(u64 j=0;j<width;j+=64) {
                u64* words=&buf[(j/64)*lanes];
                for(int a=0;a<64;a++) for(int i=0;i<m;i++) {
                    u32 k=phase[i]|(words[i]&1);
                    words[i]>>=1;
                    phase[i]=action.after(k);
                    if(cursor || i || j || a>=3) mark(k);
                }
            }
            for(int i=0;i<m;i++) assert(phase[i]==start(cursor+i+1));
            if(cursor/8192!=(cursor+m)/8192)
                std::fprintf(stderr,"%llu driver digits, CPU %.3f\n",
                    (unsigned long long)((cursor+m)*width),double(std::clock())/CLOCKS_PER_SEC);
            cursor+=m;
        }
        // Use a separate expansion for the last partial chunk. A later
        // target may process it again. The bitmap records membership.
        assert(cursor==last);
        u64 p=cursor*width;
        u32 phase=start(cursor);
        for(Byte d:ix.driver(p,t.limit)) {
            u32 k=phase|d;
            if(p++>=3) mark(k);
            phase=action.after(k);
        }
        assert(phase==t.after && p==t.limit);
        unsigned outside=0;
        for(u32 k:t.edge) if(!has(k)) {
            std::fprintf(stderr,"edge %u absent in interior\n",k);
            ++outside;
        }
        u64 lost=0;
        for(u32 i=0;i<seen.size();i++) for(u64 a=~seen[i];a;a&=a-1) {
            const u32 k=64*i+__builtin_ctzll(a);
            std::cout<<t.n<<','<<h<<','<<k<<'\n';
            lost++;
        }
        std::fprintf(stderr,"%llu sites, %llu missing, %u exposed edge keys, CPU %.3f\n",
            (unsigned long long)t.n,(unsigned long long)lost,outside,
            double(std::clock())/CLOCKS_PER_SEC);
        assert(!outside && std::cout.flush());
    }
};
}
int main(int argc,char** argv) {
    if(argc<4) return 2;
    const int h=std::stoi(argv[2]);
    if(h<5 || h>30) return 2;
    directory::Index ix(argv[1],21);
    std::vector<Target> inputs;
    for(int i=3;i<argc;i++) {
        const u64 n=std::stoull(argv[i]);
        if(n<2 || (!inputs.empty() && n<=inputs.back().n)) return 2;
        inputs.emplace_back(ix,h,n);
    }
    Scan scan(h,ix);
    std::cout<<"sites,height,key\n";
    for(const auto& t:inputs) scan.run(t);
}
