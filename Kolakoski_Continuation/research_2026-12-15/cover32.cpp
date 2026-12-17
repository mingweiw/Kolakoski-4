// Missing keys at height h in W[0:2*3^(h+2)].
// Usage: cover32 REGULAR_INDEX EXTENDED_INDEX h [reverse]
// Bit 32 is a real phase bit at height 32. Use 64-bit keys throughout.
#include "directory.hpp"
#include "phase_pair.hpp"
#include "stream.hpp"
#include <cstdio>
#include <ctime>
#include <random>
#include <string>
#ifdef NDEBUG
#error Keep assertions
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
constexpr int lanes=48;
struct Pass {
    int h;
    u64 mask,n,limit=0,stop_phase=0;
    directory::Index& ix;
    const PhasePair action;
    ByteStream w;
    LargeTable<u64> seen;
    std::vector<u64> edges;

    u64 phase(const directory::Cut& e) const {
        return (e.phase|((1-e.x%2)<<(ix.h+1)))&mask;
    }
    Pass(int h,directory::Index& index,directory::Index& other):
        h(h),mask((2ull<<h)-2),n(size_at(h+2)),ix(index),
        action(h),seen((2ull<<h)/64) {
        assert(!ix.irregular && ix.h==31 && other.h==ix.h && ix.step%64==0);
        std::mt19937_64 random(7821);
        for(u64 i=0;i<65536;++i) {
            u64 k=(h<16?i:random())&(mask+1);
            auto z=ix.dec.step(h,k);
            assert(action.after(k)==z.second);
            assert((action.after((z.second^mask)|(k&1))^mask)==(k&mask));
        }
        std::fprintf(stderr,"Verified height %d action. CPU %.3f\n",h,
                     double(std::clock())/CLOCKS_PER_SEC);
        // A cut one row higher is S^31(S(t)), obtained from the
        // extended index. The phase of every regular checkpoint follows
        // from the parity of its known S^31(t).
        auto image=[&](u64 t) {
            if(h<=ix.h)return ix.image(t,h).x;
            assert(ix.rank_small(t)<=other.top);
            return other.cut(ix.rank_small(t));
        };
        u64 lo=0,hi=std::min<u64>(ix.top,20ull<<h);
        assert(image(hi)>=n);
        while(lo+1<hi) {
            auto mid=(lo+hi)/2;
            if(image(mid)<n)lo=mid;else hi=mid;
        }
        assert(lo>8 && hi<=ix.top);
        limit=lo-4;
        auto side=[&](u64 a,u64 b) {
            u64 y=image(a);
            u64 v=phase(ix.at_cut(a));
            if(a)stop_phase=v;
            for(Byte d:ix.driver(a,b)) {
                edges.push_back(v|d);
                auto z=ix.dec.step(h,v|d);
                assert(z.second==action.after(v|d));
                y+=z.first;
                v=z.second;
            }
            assert(v==phase(ix.at_cut(b)) && y==image(b));
            return y;
        };
        side(0,3);
        auto y=side(limit,hi);
        assert(y>=n && image(lo)<n);
        if(h==32)assert(other.sum(ix.cut(lo))==image(lo));
        std::fprintf(stderr,"%lu sites, interior [3,%lu), last cut %lu, cover %lu, CPU %.3f\n",
                     n,limit,image(lo),y,double(std::clock())/CLOCKS_PER_SEC);
        for(auto v:edges)std::fprintf(stderr,"Reserved %lu\n",v);
    }
    void mark(u64 k) {seen[k>>6]|=1ull<<(k&63);}
    bool has(u64 k) const {return (seen[k>>6]>>(k&63))&1;}
    template<bool reverse>
    void run() {
        const u64 width=ix.step;
        std::vector<u64> block(lanes*(width/64));
        const size_t last=limit/width;
        for(size_t b=0;b<last;b+=lanes) {
            int m=std::min<size_t>(lanes,last-b);
            u64 z[lanes];
            for(int i=0;i<m;i++) {
                z[i]=phase(ix.table[b+i+int(reverse)]);
                for(u64 j=0;j<width;j+=64)
                    block[(j/64)*lanes+i]=w.chunk((b+i)*width+j);
            }
            for(u64 j=0;j<width;j+=64) {
                const u64 base=reverse?width-64-j:j;
                auto* row=block.data()+(base/64)*lanes;
                for(int a=0;a<64;a++) for(int i=0;i<m;i++) {
                    const u64 d=reverse?row[i]>>63:row[i]&1;
                    if(reverse)row[i]<<=1;else row[i]>>=1;
                    if(reverse)z[i]=action.after((z[i]^mask)|d)^mask;
                    if(b || i || base || (reverse?63-a:a)>=3)mark(z[i]|d);
                    if(!reverse)z[i]=action.after(z[i]|d);
                }
            }
            for(int i=0;i<m;i++)assert(z[i]==phase(ix.table[b+i+int(!reverse)]));
            if(b/16384!=(b+m)/16384)std::fprintf(stderr,"%lu drivers, CPU %.3f\n",
                 (b+m)*width,double(std::clock())/CLOCKS_PER_SEC);
        }
        u64 p=last*width;
        auto tail=ix.driver(p,limit);
        u64 z=reverse?stop_phase:phase(ix.table[last]);
        if(reverse) {
            for(size_t i=tail.size();i-->0;) {
                z=action.after((z^mask)|tail[i])^mask;
                if(p+i>=3)mark(z|tail[i]);
            }
            assert(z==phase(ix.table[last]));
        } else {
            for(Byte d:tail) {
                if(p++>=3)mark(z|d);
                z=action.after(z|d);
            }
            assert(z==stop_phase);
        }
        for(u64 e:edges)assert(has(e));
        std::puts("sites,height,key");
        u64 lost=0,pairs=0,lower=0;
        for(u64 i=0;i<seen.size();i++)for(u64 a=~seen[i];a;a&=a-1) {
            const u64 k=64*i+__builtin_ctzll(a);
            std::printf("%lu,%d,%lu\n",n,h,k);
            ++lost;
            if(k&1 || has(k+1))continue;
            ++pairs;
            const u64 y=k>>1,m=(1ull<<h)-2;
            const u64 parent=((action.after(y^m)&m)^m)|(y&1);
            if(!has(2*parent+1))++lower;
        }
        assert(!std::fflush(stdout));
        std::fprintf(stderr,"%lu missing keys, %lu paired, %lu lower, CPU %.3f\n",
                     lost,pairs,lower,double(std::clock())/CLOCKS_PER_SEC);
        assert(!lower);
    }
};
}
int main(int argc,char** argv) {
    if(argc!=4 && argc!=5)return 2;
    int h=std::stoi(argv[3]);
    if(h<13 || h>32)return 2;
    directory::Index ix(argv[1],19),other(argv[2],19);
    Pass pass(h,ix,other);
    if(argc==4)pass.run<false>();
    else if(std::string(argv[4])=="reverse")pass.run<true>();
    else return 2;
}
