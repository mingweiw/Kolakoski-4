// Two-color folding for positive return traces and endpoint collisions.
// Store only final bins, with 64-byte tables for two-step continuations.
// See circle_entropy.md. Output is compatible with positive_traces.
#include "tile.hpp"
#include <array>
#include <cinttypes>
#include <ctime>
#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
namespace {
using namespace kola;
using Row=std::array<u32,4>;
struct alignas(64) Two { u32 end[16]; };

struct Fold {
    const u32 n,part,low;
    std::vector<Row> links;
    std::vector<Two> dbl;
    Fold(int h,const Table& t,bool back):
        n(1u<<(h-1)),part(n/4),low(part-1),links(part),dbl(part) {
        assert(h>=3);
        for (u32 i=0;i<part;++i) {
            for (u32 a=0;a<4;++a) {
                u32 b=t.lookup(4*i+(a&1)).next;
                u32 z=t.lookup(b+(a>>1)).next;
                assert(!(z&3));
                z>>=2;
                if (back) links[z&low][a]=i^(z&~low);
                else links[i][a]=z;
            }
        }
        for (u32 i=0;i<part;++i)
            for (u32 a=0;a<4;++a)
                for (u32 b=0;b<4;++b) dbl[i].end[4*a+b]=step(links[i][a],b);
    }
    u32 step(u32 x,int a) const {return links[x&low][a]^(x&~low);}
};

struct Paths {
    int k;
    Fold f,b;
    std::vector<u32> s,t;
    std::vector<std::uint16_t> bin;
    std::vector<u64> returns;
    u64 collisions=0;
    Paths(int h,int steps,const Table& table):
        k(steps),f(h,table,false),b(h,table,true),s(1u<<(2*k-4)),
        t(s.size()),bin(f.n),returns(2*k+1,0) {
        for (u32 x=0;x<f.n;++x)
            for (u32 a=0;a<4;++a) {
                u32 p=table.lookup(4*x+(a&1)).next;
                u32 y=table.lookup(p+(a>>1)).next>>2;
                assert(y==f.step(x,a) && b.step(y,a)==x);
            }
    }
    template<bool back>
    void generate(u32 x) {
        const auto& g=back?b:f;
        s[0]=x;
        u32 count=1;
        int start=back?k:0;
        for (int j=1;j<=k-2;++j) {
            u64 hits=0;
            for (u32 i=0;i<count;++i) {
                u32 y=s[i];
                auto v=g.links[y&g.low];
                for (int a=0;a<4;++a) {
                    u32 p=v[a]^(y&~g.low);
                    t[i*4+a]=p;
                    hits+=back?bin[p]:(p==x);
                }
            }
            s.swap(t);
            count*=4;
            returns[start+j]+=hits;
        }
        u64 first=0,second=0,coll=0;
        if (!back) std::fill(bin.begin(),bin.end(),0);
        for (u32 i=0;i<count;++i) {
            u32 z=s[i], lo=z&g.low, hi=z^lo;
            const auto& base=g.links[lo];
            const auto& out=g.dbl[lo];
            for (int j=0;j<4;++j) {
                u32 p=base[j]^hi;
                first+=back?bin[p]:(p==x);
            }
            for (int j=0;j<16;++j) {
                const auto y=out.end[j]^hi;
                second+=back?bin[y]:(y==x);
                if (!back) {
                    auto value=bin[y]++;
                    assert(value<65535);
                    coll+=2*value+1;
                }
            }
        }
        returns[start+k-1]+=first;
        returns[start+k]+=second;
        collisions+=coll;
    }
    void work(int h,u32 begin,u32 end) {
        for (u32 x=begin;x<end;++x) {
            generate<false>(x);
            generate<true>(x);
            if (!((x+1)%4096) || x+1==end)
                std::fprintf(stderr,"%u/%u CPU %.3f\n",x+1,end,double(clock())/CLOCKS_PER_SEC);
        }
        std::puts("height,pairs,paths,returns,collisions");
        for (int i=1;i<=2*k;++i) {
            std::printf("%d,%d,%" PRIu64 ",%" PRIu64 ",",h,i,
                       u64(4*(end-begin))<<(2*i),4*returns[i]);
            if (i==2*k) std::printf("%" PRIu64,4*collisions);
            std::puts("");
        }
    }
};
}
int main(int argc,char** argv) {
    if (argc!=3 && argc!=5) return 2;
    int h=std::stoi(argv[1]),k=std::stoi(argv[2]);
    if (h<3 || h>22 || k<2 || k>11) return 2;
    u32 p=1u<<(h-3);
    u32 begin=argc==5?std::stoul(argv[3]):0;
    u32 end=argc==5?std::stoul(argv[4]):p;
    if (begin>=end || end>p || (u64(end-begin)>(~u64(0)>>(4*k+2)))) return 2;
    Paths(h,k,Table(h)).work(h,begin,end);
}
