// ./first_after H driver cover missing.csv max_driver hits.csv cuts.csv
// Reread W from site zero. Check the reported omissions and then find
// their first occurrences. Save sparse checkpoints for a second traversal.
#include "two_flips.hpp"
#include "stream.hpp"
#include "coverage.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>

#ifdef NDEBUG
#error Assertions are required.
#endif

namespace {
using namespace kola;

// Permute a table's addresses. A shallower phase walk knows the cache
// line of a future lookup before the deeper walk knows the exact index.
template<typename Value,int Bits>
struct Stage {
    int h,low;
    u32 mask,base,sel,phase;
    LargeTable<Value> data;
    explicit Stage(int d):h(d),low(d-1-Bits),mask((1u<<(d-1))-1),
        base((1u<<low)-1),sel((1u<<Bits)-1),phase(phases(d)),data(u64(1)<<(d-1)) {
        assert(d>=Bits+1 && d<=31);
        Dictionary table(h-1);
        u64 sum=0;
        const u32 count=mask+1;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:sum) if(count>=(1u<<19))
        #endif
        for (u32 j=0;j<count;++j) {
            const u32 key=(j>>Bits)|((j&sel)<<low);
            const auto a=table.pair(key);
            if constexpr (sizeof(Value)<sizeof(u64)) {
                assert((a.next&phases(h))==a.next && u32(Value(a.next))==a.next);
                data[j]=a.next;
            } else {
                const auto b=table.pair(key|count);
                assert((a.next^b.next)==count);
                const int diff=int(b.length)-int(a.length);
                assert(a.length<Dictionary::limit && diff>=-2048 && diff<2048);
                data[j]=a.next|(u64(a.length)<<32)|(u64(2048+diff)<<52);
                sum+=a.length+b.length;
            }
        }
        if constexpr (sizeof(Value)==sizeof(u64)) assert(2*sum==size_at(h));
        std::fprintf(stderr,"stage %d ready, CPU %.1fs\n",h,double(std::clock())/CLOCKS_PER_SEC);
    }

    inline u32 index(u32 k) const { return ((k&base)<<Bits)|((k>>low)&sel); }
    inline void prepare(u32 k) const { __builtin_prefetch(&data[(k&base)<<Bits],0,2); }
    inline u32 step(u32 digit) {
        const auto k=phase|digit;
        phase=u32(data[index(k)])^(k&~mask);
        return k;
    }
    inline std::pair<u32,u32> advance(u32 digit) {
        const auto k=phase|digit;
        const u64 r=data[index(k)];
        phase=u32(r)^(k&~mask);
        const int b=(r>>32)&(Dictionary::limit-1);
        const int diff=int(r>>52)-2048;
        return {k,u32(b+((k&(mask+1))?diff:0))};
    }
};

struct Missing {
    const int h;
    u32 mask;
    LargeTable<u64> bits;
    u64 todo=0;

    Missing(int height,const char* filename):h(height),mask((1u<<(h-5))-1),
                                               bits(u64(mask)+1,0) {
        std::ifstream in(filename);
        std::string s;
        if (!std::getline(in,s) || s!="height,phase,seed,minimum,left,right")
            throw std::runtime_error("missing or invalid input table");
        int j,seed;
        u32 phase,m,l,r;
        char a,b,c,d,e;
        while (in>>j>>a>>phase>>b>>seed>>c>>m>>d>>l>>e>>r) {
            assert(a==',' && b==',' && c==',' && d==',' && e==',');
            assert(j==h && seed>=0 && seed<=2 && !(phase&1) && phase<(u64(2)<<h));
            for (int s:{1,2}) if (!seed || seed==s) {
                const u32 k=phase+s-1;
                const auto bit=u64(1)<<(k>>(h-5));
                if (!(bits[k&mask]&bit)) {
                    bits[k&mask]|=bit;
                    ++todo;
                }
            }
        }
        assert(in.eof() && todo>0);
        std::fprintf(stderr,"%lu missing keys\n",todo);
    }

    inline void prepare(u32 k) const { __builtin_prefetch(&bits[k&mask],0,2); }
    inline bool take(u32 k) {
        const auto marker=u64(1)<<(k>>(h-5));
        auto& slot=bits[k&mask];
        if (!(slot&marker)) return false;
        slot^=marker;
        --todo;
        return true;
    }
};

struct Search {
    const int h;
    const u64 start,cover,limit;
    Missing missing;
    Stage<std::uint16_t,0> s;
    Stage<u32,4> m;
    Stage<u32,4> g;
    Stage<u64,3> t;
    std::ofstream hits,cuts;
    u64 position=0;

    Search(int height,u64 first,u64 end,const char* src,u64 last,
           const char* events,const char* checkpoints)
        : h(height),start(first),cover(end),limit(last),missing(h,src),
          s(std::min(14,h)),m(std::min(20,h)),g(std::min(26,h)),t(h),
          hits(events),cuts(checkpoints) {
        assert(s.h+1>=m.low && m.h+1>=g.low && g.h+1>=t.low && g.h+1>=h-5);
        hits.exceptions(std::ios::failbit|std::ios::badbit);
        cuts.exceptions(std::ios::failbit|std::ios::badbit);
        hits<<"key,ordinal,position,width\n";
        cuts<<"height,ordinal,position,phase\n";
    }
    void cut(u64 p) {
        cuts<<h<<','<<p<<','<<position<<','<<t.phase<<'\n';
    }
    void status(u64 p) {
        std::fprintf(stderr,"%lu driver letters, %lu sites, %lu left, CPU %.1fs\n",
                     p,position,missing.todo,double(std::clock())/CLOCKS_PER_SEC);
        hits.flush();
        cuts.flush();
    }

    int run() {
        ByteStream driver;
        u64 tape[4]{};
        u32 check[64]{};
        for (u64 block=0;;block+=64) {
            const u64 num=block/64;
            u64 a=tape[num%4]=driver.chunk(block);
            u64 b=tape[(num+3)%4],c=tape[(num+2)%4],d=tape[(num+1)%4];
            if (block>=192 && !((block-192)%32768)) {
                cut(block-192);
                if (block>192 && !((block-192)%(1ull<<30))) status(block-192);
            }
            for (int i=0;i<64;++i) {
                if (block>=192) {
                    const auto p=block-192+i;
                    if (p==start) {
                        assert(position==cover);
                        status(p);
                    }
                    const auto [key,width]=t.advance(d&1);
                    d>>=1;
                    // Agreement with the independent shallower walk.
                    assert((key&(phases(g.h)|1))==check[i]);
                    if (p>=3 && missing.take(key)) {
                        assert(p>=start);
                        hits<<key<<','<<p<<','<<position<<','<<width<<'\n';
                    }
                    position+=width;
                    if (!missing.todo || p+1==limit) {
                        assert(p>=start);
                        cut(p+1);
                        status(p+1);
                        hits.close(); cuts.close();
                        return missing.todo?3:0;
                    }
                }
                if (block>=128) {
                    const auto k=g.step(c&1);
                    c>>=1;
                    t.prepare(k);
                    missing.prepare(k);
                    check[i]=k;
                }
                if (block>=64) {
                    const auto k=m.step(b&1);
                    b>>=1;
                    g.prepare(k);
                }
                m.prepare(s.step(a&1));
                a>>=1;
            }
        }
    }
};
} // namespace

int main(int argc,char** argv) {
    if (argc!=8) return 2;
    const int h=std::stoi(argv[1]);
    const auto first=std::stoull(argv[2]),end=std::stoull(argv[3]),last=std::stoull(argv[5]);
    if (h<5 || h>31 || !first || !end || last<=first || last>(1ull<<38)) return 2;
    return Search(h,first,end,argv[4],last,argv[6],argv[7]).run();
}
