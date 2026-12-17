// At odd height 2r+1 count requested keys of w_J. Read height,key CSV.
// Usage: circle_targets J r [reverse]
// Use the even height 2r dictionary and recover the top two phase bits
// after the pass. The folded copy contributes the jointly flipped pair.
#include "driver_phase.hpp"
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <ctime>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
using Byte=unsigned char;
using Word=std::vector<Byte>;
constexpr int lanes=48;

Word integrate(const Word& u,bool twice) {
    Word v;
    Byte c=0;
    for(int a=0;a<=int(twice);++a) for(Byte d:u) {
        v.push_back(c);
        if(d) v.push_back(c);
        c^=1;
    }
    assert(!c);
    return v;
}
Word base(int j) {
    Word u{0};
    while(j-->0) u=integrate(integrate(u,true),false);
    return u;
}
struct Mark { u32 key,copy,offset; };
struct Count {
    u64 n=0,first=~u64(0);
    void add(u64 t) {
        ++n;
        first=std::min(first,t);
    }
};

struct Scan {
    const int j,r,h;
    const u32 filter;
    const Word parent;
    std::map<u32,Count> results;
    std::vector<u64> candidate;
    std::vector<Mark> known;
    std::vector<u32> cuts{0};

    Scan(int J,int R):
       j(J),r(R),h(2*R+1),filter((1u<<(h-1))-1),
       parent(integrate(base(j-r-1),true)),candidate((u64(filter)+64)/64) {
        char s[100];
        assert(std::fgets(s,sizeof(s),stdin) && !std::strcmp(s,"height,key\n"));
        while(std::fgets(s,sizeof(s),stdin)) {
            int y; unsigned k; char c;
            assert(std::sscanf(s,"%d,%u%c",&y,&k,&c)==3 && c=='\n');
            assert(y==h && k<(2ull<<h));
            assert(results.emplace(k,Count{}).second);
            candidate[(k&filter)>>6]|=1ull<<(k&63);
        }
        assert(!std::ferror(stdin) && !results.empty());
        assert(!(parent.size()&1) && parent.size()<(1ull<<32));
    }
    void update(u32 k,u64 t) {
        auto it=results.find(k);
        if(it!=results.end()) it->second.add(t);
    }

    // At depth 2t the previous pass supplies just the lower 2t-2 bits
    // of every period boundary. Start the forward or backward pass with
    // both remaining bits zero. The end-to-end xor is independent of
    // that provisional choice, as are the low bits of the hit tests.
    template<bool reverse,bool track>
    void layer(int t) {
        const int d=2*t,half=1<<(t-1);
        const u32 mask=(2u<<d)-2,hi=3u<<(d-1);
        assert(int(cuts.size())==half && cuts.front()==0);
        DriverPhase action(d);
        std::vector<u32> moved(half),shift(half);
        for(int i=0;i<half;i+=lanes) {
            int n=std::min(lanes,half-i);
            u32 z[lanes];
            for(int l=0;l<n;++l)
                z[l]=reverse?cuts[(i+l+1)%half]:cuts[i+l];
            for(u32 x=0;x<parent.size();++x) {
                const u32 a=reverse?u32(parent.size()-1-x):x;
                const u32 c=a&1,b=parent[a];
                for(int l=0;l<n;l++) {
                    u32 y=z[l];
                    if(reverse) {
                        y=action.after((y^mask)|c);
                        if(b)y=action.after(y|c);
                        y^=mask;
                    }
                    if(track) {
                        const u32 k=(y<<1)|(c<<1)|b;
                        if((candidate[(k&filter)>>6]>>(k&63))&1)
                            known.push_back({k,u32(i+l),a});
                    }
                    if(!reverse) {
                        y=action.after(y|c);
                        if(b)y=action.after(y|c);
                    }
                    z[l]=y;
                }
            }
            for(int l=0;l<n;++l) {
                int a=i+l,b=(a+1)%half;
                assert((z[l]&~hi)==cuts[reverse?a:b]);
                moved[a]=z[l]^cuts[reverse?b:a];
            }
        }
        std::vector<u32> next(2*half);
        u32 u=0;
        for(int a=0;a<half;++a) {
            assert((u&~hi)==cuts[a]);
            next[a]=u;
            next[a+half]=u^hi;
            if(!reverse)shift[a]=(u&hi)<<1;
            u^=moved[a];
            if(reverse)shift[a]=(u&hi)<<1;
        }
        assert(u==hi);
        cuts.swap(next);
        if(track) {
            const u64 stride=parent.size();
            for(auto m:known) {
                u32 k=m.key^shift[m.copy];
                u64 t0=m.copy*stride+m.offset;
                update(k,t0);
                update(k^(hi<<1),t0+half*stride);
            }
        }
        std::fprintf(stderr,"height %d, %d period boundaries, %zu candidates, CPU %.3f\n",
                    d,2*half,known.size(),double(std::clock())/CLOCKS_PER_SEC);
    }
    template<bool rev>
    void run() {
        for(int i=1;i<r;++i) layer<rev,false>(i);
        layer<rev,true>(r);
        std::puts("height,key,count,first");
        for(const auto& e:results) {
            auto a=e.second;
            std::printf("%d,%u,%lu,%ld\n",h,e.first,a.n,a.n?long(a.first):-1l);
        }
        std::fprintf(stderr,"%zu targets over %lu driver positions\n",results.size(),parent.size()<<r);
    }
};
}
int main(int argc,char** argv) {
    if(argc!=3 && argc!=4) return 2;
    int j=std::stoi(argv[1]),r=std::stoi(argv[2]);
    if(r<1 || r>15 || j<=r || j-r>13) return 2;
    Scan s(j,r);
    if(argc==3)s.run<false>();
    else if(std::string(argv[3])=="reverse")s.run<true>();
    else return 2;
}
