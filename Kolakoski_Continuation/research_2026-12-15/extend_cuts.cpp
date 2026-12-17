// extend_cuts H cuts.csv anchors.csv start target stop passes [checkpoint-base]
// Given sparse cuts on [a,S(a)], find the cuts on [S(a),S^2(a)].
// An interior point b is followed along b,S(b),S^2(b),...  Since each
// new left endpoint is the preceding right endpoint, there is no free
// additive constant in any computed position.
#include "two_flips.hpp"
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#ifdef NDEBUG
#error Assertions required.
#endif

namespace {
using namespace kola;
struct Cut {
    u64 t,u;
    u32 phase;
    bool operator==(const Cut& c) const {
        return t==c.t && u==c.u && phase==c.phase;
    }
};
constexpr const char *header = "height,ordinal,position,phase";
using Cuts = std::vector<Cut>;

Cut read(int h,const char* file,const char* anchors,u64 a,u64 b,u64 c,Cuts& cuts) {
    std::string s;
    std::ifstream extra(anchors);
    if (!std::getline(extra,s) || s!="ordinal,height,position,key")
        throw std::runtime_error("invalid anchors");
    u64 t,u;
    u32 g,key;
    char x,y,z;
    while (extra>>t>>x>>g>>y>>u>>z>>key) {
        assert(x==',' && y==',' && z==',');
        if (t!=a && t!=b && t!=c) continue;
        assert(g==u32(h) && key<(u64(2)<<h));
        if (t==c) assert((key&1)==1-a%2);
        cuts.push_back({t,u,key&~1u});
    }
    assert(extra.eof() && cuts.size()==3);
    std::ifstream in(file);
    if (!std::getline(in,s) || s!=header) throw std::runtime_error("invalid cuts");
    Cut last{};
    while (in>>g>>x>>t>>y>>u>>z>>key) {
        assert(x==',' && y==',' && z==',' && g==u32(h));
        assert((t>last.t && u>last.u) || (t==0 && u==0));
        assert(key<(u64(2)<<h) && key%4==2*(1-t%2));
        last={t,u,key};
        if (a<=t && t<=c) cuts.push_back(last);
    }
    assert(in.eof() && last.t>=c);
    std::sort(cuts.begin(),cuts.end(),[](Cut p,Cut q){return p.t<q.t;});
    cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
    assert(cuts.front().t==a && cuts.back().t==c);
    for (size_t i=1;i<cuts.size();++i) {
        assert(cuts[i].t>cuts[i-1].t && cuts[i].t-cuts[i-1].t<=32768);
        assert(cuts[i].u>cuts[i-1].u);
    }
    if (last.t==c) assert(last==cuts.back());
    return last;
}

// Stream W from position zero, then expand each interval W[t:t']
// into the exact driver W[S(t):S(t')]. Bits represent digit minus 1.
struct Runs {
    ByteStream w;
    u64 at=0, image=0, bits=0;
    u32 avail=0;
    u32 take(u32 n) {
        assert(n>0 && n<=8);
        if (avail<n) {
            bits|=u64(w.get(0))<<avail;
            avail+=8;
        }
        const u32 v=bits&((1u<<n)-1);
        bits>>=n;
        avail-=n;
        at+=n;
        return v;
    }
    explicit Runs(u64 start) {
        while (at+64<=start) {
            const u64 v=w.chunk(at);
            image+=64+__builtin_popcountll(v);
            at+=64;
        }
        bits=w.chunk(at);
        avail=64;
        while (at<start) {
            const u32 n=std::min<u64>(8,start-at);
            image+=n+__builtin_popcount(take(n));
        }
    }
    u32 letters(u64 end,std::vector<u64>& out) {
        assert(end>at && end-at<=(1u<<20));
        out.clear();
        u64 block=0;
        u32 used=0,count=0;
        const u64 flip=-(at%2);
        while (at<end) {
            const u32 n=std::min<u64>(8,end-at);
            const auto r=w.runs[take(n)];
            const u32 k=r.length-(8-n);
            const u64 v=(r.bits^flip)&((1u<<k)-1);
            block|=v<<used;
            if (used+k>=64) {
                out.push_back(block);
                block=v>>(64-used);
                used+=k-64;
            } else used+=k;
            count+=k;
        }
        if (used) out.push_back(block);
        image+=count;
        return count;
    }
};

struct Lift {
    // Independent segments have independently known initial states.
    // Interleave them to overlap the random table accesses.
    static constexpr int lanes=24;
    const Dictionary table;
    Runs w;
    std::array<std::vector<u64>,lanes> blocks;
    Cut check;
    int h;
    Lift(int height,u64 start,Cut reference):table(height),w(start),check(reference),h(height){}
    u32 project(Cut x) const {
        return ((x.phase>>1)&~1u)|(u32(1-x.u%2)<<h);
    }
    static double cpu() { return double(std::clock())/CLOCKS_PER_SEC; }
    void emit(int pass,Cut source,Cut dest) const {
        std::cout<<pass<<','<<source.t<<','<<source.u<<','<<dest.t<<','
                 <<dest.u<<','<<dest.phase<<'\n'<<std::flush;
    }
    u64 pass(int j,Cuts& old,u64 target) {
        const size_t count=old.size()-1;
        Cuts next(count+1);
        assert(w.at==old.front().t && w.image==old.back().t);
        const Cut anchor=old.back();
        assert(project(old.front())==anchor.phase);
        next[0]=anchor;
        u64 found=0;
        for (size_t start=0;start<count;start+=lanes) {
            const int n=std::min<size_t>(lanes,count-start);
            u32 len[lanes]{},phase[lanes]{};
            u64 sum[lanes]{},stock[lanes]{};
            u32 common=n==lanes?~0u:0;
            for (int r=0;r<n;++r) {
                const auto i=start+r;
                assert(w.at==old[i].t && w.image==next[i].t);
                phase[r]=next[i].phase;
                assert(phase[r]%4==2*(1-w.image%2));
                len[r]=w.letters(old[i+1].t,blocks[r]);
                next[i+1]={w.image,0,project(old[i+1])};
                common=std::min(common,len[r]);
                if (next[i].t<check.t && check.t<=next[i+1].t) common=0;
            }
            for (u32 base=0;base+64<=common;base+=64) {
                for (int r=0;r<lanes;++r) stock[r]=blocks[r][base/64];
                for (int k=0;k<64;++k) {
                    for (int r=0;r<lanes;++r)
                        table.prepare(phase[r]|(stock[r]&1));
                    for (int r=0;r<lanes;++r) {
                        const auto e=table.get(phase[r]|(stock[r]&1));
                        sum[r]+=e.length;
                        phase[r]=e.next;
                        stock[r]>>=1;
                    }
                }
            }
            for (int r=0;r<n;++r) {
                const size_t i=start+r;
                for (u32 k=common/64*64;k<len[r];++k) {
                    const auto e=table.get(phase[r]|((blocks[r][k/64]>>(k%64))&1));
                    sum[r]+=e.length;
                    phase[r]=e.next;
                    if (next[i].t+k+1==check.t) {
                        assert(check.u==next[i].u+sum[r] && check.phase==phase[r]);
                        std::fprintf(stderr,"overlap verified at %llu\n",
                                     (unsigned long long)check.t);
                    }
                }
                next[i+1].u=next[i].u+sum[r];
                assert(next[i+1].u>next[i].u && phase[r]==next[i+1].phase);
                if (old[i].t==target) found=next[i].t;
                if (i==0 || old[i].t==target) emit(j,old[i],next[i]);
            }
            if (start%(lanes*2048)==0)
                std::fprintf(stderr,"pass %d segment %zu of %zu, CPU %.1fs\n",j,start,count,cpu());
        }
        emit(j,old.back(),next.back());
        assert(found>next.front().t && found<next.back().t && check.t<=next.back().t);
        old.swap(next);
        return found;
    }
};
} // namespace

int main(int argc,char** argv) {
    if (argc!=8 && argc!=9) {
        std::fprintf(stderr,"usage: extend_cuts H cuts anchors start target stop passes [base]\n");
        return 1;
    }
    const int h=std::stoi(argv[1]), repeat=std::stoi(argv[7]);
    const u64 a=std::stoull(argv[4]), b=std::stoull(argv[5]), c=std::stoull(argv[6]);
    assert(2<=h && h<=31 && a<b && b<c && repeat>=1 && repeat<=5);
    Cuts x;
    const auto check=read(h,argv[2],argv[3],a,b,c,x);
    Lift solver(h,a,check);
    std::cout<<"pass,source,previous,ordinal,position,phase\n";
    u64 target=b;
    for (int j=1;j<=repeat;++j) {
        target=solver.pass(j,x,target);
        if (argc==9) {
            std::ofstream out;
            out.exceptions(std::ios::failbit|std::ios::badbit);
            out.open(std::string(argv[8])+std::to_string(j)+".csv");
            out<<header<<'\n';
            for (auto v:x) out<<h<<','<<v.t<<','<<v.u<<','<<v.phase<<'\n';
            out.close();
        }
    }
    std::fprintf(stderr,"completed in %.2fs CPU\n",Lift::cpu());
}
