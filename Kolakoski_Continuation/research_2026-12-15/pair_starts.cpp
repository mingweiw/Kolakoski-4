// For each 1221 at p in W try the color pairs at p,F(p),F^2(p),...
// F(p)=S(p)+1, color c(p)=2-p%2. Stop at the first unequal pair.
// Usage: pair_starts LIMIT H TABLE [cuts30 cuts31] >summary.csv 2>details.csv
// H pairs by phase transport. Continue the survivors with ordered sums.
// No cuts needed at small limits. For testing, H can even be zero.
#include "sum_points.hpp"
#include <cstdio>
#include <queue>
#include <string>
#include <tuple>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using namespace kola;
struct Count {
    u64 count=0,first=0,last=0,total=0,constant1=0,constant2=0;
    void add(u64 p, u64 bits, int j) {
        assert(!count || p>last);
        if (!count) first=p;
        last=p;
        total+=p;
        ++count;
        constant1+=(j && bits==0);
        constant2+=(j && bits==((1ull<<j)-1));
    }
};

struct Query {
    u64 position, start, colors;
    int step;
    bool operator<(const Query& q) const {
        return std::tie(position,start,step)>std::tie(q.position,q.start,q.step);
    }
};
} // namespace

int main(int argc,char** argv) {
    if (argc!=4 && argc!=6) return 2;
    const u64 limit=std::stoull(argv[1]);
    const int pairs=std::stoi(argv[2]), d=std::stoi(argv[3]), h=2*pairs;
    assert(0<limit && limit<=(1ull<<32) && 0<=pairs && pairs<=19);
    Decoder decoder(d);
    Checkpoints cp(decoder,argc==6?argv[4]:nullptr,argc==6?argv[5]:nullptr);
    std::priority_queue<Query> queue;
    std::vector<Count> counts(62);
    u64 position=0,phase=(2ull<<h)-2;
    Driver driver;
    u32 window=0;
    for (u64 j=0;j<3;++j) window=(window<<1)|driver[j];
    for (u64 p=0;p<limit;++p) {
        window=((window<<1)|driver[p+3])&15;
        if (window==6) { // 1221
            assert(p>0);
            counts[0].add(p,0,0);
            u64 v=phase>>1,bits=0;
            int j=0;
            for (;j<pairs;++j) {
                const u64 i=v&1;
                // After consuming the first digit of color i, move the
                // remaining list to the cut one site past the new start.
                v=decoder.step(h-1-2*j,v).second>>1;
                if ((v&1)!=i) break;
                bits|=i<<j;
                counts[j+1].add(p,bits,j+1);
                v=decoder.step(h-2-2*j,v).second>>1;
            }
            if (j==pairs) {
                u64 y=position;
                v=phase>>1;
                for (int l=0;l<h;++l) {
                    auto part=decoder.step(h-1-l,v);
                    y+=part.first; // the inserted site's entire expansion
                    v=part.second>>1;
                }
                assert(!v);
                queue.push({y,p,bits,h});
            }
        }
        auto part=decoder.step(h,phase|driver[p]);
        position+=part.first;
        phase=part.second;
        assert(!h || ((phase>>1)&1)==p%2);
    }
    std::fprintf(stderr,"start,pairs,colors,failed_at,next\n");
    while (!queue.empty()) {
        Query q=queue.top();
        queue.pop();
        int j=q.step/2;
        assert(j<60);
        auto x=q.position;
        auto y=cp.sum(x)+1;
        if (q.step%2) {
            counts[j+1].add(q.start,q.colors,j+1);
        } else if (x%2!=y%2) {
            std::fprintf(stderr,"%lu,%d,%lu,%lu,%lu\n",q.start,j,q.colors,x,y);
            continue;
        } else q.colors|=(1-x%2)<<j;
        q.position=y;
        ++q.step;
        queue.push(q);
    }
    std::puts("pairs,count,first,last,sum_starts,constant_1,constant_2");
    for (int j=0;j<=60;++j) {
        const auto& a=counts[j];
        std::printf("%d,%lu,%lu,%lu,%lu,%lu,%lu\n",j,a.count,a.first,a.last,
                    a.total,a.constant1,a.constant2);
        if (!a.count) break;
    }
}
