// g++ -std=c++17 -march=native -O3 -fopenmp -DKOLA_HUGEPAGES stack_bound.cpp -o stack_bound
// OMP_NUM_THREADS=2 ./stack_bound 12 8 400 7 8 0 4096 2 > stack12.csv
//
// A single integer score over a whole stack of consecutive expansions.
// Use all 2^h entering phases. On each root the sign of the total excess
// chooses which of the two one-sided tests can possibly survive. Keep
// this same sign until the path dies. No sum over separate paths.
#include "stack_compact.hpp"
#include <ctime>

namespace {
using namespace stacked;
struct Config {
    int h,d,q,low,top;
    u32 groups;
    Language driver;
#ifdef KOLA_FULL_STACK
    Dictionary table;
#else
    Compact table;
#endif
    std::vector<Pattern> patterns;
    Config(int height,int tests,int scale,int lower):
            h(height),d(tests),q(scale),low(lower),top(h-low),groups(2u<<top),driver(d) {
        for (auto& step:driver.links)
            if (!step.digit[0]) std::swap(step.digit[0],step.digit[1]);
        while (table.h<low) table.grow();
        for (u32 i=0;i<groups;++i) {
            patterns.emplace_back(i,top);
            const auto& x=patterns.back();
            const u64 length=x.length+x.word.size()*u64(table.longest);
            const u64 absval=std::abs(x.excess)+x.word.size()*u64(table.peak);
            assert(length<(1u<<31) && absval<(1u<<31));
            assert(__int128_t(limit+1)*(length+q*absval)<(i64(1)<<62));
        }
        std::fprintf(stderr,"%zu driver slots, %u groups\n",driver.links.size()-1,groups);
    }
};

constexpr u32 signbit=1u<<31;
constexpr int lanes=384;

struct Worker {
    const Config& m;
    std::vector<std::vector<Task>> now,later;
    alignas(64) u32 keys[lanes],lengths[lanes];
    alignas(64) int excess[lanes];
    explicit Worker(const Config& cfg):m(cfg),now(m.groups),later(m.groups) {}

    template<bool roots>
    bool extend(Stats& s,int depth) {
        if (depth>limit) std::abort();
        auto* links=m.driver.links.data();
        u64 positives=0;
        i64 best=s.peak;
        for (u32 g=0;g<m.groups;++g) {
            const auto& part=m.patterns[g];
            auto& out0=later[part.next];
            auto& out1=later[part.next+1];
            const u64 n=now[g].size();
            if (n>(1u<<24)) std::abort();
            s.visits+=n;
            for (u64 j=0;j<n;j+=lanes) {
                const int cnt=std::min<u64>(lanes,n-j);
                const Task* data=now[g].data()+j;
                for (int i=0;i<cnt;++i) {
                    keys[i]=data[i].key&~signbit;
                    lengths[i]=part.length;
                    excess[i]=part.excess;
                }
                for (u32 a:part.word) {
                    for (int i=0;i<cnt;++i) {
                        auto v=m.table.lookup(keys[i]|a);
                        keys[i]=v.next;
                        lengths[i]+=v.length;
                        excess[i]+=v.excess;
                    }
                }
                for (int i=0;i<cnt;++i) {
                    const u32 flip=roots?(excess[i]<0?signbit:0):(data[i].key&signbit);
                    const int delta=flip?-excess[i]:excess[i];
                    const i64 c=data[i].credit+i64(m.q)*delta-lengths[i];
                    if (c<=0) continue;
                    ++positives;
                    best=std::max(best,c);
                    const auto entry=links[data[i].state];
                    const auto a=entry.digit[0],b=entry.digit[1],key=keys[i]|flip;
                    if (a&1) out1.push_back({key,a,c});
                    else out0.push_back({key,a,c});
                    if (b) out1.push_back({key,b,c});
                }
            }
            now[g].clear();
        }
        now.swap(later);
        s.peak=best;
        s.positives+=positives;
        if (positives) {
            s.longest=std::max(s.longest,depth);
            s.hist[depth]+=positives;
        }
        return positives!=0;
    }

    void run(u64 first,u64 last,Stats& s) {
        const u32 mask=(1u<<m.top)-1;
        for (u64 i=first;i<last;++i) {
            const u32 g=(i&mask)<<1;
            const u32 phase=u32((i>>m.top)<<1);
            now[g].push_back({phase,2,0});
            now[g+1].push_back({phase,3,0});
        }
        if (!extend<true>(s,1)) return;
        for (int j=2;extend<false>(s,j);++j) {}
    }
};
}

int main(int argc,char** argv) {
    if (argc<6 || argc>9) return 2;
    int h=std::stoi(argv[1]),d=std::stoi(argv[2]),q=std::stoi(argv[3]);
    int b=std::stoi(argv[4]),low=std::stoi(argv[5]);
    if (h<1 || h>38 || low<1 || low>30 || h<low || h-low>12 ||
        b<0 || b>20 || d<1 || d>14 || q<1 || q>1000000) return 2;
    const u64 total=u64(1)<<h,batch=u64(1)<<b;
    const u64 start=argc>6?std::stoull(argv[6]):0;
    const u64 stop=argc>7?std::stoull(argv[7]):total;
    u64 stride=argc>8?std::stoull(argv[8]):32;
    if (start>=stop || stop>total || !stride || stride>65536) return 2;
    stride*=batch;
    Config cfg(h,d,q,low);
    const auto begin=std::clock();
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length"<<std::endl;
    #pragma omp parallel
    {
        Worker worker(cfg);
        #pragma omp for schedule(dynamic,1) ordered
        for (u64 i=start;i<stop;i+=stride) {
            const u64 end=std::min(stop,i+stride);
            Stats s;
            for (u64 j=i;j<end;j+=batch) worker.run(j,std::min(j+batch,end),s);
            #pragma omp ordered
            s.write(h,d,q,i,end);
        }
    }
    std::fprintf(stderr,"search CPU seconds %.6f\n",double(std::clock()-begin)/CLOCKS_PER_SEC);
}
