// g++ -O3 -std=c++17 -fopenmp -march=native -DKOLA_HUGEPAGES bound_batch.cpp -o bound_batch
// OMP_NUM_THREADS=2 ./bound_batch 12 8 240 7 8 0 2048 2 > batch.csv
//
// Same exhaustive test as smooth_bound.cpp, allowing more colors than
// fit in a lookup table. Group jobs by the upper phase bits AND the
// requested input digit. All jobs in a group use the same intermediate
// word and the same upper output phase. No upper phase is discarded.
#include "positive.hpp"
#include <ctime>

namespace {
using namespace bound;
using u128 = __uint128_t;

std::string decimal(u128 value) {
    std::string s;
    do {
        s.push_back('0'+value%10);
        value/=10;
    } while(value);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Pattern {
    u32 after=0;
    std::vector<u32> word;
    Pattern(u32 key,int depth) {
        word.push_back(key&1u);
        for (int j=1;j<=depth;++j) {
            u32 b=(key>>j)&1;
            std::vector<u32> expanded;
            for (u32 digit:word) {
                expanded.push_back(b);
                if (digit) expanded.push_back(b);
                b^=1;
            }
            after |= b<<j;
            word.swap(expanded);
        }
    }
};

struct Config {
    const int h,d,q,low,top;
    const u32 flip,mask,groups;
    Language driver;
    Packed decoder;
    std::vector<Pattern> parts;
    Config(int height,int tests,int scale,int bottom):
        h(height),d(tests),q(scale),low(bottom),top(h-low),
        flip(1u<<low),mask(flip-1),groups(2u<<top),driver(d) {
        // At a positive node the first link is always a valid
        // continuation. Its own low bit identifies the next digit.
        for (auto& entry:driver.links)
            if (!entry.digit[0]) std::swap(entry.digit[0],entry.digit[1]);
        u64 longest=0;
        for (u32 i=0;i<groups;++i) {
            parts.emplace_back(i,top);
            longest=std::max<u64>(longest,parts.back().word.size());
            assert(parts.back().after<groups && !(parts.back().after&1));
        }
        while (decoder.h<low) decoder.grow();
        // Up to 2^9 pieces per tile. The intermediate lengths, signed
        // sums and cumulative scores have spare range at these limits.
        assert((longest<<20)<(1u<<30));
        assert(u128(limit+1)*longest*(u64(decoder.peak)*q+(1u<<20))<(u64(1)<<62));
        std::fprintf(stderr,"%zu driver slots, %u groups, at most %lu pieces per tile\n",
                     driver.links.size()-1,groups,longest);
    }
};

// Independent of the pruning, record lengths, discrepancy bounds
// and a rounded-up second moment for EVERY starting representative.
struct Tiles {
    u64 mass=0;
    u128 squares=0;
    u32 shortest_two=~u32(0),longest=0;
    int peak=0,cut=0;
    void add(u32 digit,u32 len,int sum,int lo,int hi) {
        assert(len && std::abs(sum)<=int(len) && lo<=sum && sum<=hi);
        if (digit) shortest_two=std::min(shortest_two,len);
        longest=std::max(longest,len);
        peak=std::max(peak,std::abs(sum));
        // Prefixes and suffixes consisting of whole lower pieces.
        cut=std::max({cut,-lo,hi,sum-lo,hi-sum});
        mass+=len;
        const u64 n=u64(i64(sum)*sum);
        squares+=((u128(n)<<30)+len-1)/len;
    }
    void write(const Config& cfg) const {
        assert(shortest_two<=longest && peak<=cut && squares<=(u128(mass)<<30));
        std::cout<<','<<cfg.low<<','<<cfg.decoder.margin<<','<<mass<<','
                 <<shortest_two<<','<<longest<<','<<peak<<','<<cut<<','
                 <<decimal(squares)<<std::endl;
    }
};

constexpr int lanes=512;
struct Worker {
    const Config& m;
    std::vector<std::vector<Task>> now,later;
    alignas(64) u32 keys[lanes],lens[lanes];
    alignas(64) int sums[lanes],lo[lanes],hi[lanes];

    explicit Worker(const Config& machine) : m(machine),now(m.groups),later(m.groups) {}

    template<bool roots> bool extend(Stats& stats,Tiles& tiles,int step) {
        if (step>limit) std::abort();
        const u32 mask=m.mask,flip=m.flip;
        const u64* table=m.decoder.data.data();
        const Links* links=m.driver.links.data();
        u64 total=0;
        i64 best=stats.peak;
        for (u32 g=0;g<m.groups;++g) {
            const auto& pattern=m.parts[g];
            auto& out0=later[pattern.after];
            auto& out1=later[pattern.after+1];
            const u64 size=now[g].size();
            if (size>(1u<<24)) std::abort();
            stats.visits+=size;
            for (u64 j=0;j<size;j+=lanes) {
                const int count=std::min<u64>(lanes,size-j);
                const Task* data=now[g].data()+j;
                for (int i=0;i<count;++i) {
                    keys[i]=data[i].key;
                    sums[i]=0;
                    lens[i]=0;
                    if (roots) lo[i]=hi[i]=0;
                }
                for (u32 a:pattern.word) {
                    for (int i=0;i<count;++i) {
                        const u32 k=keys[i];
                        const u64 v=table[(k&mask)|a];
                        const u32 len=(v>>30)&((1u<<20)-1);
                        const int delta=2*(int((v>>50)^8192)-8192)+int(len&1);
                        keys[i]=(u32(v<<1)&0x7ffffffeu)^(k&flip);
                        sums[i]+=(k&flip)?-delta:delta;
                        lens[i]+=len;
                        if (roots) {
                            lo[i]=std::min(lo[i],sums[i]);
                            hi[i]=std::max(hi[i],sums[i]);
                        }
                    }
                }
                for (int i=0;i<count;++i) {
                    int delta=sums[i];
                    u32 k=keys[i];
                    if (roots) {
                        tiles.add(g&1,lens[i],delta,lo[i],hi[i]);
                        if (delta<0) { delta=-delta; k^=flip; }
                    }
                    const i64 c=data[i].credit+i64(m.q)*delta-lens[i];
                    if (c<=0) continue;
                    best=std::max(best,c);
                    ++total;
                    const auto a=links[data[i].state];
                    if (a.digit[0]&1) out1.push_back({k,a.digit[0],c});
                    else out0.push_back({k,a.digit[0],c});
                    if (a.digit[1]) out1.push_back({k,a.digit[1],c});
                }
            }
            now[g].clear();
        }
        stats.positives+=total;
        stats.peak=best;
        if (total) {
            stats.longest=std::max(stats.longest,step);
            stats.hist[step]+=total;
        }
        now.swap(later);
        return total!=0;
    }

    void run(u64 first,u64 last,Stats& stats,Tiles& tiles) {
        const u32 top=m.top,hi=(1u<<top)-1;
        for (u64 i=first;i<last;++i) {
            const u32 g=(i&hi)<<1;
            const u32 lower=u32((i>>top)<<1);
            now[g].push_back({lower,2,0});
            now[g+1].push_back({lower,3,0});
        }
        if (!extend<true>(stats,tiles,1)) return;
        for (int j=2;extend<false>(stats,tiles,j);++j) {}
    }
};
}

// h, test depth, Q, log2(batch size), lower table height,
// optional first, exclusive end and batches per reporting range.
int main(int argc,char** argv) {
    if (argc<6 || argc>9) return 2;
    const int h=std::stoi(argv[1]), d=std::stoi(argv[2]), q=std::stoi(argv[3]);
    const int b=std::stoi(argv[4]), low=std::stoi(argv[5]);
    if (low>30 || low<1 || h<low || h>38 || h-low>9 || d<1 || d>14 ||
        q<1 || q>1000000 || b<0 || b>20) return 2;
    const u64 total=u64(1)<<(h-1),batch=u64(1)<<b;
    const u64 start=argc>6?std::stoull(argv[6]):0;
    const u64 stop=argc>7?std::stoull(argv[7]):total;
    u64 stride=argc>8?std::stoull(argv[8]):32;
    if (start>=stop || stop>total || !stride || stride>65536) return 2;
    stride*=batch;
    Config machine(h,d,q,low);
    const double begin=double(std::clock());
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length,"
             <<"lower,lower_margin,half_mass,min_length_seed2,max_length,max_excess,"
             <<"cut_excess,rounded"<<std::endl;
    u64 sum=0;
    #pragma omp parallel reduction(+:sum)
    {
        Worker worker(machine);
        #pragma omp for schedule(dynamic,1) ordered
        for (u64 i=start;i<stop;i+=stride) {
            const u64 end=std::min(stop,i+stride);
            Stats stats;
            Tiles tiles;
            for (u64 j=i;j<end;j+=batch) worker.run(j,std::min(j+batch,end),stats,tiles);
            sum+=tiles.mass;
            #pragma omp ordered
            {
                stats.write(h,d,q,i,end,false);
                tiles.write(machine);
            }
        }
    }
    if (!start && stop==total) assert(2*sum==size_at(h));
    std::fprintf(stderr,"search CPU seconds %.6f\n",(double(std::clock())-begin)/CLOCKS_PER_SEC);
}
