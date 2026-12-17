// g++ -std=c++17 -march=native -O3 -fopenmp smooth_bound.cpp -o smooth_bound
// OMP_NUM_THREADS=2 ./smooth_bound 18 8 600 13 > small_bound.csv
//
// Upper bound on |#2 - #1| / length for all smooth words, with an
// explicit additive error. At each h-phase, extend every top driver
// prefix whose trimmed derivatives satisfy the no-triple tests and
// whose nonempty prefixes have positive total charge. A failed or
// incomplete run is NOT a certificate. See smooth_bound.md.
#include "positive.hpp"

namespace {
using namespace bound;
struct Machine {
    const int h,d,q;
    const u32 flip,mask;
    Language driver;
    Packed decoder;

    Machine(int h,int d,int q) : h(h),d(d),q(q),flip(1u<<h),mask(flip-1),driver(d) {
        while (decoder.h<h) decoder.grow();
        assert(__int128_t(limit+1)*(i64(decoder.peak)*q+(1u<<20))<(i64(1)<<62));
        std::fprintf(stderr,"depth %d, %zu driver states including empty, table length %zu\n",
                     d,driver.links.size()-1,decoder.data.size());
    }
};

struct Worker {
    const Machine& m;
    std::vector<Task> now, later;

    explicit Worker(const Machine& machine) : m(machine) {}

    template<bool roots>
    void extend(Stats& results,int step) {
        const u32 mask=m.mask;
        const u32 flip=m.flip;
        const u64* table=m.decoder.data.data();
        const Links* links=m.driver.links.data();
        i64 best=results.peak;
        u64 positive=0;
        const std::size_t size=now.size();
        if (size>(1u<<24) || step>limit) {
            std::fprintf(stderr,"unresolved frontier at step %d, %zu candidates\n",step,size);
            std::abort();
        }
        later.clear();
        if (later.capacity()<2*size) later.reserve(2*size);
        for (std::size_t i=0; i<size; ++i) {
            constexpr unsigned lead=32;
            if (i+lead<size) {
                __builtin_prefetch(table+(now[i+lead].key&mask),0,0);
                __builtin_prefetch(links+now[i+lead].state,0,1);
            }
            const auto job=now[i];
            const u64 raw=table[job.key&mask];
            const u32 length=(raw>>30)&((1u<<20)-1);
            const int unsigned_orientation=2*(int((raw>>50)^8192)-8192)+int(length&1);
            int excess=(job.key&flip)?-unsigned_orientation:unsigned_orientation;
            u32 phase=(u32(raw<<1)&0x7ffffffeu)^(job.key&flip);
            // Both last colors were represented by this root. At most
            // one can survive because the bottom words are complements.
            if (roots && excess<0) {
                excess=-excess;
                phase^=flip;
            }
            const i64 credit=job.credit+i64(m.q)*excess-length;
            if (credit<=0) continue;
            best=std::max(best,credit);
            ++positive;
            const auto a=links[job.state];
            if (a.digit[0]) later.push_back({phase,a.digit[0],credit});
            if (a.digit[1]) later.push_back({phase|1u,a.digit[1],credit});
        }
        results.visits+=size;
        results.positives+=positive;
        results.peak=best;
        if (positive) {
            results.longest=std::max(results.longest,step);
            results.hist[step]+=positive;
        }
        now.swap(later);
    }

    void run(u64 first,u64 last,Stats& results) {
        now.clear();
        for (u64 i=first; i<last; ++i) {
            for (u32 b=0; b<=1; ++b) now.push_back({u32(2*i+b),2+b,0});
        }
        extend<true>(results,1);
        for (int step=2; !now.empty(); ++step) extend<false>(results,step);
    }
};
}

// Arguments are h, number of driver tests, q, batch exponent, optional
// first and exclusive last representative, optional number of batches
// in one record. With no range specified the entire graph is tested.
int main(int argc,char** argv) {
    if (argc<5 || argc>8) return 2;
    int h=std::stoi(argv[1]), d=std::stoi(argv[2]), q=std::stoi(argv[3]), b=std::stoi(argv[4]);
    if (h<1 || h>30 || d<1 || d>14 || q<1 || b<0 || b>20) return 2;
    const u64 total=u64(1)<<(h-1), batch=u64(1)<<b;
    u64 start=argc>5?std::stoull(argv[5]):0, stop=argc>6?std::stoull(argv[6]):total;
    u64 stride=argc>7?std::stoull(argv[7]):32;
    if (start>=stop || stop>total || !stride || stride>65536) return 2;
    stride*=batch;
    Machine machine(h,d,q);
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length"<<std::endl;
    #pragma omp parallel
    {
        Worker worker(machine);
        #pragma omp for schedule(dynamic,1) ordered
        for (u64 i=start;i<stop;i+=stride) {
            const u64 end=std::min(stop,i+stride);
            Stats stats;
            for (u64 j=i;j<end;j+=batch) worker.run(j,std::min(j+batch,end),stats);
            #pragma omp ordered
            stats.write(h,d,q,i,end);
        }
    }
}
