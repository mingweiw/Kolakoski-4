// g++ -O3 -std=c++17 -march=native -fopenmp -DKOLA_HUGEPAGES charged.cpp -o charged
// ./charged stack 12 8 400 381 7 9 0 4096 2 > fixed_stack.csv
//
// Exhaustive search on driver prefixes with a fixed, positive integer
// penalty per top digit. "final" scores just the last row and "stack"
// scores all rows from the original digit through its final expansion.
#include "charge32.hpp"
#include "stack.hpp"
#include <ctime>
#ifdef KOLA_GATHER
#include <immintrin.h>
#endif

namespace charged {
struct Job {
    u32 key,state;
    int value;
    // key holds the lower phase starting in bit 1. For stacked scores,
    // bit 0 stores the persistent minus-sign flag between lookups.
};

template<bool stack> struct Config {
    const int h,d,q,toll,top;
    const u32 groups;
    Language driver;
    Dictionary<stack> decoder;
    std::vector<stacked::Pattern> patterns;

    Config(int height,int tests,int scale,int price,int low):
             h(height),d(tests),q(scale),toll(price),top(h-low),groups(2u<<top),driver(d) {
        for (auto& step:driver.links)
            if (!step.digit[0]) std::swap(step.digit[0],step.digit[1]);
        while (decoder.h<low) decoder.grow();
        for (u32 i=0;i<groups;++i) {
            patterns.emplace_back(i,top);
            const auto& x=patterns.back();
            assert(x.next<groups && !(x.next&1));
            // Bound every running sum inside a job and the 64-bit charge.
            const u64 peak=std::abs(x.excess)+u64(x.word.size())*decoder.peak;
            assert(peak*limit<(u64(1)<<31));
            assert(u64(limit)*(peak*q+toll)<(u64(1)<<62));
        }
        std::fprintf(stderr,"%zu driver slots, %u groups\n",driver.links.size()-1,groups);
    }
};

constexpr int lanes=512;
template<bool stack> struct Worker {
    const Config<stack>& m;
    std::vector<std::vector<Job>> now,later;
    alignas(64) u32 keys[lanes];
    alignas(64) int sums[lanes];
    explicit Worker(const Config<stack>& cfg):m(cfg),now(m.groups),later(m.groups) {}

    template<bool roots>
    bool extend(Stats& s,int depth) {
        if (depth>limit) std::abort();
        const Links* links=m.driver.links.data();
        const i64 total_toll=i64(depth)*m.toll;
        const i64 floor=total_toll/m.q;
        u64 positives=0;
        int best=0;
        for (u32 g=0;g<m.groups;++g) {
            const auto& part=m.patterns[g];
            auto& out0=later[part.next];
            auto& out1=later[part.next+1];
            const u64 n=now[g].size();
            if (n>(1u<<24)) std::abort();
            s.visits+=n;
            for (u64 j=0;j<n;j+=lanes) {
                const int cnt=std::min<u64>(lanes,n-j);
                const Job* data=now[g].data()+j;
                for (int i=0;i<cnt;++i) {
                    keys[i]=data[i].key&~1u;
                    sums[i]=stack ? part.excess : 0;
                }
                for (u32 a:part.word) {
                    int i=0;
#ifdef KOLA_GATHER
                    // Same fields as Dictionary::get. Both gathers have
                    // unsigned indices less than 2^31, in 32-bit elements.
                    const auto mask=_mm512_set1_epi32(m.decoder.flip-1);
                    const auto small=_mm512_set1_epi32(m.decoder.low_mask);
                    const auto bottom=_mm512_set1_epi32(m.decoder.flip);
                    for (;i+15<cnt;i+=16) {
                        const auto key=_mm512_or_si512(_mm512_load_si512(keys+i),_mm512_set1_epi32(a));
                        const auto rep=_mm512_and_si512(key,mask);
                        const auto index=_mm512_and_si512(rep,small);
                        const auto raw=_mm512_mask_i32gather_epi32(_mm512_setzero_si512(),0xffff,
                                        rep,m.decoder.data.data(),4);
                        const auto head=_mm512_mask_i32gather_epi32(_mm512_setzero_si512(),0xffff,
                                        index,m.decoder.head.data(),4);
                        const auto flip=_mm512_and_si512(key,bottom);
                        const auto next=_mm512_or_si512(head,_mm512_andnot_si512(small,raw));
                        _mm512_store_si512(keys+i,_mm512_xor_si512(next,flip));
                        const auto d=_mm512_srai_epi32(_mm512_slli_epi32(raw,22),22);
                        auto val=_mm512_mask_sub_epi32(d,_mm512_test_epi32_mask(flip,flip),
                                                        _mm512_setzero_si512(),d);
                        if constexpr (stack) {
                            const auto s=_mm512_srai_epi32(_mm512_slli_epi32(raw,10),20);
                            val=_mm512_add_epi32(val,s);
                        }
                        _mm512_store_si512(sums+i,_mm512_add_epi32(_mm512_load_si512(sums+i),val));
                    }
#endif
                    for (;i<cnt;++i) {
                        const auto v=m.decoder.get(keys[i]|a);
                        keys[i]=v.next;
                        sums[i]+=v.prior+v.delta;
                    }
                }
                for (int i=0;i<cnt;++i) {
                    const u32 minus=roots ? u32(sums[i]<0) : (stack ? (data[i].key&1) : 0);
                    const int val=data[i].value+(minus ? -sums[i] : sums[i]);
                    if (val<=floor) continue;
                    ++positives;
                    best=std::max(best,val);
                    // In final mode choose the successful terminal
                    // orientation at the root and keep its actual exit.
                    // In stack mode the sign is separate from the phase.
                    const u32 key=keys[i]^(stack ? minus : (minus ? m.decoder.flip : 0));
                    const auto entry=links[data[i].state];
                    const u32 a=entry.digit[0],b=entry.digit[1];
                    if (a&1) out1.push_back({key,a,val});
                    else out0.push_back({key,a,val});
                    if (b) out1.push_back({key,b,val});
                }
            }
            now[g].clear();
        }
        now.swap(later);
        if (positives) {
            s.peak=std::max(s.peak,i64(m.q)*best-total_toll);
            s.positives+=positives;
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

template<bool stack>
int search(int h,int d,int q,int price,int low,u64 batch,u64 start,u64 stop,u64 stride) {
    if (start>=stop || stop>(u64(1)<<(h-!stack))) return 2;
    Config<stack> cfg(h,d,q,price,low);
    const auto begin=std::clock();
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length,toll"<<std::endl;
    #pragma omp parallel
    {
        Worker<stack> worker(cfg);
        #pragma omp for schedule(dynamic,1) ordered
        for (u64 i=start;i<stop;i+=stride) {
            const u64 end=std::min(stop,i+stride);
            Stats s;
            for (u64 j=i;j<end;j+=batch) worker.run(j,std::min(j+batch,end),s);
            #pragma omp ordered
            {
                s.write(h,d,q,i,end,false);
                std::cout<<','<<price<<std::endl;
            }
        }
    }
    std::fprintf(stderr,"search CPU seconds %.6f\n",double(std::clock()-begin)/CLOCKS_PER_SEC);
    return 0;
}
}

int main(int argc,char** argv) {
    if (argc<8 || argc>11) return 2;
    const std::string mode=argv[1];
    const bool stack=mode=="stack";
    if (!stack && mode!="final") return 2;
    const int h=std::stoi(argv[2]),d=std::stoi(argv[3]),q=std::stoi(argv[4]);
    const int price=std::stoi(argv[5]),b=std::stoi(argv[6]),low=std::stoi(argv[7]);
    if (h<1 || h>38 || low<1 || low>31 || h<low || h-low>10 ||
        b<0 || b>20 || d<1 || d>14 || q<1 || q>1000000 || price<1 || price>1000000000) return 2;
    const u64 total=u64(1)<<(h-!stack),batch=u64(1)<<b;
    const u64 start=argc>8?std::stoull(argv[8]):0;
    const u64 stop=argc>9?std::stoull(argv[9]):total;
    const u64 stride=argc>10?std::stoull(argv[10]):32;
    if (start>=stop || stop>total || !stride || stride>65536) return 2;
    return (stack?charged::search<true>:charged::search<false>)
           (h,d,q,price,low,batch,start,stop,stride*batch);
}
