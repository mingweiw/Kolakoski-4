// Lengths from seed 2. One representative per last-color pair.
// Usage: ./seed_hist 31 28 seed.csv > seed_levels.csv
#include "packed.hpp"
#include <fstream>
#include <iostream>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef NDEBUG
#error Keep assertions on
#endif

using Words = std::vector<std::string>;

static Words grow(const Words& words) {
    Words next;
    for (const auto& w:words) {
        for (int first:{0,1}) {
            int c=first;
            std::string a;
            for (int x:w) {
                a.append(x+1,char(c));
                c=1-c;
            }
            next.emplace_back(std::move(a));
        }
    }
    return next;
}

static std::string decimal(i128 x) {
    assert(x>0);
    std::string r;
    do {
        r.push_back('0'+int(x%10));
        x/=10;
    } while(x);
    std::reverse(r.begin(),r.end());
    return r;
}

static void count(const Packed& t, const Words& words, std::vector<u64>& hist) {
    constexpr u32 batch=32;
    const u32 n=u32(1)<<(t.h-1);
    const u64 blocks=(n+batch-1)/batch, jobs=blocks*words.size();
    #ifdef _OPENMP
    #pragma omp parallel if(jobs>=4096)
    #endif
    {
        std::vector<u64> local(hist.size());
        std::array<u32,batch> phases, lengths;
        std::array<int,batch> signs;
        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for (u64 job=0;job<jobs;++job) {
            const u32 start=u32(job%blocks)*batch;
            const auto& w=words[job/blocks];
            const u32 m=std::min(batch,n-start);
            for (u32 i=0;i<m;++i) {
                phases[i]=(start+i)<<1;
                lengths[i]=0;
                signs[i]=0;
            }
            for (u32 v:w) {
                for (u32 i=0;i<m;++i) {
                    const auto seg=t.get(phases[i]|v);
                    lengths[i]+=seg.length;
                    signs[i]+=seg.sum;
                    phases[i]=seg.next;
                }
            }
            for (u32 i=0;i<m;++i) {
                const int d=signs[i], x=int(lengths[i]);
                assert(std::abs(d)<=x && (x+d)%2==0);
                // Both possible orientations of the penultimate row.
                const u32 a=(3*x+d)/2, b=(3*x-d)/2;
                assert(a<local.size() && b<local.size());
                ++local[a];
                ++local[b];
            }
        }
        #ifdef _OPENMP
        #pragma omp critical
        #endif
        for (size_t i=0;i<hist.size();++i) hist[i]+=local[i];
    }
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    const int last=std::stoi(argv[1]), cut=std::stoi(argv[2]);
    // At most 2^7 upper letters, lower length <2^20 and |sum| <=2^14.
    if (last<2 || last>34 || cut<1 || cut>30 || cut>=last || last-1-cut>7) return 2;
    #ifdef _OPENMP
    omp_set_num_threads(std::min(4,omp_get_max_threads()));
    #endif
    std::ofstream out(argv[3]);
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out<<"h,length,pairs\n1,2,1\n";
    std::cout<<"h,pairs,minimum,maximum,distinct_lengths,mass,squares\n"
             <<"1,1,2,2,1,2,4"<<std::endl;
    Packed t;
    Words words{std::string(1,'\1')};
    u32 prev=2;
    for (int h=2;h<=last;++h) {
        if (h-1<=cut) t.grow();
        else words=grow(words);
        std::vector<u64> hist(2*prev+1);
        count(t,words,hist);
        u64 total=0, mass=0;
        i128 squares=0;
        u32 lo=UINT32_MAX, hi=0, used=0;
        for (u32 l=0;l<hist.size();++l) if (hist[l]) {
            const u64 freq=hist[l];
            out<<h<<','<<l<<','<<freq<<'\n';
            total+=freq;
            mass+=l*freq;
            squares+=i128(l)*l*freq;
            lo=std::min(l,lo);
            hi=l;
            ++used;
        }
        assert(total==(u64(1)<<(h-1)));
        assert(mass==size_at(h-1));
        out.flush();
        std::cout<<h<<','<<total<<','<<lo<<','<<hi<<','<<used<<','
                 <<mass<<','<<decimal(squares)<<std::endl;
        prev=hi;
    }
    out.close();
}
