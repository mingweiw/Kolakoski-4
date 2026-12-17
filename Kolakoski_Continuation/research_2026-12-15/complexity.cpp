// Count all strong bispecial words, including their flanks.
// ./complexity 12 10 hist.csv > levels.csv
// ./complexity 12 10 hist-single.csv --single > levels-single.csv
// Each histogram row stores a generation, a length and its multiplicity.
// Optional --literal h omits the two flanks at the last h steps.
// See complexity.md for the two boundary recursions.
#include "packed.hpp"
#include <fstream>
#include <iostream>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef NDEBUG
#error Keep assertions on
#endif

namespace {
std::string show(i128 n) {
    assert(n >= 0);
    std::string a;
    do {
        a.push_back('0'+int(n%10));
        n /= 10;
    } while (n);
    std::reverse(a.begin(),a.end());
    return a;
}

// Zero-based digits. Grow only the upper few padded steps literally.
std::vector<std::string> pad(const std::vector<std::string>& words) {
    std::vector<std::string> next;
    for (const auto& w:words) for (int c=0;c<2;++c) {
        std::string a(1,char(1-c));
        int color=c;
        for (int x:w) {
            a.append(1+x,char(color));
            color=1-color;
        }
        a.push_back(char(color));
        next.emplace_back(std::move(a));
    }
    return next;
}

struct Lower {
    Packed table;
    LargeTable<u32> right{0};
    // The outgoing first color is the next added flank. Integrate
    // that digit with the remaining colors, then add their flanks.
    void grow(int literal) {
        const u32 count=1u<<table.h;
        LargeTable<u32> next(count);
        const u32 prev=u32(right.size()-1);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(count>=(1u<<18))
        #endif
        for (u32 p=0;p<count;++p) {
            const Segment a=table.get(p);
            const u64 length=table.h<literal?0:a.length+u64(right[(a.next>>1)&prev]);
            assert(length<=UINT32_MAX);
            next[p]=u32(length);
        }
        right.swap(next);
        next.clear();
        next.shrink_to_fit();
        table.grow();
    }
};

void tally(const Lower& lower,const std::vector<std::string>& words,
           std::vector<u64>& hist,int threads) {
    const u32 half=u32(lower.right.size());
    const u32 mask=half-1;
    assert(2*half==(1u<<lower.table.h));
    assert(half*words.size()<=(u64(1)<<32));
    const u64 batch=32;
    const u64 blocks=(half+batch-1)/batch;
    const u64 jobs=blocks*words.size();
    #ifndef _OPENMP
    (void)threads;
    #else
    #pragma omp parallel num_threads(threads) if(jobs>=4096)
    #endif
    {
        std::vector<u64> local(hist.size());
        std::array<u32,batch> lengths,states;
        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for (u64 job=0;job<jobs;++job) {
            const auto& w=words[job/blocks];
            const u32 from=u32(job%blocks*batch);
            const u32 n=std::min<u32>(half-from,batch);
            for (u32 i=0;i<n;++i) {
                lengths[i]=lower.right[mask^(from+i)];
                states[i]=(from+i)<<1;
            }
            for (u32 a:w) {
                for (u32 i=0;i<n;++i) {
                    const Segment piece=lower.table.get(states[i]|a);
                    assert(piece.length<=UINT32_MAX-lengths[i]);
                    lengths[i]+=piece.length;
                    states[i]=piece.next;
                }
            }
            for (u32 i=0;i<n;++i) {
                const u64 total=lengths[i]+u64(lower.right[(states[i]>>1)&mask]);
                assert(total<local.size());
                ++local[total];
            }
        }
        #ifdef _OPENMP
        #pragma omp critical
        #endif
        for (size_t i=0;i<hist.size();++i) hist[i]+=local[i];
    }
}
} // namespace

int main(int argc,char** argv) {
    if (argc<4) return 2;
    int i=4;
    bool single=false;
    if(i<argc && std::string(argv[i])=="--single") {single=true;++i;}
    int literal=0;
    if(i+2==argc && std::string(argv[i])=="--literal") {
        literal=std::stoi(argv[i+1]);i+=2;
    }
    if(i!=argc) return 2;
    int last=std::stoi(argv[1]),cut=std::stoi(argv[2]);
    if (last<1 || last>32 || cut<1 || cut>30 || cut>last || last-cut>6) return 2;
    if(literal<0 || literal>cut) return 2;
    std::ofstream out(argv[3]);
    if (!out) return 2;
    out<<"j,length,words\n"<<(single?"0,1,2\n":"0,2,2\n");
    std::cout<<"j,words,minimum,maximum,distinct_lengths,mass,squares\n"
             <<(single?"0,2,1,1,1,2,2":"0,2,2,2,1,4,8")<<std::endl;
    Lower lower;
    u32 maxlen=single?1:2,minlen=maxlen;
    int threads=1;
    #ifdef _OPENMP
    threads=std::min(4,omp_get_max_threads());
    omp_set_num_threads(threads);
    #endif
    std::vector<std::string> upper{std::string("\0\1",2)};
    if (single) upper={std::string(1,char(0)),std::string(1,char(1))};
    for (int j=1;j<=last;++j) {
        if (j<=cut) lower.grow(literal);
        else upper=pad(upper);
        // A new padding step, just before the literal ones, adds two
        // flank images. The old central part gets one extra integration.
        const u64 flanks=j>literal ? 2ull<<literal : 0;
        std::vector<u64> hist((5*u64(maxlen)+2)/3+flanks+1);
        tally(lower,upper,hist,threads);
        u64 total=0,mass=0;
        u32 lo=UINT32_MAX,hi=0,used=0;
        i128 squares=0;
        for (u32 n=0;n<hist.size();++n) if (hist[n]) {
            // Bottom flip. Only the pair experiment also uses reversal.
            const u64 count=(single?2:4)*u64(hist[n]);
            out<<j<<','<<n<<','<<count<<'\n';
            total+=count;
            mass+=n*count;
            squares+=i128(n)*n*count;
            lo=std::min(lo,n);
            hi=n;
            ++used;
        }
        assert(total==(u64(2)<<j));
        const int k=std::min(j,literal);
        assert(mass+4*(size_at(k)<<(j-k))==(single?5:6)*size_at(j));
        // The literal steps increase the extrema weakly. With a new
        // pad, the central part still occurs inside the longer word.
        assert(lo>=minlen && hi>=maxlen);
        if(j>literal) assert(lo>=minlen+2 && hi>=maxlen+2);
        out.flush();
        assert(out);
        std::cout<<j<<','<<total<<','<<lo<<','<<hi<<','<<used<<','
                 <<mass<<','<<show(squares)<<std::endl;
        minlen=lo;
        maxlen=hi;
    }
}
