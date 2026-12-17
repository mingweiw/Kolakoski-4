// Positive-prefix search for final-row imbalance with two phase symmetries.
// ./folded 12 8 240 127 7 10 0 2048 2 1
// ./folded 34 11 20000 969397 17 33 0 8589934592 8 3
// ./folded 34 11 20000 969397 17 33 0 4294967296 8 3 --pairs
// See fixed_cost.md. Do not disable assertions.
#include "charge32.hpp"
#include "stack.hpp"
#include <ctime>
#ifdef KOLA_GATHER
#include <immintrin.h>
#endif

namespace folded {
using namespace bound;
constexpr u32 dmask=4095, parity_bit=4096, low_mask=8191, head_mask=16383;
struct Piece {
    // Phase bits except the last. Parity tells whether the last bit flips.
    u32 next, parity;
    int delta;
};

struct Table {
    const int h;
    u32 flip,mask;
    int peak=0;
    LargeTable<u32> data;
    alignas(64) std::array<u32,head_mask+1> head{};

    static u32 pack(u32 next, u32 parity, int delta) {
        assert(parity<=1 && delta>=-2048 && delta<2048);
        return (next&~low_mask)|(parity*parity_bit)|(u32(delta)&dmask);
    }
    // A lookup always starts with the final orientation set to 1.
    // Restore the penultimate orientation by complementing its output.
    // The first run at the last step is a run of 1's (negative sign).
    Piece get(u32 phase,u32 a,int shift=0) const {
        const u32 index=((phase<<1)|a)&mask;
        const u32 raw=data[u64(index)<<shift];
        const u32 out=(raw&~low_mask)|head[index&head_mask];
        const u32 toggle=phase&flip;
        const u32 parity=(raw>>12)&1;
        const int d=int((raw&dmask)^2048)-2048;
        return {out^toggle,parity,toggle?-int(3*parity)-d:d};
    }

    explicit Table(int depth) : h(depth), data(u64(1)<<(depth-1)) {
        const int base=h<=14?h:std::min(26,h-1);
        flip=1u<<(base-2);
        mask=2*flip-1;
        {
            charged::Dictionary<false> full;
            while (full.h<base) full.grow();
            peak=full.terminal;
            for (u32 i=0;i<=std::min(head_mask,(1u<<base)-1);++i)
                head[i]=(full.get(i).next>>1)&low_mask&mask;
            const u32 n=u32(1)<<(base-1);
            #pragma omp parallel for schedule(static) if(base>=18)
            for (u32 i=0;i<n;++i) {
                const auto a=full.get(i);
                data[u64(i)<<(h-base)]=pack((a.next>>1)&mask,(a.next>>base)&1,a.delta);
            }
            // Compare both penultimate colors against the old dictionary.
            #pragma omp parallel for schedule(static) if(base>=18)
            for (u32 i=0;i<2*n;++i) {
                const auto x=full.get(i);
                const Piece y=get(i>>1,i&1,h-base);
                assert(x.delta==y.delta && (x.next>>1)==(y.next|(y.parity<<(base-1))));
            }
        }
        // At each stage the old entries occupy the future even positions.
        // All new odd positions are independent. Finish those before
        // updating even positions from just their own previous value.
        for (int level=base;level<h;++level) {
            const u64 n=u64(1)<<(level-1);
            const int shift=h-level;
            int mx=0;
            u64 odds=0;
            #pragma omp parallel for schedule(static) reduction(max:mx) reduction(+:odds) if(level>=17)
            for (u64 i=0;i<n;++i) {
                const u32 c=i&1;
                const Piece x=get(u32(i>>1),c,shift);
                const Piece y=get(x.next,c,shift);
                const int d=x.delta+(x.parity?-y.delta:y.delta);
                const u32 p=x.parity^y.parity;
                data[(2*i+1)<<(shift-1)]=pack((y.next<<1)|(1-c),p,d);
                mx=std::max({mx,std::abs(d),std::abs(-int(3*p)-d)});
                odds+=(u32(d)&1)+(u32(-int(3*p)-d)&1);
            }
            #pragma omp parallel for schedule(static) reduction(max:mx) reduction(+:odds) if(level>=17)
            for (u64 i=0;i<n;++i) {
                const u32 c=i&1;
                const Piece x=get(u32(i>>1),c,shift);
                data[i<<shift]=pack((x.next<<1)|(1-c),x.parity,x.delta);
                mx=std::max({mx,std::abs(x.delta),std::abs(-int(3*x.parity)-x.delta)});
                odds+=(u32(x.delta)&1)+(u32(-int(3*x.parity)-x.delta)&1);
            }
            assert(odds&1);
            peak=mx;
            flip<<=1;
            mask=2*flip-1;  // unsigned wrap gives UINT32_MAX at h=33
            std::fprintf(stderr,"folded %d, peak %d, odd lengths %lu\n",level+1,peak,odds);
        }
        assert(u64(mask)+1==data.size());
    }
};

struct Config {
    int h,d,q,price,top;
    u32 groups;
    Table table;
    Language driver;
    std::vector<stacked::Pattern> upper;
    Config(int height,int tests,int scale,int toll,int low):
        h(height),d(tests),q(scale),price(toll),top(h-low),groups(2u<<top),
        table(low),driver(d) {
        for (auto& entry:driver.links)
            if (!entry.digit[0]) std::swap(entry.digit[0],entry.digit[1]);
        for (u32 i=0;i<groups;++i) {
            upper.emplace_back(i,top);
            const auto& u=upper.back();
            assert(u.next<groups && !(u.next&1));
            const u64 bound=u.word.size()*u64(table.peak);
            assert(2*bound*limit+3<(u64(1)<<31));
            assert(u64(limit)*(q*bound+price)<(u64(1)<<62));
        }
    }
};

struct Job { u32 phase,state; int code; };
constexpr int lanes=512;
struct Worker {
    const Config& c;
    std::vector<std::vector<Job>> now,later;
    alignas(64) u32 keys[lanes];
    alignas(64) int codes[lanes];
    explicit Worker(const Config& cfg): c(cfg),now(c.groups),later(c.groups) {}

    void apply(u32 a,int count) {
        const auto& t=c.table;
        int i=0;
#ifdef KOLA_GATHER
        const auto one=_mm512_set1_epi32(1);
        const auto flag=_mm512_set1_epi32(int(t.flip));
        const auto low=_mm512_set1_epi32(low_mask);
        const auto digit=_mm512_set1_epi32(int(a));
        for (;i+15<count;i+=16) {
            const auto phase=_mm512_load_si512(keys+i);
            const auto bit=_mm512_and_si512(phase,flag);
            const auto full=_mm512_or_si512(_mm512_add_epi32(phase,phase),digit);
            const auto idx=_mm512_and_si512(full,_mm512_set1_epi32(int(t.mask)));
            // Center the table so the largest 2^32-slot dictionary
            // is indexed by signed offsets -2^31 through 2^31-1.
            const auto raw=_mm512_mask_i32gather_epi32(_mm512_setzero_si512(),0xffff,
                           _mm512_sub_epi32(idx,flag),t.data.data()+t.flip,4);
            const auto v=_mm512_and_si512(idx,_mm512_set1_epi32(head_mask));
            const auto head=_mm512_mask_i32gather_epi32(_mm512_setzero_si512(),0xffff,
                           v,t.head.data(),4);
            const auto out=_mm512_or_si512(head,_mm512_andnot_si512(low,raw));
            _mm512_store_si512(keys+i,_mm512_xor_si512(out,bit));
            const auto parity=_mm512_and_si512(_mm512_srli_epi32(raw,12),one);
            const auto d=_mm512_srai_epi32(_mm512_slli_epi32(raw,20),20);
            const auto three=_mm512_mullo_epi32(parity,_mm512_set1_epi32(-3));
            const auto val=_mm512_mask_sub_epi32(d,_mm512_test_epi32_mask(bit,bit),three,d);
            const auto z=_mm512_add_epi32(_mm512_load_si512(codes+i),_mm512_add_epi32(val,val));
            _mm512_store_si512(codes+i,_mm512_mask_sub_epi32(z,_mm512_test_epi32_mask(parity,parity),one,z));
        }
#endif
        for (;i<count;++i) {
            const Piece x=t.get(keys[i],a);
            keys[i]=x.next;
            const int z=codes[i]+2*x.delta;
            codes[i]=x.parity?1-z:z;
        }
    }

    template<bool roots> bool extend(Stats& s,int j) {
        if (j>limit) std::abort();
        const i64 cost=i64(j)*c.price;
        const i64 floor=cost/c.q;
        int best=0;
        u64 positives=0;
        const Links* links=c.driver.links.data();
        for (u32 g=0;g<c.groups;++g) {
            const auto& upper=c.upper[g];
            auto& out0=later[upper.next];
            auto& out1=later[upper.next+1];
            const u64 n=now[g].size();
            if (n>(1u<<24)) std::abort();
            s.visits+=n;
            for (u64 start=0;start<n;start+=lanes) {
                const int size=int(std::min<u64>(n-start,lanes));
                const Job* src=now[g].data()+start;
                for (int i=0;i<size;++i) {
                    keys[i]=src[i].phase;
                    codes[i]=src[i].code;
                }
                for (u32 a:upper.word) apply(a,size);
                for (int i=0;i<size;++i) {
                    int code=codes[i];
                    // Last color 1 stores 2*x, color 2 stores 1-2*x.
                    const int neg=u32(code)&1;
                    int val=(code-neg)/2;
                    if (neg) val=-val;
                    if constexpr (roots) {
                        if (val<0) {
                            val=-val;
                            code^=1;
                        }
                    }
                    if (val<=floor) continue;
                    ++positives;
                    best=std::max(best,val);
                    const auto entry=links[src[i].state];
                    const u32 a=entry.digit[0], b=entry.digit[1];
                    if (a&1) out1.push_back({keys[i],a,code});
                    else out0.push_back({keys[i],a,code});
                    if (b) out1.push_back({keys[i],b,code});
                }
            }
            now[g].clear();
        }
        now.swap(later);
        if (positives) {
            s.peak=std::max(s.peak,i64(c.q)*best-cost);
            s.positives+=positives;
            s.longest=std::max(s.longest,j);
            s.hist[j]+=positives;
        }
        return positives>0;
    }
    void run(u64 begin,u64 end,Stats& s) {
        const u32 mask=(1u<<c.top)-1;
        for (u64 i=begin;i<end;++i) {
            const u32 group=(i&mask)<<1, phase=u32(i>>c.top);
            now[group].push_back({phase,2,0});
            now[group+1].push_back({phase,3,0});
        }
        if (!extend<true>(s,1)) return;
        for (int j=2;extend<false>(s,j);++j) {}
    }

    // Run both penultimate orientations along the same paths. For the
    // canonical penultimate and final colors equal to 1, let x be the
    // cumulative excess, p the parity of the penultimate length. The
    // two charges, after root orientation, use s*x and s*(x+3*p).
    // At the root no surviving pair can require opposite choices of s
    // since the first toll is at least 3 units of excess.
    static constexpr u32 state_mask=(1u<<29)-1;
    template<bool roots> bool extend_both(Stats& s0,Stats& s1,int j) {
        if (j>limit) std::abort();
        const i64 cost=i64(j)*c.price;
        const i64 threshold=cost/c.q;
        u64 n0=0,n1=0,p0=0,p1=0;
        int best0=0,best1=0;
        const Links* links=c.driver.links.data();
        for (u32 g=0;g<c.groups;++g) {
            const auto& upper=c.upper[g];
            auto& out0=later[upper.next];
            auto& out1=later[upper.next+1];
            const u64 n=now[g].size();
            if (n>(1u<<24)) std::abort();
            for (u64 start=0;start<n;start+=lanes) {
                const int size=int(std::min<u64>(n-start,lanes));
                const Job* src=now[g].data()+start;
                for (int i=0;i<size;++i) {
                    keys[i]=src[i].phase;
                    codes[i]=src[i].code;
                }
                for (u32 a:upper.word) apply(a,size);
                for (int i=0;i<size;++i) {
                    const int code=codes[i], p=u32(code)&1;
                    const int x=(p?1-code:code)/2;
                    const u32 meta=src[i].state;
                    const int neg=roots?int(x<0):int((meta>>29)&1);
                    const int v0=neg?-x:x, v1=v0+(neg?-3:3)*p;
                    const u32 live=meta>>30;
                    n0+=live&1;
                    n1+=live>>1;
                    const u32 a0=(live&1)&u32(v0>threshold);
                    const u32 a1=(live>>1)&u32(v1>threshold);
                    const u32 survivors=a0+2*a1;
                    if (!survivors) continue;
                    p0+=a0;
                    p1+=a1;
                    if (a0) best0=std::max(best0,v0);
                    if (a1) best1=std::max(best1,v1);
                    const u32 flags=(survivors<<30)|(u32(neg)<<29);
                    const auto entry=links[meta&state_mask];
                    const u32 a=entry.digit[0], b=entry.digit[1];
                    if (a&1) out1.push_back({keys[i],a|flags,code});
                    else out0.push_back({keys[i],a|flags,code});
                    if (b) out1.push_back({keys[i],b|flags,code});
                }
            }
            now[g].clear();
        }
        now.swap(later);
        auto count=[&](Stats& s,u64 visited,u64 positive,int best) {
            s.visits+=visited;
            if (positive) {
                s.peak=std::max(s.peak,i64(c.q)*best-cost);
                s.positives+=positive;
                s.longest=std::max(s.longest,j);
                s.hist[j]+=positive;
            }
        };
        count(s0,n0,p0,best0);
        count(s1,n1,p1,best1);
        return p0+p1>0;
    }
    void run_both(u64 begin,u64 end,Stats& s0,Stats& s1) {
        assert(c.price>=3*c.q && c.driver.links.size()<=state_mask);
        const u32 mask=(1u<<c.top)-1;
        for (u64 i=begin;i<end;++i) {
            const u32 group=(i&mask)<<1, phase=u32(i>>c.top);
            assert(phase<c.table.flip);
            now[group].push_back({phase,(3u<<30)|2,0});
            now[group+1].push_back({phase,(3u<<30)|3,0});
        }
        if (!extend_both<true>(s0,s1,1)) return;
        for (int j=2;extend_both<false>(s0,s1,j);++j) {}
    }
};
} // namespace folded

int main(int argc,char** argv) {
    using namespace folded;
    const bool paired=argc==12 && std::string(argv[11])=="--pairs";
    if (argc!=11 && !paired) return 2;
    int h=std::stoi(argv[1]), d=std::stoi(argv[2]), q=std::stoi(argv[3]),
        price=std::stoi(argv[4]), b=std::stoi(argv[5]), low=std::stoi(argv[6]),
        span=std::stoi(argv[9]), threads=std::stoi(argv[10]);
    u64 first=std::stoull(argv[7]), last=std::stoull(argv[8]);
    if (h<2 || h>38 || low<2 || low>33 || low>h || h-low>10 ||
        d<1 || d>14 || b<0 || b>20 || price<1 || price>100000000 ||
        q<1 || q>1000000 || first>=last || last>(u64(1)<<(h-1)) ||
        span<1 || span>65536 || threads<1 || threads>64) return 2;
    const u64 offset=u64(1)<<(h-2);
    if (paired && (last>offset || price<3*q)) return 2;
    const u64 batch=u64(1)<<b, stride=batch*span;
    const auto started=std::clock();
    Config cfg(h,d,q,price,low);
    const auto begin=std::clock();
    std::fprintf(stderr,"setup CPU seconds %.6f\n",double(begin-started)/CLOCKS_PER_SEC);
    std::cout<<"h,driver_depth,q,begin,end,visits,positive,max_charge,longest,count_by_length,toll"<<std::endl;
    #pragma omp parallel num_threads(threads)
    {
        Worker worker(cfg);
        #pragma omp for schedule(dynamic,1) ordered
        for (u64 i=first;i<last;i+=stride) {
            const u64 end=std::min(last,i+stride);
            Stats s,other;
            for (u64 j=i;j<end;j+=batch) {
                if (paired) worker.run_both(j,std::min(j+batch,end),s,other);
                else worker.run(j,std::min(j+batch,end),s);
            }
            #pragma omp ordered
            {
                s.write(h,d,q,i,end,false);
                std::cout<<','<<price<<std::endl;
                if (paired) {
                    other.write(h,d,q,i+offset,end+offset,false);
                    std::cout<<','<<price<<std::endl;
                }
            }
        }
    }
    std::fprintf(stderr,"search CPU seconds %.6f\n",double(std::clock()-begin)/CLOCKS_PER_SEC);
}
