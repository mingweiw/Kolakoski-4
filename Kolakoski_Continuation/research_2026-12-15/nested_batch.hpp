#pragma once
// Included by nested.cpp. Process 32 trajectories in the upper six
// phase bits, in addition to the final-bit symmetry checked at setup.
// All 32 have the same low-bit itinerary. On each visit to a low key,
// only earlier visits to that low key can raise a multiplicity.
#if defined(__AVX512BW__)
#include <immintrin.h>

namespace nested_batch {
struct alignas(64) Step {
    __m512i next, width;
};
struct alignas(64) Sum {
    __m512i even, odd;
    void add(__m512i w) {
        even=_mm512_add_epi32(even,_mm512_and_si512(w,_mm512_set1_epi32(65535)));
        odd=_mm512_add_epi32(odd,_mm512_srli_epi32(w,16));
    }
    void clear() { even=odd=_mm512_setzero_si512(); }
    void store(u32* dest) const {
        alignas(64) u32 a[16], b[16];
        _mm512_store_si512(a,even);
        _mm512_store_si512(b,odd);
        for (unsigned i=0;i<16;++i) {
            dest[2*i]=a[i];
            dest[2*i+1]=b[i];
        }
    }
};
struct alignas(64) Record { __m512i phases; };

static void run(int n, const Table& lower, const Counts& counts,
                std::vector<Matrix>& partial) {
    const int k=lower.depth, upper=n-k;
    assert(6<=k && k<=16);
    const u32 low_count=2u<<(k-6), high=1u<<k, shift=k-5;
    const u32 top_count=2u<<upper;
    const u64 flip=u64(1)<<n;
    const __m512i last=_mm512_set1_epi16(32);
    std::vector<Step> step(low_count);
    std::vector<u32> low_next(low_count);
    alignas(64) std::uint16_t id[32];
    for (u32 i=0;i<32;++i) id[i]=i;
    const __m512i identity=_mm512_load_si512(id);
    u32 peak=0;
    for (u32 x=0;x<low_count;++x) {
        alignas(64) std::uint16_t to[32], width[32];
        low_next[x]=lower.lookup(x).next&(low_count-1);
        for (u32 i=0;i<32;++i) {
            const u32 key=x|(i<<shift);
            const auto a=lower.lookup(key), b=lower.lookup(key|high);
            assert((a.next&(low_count-1))==low_next[x] && !(a.next&1));
            assert(b.next==(a.next^high) && b.length==a.length);
            assert(a.length<65536 && (a.next>>shift)<64);
            peak=std::max(peak,a.length);
            to[i]=a.next>>shift;
            width[i]=a.length;
        }
        step[x]={_mm512_load_si512(to),_mm512_load_si512(width)};
    }
    #pragma omp parallel
    {
        auto& out=partial[omp_get_thread_num()];
        std::vector<int> head(low_count), prev;
        std::vector<Record> record;
        // A bin accumulates the width of each visit on which the count
        // first reaches its index. The final differences count exact m.
        Sum bin[256]{};
        alignas(64) u32 rows[257][32]{};
        #pragma omp for schedule(dynamic,8)
        for (u32 top=0;top<top_count;++top) {
            const auto word=expand(top,upper);
            assert(u64(peak)*word.size()<(u64(1)<<32) && word.size()<65536);
            const int len=int(word.size());
            prev.resize(len);
            record.resize(len);
            for (u32 v=0;v<low_count;v+=2) {
                std::fill(head.begin(),head.end(),-1);
                u32 low=v, maximum=1;
                __m512i phase=identity;
                for (int i=0;i<len;++i) {
                    const u32 x=low|word[i];
                    low=low_next[x];
                    const __m512i old=phase;
                    // Permute on bits 0..4. The last phase bit is
                    // propagated by xor and has no effect on width.
                    phase=_mm512_xor_si512(_mm512_permutexvar_epi16(old,step[x].next),
                                           _mm512_and_si512(old,last));
                    const __m512i w=_mm512_permutexvar_epi16(old,step[x].width);
                    const int j=head[x];
                    head[x]=i;
                    prev[i]=j;
                    record[i].phases=old;
                    __m512i matches=_mm512_setzero_si512();
                    for (int p=j;p>=0;p=prev[p]) {
                        const auto equal=_mm512_cmpeq_epi16_mask(record[p].phases,old);
                        matches=_mm512_mask_add_epi16(matches,equal,matches,
                                                       _mm512_set1_epi16(1));
                    }
                    const auto another=_mm512_cmpneq_epi16_mask(matches,_mm512_setzero_si512());
                    if (!another) {
                        bin[1].add(w);
                    } else {
                        bin[1].add(_mm512_maskz_mov_epi16(~another,w));
                        __mmask32 mask=another;
                        u32 m=1;
                        while (mask) {
                            ++m;
                            assert(m<256);
                            const auto hit=_mm512_cmpeq_epi16_mask(matches,_mm512_set1_epi16(m-1));
                            bin[m].add(_mm512_maskz_mov_epi16(hit,w));
                            mask&=~hit;
                        }
                        maximum=std::max(maximum,m);
                    }
                }
                for (u32 j=1;j<=maximum;++j) {
                    bin[j].store(rows[j]);
                    bin[j].clear();
                }
                std::fill_n(rows[maximum+1],32,0u);
                for (u32 i=0;i<32;++i) {
                    const u64 key=top|((u64(v)|(u64(i)<<shift))<<upper);
                    auto& a=out[counts[key]];
                    auto& b=out[counts[key|flip]];
                    for (u32 m=1;m<=maximum;++m) {
                        assert(rows[m][i]>=rows[m+1][i]);
                        const u64 sites=u64(m)*(rows[m][i]-rows[m+1][i]);
                        a[m]+=sites;
                        b[m]+=sites;
                    }
                }
            }
            if (top_count>=4096 && !(top%1024))
                std::fprintf(stderr,"batch top %u of %u, CPU %.1fs\n",
                             top,top_count,double(std::clock())/CLOCKS_PER_SEC);
        }
    }
}
}
#endif
