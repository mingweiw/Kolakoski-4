// Periodic double integrals from the letter 1. See odd_circles.md.
// odd_circles M J [gather] outputs j=0..J. Store the driver w_M literally.
// odd_circles direct J D uses an independent length and sum traversal.
#include "sum_index.hpp"
#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <climits>
#include <cstdio>
#include <ctime>
#include <stdexcept>
#include <string>
#if defined(KOLA_GATHER)
#include <immintrin.h>
#endif
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using kola::u32;
using kola::u64;
using i64=std::int64_t;
using Byte=unsigned char;
using Word=std::vector<Byte>;
struct Step { u32 next; std::int32_t gain; };
static_assert(sizeof(Step)==8);
using Table=std::vector<Step>;

i64 sign(u32 phase,u32 hi) { return __builtin_parity(phase&hi) ? -1 : 1; }

// The seed is a bit at position 0, zero for a 1, one for a 2.
// d ordinary colors precede a final pair of color bits (mask hi).
// Store exit with pair initialized to 00, and the joint excess
// for initial pairs 00 and 11. Flipping either bit negates it.
Table grow(const Table& old) {
    const u32 span=old.size(), hi=3*span, mask=span-1;
    Table next(2*span);
    for (u32 q=0;q<span;++q) {
        Step a=old[q], b=old[(a.next&mask)|(q&1)];
        u32 flip=(1-(q&1))<<1;
        i64 z=a.gain+sign(a.next,hi)*b.gain;
        assert(-i64(span)<=z && z<=i64(span));
        next[2*q]={(a.next<<1)|flip,a.gain};
        next[2*q+1]={((b.next^(a.next&hi))<<1)|flip,std::int32_t(z)};
        assert((z&1)==(next[2*q+1].next/(4*span)));
    }
    return next;
}

struct Batch {
    static constexpr unsigned B=64;
    alignas(64) u32 phase[B]{};
    alignas(64) i64 sum[B]{};

    void scan(const Word& w,const Table& tab,unsigned size) {
        const u32 mask=tab.size()-1, hi=3*(mask+1);
        for (Byte x:w) {
            for (unsigned i=0;i<size;++i) {
                u32 p=phase[i];
                Step a=tab[(p&mask)|x];
                phase[i]=(p&hi)^a.next;
                sum[i]+=sign(p,hi)*a.gain;
            }
        }
    }
#if defined(KOLA_GATHER)
    // 8 groups, each handling 8 independent copies of w.
    void scan64(const Word& w,const Table& tab) {
        __m512i p[8],z[8];
        for (int k=0;k<8;++k) {
            p[k]=_mm512_cvtepu32_epi64(_mm256_load_si256(
                reinterpret_cast<const __m256i*>(phase+8*k)));
            z[k]=_mm512_setzero_si512();
        }
        const __m512i mask=_mm512_set1_epi64(tab.size()-1);
        const __m512i hi=_mm512_set1_epi64(3*tab.size());
        const __m512i bit=_mm512_set1_epi64(tab.size());
        for (Byte x:w) {
            const __m512i a=_mm512_set1_epi64(x);
            #pragma GCC unroll 8
            for (int k=0;k<8;++k) {
                __m512i h=_mm512_and_si512(p[k],hi);
                __m512i index=_mm512_or_si512(_mm512_and_si512(p[k],mask),a);
                __m512i step=_mm512_i64gather_epi64(index,tab.data(),8);
                __mmask8 minus=_mm512_test_epi64_mask(
                    _mm512_xor_si512(h,_mm512_srli_epi64(h,1)),bit);
                __m512i delta=_mm512_srai_epi64(step,32);
                z[k]=_mm512_add_epi64(z[k],_mm512_mask_sub_epi64(
                    delta,minus,_mm512_setzero_si512(),delta));
                p[k]=_mm512_xor_si512(step,h); // upper half ignored on next step
            }
        }
        for (int k=0;k<8;++k) {
            _mm256_store_si256(reinterpret_cast<__m256i*>(phase+8*k),
                _mm512_cvtepi64_epi32(p[k]));
            _mm512_store_si512(sum+8*k,z[k]);
        }
    }
#endif
};

void emit(int j,i64 n,i64 sum) {
    assert(n>0 && n<=INT64_MAX/4 && n<=sum && sum<=2*n);
    assert((n&1) && (sum&1) && (sum-n)%2==0);
    std::printf("%d,%" PRId64 ",%" PRId64 ",%" PRId64 "\n",j,n,sum,2*sum-3*n);
    std::fflush(stdout);
    std::fprintf(stderr,"j %d CPU %.3f\n",j,double(std::clock())/CLOCKS_PER_SEC);
}

// Literal integration with one or two copies of the input.
Word integrate(const Word& w,int copies,u64 digit_sum) {
    Word result(copies*digit_sum);
    size_t j=0;
    Byte color=0;
    for (int k=0;k<copies;++k) for (Byte x:w) {
        result[j++]=color;
        if (x) result[j++]=color;
        color^=1;
    }
    assert(j==result.size() && color==0);
    return result;
}

void paired(int m,int last,bool gather) {
    Word w{0};
    i64 total=1;
    emit(0,1,total);
    for (int j=1;j<=m;++j) {
        Word z=integrate(w,2,total);
        w=integrate(z,1,3*total);
        assert(w[0]==0 && std::equal(w.begin()+1,w.end(),w.rbegin()));
        total=w.size()+std::count(w.begin(),w.end(),1);
        emit(j,w.size(),total);
    }
    Table tab{{6,1},{2,0}};
    std::vector<u32> start{0};
    for (int j=m+1;j<=last;++j) {
        if (j>m+1) for (int t=0;t<2;++t) tab=grow(tab);
        const u32 count=start.size(), span=tab.size();
        const u32 mask=span-1, hi=3*span;
        assert(span==2*count*count);
        assert(w.size()<=u64(INT64_MAX)/span); // bound absolute gain of each scan
        std::vector<u32> next(2*count);
        u32 phase=0;
        __int128 excess=0;
        for (unsigned i=0;i<count;i+=Batch::B) {
            Batch work;
            unsigned n=std::min(Batch::B,count-i);
            std::copy_n(start.begin()+i,n,work.phase);
            if (gather && n==Batch::B) {
#if defined(KOLA_GATHER)
                work.scan64(w,tab);
#else
                throw std::logic_error("build with -DKOLA_GATHER for this option");
#endif
            } else work.scan(w,tab,n);
            for (unsigned k=0;k<n;++k) {
                assert((phase&mask)==start[i+k]);
                next[i+k]=phase;
                next[i+k+count]=phase^hi;
                excess+=sign(phase,hi)*work.sum[k];
                phase=work.phase[k]^(phase&hi);
            }
        }
        assert(phase==hi);
        start.swap(next);
        __int128 len=3*__int128(total);
        assert(len<=INT64_MAX/4 && -len<=excess && excess<=len && (excess&1));
        total=i64((3*len+excess)/2);
        emit(j,i64(len),total);
    }
}

void direct(int last,int depth) {
    kola::Decoder decoder(depth);
    for (int j=0;j<=last;++j) {
        u64 phase=0, length=0, sum=0;
        for (u32 i=0;i<(1u<<j);++i) {
            auto t=decoder.whole(2*j,phase);
            length+=t.length;
            sum+=t.sum;
            phase=t.next;
        }
        assert(phase==(2ull<<(2*j)));
        emit(j,length,sum);
    }
}
}
int main(int argc,char** argv) try {
    if (argc<3 || argc>4) throw std::invalid_argument(
        "usage: odd_circles M J [gather] | odd_circles direct J D");
    std::puts("j,length,sum,excess");
    int last=std::stoi(argv[2]);
    if (std::string(argv[1])=="direct" && argc==4) {
        int d=std::stoi(argv[3]);
        if (last<0 || last>23 || d<1 || d>24) throw std::invalid_argument("bad J,D");
        direct(last,d);
    } else {
        int m=std::stoi(argv[1]);
        if (m<0 || m>14 || last<m || last>m+14 || last>28)
            throw std::invalid_argument("require 0 <= M <= 14 and M <= J <= M+14");
        if (argc==4 && std::string(argv[3])!="gather") throw std::invalid_argument("bad option");
#ifndef KOLA_GATHER
        if (argc==4) throw std::invalid_argument("build with -DKOLA_GATHER for this option");
#endif
        paired(m,last,argc==4);
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"odd_circles: %s\n",e.what());
    return 1;
}
