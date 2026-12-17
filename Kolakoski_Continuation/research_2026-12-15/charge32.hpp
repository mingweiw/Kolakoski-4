#pragma once

// One 32-bit record per pair of terminal orientations. Used only in
// searches with fixed charge per DRIVER digit, so lengths are unnecessary.
// The two tables keep different numbers of low-order exit bits in head.
#include "positive.hpp"

namespace charged {
using namespace bound;
template<bool stacked> struct Dictionary {
    // A key has its seed in bit 0 and up to 31 phase bits above it.
    // Store 10 bits of signed terminal excess at the bottom of the record.
    // For a stack we also need 12 bits for the sum over the preceding rows.
    static constexpr unsigned split=stacked?22:10;
    static constexpr u32 low_mask=(1u<<split)-1;
    struct Value {
        u32 next;
        int delta, prior;
    };
    int h=0,peak=1,terminal=1;
    u32 flip=1;
    LargeTable<u32> data,head;

    static u32 pack(u32 next,int d,int s) {
        assert(!(next&1) && d>=-512 && d<512);
        u32 v=(next&~low_mask)|(u32(d)&1023);
        if constexpr (stacked) {
            assert(s>=-2048 && s<2048);
            v|=(u32(s)&4095)<<10;
        }
        return v;
    }
    Value get(u32 key) const {
        const u32 rep=key&(flip-1);
        const u32 v=data[rep];
        const u32 next=((v&~low_mask)|head[rep&low_mask])^(key&flip);
        const int d=int((v&1023)^512)-512;
        const int s=stacked ? int(((v>>10)&4095)^2048)-2048 : 0;
        return {next,(key&flip)?-d:d,s};
    }

    void grow() {
        assert(h<31);
        const u32 n=1u<<h;
        const u32 changed=n<<1;
        LargeTable<u32> buffer(2*n),small;
        const bool build=h+1<int(split);
        if (build) small.resize(4*n);
        int max_delta=0,max_prior=0,max_total=0;
        i64 sum=0;
        u64 odd=0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:sum,odd) reduction(max:max_delta,max_prior,max_total) if(h>=17)
        #endif
        for (u32 i=0;i<n;++i) {
            const u32 color=i&1, toggle=(1-color)<<1;
            const auto a=h?get(i):Value{0,-1,0};
            const auto b=h?get(a.next|color):Value{0,-1,0};
            const u32 x=(a.next<<1)|toggle, y=(b.next<<1)|toggle;
            const int d=a.delta,e=d+b.delta;
            const int s=stacked?a.prior-1:0, t=stacked?a.prior+b.prior+1:0;
            buffer[2*i]=pack(x,d,s);
            buffer[2*i+1]=pack(y,e,t);
            if (build) {
                small[2*i]=x;
                small[2*i+1]=y;
                small[2*i+changed]=x^changed;
                small[2*i+1+changed]=y^changed;
            }
            max_delta=std::max({max_delta,std::abs(d),std::abs(e)});
            max_prior=std::max({max_prior,std::abs(s),std::abs(t)});
            max_total=std::max({max_total,std::abs(s)+std::abs(d),std::abs(t)+std::abs(e)});
            sum+=s+t;
            odd+=(u32(d)&1)+(u32(e)&1);
        }
        // The two terminal orientations cancel in the final discrepancy.
        // Earlier rows have zero total by complementing at their own levels.
        assert(sum==0 && (odd&1u));  // lengths sum to 3^(h+1) on representatives
        data.swap(buffer);
        if (build) head.swap(small);
        flip=changed;
        ++h;
        terminal=max_delta;
        peak=max_total;
        std::fprintf(stderr,"depth %d, max |delta| %d, |prior| %d, |total| %d, odd lengths %lu\n",
                     h,max_delta,max_prior,max_total,odd);
    }
};
}
