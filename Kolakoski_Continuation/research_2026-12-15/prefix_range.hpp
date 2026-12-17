#pragma once

// A low-memory exact prefix-range table for an additional sign census.
// The low exit bits depend only on the corresponding prefix of the key.
#include "prefix.hpp"
#include "table_memory.hpp"

namespace ranges {
struct Exact {
    static constexpr u32 mask=(1u<<16)-1;
    u32 bit;
    LargeTable<u64> entries;
    std::array<u32,mask+1> head{};

    u64 pack(u32 rep,Segment a) const {
        assert(a.length && a.length<(1u<<18) && a.next<(1u<<30));
        assert((a.next&mask)==head[rep&mask] && !(a.next&1));
        assert(a.sum>=-512 && a.sum<512 && (a.sum-int(a.length))%2==0);
        assert(a.lo<=std::min(a.sum,0) && a.hi>=std::max(a.sum,0));
        assert(a.lo>-2048 && a.hi<2048);
        return u64(a.next>>16)|(u64(a.length)<<14)|(u64(-a.lo)<<32)
               |(u64(a.hi)<<43)|(u64(u32(a.sum)&1023)<<54);
    }

    Segment get(u32 key,int gap=0) const {
        const u32 rep=key&(bit-1);
        const u64 t=entries[u64(rep)<<gap];
        const u32 length=u32(t)>>14;
        const u32 next=(u32(t&16383)<<16)|head[rep&mask];
        const int lo=-int((t>>32)&2047), hi=int((t>>43)&2047);
        const int sum=int((t>>54)^512)-512;
        if (key&bit) return {length,next^bit,-sum,-hi,-lo};
        return {length,next,sum,lo,hi};
    }

    explicit Exact(int depth): bit(1u<<std::min(depth,16)),entries(u64(1)<<depth) {
        assert(depth>=15 && depth<=29);
        const int base=std::min(depth,16);
        Level source;
        while (source.h<base) source=source.grow();
        for (u32 i=0;i<bit;++i) head[i]=source.get(i).next&mask;
        for (u32 i=0;i<bit;++i)
            entries[u64(i)<<(depth-base)]=pack(i,source.get(i));
        for (u32 i=0;i<2*bit;++i) {
            auto x=get(i,depth-base), y=source.get(i);
            assert(x.length==y.length && x.next==y.next && x.sum==y.sum);
            assert(x.lo==y.lo && x.hi==y.hi);
        }
        for (int h=base;h<depth;++h) {
            const int gap=depth-h;
            u64 mass=0;
            // Old entries occupy even slots. Both inputs to the new
            // odd slots are read before any even slot is replaced.
            #pragma omp parallel for schedule(static) reduction(+:mass)
            for (u32 i=0;i<bit;++i) {
                const auto a=get(i,gap), b=get(a.next|(i&1),gap);
                const u32 next=(b.next<<1)|((1-(i&1))<<1);
                const Segment x{a.length+b.length,next,a.sum+b.sum,
                                std::min(a.lo,a.sum+b.lo),std::max(a.hi,a.sum+b.hi)};
                entries[u64(2*i+1)<<(gap-1)]=pack(2*i+1,x);
                mass+=x.length;
            }
            #pragma omp parallel for schedule(static) reduction(+:mass)
            for (u32 i=0;i<bit;++i) {
                auto a=get(i,gap);
                a.next=(a.next<<1)|((1-(i&1))<<1);
                entries[u64(i)<<gap]=pack(2*i,a);
                mass+=a.length;
            }
            bit<<=1;
            assert(2*mass==size_at(h+1));
            std::fprintf(stderr,"exact ranges depth %d, mass %lu\n",h+1,mass);
        }
        assert(entries.size()==bit);
    }
};
} // namespace ranges
