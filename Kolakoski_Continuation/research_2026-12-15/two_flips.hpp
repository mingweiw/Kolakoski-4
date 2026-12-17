#pragma once

#include "table_memory.hpp"
#include "tile.hpp"
#include <cstdio>
#include <ctime>

namespace kola {
// The last two entering phase bits have a particularly simple action.
// Each flips its own outgoing bit. Only the penultimate one changes
// length. Store the two possible lengths as a baseline and a difference.
struct Dictionary {
    int depth = 1;
    u32 mask = 1;
    LargeTable<u64> raw;
    static constexpr u32 limit = 1u<<20;

    inline Entry get(u32 key) const {
        const auto r = raw[key&mask];
        const int base = (r>>32)&(limit-1);
        const int diff = int(r>>52)-2048;
        return {u32(base + ((key&(mask+1)) ? diff : 0)), u32(r)^(key&~mask)};
    }

    inline void prepare(u32 key) const {
        __builtin_prefetch(&raw[key&mask],0,0);
    }

    Entry pair(u32 key) const {
        const auto first = key>>1;
        auto a = get(first);
        if (key&1) {
            const auto b = get(a.next|(first&1));
            a.length += b.length;
            a.next = b.next;
        }
        return {a.length,(a.next<<1)|((~key)&2)};
    }

    explicit Dictionary(int h) {
        assert(0<=h && h<=31);
        if (!h) {
            depth=0;
            raw.assign(2,(u64(2048)<<52)|(u64(1)<<32));
            return;
        }
        // At height one the seed still indexes both entries.
        for (u32 i=0; i<=1; ++i)
            raw.push_back((u64(2048)<<52)|(u64(1+i)<<32)|2);
        while (depth<h) grow();
    }

    void grow() {
        assert(depth>=1 && depth<31);
        const u32 count = 1u<<depth;
        LargeTable<u64> next(count);
        u64 sum=0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:sum) if(count>=(1u<<19))
        #endif
        for (u32 i=0; i<count; ++i) {
            const auto a = pair(i);
            const auto b = pair(i|count);
            assert(b.next==(a.next^count) && !(a.next&1));
            const int diff = int(b.length)-int(a.length);
            assert(a.length<limit && -2048<=diff && diff<2048);
            next[i] = a.next | (u64(a.length)<<32) | (u64(2048+diff)<<52);
            sum += a.length + b.length;
        }
        raw.swap(next);
        mask = count-1;
        ++depth;
        assert(sum*2==size_at(depth));
        if (depth>=25)
            std::fprintf(stderr,"dictionary height %d, CPU %.1fs\n",depth,
                         double(std::clock())/CLOCKS_PER_SEC);
    }
};
} // namespace kola
