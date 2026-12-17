#pragma once

#include "table_memory.hpp"
#include "tile.hpp"
#include <array>
#include <cstdio>
#include <ctime>

// Last three entering colors a,b,c. Flipping a complements the word
// before the last two integrations. See three_flips.md for the formulas.
// A single 64-bit record suffices for all eight choices at heights 10..31.
namespace kola {
class TripleDictionary {
    std::array<u32,256> head{};
    LargeTable<u64> data;
    u32 mask = 0;
    int shift = 0;

    inline Entry decode(u32 key, u64 r, unsigned s) const {
        const u32 high = key >> s;
        const int a = high & 1, b = (high >> 1) & 1;
        // The lower table supplies the first seven outgoing color bits.
        const u32 base = (u32(r) << 8) | head[key & 255];
        const int e = (base >> (s+1)) & 1;
        const int len = int((r >> 24) & 0xfffff);
        const int d = int((r >> 44) & 1023) - 512;
        const int z = int(r >> 54) - 512;
        const int total = len + (a ^ b)*z + 3*a*(d + b*e);
        const u32 extra = u32(a & e) << (s+2);
        return {u32(total), base ^ (high << s) ^ extra};
    }

    template<class Lookup>
    void build(int h, Lookup previous) {
        const unsigned s = h-2;
        const u32 count = 1u << s;
        LargeTable<u64> next(count);
        u64 total = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:total) if(h>=21)
        #endif
        for (u32 i=0; i<count; ++i) {
            std::array<Entry,4> val;
            for (u32 j=0; j<4; ++j) {
                const u32 key = i | (j << s), first = key >> 1;
                auto x = previous(first);
                if (key & 1) {
                    const auto y = previous(x.next | (first & 1));
                    x.length += y.length;
                    x.next = y.next;
                }
                val[j] = {x.length, (x.next << 1) | ((~key) & 2)};
                total += 2*x.length;
            }
            const u32 len = val[0].length;
            const int z = int(val[2].length) - int(len);
            const int diff = int(val[1].length) - int(val[2].length);
            assert(len < (1u << 20) && diff%3 == 0);
            const int d = diff/3;
            assert(-512<=d && d<512 && -512<=z && z<512);
            const u64 r = (val[0].next >> 8) | (u64(len) << 24)
                        | (u64(d+512) << 44) | (u64(z+512) << 54);
            for (u32 j=0; j<4; ++j) {
                const auto y = decode(i | (j << s), r, s);
                assert(y.next == val[j].next && y.length == val[j].length);
            }
            next[i] = r;
        }
        assert(total == size_at(h));
        shift = s;
        mask = count-1;
        data.swap(next);
        if (h>=25)
            std::fprintf(stderr,"triple dictionary height %d, CPU %.1fs\n",h,
                         double(std::clock())/CLOCKS_PER_SEC);
    }

public:
    explicit TripleDictionary(int h) {
        assert(10<=h && h<=31);
        Table small(7);
        for (u32 i=0; i<256; ++i) head[i] = small.lookup(i).next;
        small.grow();
        small.grow();
        build(10,[&](u32 i){return small.lookup(i);});
        for (int k=11; k<=h; ++k) build(k,[this](u32 i){return get(i);});
    }
    inline Entry get(u32 key) const {
        return decode(key,data[key & mask],shift);
    }
    inline void prepare(u32 key) const {
        __builtin_prefetch(&data[key & mask],0,0);
    }
};
} // namespace kola
