#pragma once

#include "prefix.hpp"
#include "table_memory.hpp"

// An entry has 30 phase bits, 20 length bits, and 14 signed bits for
// half the discrepancy after subtracting its parity. Check the range at
// every construction. Prefixes use a safe common bound, with an exact
// replay down to smaller levels when a new record cannot be excluded.
struct Packed {
    int h = 0;
    int margin = 1, peak = 1;
    LargeTable<u64> data;

    static u64 pack(u32 length, u32 next, int sum) {
        assert(length < (1u << 20) && next < (1u << 31) && !(next & 1));
        int even = sum - int(length & 1);
        assert(!(even % 2) && even >= -16384 && even < 16384);
        return u64(next >> 1) | (u64(length) << 30) | (u64(even / 2) << 50);
    }

    Segment get(u32 key) const {
        if (h == 0) return {1,0,key ? 1 : -1,-1,1};
        const u32 high = 1u << h;
        const u64 raw = data[key & (high - 1)];
        const u32 length = u32(raw >> 30) & ((1u << 20) - 1);
        const u32 next = (u32(raw << 1) & 0x7ffffffeu) ^ (key & high);
        int sum = 2 * (int((raw >> 50) ^ 8192) - 8192) + int(length & 1);
        if (key & high) sum = -sum;
        return {length, next, sum, -margin, margin};
    }

    void grow() {
        const u32 pairs = 1u << h;
        LargeTable<u64> buffer(2 * pairs);
        u64 total = 0;
        u32 longest = 0;
        int largest = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:total) reduction(max:longest,largest) if(h>=17)
        #endif
        for (u32 i = 0; i < pairs; ++i) {
            const u32 color = i & 1, toggle = (1 - color) << 1;
            const auto a = get(i), b = get(a.next | color);
            buffer[2*i] = pack(a.length, (a.next << 1) | toggle, a.sum);
            buffer[2*i+1] = pack(a.length + b.length, (b.next << 1) | toggle, a.sum + b.sum);
            largest = std::max({largest, std::abs(a.sum), std::abs(a.sum + b.sum)});
            longest = std::max(longest, a.length + b.length);
            total += 2 * u64(a.length) + b.length;
        }
        // A prefix ends in the first child or has one complete child
        // followed by a prefix of the second one.
        margin += peak;
        peak = largest;
        ++h;
        assert(2 * total == size_at(h) && peak <= margin);
        data.swap(buffer);
        std::fprintf(stderr, "height %d, maximum length %u, maximum |sum| %d, prefix bound %d\n",
                     h, longest, peak, margin);
    }
};
