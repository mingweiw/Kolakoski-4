#pragma once

#include <cassert>
#include <cstdint>
#include <vector>

namespace kola {

using u32 = std::uint32_t;
using u64 = std::uint64_t;

inline u64 size_at(int depth) {
    assert(0 <= depth && depth <= 39);
    u64 size = 2;
    while (depth-- > 0) size *= 3;
    return size;
}

// A full key has seed (0 for 1, 1 for 2) in bit zero. Bit 1 is
// the top entering color and bit h the bottom entering color.
// Complementing the last expansion preserves length and just
// complements the last outgoing color. Store half the table.
struct Entry {
    u32 length;
    u32 next; // Outgoing phase, already shifted left to make room for a seed.
};

struct Table {
    int depth = 0;
    std::vector<Entry> entries{{1,0}, {1,0}};

    Entry lookup(u32 key) const {
        if (depth == 0) return entries[key];
        const u32 complement = u32(1) << depth;
        Entry e = entries[key & (complement - 1)];
        e.next ^= key & complement;
        return e;
    }

    void grow() {
        assert(depth < 31);
        const u32 high = u32(1) << (depth + 1);
        std::vector<Entry> next(high);
        // Each pair of keys uses the same first child. The second
        // child, when present, starts in that child's outgoing phase.
        u64 total = 0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:total) if(high >= (1u<<18))
        #endif
        for (u32 first_key = 0; first_key < high / 2; ++first_key) {
            const u32 color = first_key & 1;
            const Entry a = lookup(first_key);
            const Entry b = lookup(a.next | color);
            const u32 toggled = (1 - color) << 1;
            next[2 * first_key] = {a.length, (a.next << 1) | toggled};
            next[2 * first_key + 1] = {a.length + b.length, (b.next << 1) | toggled};
            total += 2 * u64(a.length) + b.length;
        }
        ++depth;
        assert(2 * total == size_at(depth));
        entries.swap(next);
    }

    explicit Table(int levels) {
        while (depth < levels) grow();
    }
};

// Generate W directly at the driver level. Each call appends one
// complete run if needed. Bits store digit minus one.
class Driver {
    std::vector<u64> bits;
    u64 size = 0;
    u64 run = 1;

    void append(u32 digit) {
        if (size % 64 == 0) bits.push_back(0);
        bits.back() |= u64(digit) << (size % 64);
        ++size;
    }

    u32 read(u64 i) const {
        return (bits[i / 64] >> (i % 64)) & 1;
    }

public:
    Driver() {
        append(1);
        append(1);
    }

    u32 operator[](u64 index) {
        while (size <= index) {
            const u32 color = 1 - (run & 1);
            const bool twice = read(run++);
            append(color);
            if (twice) append(color);
        }
        return read(index);
    }
};

} // namespace kola
