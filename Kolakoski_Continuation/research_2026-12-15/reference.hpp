#pragma once

// Independent high-to-low bit ordering. The table stores the number
// of twos and the length separately, together with the exit colors.
#include <cassert>
#include <cstdint>
#include "table_memory.hpp"

namespace reference {
using u32 = std::uint32_t;
using u64 = std::uint64_t;

struct Part {
    u32 state, size, twos;
    u64 pack() const {
        assert(state < (1u << 28) && size < (1u << 18) && twos <= size);
        return (u64(state) << 36) | (u64(size) << 18) | twos;
    }
    explicit Part(u64 packed) : state(packed >> 36), size((packed >> 18) & 262143),
                                twos(packed & 262143) {}
    Part(u32 s, u32 l, u32 t) : state(s), size(l), twos(t) {}
};

struct Blocks {
    int depth = 0;
    LargeTable<u64> map;
    Part get(int symbol, u32 state) const {
        if (!depth) return {0, 1, u32(symbol-1)};
        u32 key = (u32(symbol-1) << (depth-1)) + (state >> 1);
        Part out(map[key]);
        if (state & 1) {
            out.state ^= 1;
            out.twos = out.size - out.twos;
        }
        return out;
    }
    explicit Blocks(int h) {
        for (; depth < h; ++depth) {
            u32 half = 1u << depth;
            LargeTable<u64> larger(2*half);
            for (u32 k=0; k<half; ++k) {
                u32 state = 2*k, top = state >> depth;
                Part a = get(1+top, state % half);
                Part b = get(1+top, a.state);
                u32 changed = (1-top) << depth;
                larger[k] = Part(changed+a.state, a.size, a.twos).pack();
                larger[k+half] = Part(changed+b.state, a.size+b.size, a.twos+b.twos).pack();
            }
            map.swap(larger);
        }
    }
};

} // namespace reference
