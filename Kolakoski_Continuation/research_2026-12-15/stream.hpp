#pragma once

#include "tile.hpp"
#include <array>

namespace kola {

// A recursive stream for W starting at position 64. Level i emits
// W[64:S(64)] and then the expansion of level i+1. S(64) > 72,
// so only finitely many levels are needed for any finite request.
struct ByteStream {
    struct Buffer {
        u64 bits = 0;
        unsigned length = 0;
    };
    std::array<Buffer, 256> runs{};
    std::array<Buffer, 128> levels{};
    u64 first = 0;

    ByteStream() {
        Driver w;
        u32 prefix = 0;
        for (int i = 0; i < 64; ++i) {
            first |= u64(w[i]) << i;
            prefix += w[i] + 1;
        }
        assert(prefix >= 72 && prefix < 128);
        Buffer initial;
        for (u32 i = 64; i < prefix; ++i) {
            initial.bits |= u64(w[i]) << initial.length;
            ++initial.length;
        }
        levels.fill(initial);
        for (u32 bits = 0; bits < 256; ++bits) {
            auto& r = runs[bits];
            for (int i = 0; i < 8; ++i) {
                const u32 width = 1 + ((bits >> i) & 1);
                if (i % 2 == 0) r.bits |= u64((1u << width) - 1) << r.length;
                r.length += width;
            }
        }
    }

    u32 get(unsigned level) {
        assert(level < levels.size());
        auto& current = levels[level];
        if (current.length < 8) {
            const auto extra = runs[get(level + 1)];
            current.bits |= extra.bits << current.length;
            current.length += extra.length;
        }
        const u32 result = current.bits & 255;
        current.length -= 8;
        current.bits >>= 8;
        return result;
    }

    u64 chunk(u64 base) {
        if (!base) return first;
        u64 result = 0;
        for (int i = 0; i < 64; i += 8) result |= u64(get(0)) << i;
        return result;
    }
};

} // namespace kola
