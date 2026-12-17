#pragma once

#include "tile.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

using namespace kola;
using i64 = std::int64_t;
using i128 = __int128_t;

struct Segment {
    u32 length, next;
    int sum, lo, hi; // twos minus ones, including the empty prefix for extrema
};

struct Level {
    int h = 0;
    std::vector<Segment> table{{1,0,-1,-1,0}, {1,0,1,0,1}};

    Segment get(u32 key) const {
        if (!h) return table[key];
        u32 high = 1u << h;
        auto r = table[key & (high - 1)];
        if (key & high) {
            r.next ^= high;
            r.sum = -r.sum;
            r.lo = -r.lo;
            r.hi = -r.hi;
            std::swap(r.lo, r.hi);
        }
        return r;
    }

    Level grow() const {
        Level result;
        result.h = h + 1;
        u32 pairs = 1u << h;
        result.table.resize(2 * pairs);
        u64 total = 0;
        #ifdef _OPENMP
        #pragma omp parallel for reduction(+:total) schedule(static) if(h>=17)
        #endif
        for (u32 i = 0; i < pairs; ++i) {
            const u32 color = i & 1;
            auto a = get(i);
            auto b = get(a.next | color);
            const u32 toggle = (1 - color) << 1;
            result.table[2*i] = {a.length, (a.next << 1) | toggle, a.sum, a.lo, a.hi};
            result.table[2*i+1] = {a.length + b.length, (b.next << 1) | toggle,
                                   a.sum + b.sum, std::min(a.lo, a.sum + b.lo),
                                   std::max(a.hi, a.sum + b.hi)};
            total += 2 * u64(a.length) + b.length;
        }
        assert(2 * total == size_at(h + 1));
        return result;
    }
};

struct Record {
    i64 sum;
    u64 length;
};

struct Scanner {
    static constexpr int small = 16;
    std::array<Level, small + 1> levels{};
    const int goal;
    int band = 0;
    u64 position = 0, end = 2;
    i64 sum = 0;
    Record lo{}, hi{}, min_rate{}, max_rate{};

    explicit Scanner(int limit) : goal(limit) {
        for (int i = 0; i < small; ++i) levels[i + 1] = levels[i].grow();
    }

    // Bound both slopes using the corners of the rectangle containing
    // all (length, sum) pairs for the prefixes of this segment.
    bool skip(const Segment& t) const {
        if (!position || position + t.length >= end) return false;
        const i64 l = sum + t.lo, h = sum + t.hi;
        if (l < lo.sum || h > hi.sum) return false;
        return i128(l) * min_rate.length >= i128(min_rate.sum) * (l <= 0 ? position : position + t.length)
            && i128(h) * max_rate.length <= i128(max_rate.sum) * (h >= 0 ? position : position + t.length);
    }

    void letter(int sign) {
        ++position;
        sum += sign;
        const Record r{sum, position};
        if (position == 1) lo = hi = min_rate = max_rate = r;
        if (sum < lo.sum) lo = r;
        if (sum > hi.sum) hi = r;
        if (i128(sum) * min_rate.length < i128(min_rate.sum) * position) min_rate = r;
        if (i128(sum) * max_rate.length > i128(max_rate.sum) * position) max_rate = r;
        if (position == end) {
            std::printf("%d,%lu,%ld,%ld,%lu,%ld,%lu,%ld,%lu,%ld,%lu\n",
                        band, end, sum, lo.sum, lo.length, hi.sum, hi.length,
                        min_rate.sum, min_rate.length, max_rate.sum, max_rate.length);
            std::fflush(stdout);
            lo = hi = min_rate = max_rate = r;
            ++band;
            end *= 3;
        }
    }

    void visit(int h, u32 key, const Segment& t) {
        if (band > goal) return;
        if (skip(t)) {
            position += t.length;
            sum += t.sum;
            return;
        }
        if (h == 0) {
            letter(t.sum);
            return;
        }
        if (h <= small) {
            const u32 first = key >> 1;
            auto child = levels[h-1].get(first);
            visit(h-1, first, child);
            if (key & 1) {
                const u32 second = child.next | (first & 1);
                visit(h-1, second, levels[h-1].get(second));
            }
            return;
        }
        // The large table has no retained intermediate levels. Rebuild
        // only the short precursor of this particular candidate.
        const int upper = h - small;
        std::vector<std::uint8_t> row{std::uint8_t(key & 1)};
        for (int j = 1; j <= upper; ++j) {
            u32 color = (key >> j) & 1;
            std::vector<std::uint8_t> next;
            next.reserve(row.size() * 2);
            for (auto digit : row) {
                next.push_back(color);
                if (digit) next.push_back(color);
                color ^= 1;
            }
            row.swap(next);
        }
        u32 phase = (key >> upper) & ~1u;
        const u64 before = position;
        const i64 previous = sum;
        for (auto digit : row) {
            const u32 child = phase | digit;
            const auto part = levels[small].get(child);
            visit(small, child, part);
            if (band > goal) return;
            phase = part.next;
        }
        assert(position - before == t.length && sum - previous == t.sum);
    }

    void run(int depth) {
        auto top = levels[std::min(depth, small)];
        while (top.h < depth) top = top.grow();
        Driver word;
        std::puts("N,end,end_sum,min_sum,first_min,max_sum,first_max,min_ratio_sum,min_ratio_at,max_ratio_sum,max_ratio_at");
        u32 phase = (2u << depth) - 2;
        for (u64 index = 0; band <= goal; ++index) {
            const u32 key = phase | word[index];
            const auto tile = top.get(key);
            visit(depth, key, tile);
            phase = tile.next;
        }
        assert(position == size_at(goal));
    }
};

