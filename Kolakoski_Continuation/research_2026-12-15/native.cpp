// g++ -std=c++17 -O3 -march=native native.cpp -o native
// ./native 30 /tmp/cuts.csv > native.csv
//
// Equal orientations at short source lags in W itself. Use the first
// 22 bits everywhere and replay only the rare survivors at lag 16.
// Both endpoints are in the first 2^exponent driver letters.
#include "checkpoints.hpp"

#include <cstdio>
#include <limits>
#include <map>
#include <utility>

using namespace kola;

namespace {
constexpr int filter_height = 22, max_lag = 18;
constexpr u64 none = std::numeric_limits<u64>::max();

struct Hits {
    u64 count = 0, first = none, start = 0, next = 0;
    int tested = 0;
    void record(u64 i, u64 a, u64 b, int height) {
        ++count;
        if (i < first) {
            first = i;
            start = a;
            next = b;
            tested = height;
        }
    }
    void add(const Hits& other) {
        u64 total = count+other.count;
        if (first > other.first) *this = other;
        count = total;
    }
};

struct Transition { u64 length, phase; };

Transition advance(const Table& bottom, int h, u64 key) {
    if (h == bottom.depth) {
        auto a = bottom.lookup(u32(key));
        return {a.length,a.next};
    }
    const u64 first = key >> 1;
    auto a = advance(bottom,h-1,first);
    if (key & 1) {
        auto b = advance(bottom,h-1,a.phase | (first&1));
        a = {a.length+b.length,b.phase};
    }
    return {a.length,(a.phase << 1) | ((~key)&2)};
}

int agreement(u64 first, u64 next, int depth) {
    // Phases have a free bit 0 for the seed. The first differing
    // phase bit i >= 1 means that exactly i-1 top colors agree.
    const u64 difference = first ^ next;
    return difference ? __builtin_ctzll(difference)-1 : depth;
}

struct Scan {
    const u64 limit;
    const Index index;
    Hits exact[max_lag+1][34]{};
    std::vector<u64> candidates;
    std::map<u64,u64> selected;

    Scan(u64 end, const char* path) : limit(end),index(path,end,true) {}

    u32 digit(u64 i) const {
        return (index.word[i/64] >> (i%64)) & 1;
    }

    void filter() {
        const Table t(filter_height);
        const u32 mask = (2u << filter_height)-2;
        u32 phase = mask;
        std::array<u32,32> recent{};
        unsigned checkpoint = 0;
        for (u64 i = 0; i < limit; ++i) {
            if (i == index.cuts[checkpoint].ordinal) {
                assert(phase == (index.cuts[checkpoint].phase & mask));
                ++checkpoint;
            }
            const u32 key = phase | digit(i);
            recent[i & 31] = key;
            for (int d = 2; d <= max_lag && u64(d) <= i; d += 2) {
                const u32 past = recent[(i-d) & 31];
                if ((key^past)&1) continue;
                const u32 start = past & mask;
                const int matched = agreement(start,phase,filter_height);
                assert(matched >= 1);
                if (matched == filter_height) {
                    // The exact short-lag search rules out all other
                    // lags in this range, including lag 18.
                    assert(d == 16);
                    candidates.push_back(i-d);
                    selected[i-d] = start;
                    selected[i] = phase;
                } else {
                    exact[d][matched].record(i-d,start,phase,filter_height);
                }
            }
            phase = t.lookup(key).next;
        }
        if (index.cuts[checkpoint].ordinal == limit)
            assert(phase == (index.cuts[checkpoint].phase & mask));
        std::fprintf(stderr,"%zu ranges of length 16 pass the %d-bit filter\n",
                     candidates.size(),filter_height);
    }

    void replay() {
        if (selected.empty()) return;
        const int h = index.height;
        const Table bottom(std::min(25,h));
        auto it = selected.begin();
        for (unsigned j = 0; j+1 < index.cuts.size() && it != selected.end(); ++j) {
            const Cut a = index.cuts[j], b = index.cuts[j+1];
            if (it->first >= b.ordinal) continue;
            u64 phase = a.phase, pos = a.position;
            for (u64 i = a.ordinal; i < b.ordinal; ++i) {
                if (it != selected.end() && it->first == i) {
                    assert((phase & ((2u<<filter_height)-2)) == it->second);
                    it->second = phase;
                    ++it;
                }
                auto t = advance(bottom,h,phase | digit(i));
                phase = t.phase;
                pos += t.length;
            }
            assert(pos == b.position && phase == b.phase);
        }
        assert(it == selected.end());
        for (u64 i : candidates) {
            const u64 a = selected.at(i), b = selected.at(i+16);
            const int m = agreement(a,b,h);
            assert(m >= filter_height && m <= h);
            exact[16][m].record(i,a,b,h);
        }
    }

    void write() {
        std::puts("driver_length,lag,h,pairs,first_start,bits_tested,phase,next_phase,word");
        for (int d = 2; d <= max_lag; d += 2) {
            for (int h = index.height-1; h > 0; --h) exact[d][h].add(exact[d][h+1]);
            for (int h = 1; h <= index.height; ++h) {
                const auto& r = exact[d][h];
                std::printf("%lu,%d,%d,%lu,",limit,d,h,r.count);
                if (!r.count) {
                    std::puts(",,,,");
                    continue;
                }
                std::printf("%lu,%d,%lu,%lu,",r.first,r.tested,r.start >> 1,r.next >> 1);
                for (u64 i = r.first; i <= r.first+d; ++i) std::putchar('1'+digit(i));
                std::putchar('\n');
            }
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const int exponent = std::stoi(argv[1]);
    if (exponent < 5 || exponent > 34) return 2;
    Scan s(u64(1) << exponent,argv[2]);
    if (s.index.height < filter_height) return 2;
    s.filter();
    s.replay();
    s.write();
}
