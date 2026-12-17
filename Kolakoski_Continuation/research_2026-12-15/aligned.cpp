// g++ -O3 -std=c++17 -march=native aligned.cpp -o aligned
// ./aligned 28 > aligned28.csv
#include "stream.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <string>

using namespace kola;

using Bins = std::array<u64, 256>;

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3) return 2;
    const int n = std::stoi(argv[1]);
    const int k = argc == 3 ? std::stoi(argv[2]) : n / 2;
    if (n < 2 || n > 32 || k < 1 || k > 16 || k > n) return 2;
    const u64 block_size = size_at(k);
    const u64 num_blocks = size_at(n) / block_size;
    const u64 threshold = (size_at(2 * k) / 2) >> (3 * k);
    const Table table(k);
    const u32 types = 2u << k;
    std::vector<Entry> transitions(types);
    for (u32 key = 0; key < types; ++key) transitions[key] = table.lookup(key);
    ByteStream word;
    std::vector<std::uint8_t> copies(types);
    u32 phase = types - 2;
    u64 base = 0, digits = word.chunk(0), position = 0;
    u64 clipped = 0, passes = 0, min_pass = block_size, max_pass = 0;
    u64 min_distinct = block_size, max_distinct = 0, worst_index = 0;
    u64 max_pairs = 0;
    Bins hist{};
    for (u64 block = 0; block < num_blocks; ++block) {
        const u64 begin = block * block_size;
        const u64 end = begin + block_size;
        Bins at_least{};
        u32 maximum = 0;
        std::fill(copies.begin(), copies.end(), 0);
        u32 first = types, last = types, left = 0, right = 0;

        for (;;) {
            const u32 key = phase | (digits & 1);
            const auto tile = transitions[key];
            if (position < begin) {
                assert(position + tile.length > begin && position + tile.length < end);
                first = key;
                left = u32(position + tile.length - begin);
            } else if (position + tile.length > end) {
                last = key;
                right = u32(end - position);
                break;
            } else {
                const u32 m = ++copies[key];
                assert(m && m <= 253);
                at_least[m] += tile.length;
                maximum = std::max(maximum, m);
            }
            position += tile.length;
            phase = tile.next;
            digits >>= 1;
            ++base;
            if ((base & 63) == 0) digits = word.chunk(base);
            if (position == end) break;
        }

        // A clipped suffix and prefix each add one to the offsets they
        // cover. On their overlap the second update increments a higher bin.
        if (left || right) ++clipped;
        auto fragment = [&](u32 key, u32 len, u32 overlap) {
            if (!len) return;
            const u32 m = copies[key] + 1;
            at_least[m] += len - overlap;
            at_least[m + 1] += overlap;
            maximum = std::max(maximum, m + u32(overlap > 0));
        };
        fragment(first, left, 0);
        u32 overlap = 0;
        if (left && first == last && left + right > transitions[first].length)
            overlap = left + right - transitions[first].length;
        fragment(last, right, overlap);
        const u64 distinct = at_least[1];
        if (distinct < min_distinct) {
            min_distinct = distinct;
            worst_index = block;
        }
        max_distinct = std::max(max_distinct, distinct);
        u64 good = 0, pairs = 0, sites = 0, higher = 0;
        for (u32 m = maximum; m; --m) {
            assert(at_least[m] >= higher);
            const u64 mass = (at_least[m] - higher) * m;
            hist[m] += mass;
            sites += mass;
            pairs += mass * m;
            if (m <= threshold) good += mass;
            higher = at_least[m];
        }
        assert(sites == block_size);
        passes += good;
        min_pass = std::min(min_pass, good);
        max_pass = std::max(max_pass, good);
        max_pairs = std::max(max_pairs, pairs);
    }
    u32 max_m = 0;
    for (u32 m = 1; m < hist.size(); ++m) {
        assert(hist[m] % m == 0);
        if (hist[m]) max_m = m;
    }
    std::puts("N,h,sites,blocks,block_size,threshold,good_sites,min_good_per_block,max_good_per_block,"
              "max_m,blocks_with_clip,complete_driver_count,min_distinct,worst_index,max_distinct,"
              "max_collision_numerator,site_histogram");
    std::printf("%d,%d,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%u,%lu,%lu,%lu,%lu,%lu,%lu,",
                n, k, size_at(n), num_blocks, block_size, threshold, passes, min_pass, max_pass,
                max_m, clipped, base, min_distinct, worst_index, max_distinct, max_pairs);
    for (u32 m = 1; m <= max_m; ++m) std::printf("%s%lu", m == 1 ? "" : " ", hist[m]);
    std::puts("");
}
