// g++ -std=c++17 -O3 -march=native -fopenmp parallel_aligned.cpp -o parallel_aligned
// OMP_NUM_THREADS=3 ./parallel_aligned 31 /tmp/cuts.csv /tmp
//
// Divide work at known high-level cuts. Each job owns every complete
// aligned block whose left endpoint is between its two checkpoint cuts.
// Reconstruct the intervening driver digits by actual alternating
// expansion. The next job starts independently at the next checkpoint.
#include "checkpoints.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

using namespace kola;
using Bins = std::array<u64,256>;
constexpr u64 inf = std::numeric_limits<u64>::max();

struct Stats {
    Bins hist{};
    u64 blocks = 0, driver = 0, clipped = 0, good = 0;
    u64 min_good = inf, max_good = 0, min_distinct = inf, max_distinct = 0, worst = inf, max_pairs = 0;

    void add(const Stats& s) {
        for (u32 i = 1; i < hist.size(); ++i) hist[i] += s.hist[i];
        blocks += s.blocks;
        driver += s.driver;
        clipped += s.clipped;
        good += s.good;
        min_good = std::min(min_good, s.min_good);
        max_good = std::max(max_good, s.max_good);
        if (s.min_distinct < min_distinct || (s.min_distinct == min_distinct && s.worst < worst)) {
            min_distinct = s.min_distinct;
            worst = s.worst;
        }
        max_distinct = std::max(max_distinct, s.max_distinct);
        max_pairs = std::max(max_pairs, s.max_pairs);
    }

    void write(int n, const std::string& dir) const {
        const int k = n / 2;
        const u64 d = size_at(k), threshold = (size_at(2*k) / 2) >> (3*k);
        assert(blocks * d == size_at(n));
        u64 sites = 0;
        u32 max_m = 0;
        for (u32 i = 1; i < hist.size(); ++i) {
            assert(hist[i] % i == 0);
            sites += hist[i];
            if (hist[i]) max_m = i;
        }
        assert(sites == size_at(n));
        std::ofstream out(dir + "/a" + std::to_string(n) + ".csv");
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "N,h,sites,blocks,block_size,threshold,good_sites,min_good_per_block,max_good_per_block,"
               "max_m,blocks_with_clip,complete_driver_count,min_distinct,worst_index,max_distinct,"
               "max_collision_numerator,site_histogram\n";
        out << n << ',' << k << ',' << sites << ',' << blocks << ',' << d << ',' << threshold << ','
            << good << ',' << min_good << ',' << max_good << ',' << max_m << ',' << clipped << ','
            << driver << ',' << min_distinct << ',' << worst << ',' << max_distinct << ',' << max_pairs << ',';
        for (u32 i = 1; i <= max_m; ++i) out << (i == 1 ? "" : " ") << hist[i];
        out << '\n';
        out.close();
    }
};

struct Batch {
    const Index& index;
    const Macros& macro;
    const std::vector<Entry>& lower;
    std::vector<std::uint8_t> count;
    const u64 d, threshold, midpoint, stop;
    Stats first, rest;

    Batch(int n, const Index& idx, const Macros& m, const std::vector<Entry>& l)
        : index(idx), macro(m), lower(l), count(l.size()), d(size_at(n/2)),
          threshold((size_at(2*(n/2)) / 2) >> (3*(n/2))),
          midpoint(size_at(n - n%2)/d), stop(size_at(n)/d) {}

    void run(u64 i) {
        const Cut& c = index.cuts[i];
        const u64 begin = (c.position + d - 1) / d;
        const u64 limit = std::min(stop, (index.cuts[i+1].position + d - 1) / d);
        if (begin >= limit) return;
        Source word(index, macro, c);
        u32 key = ((c.phase >> macro.depth) & ~u64(1)) | word.read();
        u64 pos = c.position;
        // The first owned block may begin inside a low tile.
        while (pos + lower[key].length <= begin * d) {
            pos += lower[key].length;
            key = lower[key].next | word.read();
        }
        for (u64 block = begin; block < limit; ++block) {
            Stats& out = block < midpoint ? first : rest;
            ++out.blocks;
            std::fill(count.begin(), count.end(), 0);
            const u64 x = block*d, y = x+d;
            u32 left = 0, right = 0, left_key = 0;
            Bins bins{};
            u32 max_m = 0;
            u64 ends = 0;
            if (pos < x) {
                left_key = key;
                pos += lower[key].length;
                assert(pos > x && pos < y);
                left = pos - x;
                ++ends;
                key = lower[key].next | word.read();
            }
            while (pos < y) {
                const auto t = lower[key];
                if (pos + t.length > y) {
                    right = y - pos;
                    break;
                }
                const u32 times = ++count[key];
                assert(times && times <= 253);
                bins[times] += t.length;
                max_m = std::max(max_m, times);
                pos += t.length;
                ++ends;
                if (pos < y || block+1 < limit) key = t.next | word.read();
            }
            out.driver += ends;
            out.clipped += (left || right);
            if (left) {
                const u32 m = 1 + count[left_key];
                bins[m] += left;
                max_m = std::max(max_m, m);
            }
            if (right) {
                const u32 m = 1 + count[key];
                const u32 overlap = left_key == key && left+right > lower[key].length
                                  ? left+right-lower[key].length : 0;
                bins[m] += right-overlap;
                bins[m+1] += overlap;
                max_m = std::max(max_m, m + u32(overlap > 0));
            }
            u64 total = 0, good = 0, pairs = 0, previous = 0;
            for (u32 m = max_m; m > 0; --m) {
                assert(bins[m] >= previous);
                u64 mass = m * (bins[m]-previous);
                total += mass;
                out.hist[m] += mass;
                if (m <= threshold) good += mass;
                pairs += mass * m;
                previous = bins[m];
            }
            assert(total == d);
            out.good += good;
            out.min_good = std::min(out.min_good, good);
            out.max_good = std::max(out.max_good, good);
            if (bins[1] < out.min_distinct) {
                out.min_distinct = bins[1];
                out.worst = block;
            }
            out.max_distinct = std::max(out.max_distinct, bins[1]);
            out.max_pairs = std::max(out.max_pairs, pairs);
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const int n = std::stoi(argv[1]), k = n/2;
    if (n < 2 || n > 33) return 2;
    const Index index(argv[2], size_at(n));
    const int upper = index.height - k;
    if (upper < 1 || upper > 19) return 2;
    const Macros macro(upper);
    const Table t(k);
    std::vector<Entry> lower(2u << k);
    for (u32 i = 0; i < lower.size(); ++i) lower[i] = t.lookup(i);
    Stats one, both;
    const u64 jobs = index.cuts.size() - 1;
    u64 done = 0;
    #pragma omp parallel
    {
        Batch batch(n, index, macro, lower);
        #pragma omp for schedule(dynamic, 1)
        for (u64 i = 0; i < jobs; ++i) {
            batch.run(i);
            u64 complete;
            #pragma omp atomic capture
            complete = ++done;
            if (complete % 500 == 0 || complete == jobs)
                std::fprintf(stderr, "%lu of %lu ranges completed\n", complete, jobs);
        }
        #pragma omp critical
        {
            one.add(batch.first);
            both.add(batch.rest);
        }
    }
    both.add(one);
    if (n % 2) one.write(n - 1, argv[3]);
    both.write(n, argv[3]);
}
