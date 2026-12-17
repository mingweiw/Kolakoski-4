// g++ -std=c++17 -O3 -march=native -fopenmp long_scan.cpp -o long_scan
// OMP_NUM_THREADS=2 ./long_scan 33 30 /tmp /tmp/cuts.csv > /tmp/prefix.csv
//
// Compute prefix extrema and the global histograms at several depths in
// one traversal. The second argument is the height of the packed table.
// For each larger height N up to the first argument, write gN.csv to
// the specified directory. An optional last file records sparse top
// cuts for parallel_aligned.cpp. No binary files are needed.
#include "packed.hpp"
#include "stream.hpp"

#include <fstream>
#include <limits>
#include <unordered_map>

namespace {

// Four-bit counts keep the full key table small. The sparse side table
// makes an observed multiplicity above 15 harmless.
struct Census {
    const int n;
    const u64 sites;
    const std::string path;
    u64 complete = 0;
    std::vector<std::uint8_t> counters;
    std::unordered_map<u64,u64> large;
    std::vector<u64> at_least{0,0};
    bool finished = false;

    Census(int height, const std::string& out) : n(height), sites(size_at(n)),
        path(out + "/g" + std::to_string(n) + ".csv"), counters(u64(1) << n) {}

    void see(u64 key, u64 start, u64 width) {
        if (finished) return;
        assert(start <= sites && key < (u64(2) << n));
        auto& byte = counters[key >> 1];
        const int shift = (key & 1) * 4;
        const u32 small = (byte >> shift) & 15;
        const u64 m = small < 15 ? small + 1 : 16 + large[key]++;
        if (m + 1 >= at_least.size()) at_least.resize(m + 2);
        if (start + width <= sites) {
            if (small < 15) byte += 1u << shift;
            at_least[m] += width;
            ++complete;
        } else {
            at_least[m] += sites - start;
            finish(key, sites - start);
        }
    }

    void finish(u64 tail_key, u64 tail) {
        finished = true;
        std::vector<std::uint8_t>().swap(counters);
        std::vector<u64> hist{sites - at_least[1]};
        u64 mass = 0;
        __uint128_t pairs = 0;
        at_least.push_back(0);
        for (u64 m = 1; m + 1 < at_least.size(); ++m) {
            assert(at_least[m] >= at_least[m + 1]);
            const u64 diff = at_least[m] - at_least[m + 1];
            hist.push_back(diff);
            mass += diff * m;
            pairs += __uint128_t(diff) * m * m;
        }
        assert(mass == sites && pairs <= std::numeric_limits<u64>::max());
        while (!hist.back()) hist.pop_back();
        std::ofstream out(path);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "N,sites,complete_driver,tail_key,tail,distinct,collision_numerator,max_n,histogram\n";
        out << n << ',' << sites << ',' << complete << ',' << tail_key << ',' << tail << ','
            << at_least[1] << ',' << u64(pairs) << ',' << hist.size() - 1 << ',';
        for (u64 m = 0; m < hist.size(); ++m) out << (m ? " " : "") << hist[m];
        out << '\n';
        out.close();
        std::fprintf(stderr, "completed %s\n", path.c_str());
    }
};

struct Step { u64 width, next; };

struct Survey {
    Packed table;
    Scanner scan;
    std::vector<Census> counts;
    u64 offset = 0;

    Survey(int goal, int depth, const std::string& dir) : scan(goal) {
        while (table.h < depth) table.grow();
        counts.reserve(goal - depth);
        for (int n = depth+1; n <= goal; ++n) counts.emplace_back(n, dir);
    }

    Step walk(int h, u64 key) {
        if (h == table.h) {
            const auto t = table.get(u32(key));
            scan.visit(h, u32(key), t);
            offset += t.length;
            return {t.length, t.next};
        }
        const u64 start = offset, first = key >> 1;
        auto part = walk(h-1, first);
        if (key & 1) part = walk(h-1, part.next | (first & 1));
        const u64 length = offset - start;
        counts[h - table.h - 1].see(key, start, length);
        return {length, (part.next << 1) | ((~key) & 2)};
    }

    void run(const char* cuts) {
        ByteStream driver;
        const int h = scan.goal;
        const u64 stride = h >= 27 ? 32768 : 1024;
        std::ofstream index;
        if (cuts) {
            index.open(cuts);
            index.exceptions(std::ios::failbit | std::ios::badbit);
            index << "height,ordinal,position,phase\n";
        }
        u64 phase = (u64(2) << h) - 2;
        u64 ordinal = 0;
        std::puts("N,end,end_sum,min_sum,first_min,max_sum,first_max,min_ratio_sum,min_ratio_at,max_ratio_sum,max_ratio_at");
        for (u64 base = 0; !counts.back().finished; base += 64) {
            if (cuts && !(base % stride)) {
                index << h << ',' << base << ',' << offset << ',' << phase << '\n';
                if (!(base % (stride * 128))) index.flush();
            }
            auto bits = driver.chunk(base);
            for (int i = 0; i < 64 && !counts.back().finished; ++i) {
                phase = walk(h, phase | (bits & 1)).next;
                bits >>= 1;
                ++ordinal;
            }
            if (base && (base & ((1u << 28) - 1)) == 0)
                std::fprintf(stderr, "%lu driver letters, %lu sites\n", base + 64, offset);
        }
        if (cuts) {
            index << h << ',' << ordinal << ',' << offset << ',' << phase << '\n';
            index.close();
        }
        assert(scan.position == size_at(h));
        for (auto& c : counts) assert(c.finished);
    }
};

} // namespace

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) return 2;
    const int n = std::stoi(argv[1]), depth = std::stoi(argv[2]);
    if (n < 2 || n > 33 || depth < 1 || depth > 30 || n <= depth) return 2;
    Survey(n, depth, argv[3]).run(argc == 5 ? argv[4] : nullptr);
}
