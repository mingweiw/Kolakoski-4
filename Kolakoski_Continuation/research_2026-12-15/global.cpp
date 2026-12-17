// g++ -O3 -std=c++17 -march=native -fopenmp global.cpp -o global
// OMP_NUM_THREADS=4 ./global 28 /tmp/counts28 > /tmp/global28.csv
// Optional second argument saves complete-copy counts (one byte per key)
// preceded by N, terminal key, and number of terminal offsets in ASCII.
#include "tile.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

using namespace kola;

int main(int argc, char **argv) {
    if (argc < 2 || argc > 3) return 2;
    const int n = std::stoi(argv[1]);
    if (n < 1 || n > 31) return 2;
    const u64 num_keys = u64(2) << n;
    const u64 sites = size_at(n);
    Table table(n);
    std::vector<std::uint8_t> counts(num_keys, 0);
    Driver word;
    u64 complete = 0, remaining = sites;
    u32 phase = u32(num_keys - 2);
    u32 last = 0;
    while (true) {
        const u32 key = phase | word[complete];
        const Entry tile = table.lookup(key);
        if (tile.length > remaining) {
            last = key;
            break;
        }
        assert(counts[key] < 254);
        ++counts[key];
        remaining -= tile.length;
        phase = tile.next;
        ++complete;
    }

    std::array<u64, 256> histogram{};
    for (u64 key = 0; key < num_keys; ++key)
        histogram[counts[key]] += table.lookup(u32(key)).length;
    assert(histogram[counts[last]] >= remaining);
    histogram[counts[last]] -= remaining;
    histogram[counts[last] + 1] += remaining;

    u64 addresses = 0, mass = 0, pairs = 0;
    int maximum = 0;
    for (int m = 0; m < 256; ++m) {
        addresses += histogram[m];
        mass += histogram[m] * m;
        // Pairs <= 255 * sites for counts <= 255 (N <= 31).
        pairs += histogram[m] * m * m;
        if (histogram[m]) maximum = m;
    }
    assert(addresses == sites && mass == sites);
    std::puts("N,sites,complete_driver,tail_key,tail,distinct,collision_numerator,max_n,histogram");
    std::printf("%d,%lu,%lu,%u,%lu,%lu,%lu,%d,", n, sites, complete, last, remaining,
                sites - histogram[0], pairs, maximum);
    for (int m = 0; m <= maximum; ++m)
        std::printf("%s%lu", m ? " " : "", histogram[m]);
    std::puts("");
    if (argc == 3) {
        std::ofstream file(argv[2], std::ios::binary);
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file << n << " " << last << " " << remaining << "\n";
        file.write(reinterpret_cast<const char *>(counts.data()), counts.size());
        file.close();
    }
}
