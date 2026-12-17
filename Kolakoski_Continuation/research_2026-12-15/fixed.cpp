// g++ -O3 -std=c++17 -march=native fixed.cpp -o fixed
// python3 fixed_stems.py 18 | ./fixed 44 21 > fixed.csv
//
// Extend every fixed phase of every listed intervening word by one bit
// at a time. For large depths, integrate the upper portion literally
// and advance a shorter table through that expanded interval.
#include "tile.hpp"
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>

using namespace kola;
using Word = std::vector<std::uint8_t>;

struct Class {
    std::string stem;
    u64 copies;
    std::vector<u64> phases{0};

    void extend(const Table& table, int k) {
        if (phases.empty()) return;
        const int up = k - table.depth;
        assert(up >= 0);
        std::vector<u64> next;
        Word letters, buffer;
        u64 previous = ~u64(0);
        for (u64 p : phases) {
            // The last bit complements the final output without changing
            // its length. Test one representative for the two last bits.
            if (k && (p >> (k-1))) continue;
            const u64 top = p & ((u64(1) << up)-1);
            if (top != previous) {
                letters.clear();
                for (char c : stem) letters.push_back(c-'1');
                for (int i = 0; i < up; ++i) {
                    assert(letters.size() % 2 == 0);
                    buffer.clear();
                    unsigned color = (p >> i) & 1;
                    for (auto a : letters) {
                        buffer.push_back(color);
                        if (a) buffer.push_back(color);
                        color ^= 1;
                    }
                    letters.swap(buffer);
                }
                previous = top;
            }
            const u32 start = u32(p >> up) << 1;
            u32 phase = start, parity = 0;
            for (auto digit : letters) {
                const auto entry = table.lookup(phase | digit);
                parity ^= entry.length;
                phase = entry.next;
            }
            assert(phase == start);
            if (parity & 1) continue;
            for (int j = 0; j < (k ? 4 : 2); ++j)
                next.push_back(p | (u64(j) << (k ? k-1 : 0)));
        }
        phases.swap(next);
    }
};

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const int height = std::stoi(argv[1]), depth = std::stoi(argv[2]);
    if (height < 1 || height > 63 || depth < 1 || depth > 28) return 2;
    std::vector<std::vector<Class>> lists(1);
    Class c;
    while (std::cin >> c.stem >> c.copies) {
        assert(c.stem.find_first_not_of("12") == std::string::npos);
        const int d = c.stem.size();
        assert(d > 0 && !(d%2) && c.copies);
        if (lists.size() <= u64(d)) lists.resize(d+1);
        lists[d].push_back(c);
    }
    if (lists.size() <= 1) return 2;
    std::cout << "lag,h,support,classes,max_fixed,stem,phase\n";
    Table table(0);
    for (int k = 0; k <= height; ++k) {
        if (table.depth < std::min(k, depth)) table.grow();
        u64 total = 0;
        for (int d = 2; d < int(lists.size()); d += 2) {
            auto& cases = lists[d];
            if (cases.empty()) continue;
            u64 words = 0, best = 0, phase = 0, active = 0;
            std::string stem;
            for (auto& item : cases) {
                if (item.phases.empty()) continue;
                ++active;
                words += item.copies;
                if (item.phases.size() > best) {
                    best = item.phases.size();
                    stem = item.stem;
                    phase = item.phases.front();
                }
                if (k < height) item.extend(table, k);
            }
            total += active;
            std::cout << d << ',' << k << ',' << words << ',' << active << ',' << best << ','
                      << stem << ',' << phase << '\n';
            if (!active) cases.clear();
        }
        std::cout.flush();
        if (!total) break;
    }
}
