// g++ -std=c++17 -O3 -march=native integrals.cpp -o integrals
// ./integrals 591396796 16 33 28 > native_witness.csv
//
// Standalone witness check. Compute S^j(i) and S^j(i+d), where
// S(x) is the sum of the first x digits of W. No checkpoint input.
// Read W at a fixed height and take prefix sums successively at the
// bottom. Only a tile containing a requested coordinate needs literal
// expansion. Bits in the state run from TOP (most significant) down
// to BOTTOM (least significant), a different order from native.cpp.
#include "reference.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace {
using u32 = std::uint32_t;
using u64 = std::uint64_t;

struct Word {
    std::vector<u64> tape{3};
    u64 length = 2, run = 1;

    int read(u64 i) const { return 1 + int((tape[i/64] >> (i%64)) & 1); }
    int operator[](u64 i) {
        while (length <= i) {
            int count = read(run);
            while (count--) {
                if (!(length % 64)) tape.push_back(0);
                tape[length / 64] |= u64(!(run % 2)) << (length % 64);
                ++length;
            }
            ++run;
        }
        return read(i);
    }
};

using reference::Blocks;
using reference::Part;

struct Reader {
    Word word;
    Blocks blocks;
    u64 i=0, start=0, integral=0;
    u32 state;
    explicit Reader(int h) : blocks(h), state((1u << h)-1) {}

    // Answer (S(x), W[x]) in nondecreasing order of x.
    std::pair<u64,int> at(u64 x) {
        assert(start <= x && x < std::numeric_limits<u64>::max()/3);
        for (;;) {
            int letter = word[i];
            Part p = blocks.get(letter, state);
            if (x < start+p.size) {
                std::vector<unsigned char> row{static_cast<unsigned char>(letter)};
                u32 outgoing = 0;
                for (int b=blocks.depth-1; b>=0; --b) {
                    int color = 1 + ((state >> b) & 1);
                    std::vector<unsigned char> decoded;
                    decoded.reserve(2*row.size());
                    for (int value : row) {
                        decoded.insert(decoded.end(), value, color);
                        color = 3-color;
                    }
                    outgoing = 2*outgoing + color-1;
                    row.swap(decoded);
                }
                assert(p.state == outgoing && p.size == row.size());
                assert(std::count(row.begin(),row.end(),2) == p.twos);
                auto offset = x-start;
                return {std::accumulate(row.begin(), row.begin()+offset, integral), row[offset]};
            }
            start += p.size;
            integral += p.size + p.twos;
            state = p.state;
            ++i;
        }
    }
};
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    u64 a = std::stoull(argv[1]), b = a + std::stoull(argv[2]);
    int height = std::stoi(argv[3]), table = std::stoi(argv[4]);
    if (!a || b <= a || height < 1 || height > 60 || table < 1 || table > 28) return 2;
    Reader reader(table);
    std::puts("level,left,right,intervening_length,digit_left,digit_right");
    for (int j=0; j<=height; ++j) {
        auto l = reader.at(a), r = reader.at(b);
        std::printf("%d,%lu,%lu,%lu,%d,%d\n", j,a,b,b-a,l.second,r.second);
        std::fflush(stdout);
        if (j == height) break;
        if (l.first < b) return 2; // the next pair must lie beyond this one
        a = l.first;
        b = r.first;
    }
}
