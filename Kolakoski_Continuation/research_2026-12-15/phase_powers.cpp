// g++ -O3 -std=c++17 -march=native phase_powers.cpp -o phase_powers
// ./phase_powers 14 96 > phase_powers.csv
//
// Bound the infinity norm of a power of the signed adjacency operator.
// Each iteration truncates individual coordinates toward zero. The
// verifier adds the accumulated error using exact integer arithmetic.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>

using namespace kola;
using i64 = std::int64_t;
constexpr i64 scale = i64(1) << 58;
constexpr int width = 16;
using Block = std::array<i64,width>;

struct Arc { u32 to; int sign; };

u64 bound(int depth, int power) {
    const u32 n = 1u << (depth-1);
    std::vector<std::array<Arc,4>> edges(n);
    const Table lower(depth-1);
    for (u32 v = 0; v < n; ++v) {
        for (u32 a = 0; a < 2; ++a) {
            // Enter with last color 1. That color flips iff the
            // expansion through the first depth-1 layers is odd.
            auto t = lower.lookup(2*v+a);
            u32 w = t.next/2;
            int sign = t.length % 2 ? -1 : 1;
            edges[v][a] = {w,sign};
            assert(!edges[w][a+2].sign);
            edges[w][a+2] = {v,sign};
        }
    }

    std::vector<Block> x(n), y(n);
    u64 worst = 0;
    for (u32 v = 0; v < n; v += width) {
        std::fill(x.begin(),x.end(),Block{});
        for (int i = 0; i < width && v+i < n; ++i) x[v+i][i] = scale;
        for (int t = 0; t < power; ++t) {
            for (u32 r = 0; r < n; ++r) {
                auto [a,b,c,d] = edges[r];
                const auto& xa = x[a.to];
                const auto& xb = x[b.to];
                const auto& xc = x[c.to];
                const auto& xd = x[d.to];
                for (int i = 0; i < width; ++i) {
                    const i64 sum = a.sign*xa[i] + b.sign*xb[i] + c.sign*xc[i] + d.sign*xd[i];
                    y[r][i] = sum / 4;
                }
            }
            x.swap(y);
        }
        std::array<u64,width> totals{};
        for (const auto& row : x)
            for (int i = 0; i < width; ++i)
                totals[i] += std::abs(row[i]);
        for (u64 s : totals) {
            // Absolute column sums never increase under an averaging
            // operation with signs and truncation toward zero.
            assert(s <= u64(scale));
            worst = std::max(worst,s);
        }
    }
    return worst;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    const int stop = std::stoi(argv[1]), power = std::stoi(argv[2]);
    if (stop < 2 || stop > 18 || power < 1 || power > 1024) return 2;
    std::puts("h,power,scale,largest_truncated_sum,error_numerator");
    for (int h = 2; h <= stop; ++h) {
        u64 num = bound(h,power);
        std::printf("%d,%d,%ld,%lu,%lu\n",h,power,scale,num,u64(power) << (h-1));
        std::fflush(stdout);
    }
}
