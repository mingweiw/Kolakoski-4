// g++ -O3 -march=native -std=c++17 phase_trace.cpp -o phase_trace
// ./phase_trace 17 18 > phase_trace.csv
//
// Exact even spectral information for the odd phase adjacency.
// On the signed four-regular multigraph A=4*C, use the polynomials
// P_0=1, P_1=x, P_2=x^2-4, P_t=x*P_{t-1}-3*P_{t-2} thereafter.
// Their entries count signed non-backtracking walks. Store only
// the active half for each step, using the bipartition by top color.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>

using namespace kola;
using u128 = __uint128_t;
using i32 = std::int32_t;
constexpr int width = 16, stop = 18;
using Panel = std::array<i32,width>;
struct Arc { u32 to; i32 sign; };
using Arrows = std::array<Arc,4>;

std::string decimal(u128 x) {
    std::string digits;
    do {
        digits.push_back('0'+x%10);
        x /= 10;
    } while (x);
    std::reverse(digits.begin(),digits.end());
    return digits;
}

void measure(int h, int steps) {
    const u32 m = 1u << (h-2);
    const Table lower(h-1);
    std::vector<Arrows> edges(2*m);
    for (u32 v=0; v<2*m; ++v) {
        for (u32 a=0; a<2; ++a) {
            auto t = lower.lookup(2*v+a);
            u32 w = t.next/2;
            assert((v^w)&1);
            int s = (t.length & 1) ? -1 : 1;
            edges[v][a] = {w/2,s};
            assert(!edges[w][a+2].sign);
            edges[w][a+2] = {v/2,s};
        }
    }
    std::array<u128,stop+1> squares{};
    std::vector<Panel> x(m), y(m);
    for (u32 v=0; v<m; v+=width) {
        std::fill(x.begin(), x.end(), Panel{});
        std::fill(y.begin(), y.end(), Panel{});
        for (int i=0; i<width && v+i<m; ++i) x[v+i][i]=1;
        for (int t=1; t<=steps; ++t) {
            u64 batch = 0;
            int coefficient = t == 2 ? 4 : 3;
            for (u32 j=0; j<m; ++j) {
                auto [a,b,c,d] = edges[2*j+(t&1)];
                const auto& xa = x[a.to];
                const auto& xb = x[b.to];
                const auto& xc = x[c.to];
                const auto& xd = x[d.to];
                auto& dest = y[j];
                // The largest possible intermediate magnitude is at
                // most 4*4*3^16 + 3*4*3^15 < 2^31 for t <= 18.
                for (int i=0; i<width; ++i) {
                    const i32 value = a.sign*xa[i]+b.sign*xb[i]+c.sign*xc[i]+d.sign*xd[i]
                                    -coefficient*dest[i];
                    dest[i] = value;
                    batch += u64(std::int64_t(value)*value);
                }
            }
            x.swap(y);
            // Even for 16 starting vectors, 16*(4*3^17)^2 < 2^63.
            squares[t] += u128(2)*batch;
        }
    }
    u64 paths = 1;
    squares[0] = 2*m;
    for (int t=0; t<=steps; ++t) {
        if (t) paths *= t==1 ? 4 : 3;
        assert(squares[t] <= u128(2*m)*paths*paths);
        std::printf("%d,%u,%d,%lu,%s\n",h,2*m,t,paths,decimal(squares[t]).c_str());
    }
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    int h = std::stoi(argv[1]), t = std::stoi(argv[2]);
    if (h < 2 || h > 19 || t < 1 || t > stop) return 2;
    std::puts("h,dimension,steps,paths_per_vertex,trace_square");
    for (int j=2; j<=h; ++j) measure(j,t);
}
