// g++ -std=c++17 -O3 -march=native weighted_powers.cpp -o weighted_powers
// ./weighted_powers 12 144 > weighted_powers.csv
//
// Certify a lower bound for the canonical two-step loss. Form R*R in
// unscaled coordinates, so each row has absolute sum at most 1. Truncate
// each contributing signed transition weight toward zero, then truncate
// again after applying the resulting matrix to integer vectors.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>
#include <utility>

using namespace kola;
using i64 = std::int64_t;
using Edge = std::pair<u32,i64>;
constexpr i64 coeff = i64(1)<<30, scale = i64(1)<<32;
constexpr int width = 16;
using Panel = std::array<i64,width>;

struct Child {
    u32 key, size;
    int sign;
};

struct Matrix {
    int h;
    u32 n;
    std::vector<std::vector<Edge>> rows;

    explicit Matrix(int h) : h(h), n(1u<<h), rows(n) {
        Table table(h);
        std::vector<u32> multiplicity(n);
        for (u32 key=0; key<4*n; ++key) {
            std::array<Child,4> word{};
            u32 phase = (key>>2)&~1u, total = 0;
            int m = 0;
            // Integrate the top seed literally through the two new
            // levels. Each resulting digit is an h-tile seed.
            for (u32 run=0; run<= (key&1); ++run) {
                const u32 digit = ((key>>2)&1)^run;
                for (u32 pos=0; pos<=((key>>1)&1); ++pos) {
                    const auto t = table.lookup(phase|digit);
                    const u32 child = (phase|digit)&(n-1);
                    word[m++] = {child,t.length, (phase&n) ? -1 : 1};
                    ++multiplicity[child];
                    phase = t.next;
                    total += t.length;
                }
            }
            assert(1<=m && m<=4);
            for (int i=0; i<m; ++i) {
                auto& row = rows[word[i].key];
                for (int j=0; j<m; ++j) {
                    const auto& c = word[j];
                    i64 mass = coeff*c.size/(9*total);
                    const i64 signed_mass = word[i].sign*c.sign*mass;
                    auto it=std::find_if(row.begin(),row.end(),[&](Edge e){return e.first==c.key;});
                    if (it == row.end()) row.emplace_back(c.key,signed_mass);
                    else it->second += signed_mass;
                }
            }
        }
        for (u32 i=0; i<n; ++i) {
            assert(multiplicity[i]==9);
            i64 mass=0;
            for (auto [j,a] : rows[i]) mass += std::abs(a);
            assert(mass<=coeff && rows[i].size()<=36);
        }
    }

    u64 bound(int power) const {
        std::vector<Panel> x(n), y(n);
        std::vector<u64> totals(n);
        for (u32 i=0; i<n; i+=width) {
            std::fill(x.begin(),x.end(),Panel{});
            for (int j=0; j<width && i+j<n; ++j) x[i+j][j]=scale;
            for (int t=0; t<power; ++t) {
                for (u32 j=0; j<n; ++j) {
                    Panel sums{};
                    for (const auto& [k,a] : rows[j]) {
                        const auto& from = x[k];
                        for (int l=0; l<width; ++l) sums[l] += a*from[l];
                    }
                    // Intermediate magnitudes are bounded by 2^62.
                    for (int l=0; l<width; ++l) y[j][l]=sums[l]/coeff;
                }
                x.swap(y);
            }
            for (u32 j=0; j<n; ++j)
                for (auto value : x[j]) totals[j]+=std::abs(value);
        }
        u64 peak=*std::max_element(totals.begin(),totals.end());
        assert(peak<=scale);
        return peak;
    }
};

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    int last=std::stoi(argv[1]), t=std::stoi(argv[2]);
    if (last<1 || last>17 || t<1 || t>1024) return 2;
    std::puts("h,power,coefficient_scale,vector_scale,largest_truncated_sum,error_numerator");
    for (int h=1; h<=last; ++h) {
        const Matrix M(h);
        std::printf("%d,%d,%ld,%ld,%lu,%lu\n", h,t,coeff,scale,M.bound(t),
                    u64(t)*(M.n+36*(scale/coeff)));
        std::fflush(stdout);
    }
}
