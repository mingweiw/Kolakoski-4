// g++ -O3 -std=c++17 -march=native returns.cpp -o returns
// ./returns 22 256 > returns.csv
//
// Exact cut and physical probabilities for returns to a marked tile type.
// The two sampling laws use different weights on the same finite events.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <string>
#include <ctime>

using namespace kola;
using u128 = __uint128_t;

namespace {
constexpr int max_depth = 24;
constexpr int max_lag = 1024;

std::string decimal(u128 x) {
    std::string answer;
    do {
        answer.push_back('0' + x % 10);
        x /= 10;
    } while (x);
    std::reverse(answer.begin(), answer.end());
    return answer;
}

// Cylinders have probability 1/3 times that of the trimmed derivative
// until a singleton or the empty word is reached. Return zero if the
// word has no smooth extension. Here characters are the bytes 0 and 1.
u64 cylinder(const std::string& w) {
    std::array<char, max_lag+2> work;
    const char* data = w.data();
    std::size_t n = w.size();
    u64 mass = size_at(max_depth);
    while (n > 1) {
        assert(mass % 3 == 0);
        mass /= 3;
        std::size_t d = 0;
        for (std::size_t i = 0; i < n;) {
            const std::size_t start = i++;
            if (i < n && data[i] == data[start]) ++i;
            if (i < n && data[i] == data[start]) return 0;
            const bool single = (i == start+1);
            if (!single || (start && i != n)) work[d++] = !single;
        }
        n = d;
        data = work.data();
    }
    return n ? mass / 2 : mass;
}

struct Counts {
    u128 hit = 0, first = 0, marked_hit = 0, marked_first = 0;
    u64 words = 0, maximum = 0;
};

struct Search {
    const int h;
    std::vector<Table> tables;
    std::vector<u32> states, next;
    std::vector<Counts> sums;
    std::vector<u128> prior, marked_prior;

    explicit Search(int depth) : h(depth), sums(h+1), prior(h+1), marked_prior(h+1) {
        tables.reserve(h+1);
        tables.emplace_back(0);
        for (int i = 1; i <= h; ++i) {
            tables.push_back(tables.back());
            tables.back().grow();
        }
    }

    void examine(const std::string& w, u64 mass) {
        const int d = int(w.size()) - 1;
        const u32 seed = w[0];
        states.assign(1, 0);
        for (int k = 1; k <= h && !states.empty(); ++k) {
            const Table& table = tables[k];
            auto& s = sums[k];
            next.clear();
            for (u32 start : states) {
                // Representatives have the last color set to 1 (zero bit).
                // The two last colors give identical lengths and return times.
                auto a = table.lookup(start | seed);
                u32 phase = a.next;
                bool earlier = false;
                for (int i = 1; i < d; ++i) {
                    const u32 key = phase | u32(w[i]);
                    earlier |= (key == (start | seed));
                    phase = table.lookup(key).next;
                }
                if (phase != start) continue;
                next.push_back(start);
                next.push_back(start | (1u << k));
                s.hit += 2 * u128(mass);
                s.marked_hit += 2 * u128(mass) * a.length;
                if (!earlier) {
                    s.first += 2 * u128(mass);
                    s.marked_first += 2 * u128(mass) * a.length;
                }
            }
            if (!next.empty()) ++s.words;
            s.maximum = std::max(s.maximum, u64(next.size()));
            states.swap(next);
        }
    }

    void output(int d, u64 count, u64 equal) {
        for (int k = 1; k <= h; ++k) {
            const auto& s = sums[k];
            u128 cut_den = u128(size_at(max_depth)) << k;
            u128 mark_den = u128(size_at(max_depth)) * (size_at(k)/2);
            prior[k] += s.first;
            marked_prior[k] += s.marked_first;
            assert(s.first <= s.hit && s.hit <= cut_den && prior[k] <= cut_den);
            assert(s.marked_first <= s.marked_hit && s.marked_hit <= mark_den && marked_prior[k] <= mark_den);
            std::printf("%d,%d,%lu,%lu,%lu,%lu,%s,%s,%s,%s,%s,%s\n", d, k, count, equal,
                        s.words, s.maximum, decimal(cut_den).c_str(), decimal(s.hit).c_str(),
                        decimal(s.first).c_str(), decimal(mark_den).c_str(),
                        decimal(s.marked_hit).c_str(), decimal(s.marked_first).c_str());
        }
        std::fflush(stdout);
    }

    void run(int limit) {
        std::puts("lag,h,words,equal_ends,support,max_fixed,cut_den,cut_return,cut_first,physical_den,physical_return,physical_first");
        std::vector<std::string> words(1);
        for (int n = 1; n <= limit + 1; ++n) {
            std::vector<std::string> children;
            std::fill(sums.begin(), sums.end(), Counts{});
            u64 total = 0, equal = 0;
            for (const auto& stem : words) {
                for (char bit : {0,1}) {
                    std::string w;
                    w.reserve(n);
                    w.assign(stem);
                    w.push_back(bit);
                    const u64 mass = cylinder(w);
                    if (!mass) continue;
                    total += mass;
                    if (n >= 3 && n % 2 && w.front() == w.back()) {
                        ++equal;
                        examine(w, mass);
                    }
                    children.push_back(std::move(w));
                }
            }
            assert(total == size_at(max_depth));
            words.swap(children);
            if (n >= 3 && n % 2) output(n-1, words.size(), equal);
            if (n % 32 == 1) std::fprintf(stderr, "lag %d, %zu words\n", n-1, words.size());
        }
    }
};
#include "return_lift.hpp"
#include "return_blocks.hpp"
} // namespace

int main(int argc, char** argv) {
    const bool lifted=argc==5 && std::string(argv[3])=="--lifted";
    const bool blocks=argc==5 && std::string(argv[3])=="--blocks";
    const bool triples=argc==5 && std::string(argv[3])=="--triples";
    if (argc != 3 && !lifted && !blocks && !triples) return 2;
    const int height = std::stoi(argv[1]), lag = std::stoi(argv[2]);
    if (height < 1 || height > max_depth || lag < 2 || lag > max_lag || lag % 2) return 2;
    if (lifted || blocks || triples) {
        const int first=std::stoi(argv[4]);
        if (first<2 || first>lag || first%2) return 2;
        if (triples) {
            if (height<BlockSearch::keep) return 2;
            BlockSearch(height).run_triples(first,lag);
        } else if (blocks) BlockSearch(height).run(first,lag);
        else LiftedSearch(height).run(first,lag);
    } else Search(height).run(lag);
}
