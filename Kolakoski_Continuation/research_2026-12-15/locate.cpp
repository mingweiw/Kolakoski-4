// g++ -O3 -std=c++17 -march=native -fopenmp locate.cpp -o locate
// ./locate 31 /tmp/cuts.csv data/witnesses.csv > positions31.csv
//
// Locate every occurrence of every maximum type without storing a
// counter per key. Filter full ranges by the seed and a prefix of
// the entering colors. Replay a candidate range at complete depth.
#include "checkpoints.hpp"
#include <cstdio>
#include <limits>
#include <map>
#include <sstream>

using namespace kola;

namespace {
struct Target { u64 expected, length, stop, found = 0; };

std::map<u64, Target> targets(const char* file, int level) {
    std::ifstream f(file);
    std::string line;
    if (!std::getline(f, line) || line != "N,max_n,key,seed,colors,length,offset_stop,twos_minus_ones")
        throw std::runtime_error("missing witness table header");
    std::map<u64, Target> answer;
    while (std::getline(f, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        u32 n, seed;
        u64 key;
        int sum;
        std::string colors;
        Target row{};
        if (!(fields >> n >> row.expected >> key >> seed >> colors >> row.length >> row.stop >> sum))
            throw std::runtime_error("malformed witness row");
        if (int(n) == level) {
            assert(row.stop && row.stop <= row.length && !answer.count(key));
            answer[key] = row;
        }
    }
    if (answer.empty()) throw std::runtime_error("requested level missing");
    return answer;
}

struct WideStep { u32 length; u64 next; };
WideStep step(int depth, const Table& bottom, u64 key) {
    if (depth == bottom.depth) {
        const auto e = bottom.lookup(u32(key));
        return {e.length, e.next};
    }
    const u64 first = key >> 1;
    auto a = step(depth-1, bottom, first);
    if (key & 1) {
        auto b = step(depth-1, bottom, a.next | (first & 1));
        a = {a.length+b.length, b.next};
    }
    return {a.length, (a.next << 1) | ((~key) & 2)};
}

// Return the exact number of level-n driver letters in the range.
// Complete replays also compute and check positions down to the raw row.
struct Finder {
    const int n, up;
    const Index& index;
    const Macros macro;
    const Table filter, bottom;
    const u32 mask;
    const u64 end;
    std::vector<std::uint8_t> wanted;
    std::map<u64, Target> matches;

    Finder(int h, const Index& idx, const char* witnesses)
        : n(h), up(idx.height - n), index(idx), macro(up),
          filter(std::min(22, n)), bottom(std::min(25, n)),
          mask((2u << filter.depth)-1), end(size_at(n)), wanted(u64(mask)+1),
          matches(targets(witnesses, n)) {
        for (auto [key,t] : matches) wanted[key & mask] = 1;
    }
    u64 state(Cut c) const { return (c.phase >> up) & ~u64(1); }

    u64 range(int id, u64 ordinal) {
        const auto a = index.cuts[id], b = index.cuts[id+1];
        Source src(index, macro, a);
        u64 phase = state(a) & mask;
        u64 width = 0;
        bool candidate = false;
        while (src.ordinal < b.ordinal || src.left || src.remaining) {
            const u32 key = phase | src.read();
            candidate |= bool(wanted[key]);
            phase = filter.lookup(key).next;
            ++width;
        }
        assert(src.phase == (b.phase & (2*macro.flip-2)));
        assert(phase == (state(b) & mask));
        if (!candidate && b.position < end) return width;

        Source replay(index, macro, a);
        phase = state(a);
        u64 pos = a.position;
        for (u64 j = 0; j < width; ++j) {
            const u64 key = phase | replay.read();
            const auto tile = step(n, bottom, key);
            if (pos < end && wanted[key & mask]) {
                auto it = matches.find(key);
                if (it != matches.end()) {
                    auto& t = it->second;
                    const u64 kept = std::min<u64>(tile.length, end - pos);
                    assert(t.length == tile.length && kept >= t.stop);
                    ++t.found;
                    std::printf("%d,%lu,%lu,%lu,%lu,%u,%lu\n", n, key, t.found,
                                ordinal + j, pos, tile.length, kept);
                }
            }
            pos += tile.length;
            phase = tile.next;
        }
        assert(phase == state(b) && pos == b.position);
        return width;
    }

    void run() {
        std::puts("N,key,copy,driver_ordinal,start,length,kept");
        u64 ordinal = 0;
        for (unsigned i = 0; i+1 < index.cuts.size(); ++i)
            ordinal += range(i, ordinal);
        for (auto [key,t] : matches) assert(t.found == t.expected);
    }
};
} // namespace

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const int h = std::stoi(argv[1]);
    if (h < 1 || h > 33) return 2;
    const Index idx(argv[2], size_at(h));
    if (idx.height < h || idx.height-h > 19) return 2;
    Finder(h, idx, argv[3]).run();
}
