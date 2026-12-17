// Count shortest height-(n+1) words at the first 2*3^n starts in W.
// Kinds 0 and 1 give the resulting word classified by its top pair.
// Kind 2 stops earlier, just after n complete ternary choices.
// Arbitrarily many digits may be read past the right edge of the sample.
// See height_address.md and stopping_counts.md.
#include "tile.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>

using namespace kola;

namespace {
struct Wide { u64 length, next; };

// The shifted cut follows P(i)=S(i)-1. A seed of size a gives the
// opposite of its entering color followed by a-1 copies of that color.
struct Shifted {
    int depth = 0;
    std::vector<Entry> rows{{1,0},{1,0}};
    Entry lookup(u32 key) const {
        if (!depth) return rows[key];
        const u32 bit = 1u << depth;
        Entry out = rows[key & (bit-1)];
        out.next ^= key & bit;
        return out;
    }
    explicit Shifted(int h) {
        while (depth < h) {
            const u32 count = 2u << depth;
            std::vector<Entry> next(count);
            u64 mass = 0;
            for (u32 k = 0; k < count/2; ++k) {
                const u32 c = k & 1, flip = (1-c) << 1;
                const Entry first = lookup(k^1);
                const Entry second = lookup(first.next | c);
                next[2*k] = {first.length,(first.next<<1)|flip};
                next[2*k+1] = {first.length+second.length,(second.next<<1)|flip};
                mass += 2*u64(first.length)+second.length;
            }
            ++depth;
            assert(2*mass == size_at(depth));
            rows.swap(next);
        }
    }
};

struct Upper {
    u32 next;
    std::vector<u32> word;
    explicit Upper(u32 key, int steps) {
        word.push_back(key&1);
        next = 0;
        for (int i = 1; i <= steps; ++i) {
            u32 c = (key >> i)&1;
            std::vector<u32> v;
            for (u32 a : word) {
                v.push_back(c^1);
                if (a) v.push_back(c);
                c ^= 1;
            }
            next |= c << i;
            word.swap(v);
        }
    }
};

struct Lookup {
    int top;
    u32 mask;
    Shifted lower;
    std::vector<Upper> upper;
    Lookup(int n, int d) : top(n-d), mask((2u<<top)-1), lower(d) {
        for (u32 k = 0; k <= mask; ++k) upper.emplace_back(k,top);
    }
    Wide operator()(u64 key) const {
        if (!top) {
            const Entry e = lower.lookup(u32(key));
            return {e.length,e.next};
        }
        const Upper &v = upper[key&mask];
        u32 phase = u32(key>>top) & ~1u;
        u64 length = 0;
        for (u32 a : v.word) {
            const Entry e = lower.lookup(phase|a);
            phase = e.next;
            length += e.length;
        }
        return {length,(u64(phase)<<top)|v.next};
    }
};

void census(int n, int d) {
    const u64 keys = u64(2) << n, size = size_at(n);
    const Lookup table(n,d);
    std::vector<std::uint8_t> counts(keys);
    Driver word;
    // In W, P^n(1) = 1. Start at top index 1 with all colors 1.
    // Save the single position preceding that cut for a later correction.
    u64 t = 1, remaining = size-1, phase = 0, tailkey = 0;
    unsigned tailclass = 0;
    while (true) {
        const u64 key = phase | word[t];
        const unsigned c = word[t+1] ^ unsigned(key&1);
        const Wide e = table(key);
        if (e.length > remaining) {
            tailkey = key;
            tailclass = c;
            break;
        }
        assert(((counts[key] >> (4*c)) & 15) < 15);
        counts[key] += 1 << (4*c);
        remaining -= e.length;
        phase = e.next;
        ++t;
    }
    u64 hist[3][32]{}, head = keys;
    for (u64 k = 0; k < keys; ++k) {
        const Wide e = table(k);
        hist[0][counts[k]&15] += e.length;
        hist[1][counts[k]>>4] += e.length;
        hist[2][(counts[k]&15)+(counts[k]>>4)] += e.length;
        if (e.next == 0 && (k&1)) {
            assert(head == keys);
            head = k;
        }
    }
    assert(head != keys);
    auto add_partial = [&](u64 key, unsigned c, u64 length) {
        unsigned g = (counts[key] >> (4*c)) & 15;
        assert(hist[c][g] >= length);
        hist[c][g] -= length;
        hist[c][g+1] += length;
        const unsigned both = (counts[key]&15)+(counts[key]>>4);
        assert(hist[2][both] >= length);
        hist[2][both] -= length;
        hist[2][both+1] += length;
    };
    // The first position is the last offset of the unique shifted key
    // starting with 2 whose outgoing phase is zero. The next digit is 2.
    // A strict initial piece of the last tile cannot include that offset.
    add_partial(head,0,1);
    add_partial(tailkey,tailclass,remaining);

    u64 total = 0;
    for (int c = 0; c < 3; ++c) {
        u64 words = 0, mass = 0, pairs = 0;
        int peak = 0;
        for (int j = 0; j < 32; ++j) {
            u64 v = hist[c][j];
            words += v;
            mass += j*v;
            pairs += j*j*v;
            if (v) peak = j;
        }
        assert(words == size);
        if (c != 2) total += mass;
        else assert(mass == size);
        std::printf("%d,%lu,%d,%lu,%lu,%lu,%u,%lu,%lu,%lu,%lu,%d,",
                    n,size,c,t,head,tailkey,tailclass,remaining,
                    mass,words-hist[c][0],pairs,peak);
        for (int j = 0; j <= peak; ++j)
            std::printf("%s%lu", j ? " " : "",hist[c][j]);
        std::puts("");
    }
    assert(total == size);
    std::fflush(stdout);
    std::fprintf(stderr,"depth %d table %d CPU %.2fs\n",n,d,
                 double(std::clock())/CLOCKS_PER_SEC);
}
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const int lo = std::stoi(argv[1]), hi = std::stoi(argv[2]), depth = std::stoi(argv[3]);
    if (lo < 0 || hi > 34 || lo > hi || depth < 0 || depth > 30 || hi-depth > 12) return 2;
    std::puts("depth,sites,kind,tail_index,head_key,tail_key,tail_class,tail,starts,distinct,pairs,peak,histogram");
    for (int n = lo; n <= hi; ++n) census(n,std::min(n,depth));
}
