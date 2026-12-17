// Joint distribution of global and half-depth multiplicity at the same
// physical site. Pass one counts full tiles. Pass two handles offsets and
// both block boundaries. O(2^n) storage, O(3^n/(1.5^k)) nominal work.
#include "stream.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <string>
#include <utility>

using namespace kola;

namespace {
using Byte = std::uint8_t;

// Stream pairs of consecutive W letters without a growing driver buffer.
struct Pairs {
    ByteStream w;
    u64 lo = w.chunk(0), hi = w.chunk(64), pos = 0;
    unsigned pair() const { return (lo&3); }
    void advance() {
        lo = (lo >> 1) | (hi << 63);
        ++pos;
        if ((pos&63) == 0) hi = w.chunk(pos+64);
        else hi >>= 1;
    }
};

// Ordinary or shifted decoder, with a direct table for the final color too.
template<bool shifted> struct Small {
    std::vector<Entry> entry{{1,0},{1,0}};
    explicit Small(unsigned d) {
        for (unsigned j = 0; j < d; ++j) {
            std::vector<Entry> v(entry.size()*2);
            for (u32 key = 0; key < v.size(); ++key) {
                const u32 c = (key>>1)&1;
                const Entry f = entry[(key>>1)^shifted];
                const Entry z = (key&1) ? entry[f.next|c] : Entry{0,f.next};
                v[key] = {f.length+z.length,2*(z.next|(c^1))};
            }
            entry.swap(v);
        }
        u64 all = 0;
        for (auto e : entry) all += e.length;
        assert(all == size_at(d));
    }
};

// At p=0 the shifted tower has just its final offset in W. Compute
// all colors by integrating the forced left strip before the origin.
std::pair<u32,u32> initial(unsigned n) {
    std::vector<Byte> v;
    u32 key = 1;
    for (unsigned i = 0; i < n; ++i) {
        u32 c = 1-(v.size()&1);
        key |= c << (i+1);
        std::vector<Byte> next(1,1-c);
        for (auto a : v) {
            next.push_back(c);
            if (a) next.push_back(c);
            c ^= 1;
        }
        v.swap(next);
    }
    return {key,u32(v.size()+1)};
}

constexpr unsigned B = 64;
struct Census {
    u64 hist[B][B]{};
    void emit(unsigned n, char mode) const {
        u64 mass = 0;
        for (unsigned g = 1; g < B; ++g)
            for (unsigned h = 1; h < B; ++h) {
                const u64 z = hist[g][h];
                if (z) std::printf("%u,%u,%c,%u,%u,%lu\n",n,n/2,mode,g,h,z);
                mass += z;
            }
        assert(mass == size_at(n));
    }
};

struct Piece {
    u32 key;
    u32 a,b;  // Offsets inside a k-tile.
    unsigned g,v;
};

struct Edge { u32 key,a,b; };

template<bool shifted> struct Window {
    Census coarse, fine;
    std::vector<Piece> pieces;
    std::vector<Byte> counts, extra;
    Edge edge[2];
    u32 left, size, used = 0;
    u64 done = 0;

    explicit Window(unsigned k) : counts(2u<<k),extra(shifted?(4u<<k):0),
                                  left(size_at(k)),size(left) {
        pieces.reserve(4u<<k);
    }
    // Register a single (possibly clipped) local tile. Even a tile
    // split later by a global multiplicity change is registered just once.
    void enter(u32 key,u32 a,u32 b,u32 width) {
        if (a || b != width) {
            assert(used < 2);
            edge[used++] = {key,a,b};
        } else {
            ++counts[key>>1];
            assert(counts[key>>1] < B-2);
            if constexpr (shifted) {
                ++extra[key];
                assert(extra[key] < B-2);
            }
        }
    }
    void add(u32 key,u32 a,u32 b,unsigned g,unsigned v) {
        assert(g && g < B && a < b && left >= b-a);
        if constexpr (shifted) assert(v && v < B);
        pieces.push_back({key,a,b,g,v});
        left -= b-a;
        if (!left) flush();
    }
    void flush() {
        while (used < 2) edge[used++] = {~0u,0,0};
        for (const auto &z : pieces) {
            const u32 k = z.key>>1;
            unsigned m = counts[k], r = 0;
            if constexpr (shifted) r = extra[z.key];
            if ((edge[0].key>>1) != k && (edge[1].key>>1) != k) {
                coarse.hist[z.g][m] += z.b-z.a;
                if constexpr (shifted) fine.hist[z.v][r] += z.b-z.a;
                continue;
            }
            // At most two boundary tokens can add a copy at this offset.
            // If both match, split at all their endpoints.
            for (u32 a = z.a; a < z.b;) {
                u32 b = z.b;
                unsigned h = m, t = r;
                for (const auto &e : edge) if ((e.key>>1) == k) {
                    if (a < e.a) b = std::min(b,e.a);
                    else if (a < e.b) {
                        b = std::min(b,e.b);
                        ++h;
                        t += (e.key == z.key);
                    }
                }
                assert(h && (!shifted || t));
                coarse.hist[z.g][h] += b-a;
                if constexpr (shifted) fine.hist[z.v][t] += b-a;
                a = b;
            }
        }
        pieces.clear();
        std::fill(counts.begin(),counts.end(),0);
        std::fill(extra.begin(),extra.end(),0);
        used = 0;
        left = size;
        ++done;
    }
};

struct Copies {
    Byte same=0, different=0;
    unsigned at(bool ab) const { return ab ? different : same; }
    unsigned all() const { return same+different; }
};

template<bool shifted> void sweep(unsigned n) {
    const unsigned k = n/2, h = n-k;
    const u64 end = size_at(n);
    const Small<shifted> upper(h), lower(k);
    std::vector<Copies> copies(u64(2)<<n);
    u32 head = ~0u, head_width = 0, tail = ~0u, tail_take = 0;
    bool tail_ab = false;
    Window<shifted> out(k);

    // Unique nonnegative mark in the initial shifted tile. It is also
    // the final offset in its k-tile.
    if constexpr (shifted) {
        auto v = initial(n);
        head = v.first;
        head_width = v.second;
    }

    for (int pass = 0; pass < 2; ++pass) {
        Pairs top,mid;
        u32 phase = (2u<<h)-2, lower_phase = (2u<<k)-2;
        u64 position = 0;
        if constexpr (shifted) {
            phase = lower_phase = 0;
            top.advance();
            mid.advance();
            position = 1;
            if (pass) {
                const auto [key,width] = initial(k);
                assert(lower.entry[key].next == 0 && lower.entry[key].length == width);
                out.enter(2*key,width-1,width,width);
                out.add(2*key,width-1,width,1+copies[head].all(),1+copies[head].same);
            }
        }
        while (position < end) {
            const u32 s = top.pair();
            const u32 k0 = phase | (s&1);
            const auto high = upper.entry[k0];
            const u32 global = k0 | (lower_phase << h);
            const bool ab = shifted && ((s&1) != (s>>1));
            const u64 start = position;
            const bool special = pass && (global == head || global == tail);
            const unsigned g = pass ? copies[global].all() : 0;
            const unsigned v = pass ? copies[global].at(ab) : 0;
            for (u32 j = 0; j < high.length; ++j) {
                const u32 a = mid.pair(), e = lower_phase | (a&1);
                const auto t = lower.entry[e];
                if (pass && position < end) {
                    const u32 key = 2*e + (shifted && ((a&1) != (a>>1)));
                    u32 lo = 0;
                    const u32 width = std::min<u64>(t.length,end-position);
                    while (lo < width) {
                        const u32 stop = std::min(width,lo+out.left);
                        out.enter(key,lo,stop,t.length);
                        if (!special) {
                            out.add(key,lo,stop,g,v);
                            lo = stop;
                        } else {
                            while (lo < stop) {
                                const u32 offset = u32(position-start)+lo;
                                u32 take = stop-lo;
                                unsigned cg = g, cv = v;
                                if (global == tail && offset < tail_take) {
                                    take = std::min(take,tail_take-offset);
                                    ++cg;
                                    cv += (ab == tail_ab);
                                }
                                if (global == head) {
                                    assert(offset < head_width);
                                    if (offset == head_width-1) {
                                        ++cg;
                                        cv += !ab;
                                    } else take = std::min(take,head_width-1-offset);
                                }
                                out.add(key,lo,lo+take,cg,cv);
                                lo += take;
                            }
                        }
                    }
                }
                position += t.length;
                lower_phase = t.next;
                mid.advance();
            }
            if (!pass) {
                if (position <= end) {
                    auto &c = copies[global];
                    if (ab) ++c.different;
                    else ++c.same;
                    assert(c.all() < B-2);
                } else {
                    tail = global;
                    tail_take = end-start;
                    tail_ab = ab;
                }
            }
            phase = high.next;
            top.advance();
        }
        std::fprintf(stderr,"n=%u shifted=%d pass=%d top=%lu mid=%lu CPU %.2f\n",
                     n,shifted,pass+1,top.pos,mid.pos,double(std::clock())/CLOCKS_PER_SEC);
    }
    assert(out.done*out.size == end);
    out.coarse.emit(n,shifted ? 'C' : 'U');
    if constexpr (shifted) out.fine.emit(n,'V');
    std::fflush(stdout);
}
} // namespace

int main(int argc,char **argv) {
    if (argc != 3) return 2;
    int lo = std::stoi(argv[1]),hi = std::stoi(argv[2]);
    if (lo < 2 || hi < lo || hi > 30) return 2;
    std::puts("N,k,rule,global,local,sites");
    for (int n = lo; n <= hi; ++n) {
        sweep<false>(n);
        sweep<true>(n);
    }
}
