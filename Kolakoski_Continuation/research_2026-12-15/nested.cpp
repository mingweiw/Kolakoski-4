// g++ -std=c++17 -O3 -march=native -fopenmp nested.cpp -o nested
// OMP_NUM_THREADS=3 ./nested /tmp/counts28 > /tmp/nested28.csv
// OMP_NUM_THREADS=2 ./nested /tmp/all33.nib --four > /tmp/nested33.csv
#include "tile.hpp"
#include "table_memory.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <string>
#include <utility>
#include <omp.h>

using namespace kola;

// Literal top expansion. The lower section later starts with each
// possible phase list. The top expansion is shared across these lists.
static std::vector<std::uint8_t> expand(u32 key, int height) {
    std::vector<std::uint8_t> word{std::uint8_t(key & 1)};
    for (int i = 1; i <= height; ++i) {
        u32 color = (key >> i) & 1;
        std::vector<std::uint8_t> child;
        child.reserve(2 * word.size());
        for (auto letter : word) {
            child.push_back(color);
            if (letter) child.push_back(color);
            color ^= 1;
        }
        word.swap(child);
    }
    return word;
}

// The terminal type has one extra global occurrence just on its first
// 'width' offsets. The local count always uses the whole enclosing tile.
using Bins = std::array<u64, 256>;
static Bins terminal_prefix(const Table& lower, u64 full_key, int upper, u32 width) {
    const auto word = expand(u32(full_key), upper);
    std::vector<u32> freq(u32(2) << lower.depth);
    std::vector<u32> keys;
    u32 phase = (full_key >> upper) & ~u32(1);
    for (auto letter : word) {
        const u32 key = phase | letter;
        ++freq[key];
        keys.push_back(key);
        phase = lower.lookup(key).next;
    }
    Bins clipped{};
    for (u32 key : keys) {
        const u32 part = std::min(width, lower.lookup(key).length);
        assert(freq[key] < clipped.size());
        clipped[freq[key]] += part;
        width -= part;
        if (!width) break;
    }
    assert(!width);
    return clipped;
}

// Matrix row = full-depth multiplicity of a marked address, column =
// multiplicity of the shorter address within the enclosing full tile.
// Count each marked full address once, including absent addresses.
using Matrix = std::array<Bins, 256>;

struct Counts {
    bool nibbles;
    LargeTable<std::uint8_t> values;
    Counts(int n, bool packed): nibbles(packed), values(u64(packed ? 1 : 2)<<n) {}
    u32 operator[](u64 key) const {
        if (!nibbles) return values[key];
        return (values[key>>1]>>(4*(key&1)))&15u;
    }
};

// Both terminal bits toggle their own exit bit. All four trajectories
// have the same equality pattern. Only the penultimate flip can alter
// a k-tile length, so one traversal adds two width fields at once.
static void grouped(int n,const Table& lower,const Counts& counts,
                    std::vector<Matrix>& partial) {
    const int k=lower.depth, upper=n-k;
    assert(k>=2 && k<=16);
    const u32 top_count=2u<<upper, group_count=1u<<(k-2), high=1u<<k;
    const u64 flip=u64(1)<<n;
    std::vector<u64> small(high);
    u32 peak=0;
    for (u32 i=0;i<high;++i) {
        const auto a=lower.lookup(i), b=lower.lookup(i^(high>>1));
        peak=std::max(peak,a.length);
        assert(a.length<65536 && !(a.next&1) && (a.next^(high>>1))==b.next);
        small[i]=u64(a.length)|(u64(a.next)<<15)|(u64(b.length)<<32);
    }
    #pragma omp parallel
    {
        auto& out=partial[omp_get_thread_num()];
        std::vector<u32> seen(2*high);
        u32 stamp=0;
        Bins bins{};
        #pragma omp for schedule(dynamic, 4)
        for (u32 top=0;top<top_count;++top) {
            const auto word=expand(top,upper);
            assert(u64(peak)*word.size()<(u64(1)<<32));
            for (u32 v=0;v<group_count;++v) {
                stamp+=256;
                if (!stamp) {
                    std::fill(seen.begin(),seen.end(),0);
                    stamp=256;
                }
                u32 phase=v<<1, largest=0;
                for (auto letter:word) {
                    const u32 key=phase|letter;
                    const u64 t=small[key&(high-1)];
                    phase=(u32(t)>>15&~1u)^(phase&high);
                    const u32 old=seen[key];
                    const u32 m=(old>=stamp?old-stamp:0)+1;
                    assert(m<256);
                    seen[key]=stamp+m;
                    bins[m]+=t&0xffff0000ffffull;
                    largest=std::max(largest,m);
                }
                const u64 key=top|(u64(v)<<(upper+1));
                auto& first =out[counts[key]];
                auto& second=out[counts[key|flip]];
                auto& third =out[counts[key|(flip>>1)]];
                auto& fourth=out[counts[key|flip|(flip>>1)]];
                u64 above=0;
                for (u32 j=largest;j;--j) {
                    assert(u32(bins[j])>=u32(above) && (bins[j]>>32)>=(above>>32));
                    const u64 delta=bins[j]-above;
                    const u64 a=u64(j)*u32(delta), b=u64(j)*(delta>>32);
                    first[j]+=a;
                    second[j]+=a;
                    third[j]+=b;
                    fourth[j]+=b;
                    above=bins[j];
                    bins[j]=0;
                }
            }
            if (top_count>=4096 && !(top%1024))
                std::fprintf(stderr,"top key %u of %u, CPU %.1fs\n",
                             top,top_count,double(std::clock())/CLOCKS_PER_SEC);
        }
    }
}

#include "nested_batch.hpp"

int main(int argc, char **argv) {
    const bool batch=argc>=3 && std::string(argv[argc-1])=="--batch";
    if (batch) --argc;
    const bool four=argc>=3 && std::string(argv[argc-1])=="--four";
    if (four) --argc;
    if (argc < 2 || argc > 3) return 2;
    const std::string path=argv[1];
    const bool packed=path.size()>=4 && path.substr(path.size()-4)==".nib";
    std::ifstream file(argv[1], std::ios::binary);
    int n;
    u64 last;
    u32 width;
    if (!(file >> n >> last >> width) || file.get() != '\n' || n < 2 || n > 33 ||
        last >= (u64(2) << n) || width >= (u64(1) << n)) {
        std::fprintf(stderr, "Cannot read a valid count header from %s\n", argv[1]);
        return 2;
    }
    const int k = argc == 3 ? std::stoi(argv[2]) : n / 2;
    const int upper = n - k;
    if (k < 1 || k > 16 || upper < 1 || upper > 19) return 2;
    const u64 flip = u64(1) << n;
    Counts counts(n,packed);
    if (!file.read(reinterpret_cast<char *>(counts.values.data()), counts.values.size()) || file.peek() != EOF) {
        std::fprintf(stderr, "Wrong number of complete-copy counts in %s\n", argv[1]);
        return 2;
    }
    const Table lower(k);
    const u32 num_lower = 2u << k;
    const u32 upper_keys = 2u << upper;
    const u32 phase_pairs = 1u << (k - 1);
    std::vector<Matrix> partial(omp_get_max_threads());

    if (batch) {
#if defined(__AVX512BW__)
        if (k<6 || four) return 2;
        nested_batch::run(n,lower,counts,partial);
#else
        std::fprintf(stderr,"--batch needs a build with AVX-512BW\n");
        return 2;
#endif
    }
    else if (four && k>=2) grouped(n,lower,counts,partial);
    else {
    #pragma omp parallel
    {
        auto& out = partial[omp_get_thread_num()];
        std::vector<u32> seen(num_lower);
        u32 stamp = 0;
        Bins at_least{};
        #pragma omp for schedule(dynamic, 16)
        for (u32 top = 0; top < upper_keys; ++top) {
            const auto word = expand(top, upper);
            for (u32 v = 0; v < phase_pairs; ++v) {
                // A counter belongs only to the current tile. Reserve the
                // lower byte for the count and start over on stamp wrap.
                stamp += 256;
                if (!stamp) {
                    std::fill(seen.begin(), seen.end(), 0);
                    stamp = 256;
                }
                u32 max_local = 0;
                u32 phase = v << 1;
                for (auto letter : word) {
                    const u32 key = phase | letter;
                    const Entry a = lower.lookup(key);
                    const u32 prior = seen[key];
                    const u32 m = (prior >= stamp ? prior - stamp : 0) + 1;
                    assert(m < 256);
                    seen[key] = stamp + m;
                    at_least[m] += a.length;
                    max_local = std::max(max_local, m);
                    phase = a.next;
                }
                const u64 key = top | (u64(v) << (upper + 1));
                // The two bottom orientations produce identical equalities.
                Bins& row1 = out[counts[key]];
                Bins& row2 = out[counts[key | flip]];
                u64 higher = 0;
                for (u32 m = max_local; m; --m) {
                    assert(at_least[m] >= higher);
                    const u64 sites = m * (at_least[m] - higher);
                    row1[m] += sites;
                    row2[m] += sites;
                    higher = at_least[m];
                    at_least[m] = 0;
                }
            }
        }
    }
    }
    Matrix total{};
    for (const auto& part : partial)
        for (u32 g = 0; g < 256; ++g)
            for (u32 m = 1; m < 256; ++m)
                total[g][m] += part[g][m];

    const Bins clipped = terminal_prefix(lower, last, upper, width);
    const u32 old = counts[last];
    assert(old < 255);
    for (u32 m = 1; m < 256; ++m) {
        assert(total[old][m] >= clipped[m]);
        total[old][m] -= clipped[m];
        total[old + 1][m] += clipped[m];
    }
    u64 canonical = 0, actual = 0;
    std::puts("N,k,global,local,addresses,sites");
    for (u32 g = 0; g < 256; ++g) {
        for (u32 m = 1; m < 256; ++m) {
            const u64 count = total[g][m];
            if (!count) continue;
            canonical += count;
            actual += g * count;
            std::printf("%d,%d,%u,%u,%lu,%lu\n", n, k, g, m, count, g * count);
        }
    }
    assert(canonical == size_at(n) && actual == canonical);
}
