// g++ -std=c++17 -O3 -march=native -fopenmp sign_census.cpp -o sign_census
// OMP_NUM_THREADS=1 ./sign_census 30 26 data/prefix.csv > signs.csv
// OMP_NUM_THREADS=2 ./sign_census 33 29 --measure bounds.csv > signs.csv
// ./sign_census 33 29 --lanes bounds.csv cuts33.csv > signs.csv
//
// A second traversal using exact within-tile discrepancy ranges and
// different driver cuts. It verifies all proposed bounds on the fly,
// including their first equality positions. It also counts the signs
// of the prefix discrepancies for both starting conventions.
#include "prefix.hpp"
#include "checkpoints.hpp"
#include "prefix_range.hpp"
#include <sstream>

namespace {
struct Claim {
    int n;
    u64 end;
    i64 end_sum;
    Record lo, hi, lo_rate, hi_rate;
};

struct Excursion {
    u64 sites = 0, start = 0;

    void add(u64 length, u64 end) {
        if (length > sites) {
            sites = length;
            start = end+1-length;
        }
    }
};

struct Census {
    u64 positive = 0, zero = 0, negative = 0;
    u64 first = 0, last = 0, up = 0, down = 0;
    Excursion longest_up{}, longest_down{};

    void add(i64 sign, u64 width, u64 end) {
        if (sign > 0) {
            positive += width;
            up += width;
            down = 0;
            longest_up.add(up,end);
        } else if (sign < 0) {
            negative += width;
            down += width;
            up = 0;
            longest_down.add(down,end);
        } else {
            assert(width == 1);
            up = down = 0;
            if (!first) first = end;
            last = end;
            ++zero;
        }
    }
    void print(int n, char name, u64 length) const {
        assert(positive+negative+zero == length);
        std::printf("%d,%c,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu\n",
                    n,name,length,positive,zero,negative,first,last,longest_up.sites,
                    longest_up.start,longest_down.sites,longest_down.start);
    }
};

class Check {
    static constexpr int split = 14;
    std::array<Level,split+1> levels{};
    int n = 0;
    const int last, depth;
    u64 pos = 0;
    i64 sum = 0;
    Census w, k;
    std::vector<Claim> claims;
    std::ofstream output;
    const bool measure;
    unsigned attained = 0;
    const Macros macros;

    // Signs are known for both W and K only when the whole range
    // stays strictly above one or strictly below zero.
    bool absorb(const Segment& t) {
        const auto& c = claims[n];
        const u64 end = pos+t.length;
        const i64 lo = sum+t.lo, hi = sum+t.hi;
        if (end >= c.end || (!pos) || (lo <= 1 && hi >= 0)) return false;
        if (lo < c.lo.sum || hi > c.hi.sum) return false;
        if (lo == c.lo.sum && pos < c.lo.length) return false;
        if (hi == c.hi.sum && pos < c.hi.length) return false;
        const auto l = c.lo_rate, r = c.hi_rate;
        const i128 a = i128(l.length)*lo - i128(l.sum)*(l.sum >= 0 ? end : pos);
        const i128 b = i128(r.length)*hi - i128(r.sum)*(r.sum >= 0 ? pos : end);
        if (a < 0 || (!a && pos < l.length) || b > 0 || (!b && pos < r.length))
            return false;
        sum += t.sum;
        pos = end;
        w.add(sum,t.length,pos);
        k.add(sum-1,t.length,pos+1);
        return true;
    }

    void compare() {
        if (measure) {
            auto& c=claims[n];
            const Record x{sum,pos};
            if (!attained) c.lo=c.hi=c.lo_rate=c.hi_rate=x;
            if (sum<c.lo.sum) c.lo=x;
            if (sum>c.hi.sum) c.hi=x;
            if (i128(sum)*c.lo_rate.length<i128(c.lo_rate.sum)*pos) c.lo_rate=x;
            if (i128(sum)*c.hi_rate.length>i128(c.hi_rate.sum)*pos) c.hi_rate=x;
            attained=15;
            return;
        }
        const auto& c = claims[n];
        const i128 a = i128(c.lo_rate.length)*sum-i128(c.lo_rate.sum)*pos;
        const i128 b = i128(c.hi_rate.length)*sum-i128(c.hi_rate.sum)*pos;
        assert(sum >= c.lo.sum && sum <= c.hi.sum && a >= 0 && b <= 0);
        auto hit = [&](bool equal, Record record, unsigned bit) {
            if (equal && !(attained & bit)) {
                assert(record.length == pos && record.sum == sum);
                attained |= bit;
            }
        };
        hit(sum == c.lo.sum,c.lo,1);
        hit(sum == c.hi.sum,c.hi,2);
        hit(!a,c.lo_rate,4);
        hit(!b,c.hi_rate,8);
    }

    void letter(int sign) {
        ++pos;
        sum += sign;
        w.add(sum,1,pos);
        k.add(sum-1,1,pos+1);
        compare();
        if (pos != claims[n].end) return;
        if (measure) {
            auto& c=claims[n];
            c.end_sum=sum;
            output<<n<<','<<pos<<','<<sum;
            for (Record r:{c.lo,c.hi,c.lo_rate,c.hi_rate})
                output<<','<<r.sum<<','<<r.length;
            output<<std::endl;
        } else assert(attained == 15 && claims[n].end_sum == sum);
        w.print(n,'W',pos);
        k.print(n,'K',pos+1);
        std::fflush(stdout);
        ++n;
        attained = 0;
        if (n <= last) compare(); // endpoints belong to both bands
    }

    void small(int h, u32 key, const Segment& tile) {
        if (!h) {
            letter(tile.sum);
            return;
        }
        if (absorb(tile)) return;
        const auto& lower = levels[h-1];
        const u32 first = key >> 1;
        const auto a = lower.get(first);
        small(h-1,first,a);
        if (n <= last && (key & 1)) {
            const u32 second = a.next | (first & 1);
            small(h-1,second,lower.get(second));
        }
    }

    void inspect(u32 key, Segment tile) {
        if (absorb(tile)) return;
        const u64 start = pos;
        const i64 before = sum;
        const u32 mask = macros.flip-1;
        const auto a = macros.header[key & mask];
        const u32 flip = bool(key & macros.flip);
        u32 phase = (key >> macros.depth) & ~1u;
        for (u32 i = 0; i < a.width; ++i) {
            const u32 digit = ((macros.tape[a.first+i/64] >> (i%64)) & 1) ^ flip;
            const u32 child = phase | digit;
            const auto b = levels[split].get(child);
            small(split,child,b);
            if (n > last) return;
            phase = b.next;
        }
        assert(pos-start == tile.length && sum-before == tile.sum);
        assert(((phase << macros.depth) | (a.next ^ (key & macros.flip))) == tile.next);
    }

public:
    Check(int end, int height, const char* filename, bool discover)
        : last(end), depth(height), measure(discover), macros(height-split) {
        for (int h = 1; h <= split; ++h) levels[h]=levels[h-1].grow();
        k.add(-1,1,1);
        if (measure) {
            output.exceptions(std::ios::badbit | std::ios::failbit);
            output.open(filename);
            output<<"N,end,end_sum,min_sum,first_min,max_sum,first_max,"
                    "min_ratio_sum,min_ratio_at,max_ratio_sum,max_ratio_at\n";
            for (int i=0;i<=last;++i)
                claims.push_back({i,size_at(i),0,{},{},{},{}});
            return;
        }
        std::ifstream f(filename);
        std::string line;
        if (!std::getline(f,line)) throw std::runtime_error("missing prefix header");
        for (int i = 0; i <= last; ++i) {
            if (!std::getline(f,line)) throw std::runtime_error("incomplete prefix claims");
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream fields(line);
            Claim c{};
            if (!(fields >> c.n >> c.end >> c.end_sum >> c.lo.sum >> c.lo.length
                         >> c.hi.sum >> c.hi.length >> c.lo_rate.sum >> c.lo_rate.length
                         >> c.hi_rate.sum >> c.hi_rate.length) || c.n != i ||
                c.end != size_at(i)) throw std::runtime_error("invalid prefix claim");
            claims.push_back(c);
        }
    }
    #include "sign_blocks.hpp"
    void run(const char* cuts=nullptr) {
        std::puts("N,word,end,positive,balanced,negative,first_zero,last_zero,longest_positive,positive_start,longest_negative,negative_start");
        if (measure) {
            // Independent extrema calculation, bounded-memory stream.
            ranges::Exact top(depth);
            if (cuts) {
                batches(top,cuts);
                assert(pos==size_at(last));
                output.close();
                return;
            }
            u32 phase=(2u<<depth)-2;
            ByteStream word;
            for (u64 i=0;n<=last;i+=64) {
                u64 bits=word.chunk(i);
                for (int j=0;j<64 && n<=last;++j,bits>>=1) {
                    const u32 key=phase|(bits&1);
                    const auto t=top.get(key);
                    inspect(key,t);
                    phase=t.next;
                }
                if (i && !(i% (u64(1)<<29)))
                    std::fprintf(stderr,"%lu driver letters, %lu sites\n",i,pos);
            }
            assert(pos==size_at(last));
            output.close();
            return;
        }
        auto top = levels[split];
        while (top.h < depth) top = top.grow();
        u32 phase = (2u << depth)-2;
        Driver word;
        for (u64 i = 0; n <= last; ++i) {
            const u32 key = phase | word[i];
            auto t = top.get(key);
            inspect(key,t);
            phase = t.next;
            if (i && !(i % (u64(1) << 28)))
                std::fprintf(stderr,"%lu driver letters, %lu sites\n",i,pos);
        }
        assert(pos == size_at(last));
    }
};
} // namespace

int main(int argc, char** argv) {
    const bool lanes=argc==6 && std::string(argv[3])=="--lanes";
    if (argc != 4 && !(argc==5 && std::string(argv[3])=="--measure") && !lanes) return 2;
    const int n = std::stoi(argv[1]), height = std::stoi(argv[2]);
    if (n < 1 || n > 33 || height < 15 || height > 29) return 2;
    Check(n,height,argv[lanes?4:argc-1],argc>=5).run(lanes?argv[5]:nullptr);
}
