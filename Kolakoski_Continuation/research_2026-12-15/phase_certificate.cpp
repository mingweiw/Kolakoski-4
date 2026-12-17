// g++ -std=c++17 -O3 -march=native -fopenmp phase_certificate.cpp -o phase_certificate
// ./phase_certificate 26 > phase_certificate.csv
// ./phase_certificate 30 /tmp/all 31 lengths.csv > phase_certificate.csv
// Append /tmp/p31. moments.csv for the nested heights from paired.cpp.
//
// Upper bound on the mean squared digit imbalance of the tile of a
// canonical mark, and extremal lengths for a tile of seed 2.
#include "packed.hpp"
#include "lengths.hpp"
#include <limits>

static void record(const Packed& t) {
    const int h = t.h;
    const u64 n = u64(1) << h;
    const u64 mass = size_at(h)/2;
    const u64 scale = 1u << 30;
    u64 total = 0;
    std::vector<u64> squares(1u << 20);
    u32 maximum = 0, minimum2 = 1u << 20;
    for (u32 i = 0; i < n; ++i) {
        const auto x = t.get(i);
        assert(x.length < squares.size() && std::abs(x.sum) <= int(x.length));
        maximum = std::max(maximum, x.length);
        if (i & 1) minimum2 = std::min(minimum2, x.length);
        total += x.length;
        const u64 square = u64(i64(x.sum)*x.sum);
        assert(std::numeric_limits<u64>::max() - squares[x.length] >= square);
        squares[x.length] += square;
    }
    assert(total == mass);
    __uint128_t rounded = 0;
    for (u32 l = 1; l <= maximum; ++l) {
        rounded += (__uint128_t(squares[l])*scale+l-1)/l;
    }
    assert(rounded <= std::numeric_limits<u64>::max() && minimum2 <= maximum);
    std::printf("%d,%lu,%lu,%lu,%lu,%u,%u\n", h,n,mass,scale,
                u64(rounded),minimum2,maximum);
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc != 2 && argc != 5 && argc != 7) return 2;
    const int stop = std::stoi(argv[1]);
    if (stop < 1 || stop > 30) return 2;
    const int through=argc>=5 ? std::stoi(argv[3]) : 0;
    if (through<0 || through>stop+1) return 2;
    std::ofstream extra,moments;
    if (argc==7) {
        if (through!=stop+1) return 2;
        moments.exceptions(std::ios::failbit | std::ios::badbit);
        moments.open(argv[6]);
        moments<<"N,h,sites,tiles,min_count,max_count,sum_squares,paired_collisions,"
                 "canonical_squares,pair_squares"<<std::endl;
    }
    if (through) {
        extra.exceptions(std::ios::failbit | std::ios::badbit);
        extra.open(argv[4]);
        extra<<"N,sites,tiles,max_length,max_excess,sum_squares,overlap_numerator,"
               "mass_under_half,mass_over_twice"<<std::endl;
    }
    std::puts("m,half_types,half_mass,scale,rounded,minimum_seed2,maximum_length");
    Packed t;
    while (t.h < stop) {
        t.grow();
        record(t);
        if (argc==7) actual_lengths::chain(t,argv[5],moments);
        if (2<=t.h && t.h<=through) actual_lengths::collect(t,t.h,argv[2],extra);
    }
    if (through>stop) actual_lengths::collect(t,through,argv[2],extra,argc==7?&moments:nullptr);
    if (through) extra.close();
    if (argc==7) moments.close();
}
