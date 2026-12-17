// g++ -O3 -std=c++17 -march=native -fopenmp prefix.cpp -o prefix
// OMP_NUM_THREADS=2 ./prefix 31 28 > prefix.csv
//
// All prefix extrema on each [D_(N-1), D_N], including both endpoints.
// This calculation does not use full-address counts. A tile can be
// skipped only after certifying that no prefix in it can set a record.
#include "prefix.hpp"

int main(int argc, char **argv) {
    if (argc < 2 || argc > 3) return 2;
    const int n = std::stoi(argv[1]);
    const int depth = argc == 3 ? std::stoi(argv[2]) : std::min(n, 28);
    if (n < 1 || n > 32 || depth < 1 || depth > 29) return 2;
    Scanner(n).run(depth);
}
