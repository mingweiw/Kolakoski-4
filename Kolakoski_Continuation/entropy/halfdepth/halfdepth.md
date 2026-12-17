# Half-depth multiplicity on the classical prefix

For \(N=24\), **554,161,603,471 of 564,859,072,962 sites** pass the local multiplicity test, a fraction of 0.981061701930528. The smallest passing count in any one block is 996,238 of 1,062,882. The largest observed local multiplicity is 12.

Write \(D_r=2\cdot3^r\). For even \(N=2h\) partition the initial \(D_N\) sites of the word beginning 221121 into \(3^h\) aligned blocks of length \(D_h\). Count a site when the number of occurrences of its digit and first \(h\) ancestral trits in its own block, including itself, is at most \(\lfloor(9/8)^h\rfloor\). Every copy of an address above the threshold is excluded. The threshold is computed by exact integer division.

| N | h | Threshold | Passing sites | Passing fraction |
|---:|---:|---:|---:|---:|
| 16 | 8 | 2 | 64,040,834 | 0.743852639 |
| 18 | 9 | 2 | 571,310,876 | 0.737326616 |
| 20 | 10 | 3 | 6,414,385,090 | 0.919813839 |
| 22 | 11 | 3 | 57,721,958,107 | 0.919694217 |
| 24 | 12 | 4 | 554,161,603,471 | 0.981061702 |

The threshold rises between rows, making direct extrapolation from the passing fractions unreliable. These counts cover only finitely many heights.

## Computation

The C++ scan generates the driver word as a packed bit stream. For each seed digit and sequence of entering colors, it expands the tile literally and records its length and outgoing colors. An oriented tile and leaf offset identify a unique address. Within one block every interior type with \(m\) copies and length \(L\) contributes \(mL\) sites to multiplicity bin \(m\). At a clipped first or last copy, only offsets present in the block count that copy. If the same type is clipped at both ends, the two missing-offset corrections are applied together. At \(N=24\) the scan used 4,353,565,088 complete driver tiles plus the terminal fragment, and 531,410 of 531,441 blocks had at least one clip.

The file counts.csv reports every even \(N\) from 2 to 24. In histogram.csv the number of sites in each positive multiplicity bin equals the multiplicity times the number of pairs consisting of a block and an address with that count.

## Reproduction

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp halfdepth.cpp -o halfdepth
./halfdepth 24
python3 verify.py
~~~

The run used about 547 MiB of memory. The Python check requires NumPy. It independently generates the word by repeated integration, reads the trits upward at each site, and checks all bins and block extrema for each even \(N\) through 14. It also checks the number of clipped blocks and complete driver tiles in that range. The histogram totals, the passing counts and divisibility of each bin by its multiplicity are checked throughout the table.
