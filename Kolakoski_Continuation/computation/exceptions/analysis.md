# Five blocks with fractional losses in the first 564,859,072,962 sites

In the prefix of \(D_{24}=2\cdot3^{24}\) sites of the classical word beginning 221121, the minimum over sites of the harmonic credit from heights 14 through 24 lies strictly between **0.59581830591792543 and 0.59581830591792545**. Its shortfall from the full harmonic sum is approximately \(6.1167018263\times10^{-6}\).

The earlier integer scan in exact24.csv gives full credit on every aligned block at heights 15 and 17 through 24. Here an independent calculation at heights 14 and 16 identifies every offending address, including the length and the multiplicity that determine its fractional loss. All block indices and offsets start at zero, and intervals exclude their right endpoint.

## Contributions

Use \(D_h=2\cdot3^h\). The block with index \(b\) covers physical sites \([bD_h,(b+1)D_h)\). Its address records the starting site's digit and its \(h\) successive positions in ancestral runs. Equivalently it records the oriented tile type and the offset in that tile. The cap for each offset of a type of length \(L\) is \(h\sqrt{3^h/(2^h L)}\).

Each of the five blocks has exactly one offending oriented type. The seed digit is 2 in all five cases. A phase is written as an integer with least significant bit first and bit one denoting starting color 2. All \(m\) copies of the offending type are complete. Thus the exact normalized block deficit \(1-C_h\) in every row is
\[
 \frac{L}{2\,3^h}\left(m-h\sqrt{\frac{3^h}{2^h L}}\right).
\]

| Height | Block | Phase | Addresses \(L\) | Multiplicity \(m\) | Site incidences \(mL\) | Block deficit |
|---:|---:|---:|---:|---:|---:|---:|
| 14 | 18,114 | 15,211 | 481 | 11 | 5,291 | 0.000004690173121364 |
| 14 | 20,970 | 15,143 | 496 | 11 | 5,456 | 0.000013453302811465 |
| 14 | 30,169 | 10,869 | 552 | 11 | 6,072 | 0.000047250887845753 |
| 14 | 52,601 | 879 | 525 | 12 | 6,300 | 0.000085633825568134 |
| 16 | 6,043 | 54,141 | 1,263 | 12 | 15,156 | 0.000006770634196884 |

The total is 3,317 offending addresses and 38,275 corresponding occurrences. The resulting **block** statistic applies to every site in the affected blocks.

## End cuts

The clipped offsets below belong to other types. They are included in the computation. The CSV lists the actual driver indices, including every complete copy of the offending type.

| Height | Block | First tile offsets retained | Last tile offsets retained | Last full length |
|---:|---:|---:|---:|---:|
| 14 | 18,114 | [112,132) | [0,24) | 349 |
| 14 | 20,970 | [1,201) | [0,59) | 229 |
| 14 | 30,169 | [483,543) | [0,469) | 495 |
| 14 | 52,601 | [73,318) | [0,320) | 337 |
| 16 | 6,043 | [789,817) | [0,270) | 1,105 |

## Worst site and mean

The exceptional height-16 block covers height-14 blocks 54,387 through 54,395. Hence the five intervals are disjoint. A total of 13 out of 59,049 aligned height-14 blocks incur a loss. The maximum site loss occurs throughout \([503177904738,503187470676)\), namely height-14 block 52,601. Its exact value is
\[
 \max_x\sum_{h=14}^{24}\frac{1-C_h(x)}h
 =\frac{525}{14\cdot2\cdot3^{14}}
 \left(12-14\sqrt{\frac{3^{14}}{2^{14}\cdot525}}\right).
\]
The mean loss over all sites is approximately \(2.47188090336\times10^{-10}\). The minimum harmonic credit is the full sum \(\sum_{h=14}^{24}1/h\) less the displayed maximum loss. These computations concern a single finite prefix.

## Reproduction

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp exceptions.cpp -o exceptions
./exceptions
python3 verify_exceptions.py
~~~

The C++ program generates packed driver digits and expands each oriented type literally through its colors. It counts all copies intersecting each aligned block. A type is a candidate once the intersecting count \(m'\) satisfies \((m')^2 L>\lfloor h^2 3^h/2^h\rfloor\). For each candidate and each offset, the algorithm subtracts any copies missing that offset at either clipped end and repeats the integer comparison. The data file exceptions.csv records the resulting maximal intervals of offsets having the same offending multiplicity. The program uses about 250 MiB for the driver bit array and a few additional MiB for the two expansion scans.

The Python checker expands the reported types independently, verifies the clipped offsets, multiplicities, incidence counts and disjointness, then bounds the cap between consecutive multiples of \(10^{-36}\) by integer square roots. The interval proof compares rational endpoints before rounding any displayed values. The reported results for all heights use the zero-loss checks at the other nine heights in exact24.csv.
