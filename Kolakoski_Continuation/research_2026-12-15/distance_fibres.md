# Counting returns at the same physical distance

16 December 2026

Fix the driver and its starting index. At height \(h\) try all \(2^h\) lists of entering colors. Keep every lag \(d\) from 1 to \(B_h=\lfloor 2^{0.40001h}\rfloor\) for which both the seed and the list return. Record the lag \(d\) in driver letters and also the physical displacement \(s\) after the \(h\) integrations. Both depend on the same driver. Only the lists change. The [theoretical test](coincident_returns.md) explains the relevance of both counts in the limit.

The drivers are the starts of \(W=221121\ldots\), \(K=1W\), and the tail of \(W\) from zero-based index 591,396,796. The last, called *lag16* in the data, starts at a [known close pair](lag_cuts.md). They are three specified examples. There is no assertion about the probability of seeing such a driver.

## 1. Results

The [complete table](data/distance_fibres.csv) covers heights 1 through 33. The number of pairs counts ordered choices of a list and a successful lag. The last two columns give the largest numbers of lists sharing a lag and sharing a site distance.

| Driver | Height | Budget | Pairs | Distinct lags | Distinct distances | Max at a lag | Max at a distance |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(W\) | 25 | 1,024 | 248 | 6 | 124 | 80 | 2 |
| \(K\) | 25 | 1,024 | 160 | 3 | 80 | 80 | 2 |
| lag16 | 25 | 1,024 | 456 | 8 | 226 | 136 | 4 |
| \(W\) | 30 | 4,096 | 1,776 | 25 | 888 | 216 | 2 |
| \(K\) | 30 | 4,096 | 976 | 20 | 488 | 184 | 2 |
| lag16 | 30 | 4,096 | 2,296 | 34 | 1,142 | 208 | 6 |
| \(W\) | 33 | 9,412 | 5,000 | 65 | 2,499 | 352 | 4 |
| \(K\) | 33 | 9,412 | 5,120 | 71 | 2,559 | 352 | 4 |
| lag16 | 33 | 9,412 | 5,168 | 70 | 2,584 | 256 | 2 |

Two features hold in **every one** of the 99 rows.

* A returning list has exactly one successful lag within its budget. Thus even the unrestricted count in this range equals the first-return count.
* No two different successful lags have a common physical distance, including when tested with different lists.

These are observations within each fixed driver and height only. The second assertion follows from equality of the numbers of distinct \(s\) and distinct \((d,s)\), checked by keeping both histograms. It is stronger than strict increase of \(s\) in a single list. Overall 53,224 pairs occur. Flipping the last color gives an automatic multiplicity of two at every distance. At height 33 on the third driver, this is the entire multiplicity at every distance, including those coming from the most frequent lag. On each of the first two drivers at that height there is exactly one double coincidence after identifying this flip, at lag 7,478 and distance 4,841,176,221.

The asymptotic comparison for the canonical law quantifies over almost every driver and all sufficiently large heights with no effective starting height. This finite test does not decide it. In particular the three prefixes do not justify extrapolating either of the two observations.

## 2. Exhaustion and cross-checks

For every even lag through the *largest* budget, discard unequal endpoint seeds. All other lags start with a height-one return, since the first color changes once per digit. For each such lag carry its surviving orientations, suppressing the last color. At each level re-expand its full preceding word to get the physical displacement. Drop the trial if this displacement is odd. Otherwise make both choices for the suppressed color and suppress the new last one. This is exact by induction. Complementing the final expansion does not change its length, and the parity of that length tests whether the newly added color returns. Trials outside the current budget continue in the search so they are ready when the budget reaches them. Each representative in the current budget counts for two. [The program](distance_fibres.cpp) checks the entire returning list as well as computing the length.

The rows include the number of distinct returning lists, the sums of squared histogram counts for \(d,s,(d,s)\), and a witness \((d,s,\theta)\) for each maximum. The cross-lag columns count trials sharing \(s\) with a different lag and maximize the difference of the distance and joint counts. In a witness integer \(\theta\), bit zero gives the top color, a one denoting digit 2. [The check](verify_fibres.py) certifies the rounded budgets with rational arithmetic, checks consistency of the moments and re-expands the extremizers with the opposite bit order in its smaller table. Direct literal enumeration through height 11 gives every entry of the corresponding rows. Through height 30 the runs with different table depths agree.

~~~sh
build/window_stream cut 16 0 0 131070 591396796 591429564 | cmp - data/lag16_driver.txt
build/window_stream cut 19 0 0 1048574 591396796 591429564 | cmp - data/lag16_driver.txt
OMP_NUM_THREADS=2 build/distance_fibres 33 24 data/lag16_driver.txt > distances.csv
cmp distances.csv data/distance_fibres.csv
python3 -B verify_fibres.py --direct 11
~~~
