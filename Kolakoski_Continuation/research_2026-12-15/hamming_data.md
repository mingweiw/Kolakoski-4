# How many parity lists differ in exactly two places?

17 December 2026 · Exact counts

At \(T=2^N\) positions \(i=0,\ldots,T-1\) in \(W=221121\ldots\), form the list of parities of \(i,S(i),\ldots,S^{N-1}(i)\), where \(S\) sums the preceding digits. Count **ordered** pairs by their number of differing coordinates. The [parity tests](hamming.md) ask for upper estimates on these counts. Here are measurements together with two ways to check them.

## 1. The full sample

Write \(P_j\) for the count at distance \(j\), including all self-pairs in \(P_0\). The normalization \(R_j=P_j/(T\binom Nj)\) is for the full sample. The excess after flipping one coordinate of each list is
\[
 B_N=\frac{NP_0+2P_2}{N^2 T}-1 .
\]
The last column is the relative excess after multiplying a weight 3 for each matching coordinate, with weight 1 for a mismatch,
\[
     A_N=\frac{\sum_j3^{N-j}P_j}{8^N}-1 .
\]
Either \(B_N\to0\) or \(A_N\to0\) would imply all ordinary canonical frequencies. Neither limit follows from the table.

| \(N\) | \(P_0\) | \(P_2\) | \(R_2\) | \(B_N\) | \(A_N\) |
|---:|---:|---:|---:|---:|---:|
| 12 | 8,154 | 269,184 | 0.995738636 | 0.07865397 | 0.029683005 |
| 16 | 130,412 | 7,852,362 | 0.998479462 | 0.06044507 | 0.009527231 |
| 20 | 2,102,680 | 199,211,206 | 0.999908477 | 0.05017665 | 0.003180321 |
| 24 | 33,546,024 | 4,630,583,430 | 1.000015509 | 0.04166065 | 0.001004732 |
| 27 | 268,442,598 | 47,110,597,332 | 1.000003711 | 0.03704258 | 0.000423306 |
| 28 | 536,833,692 | 101,468,464,178 | 0.999998638 | 0.03570802 | 0.000317402 |
| 29 | 1,073,645,046 | 217,968,986,246 | 0.999997229 | 0.03447387 | 0.000237940 |
| 30 | 2,147,214,482 | 467,076,126,522 | 0.999996645 | 0.03332173 | 0.000178470 |

For independent uniform lists the expectations of \(R_0,R_2\) are \(2-1/T,1-1/T\), since the diagonal pairs are fixed. This gives \(1/N-1/T\) for \(B_N\), and \(((3/2)^N-1)/T\) for \(A_N\). These are reference scales. At \(N=29\) the actual \(A_N\) divided by the reference value is about 0.999298. The parities here come from a single deterministic sequence.

The [score table](data/parity_scores.csv) and [product table](data/parity_products.csv) use digit 0 for the whole sample, 1 or 2 for starts carrying just that digit. For the latter replace \(T\) by the number retained, normalizing \(P_j\) by \(T^2\binom Nj/2^N\). At \(N=29\) the two sample sizes are 268,437,750 and 268,433,162. The corresponding ratios \(R_2\) are about 0.999997195 and 0.999992850. The columns ending in “cost” sum the centered terms \(Z_h(0),Z_h(1/3)\) over \(1\le h\le N\) without the denominators. The two weighted columns use \(1/(h(h+1))\).

## 2. Computing all prefixes of the list

The [spectrum](data/parity_spectrum.csv) groups the squared integer character sums by highest bit and number of selected bits. For each mask \(m\), its sum is \(\sum_i(-1)^{m\cdot b(i)}\). A mask with highest bit \(h\) uses just the first \(h\) parities. Summing over highest bits at most \(h\) and order \(k\) gives the squared sum total \(Q_k\) on that prefix. The empty mask contributes \(T^2\). Changing from run colors to parity bits complements every coordinate and only changes signs. Thus the same squared sums apply. For every \(d=0,\ldots,h\), the [pair count](data/parity_distances.csv) on this prefix is the integer
\[
  2^{-h}\sum_{k=0}^{h} Q_k [z^d](1-z)^k(1+z)^{h-k}.
\]
This follows by expanding the indicators of the possible differences of the two lists into binary characters. Each division is checked for zero remainder.

The [direct transform](parity_spectrum.cpp) computes the full Walsh transform. The [split implementation](split_spectrum.cpp) writes the histogram as an array indexed by high and low bits. Fix a high part of a character and sum over all high input bits with the corresponding signs. Apply the ordinary binary transform on the low part. Repeating for all high masks gives the same coefficients. The counting pass stores the two digit counts in the nibbles of one byte, with a range check on each addition. A failed range check invalidates that run.

For the split transform the butterflies use unsigned arithmetic modulo \(2^{32}\). The least absolute residue cannot exceed the absolute true coefficient. The zero coefficient is known separately. The final sum of all recovered squares must equal \(2^N\) times the sum of the squared input counts. By Parseval this proves the exact recovery of every absolute value, even when the uncentered sample size cannot be stored in 32 bits.

The [integer verifier](verify_hamming.py) also compares projected collisions with a [separate traversal](forecast.md) of the same prefix. In extended mode it generates the physical digits and their prefix sums directly through \(N=11\), looping over the character masks and the ordered pairs without a transform. The two transform implementations agree on the complete grouped output at \(N=18,24,27\).
