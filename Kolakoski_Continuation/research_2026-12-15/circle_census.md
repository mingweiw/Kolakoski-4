# Exact extrema and means for a full window of addresses

17 December 2026 · Proposed proof and finite computation

An interval of \(D_h=2\cdot3^h\) sites could, by size alone, contain every one of the \(D_h\) marked addresses at height \(h\). At height four already this is impossible. The most it can contain in **any smooth hierarchy** is 142 of 162. At height eight even allowing **two** copies of each address leaves at least 218 sites uncredited in every interval of 13,122 sites.

Here the marked address \(z_h\) is the digit and first \(h\) trits, equivalently the oriented \(h\)-tile and the offset in it. If \(n_z(I)\) is the number of copies in an interval of length \(D_h\), let
\[
       c_R(I)=\frac1{D_h}\sum_z\min(R,n_z(I)),\qquad R=1,2,\ldots .
\]
At \(R=1\) this is the fraction of addresses seen. Its complement is the total variation distance from the uniform law. We determine the minimum, maximum and canonical mean by a sweep over a finite circle. The extrema are taken over the full smooth shift. Every reported extremum is also attained in the classical Kolakoski sequence, as verified below.

## 1. Sampling every relevant driver

Write \(b_d\) for the [minimum padded length](circular.md) at depth \(d\), \(q=3/2\). Choose a driver circle given by that construction, of length \(D_d\). Its cyclic windows have exactly the canonical law through length \(b_d+1\).

At each driver position start with every choice of the \(h\) lower run colors. Integrate the successive driver digits \(h\) times to obtain a list of oriented \(h\)-tiles. Across the end of the circle **continue** at the current colors. There is no assumption that the lower colors are restored by a whole circuit. Equivalently, start at position zero once per color list and transport it through the driver. At every position the starting lists are permuted. The final color can be fixed initially since flipping it throughout complements the site digits and permutes the address labels.

**Span check.** Require that the first \(D_h\) sites from each such cut fit within \(b_d\) successive tiles. This check is made by the sweep. It implies the same condition at every cut of every smooth hierarchy, since every smooth string of \(b_d\) driver digits occurs. For a site strictly inside a tile one more driver digit suffices by starting the bound at the next cut. Thus **all** windows in question are covered. Conversely every simulated case comes from a smooth hierarchy since the driver fragment is smooth, extends bilaterally and allows arbitrary run colors below its initial cut.

The canonical mean is obtained by giving equal weight to every physical site in this sweep. At an \(h\)-cut the canonical law has the canonical driver and \(h\) independent fair colors, independently of that driver. The intensity of cuts is \(q^{-h}\). This is also the [tile sampling formula](coincident_returns.md#2-one-top-row-and-one-infinite-path-of-colors). Summing a site statistic over one tile before normalizing therefore gives its mean under the stationary site law. The \(b_d+1\) driver digits covered by the circle suffice for that entire sum. Including every color would give \(D_d 2^h q^h=D_{h+d}\) sites. With the final flip omitted the denominator in sites is \(3^{h+d}\).

## 2. A sweep over cuts suffices

**Extrema.** As the window moves to the right, stop whenever its left or right boundary is a tile boundary. Between consecutive stops its total credit \(D_h c_R\) is affine in the distance moved. Indeed the middle tiles are complete. Each copy of a given oriented tile supplies one copy of every offset. For different end types the two partial tiles therefore contribute either their full occupied lengths or zero after caps on the complete copies. For equal end types one fragment is a suffix and one a prefix of the same tile. The sum of their lengths is fixed. The length of their overlap in offset coordinates is also fixed, being the positive part of this sum less the tile length. This proves the assertion in all cases. Each tile is strictly shorter than \(D_h\).

The extrema occur at the stops. Reversal of a smooth hierarchy exchanges the two kinds of stop and permutes the address labels, by reversing the oriented tile and its offset. Thus windows **starting** at a cut suffice for both extrema. The algorithm keeps a moving list of tile counts. When adding the last tile, charge its excess beyond the window only if the number of copies of its type in the list, including itself, is at most \(R\).

**Means.** For a site \(x\) let \(s_R(x)\) be the distance to the \(R\)-th strictly later occurrence of the same address, with infinity allowed. For the canonical mean \(a_h(R)=E_\rho c_R([0,D_h))\),
\[
              \boxed{\quad a_h(R)= E_\rho\min(1,s_R(0)/D_h).\quad}    \tag{1}
\]
In a window credit the last \(R\) copies of each address. A site loses its credit in exactly \((D_h-s_R(x))_+\) of the \(D_h\) windows containing it. Average over the possible positions of the site using stationarity. The truncated expression uses at most a single forward window, so the driver experiment is exact.

All offsets in tile \(i\) have the same \(s_R\). It is the distance between its start \(p_i\) and the start \(p_j\) of the \(R\)-th later tile of the same type. When \(j\) arrives the sweep adds
\[
                          L_i (D_h-(p_j-p_i))_+
\]
to the total loss if \(i\) belongs to the original driver circuit. It suffices to continue until the window starting at the final original cut is complete. No later arrival can give a positive contribution. This needs only the last \(R\) positions per type and avoids listing individual site addresses in the large runs.

## 3. Results

Each group of three columns gives the minimum, canonical mean and maximum. Values are rounded. The [integer table](data/circle_census.csv) supplies the exact extrema before division by \(D_h\), the site count and the losses. In particular
\[
                a_h(R)=1-\frac{\mathrm{loss}_R}{D_h\,\mathrm{sites}}.
\]

| \(h\) | \(d\) | Max tiles from a cut | Min 1 | Mean 1 | Max 1 | Min 2 | Mean 2 | Max 2 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 5 | 0.500000 | 0.827160 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 2 | 3 | 9 | 0.666667 | 0.839735 | 1.000000 | 1.000000 | 1.000000 | 1.000000 |
| 3 | 5 | 18 | 0.555556 | 0.764238 | 1.000000 | 0.851852 | 0.990262 | 1.000000 |
| 4 | 6 | 35 | 0.580247 | 0.746570 | 0.876543 | 0.814815 | 0.972978 | 1.000000 |
| 5 | 8 | 67 | 0.543210 | 0.708619 | 0.909465 | 0.829218 | 0.962542 | 1.000000 |
| 6 | 10 | 132 | 0.475309 | 0.665178 | 0.835391 | 0.746914 | 0.928698 | 1.000000 |
| 7 | 11 | 262 | 0.398034 | 0.645126 | 0.791724 | 0.657750 | 0.909395 | 1.000000 |
| 8 | 13 | 520 | 0.479043 | 0.635713 | 0.754306 | 0.730376 | 0.900162 | 0.983387 |
| 9 | 15 | 1,036 | 0.493370 | 0.632447 | 0.720520 | 0.750826 | 0.896817 | 0.966240 |
| 10 | 16 | 2,064 | 0.512456 | 0.631998 | 0.708234 | 0.786220 | 0.896345 | 0.956528 |
| 11 | 18 | 4,119 | 0.517243 | 0.632067 | 0.684607 | 0.794733 | 0.896348 | 0.942593 |

At height 11 all windows of length 354,294 have between **183,256 and 242,552** distinct addresses. If each address can receive credit twice, between **281,569 and 333,955** sites receive credit. The denominator of the sweep before multiplying by the window size is \(3^{29}=68,630,377,364,883\). The program uses 128-bit accumulators for the losses.

For comparison, the extrema at height 10 are 60,520 and 83,641 distinct addresses among 118,098. With a cap of two, between 92,851 and 112,964 sites receive credit. The unrounded means use a sweep representing \(3^{26}=2,541,865,828,329\) sites after taking out the complement symmetry.

The four witnesses per row give the actual smooth driver and starting colors at a maximizing or minimizing cut. In the phase integer, bit zero acts first and bit \(h-1\) last. A zero means color 1. [The verifier](verify_circle_census.py) integrates the given fragments, lists all their trits and checks the reported extrema. It also uses an alternative Euler circuit and scans individual sites with both choices of the final color. Through height five this gives 3,320,406 independent window comparisons. The [C++ program](circle_census.cpp) does the large enumerations. Checking a witness proves attainability. Exclusion of more extreme values at the larger heights uses the complete enumeration.

## 4. Places in the actual word

The [first complete prefixes](marked_first.md) show that every addressed window in the eleven rows occurs in \(W\), hence also in \(K\). There is a shorter way to check attainability alone. The [location table](data/circle_locations.csv) gives a position for each of the four extremal drivers, and for its reversal, digit complement after integration, and the combination of both symmetries. Indices in \(W\) start at zero. For \(K\) add one. These are examples at height eleven.

| Credit | Value | Start in \(W\) |
|---|---:|---:|
| Minimum with cap 1 | 183,256 | 66,124,065,980,017 |
| Maximum with cap 1 | 242,552 | 2,993,070,706,827 |
| Minimum with cap 2 | 281,569 | 54,488,208,672,179 |
| Maximum with cap 2 | 333,955 | 111,681,065,089,091 |

Identify the cut code of each driver, then impose the additional \(h\) run colors at the successive images of its reference cut. Search for these codes with the [first-hit procedure](appearance.md). Reversing the driver changes each entering color to the last color used at that step. It places any unused sites of the last tile before the window, recorded as an offset. To flip the physical digits, change only the final color.

The [independent location check](verify_circle_locations.py) with the query index reads the driver at the claimed position, tracks the nested cuts and their parities, and reads the physical digits at their image. It checks 8,505,164 physical digits in total including overlaps and unused parts of end tiles. In the extended check, all 176 cases also rebuild every trit and count credit directly. The table gives witnesses, with no claim of earliest attainment.

## 5. What an asymptotic estimate would give

If the canonical horizontal law is nonergodic, the [summable band theorem](summable_bands.md) implies
\[
           \sum_{i\ge0}\ \max_{2^i\le h<2^{i+1}}a_h(R_h)<\infty
                                                                    \tag{2}
\]
for **any** choice of positive integer caps with \(\limsup h^{-1}\log R_h<r_0\), where \(r_0>\log(3/2)\) is the entropy bound there. To see this, distribute each address's credit equally among its copies in a window. A uniformly chosen site has weight at most \(R_he^{-\theta h}\) unless its number of matches is at most \(e^{\theta h}\), choosing \(\theta\) strictly between the upper rate and \(r_0\). The first bound decays exponentially. After shifting the mark to zero, the second event for each possible site position is contained in the event of that theorem with \(C=\log6\). This gives (2), including the maximum over the band.

For instance \(R_h=\lfloor(3/2)^h\rfloor\) is allowed. A lower bound \(a_h(R_h)\ge c/\log(h+1)\) at even one height per large dyadic band would prove canonical ergodicity. The two small caps here are starting points for the test. Neither the asymptotic lower bound nor the transfer to the prescribed word follows from these finite data.
