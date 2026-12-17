# Extending the directory by lifting its own cuts

17 December 2026 · Algorithm and finite calculations

For the largest available range see [the four-pass file below](long_index.md#3-reading-all-four-passes).

The [second index](data/word_index_long.bin) has **16,505,152 bytes**. It gives digit access in \(W\) to 70,845,651,614,717,477 sites starting at zero. It supports prefix sums through length 47,230,494,661,677,654. For \(K=1W\) add one to each limit. The smaller [regular index](word_index.md) remains usable with the same reader.

As an example, for the first \(2^{55}=36\,028\,797\,018\,963\,968\) digits of \(W\),
\[
 \begin{aligned}
 S(2^{55})&=54\,043\,195\,539\,547\,984,\\
 \#_1&=18\,014\,398\,498\,379\,952,\\
 \#_2&=18\,014\,398\,520\,584\,016,\\
 \#_2-\#_1&=22\,204\,064.
 \end{aligned}
\]
The [offline explorer](reading/explorer.html) computes this example locally. It also reads the 3,332,584-site and 6,524,980-site spans of two [closest pairs](spacing_positions.md), verifying both copies against the beginning of \(W\). The indices here are for a single deterministic row. The measurements alone imply no limiting proportion.

~~~sh
g++ -std=c++17 -O3 word_index.cpp -o word_index
./word_index --data data/word_index_long.bin bounds
./word_index --data data/word_index_long.bin sum 36028797018963968
./word_index --k --data data/word_index_long.bin digits 47514301592537278 50
~~~

## 1. From one interval of driver cuts to the next

A height-\(H\) cut contains the driver index \(t\), the image \(x=S^H(t)\), and a phase \(f\) whose bit \(i+1\) is \(1-(S^i(t)\bmod 2)\) for \(0\le i<H\). Bit zero is clear. At the new ordinal \(u=S(t)\) the phase is
\[
           f'=\big((f\mathbin{\mathrm{div}}2)\text{ with bit 0 cleared}\big)
                +2^H\big(1-(x\bmod 2)\big).
\]
This is the [one-step overlap](lag_cuts.md) of the color lists. Ranking the driver itself gives \(u\). The image \(S^H(u)\) is still needed.

Suppose the old cuts cover \([a,S(a)]\), including both endpoints. The new range is \([S(a),S^2(a)]\). Its first image is the final old image. For successive old ordinals \(t,t'\), the new increment is the length of the \(H\)-fold expansion of \(W[S(t):S(t')]\) with the entering colors at \(S(t)\). Equivalently integrate \(W[t:t']\) through \(H+1\) levels, using the old phase and the new last bit. The raw driver for that segment is already in the range being processed. No digit past \(t'-1\) is needed to get the increment. All increments can therefore be computed separately and then added in order. Check the outgoing colors at every join.

For \(H=31\), the [two initial passes](extend_cuts.cpp) use \(a=72\,981\,124\,181\), \(S(a)=109\,471\,694\,522\). Each has 1,113,606 cuts. The right endpoints are as follows.

| Pass | Driver index | Image |
|---:|---:|---:|
| 0 | 109,471,694,522 | 31,486,956,258,383,877 |
| 1 | 164,207,532,949 | 47,230,434,397,822,359 |
| 2 | 246,311,269,787 | 70,845,651,614,717,477 |

The [batched implementation](lift_lanes.cpp) expands short packets first, then traverses a dictionary for the remaining levels. At dictionary height 29 this takes three initial integrations. It interleaves 32 independent intervals. Different lengths, including a final incomplete group, use a final direct loop. A cut records the phase again before its own seed is read. The small tests compare every position and phase with direct integration, including irregular groups of marks.

## 2. The file and the checks

The [packer](long_index.py) combines the original entries with the new ones, skipping the initial overlap and duplicate seams. It retains the last cut before any next step exceeding \(2^{18}\) driver letters, then includes the final cut. Thus the greatest jump is bounded although the steps can differ. The reader locates a preceding ordinal by binary search. All the remaining [query rules](word_index.md) are unchanged.

The little-endian format starts with KOLWIDX2, the height and maximum step in four bytes each, and the final driver index in eight bytes. Each record gives the increment in the driver index in four bytes, the absolute image in eight and the phase in four. The first increment is zero and the rest are positive. The main list ends at the final ordinal, followed by KOLWDRV1 and the small driver directory as in the regular format. The supplied copy has 1,011,497 main records and 13,382 driver records. Its SHA-256 digest is

~~~text
57ea7b2ac4f8c72c25b2212ad1959d13adaeda435b4842713e730036a67ad196
~~~

The [replay](verify_long.py) tests structure, overlaps, the [recorded lifts](data/lag_lifts.csv), and sampled images. For 513-letter blocks beginning at \(u\), it reads the digits directly, expands them in the starting color determined by \(u\), checks the length against the prefix sum difference and compares the actual output at \(S(u)\) whenever the expanded block fits inside the index. A sum can be returned slightly beyond the digit limit because only the initial cut of its interval needs a stored image at the next height. The final two sum checks use this property. These sample checks supplement the phase tests at every segment. Reproduction commands are in the [guide](REPRODUCE.md).

## 3. Reading all four passes

The [four-pass directory](data/word_index_four.bin) extends the two-pass file using the two further intervals in the [large prefix calculation](high_samples.md). The regular and two-pass files remain available for their earlier replays. The new limits, inclusive in **length**, are

| Word | Digits accessible | Longest prefix with a sum |
|---|---:|---:|
| \(W\) | 159,402,716,181,288,305 | 106,268,517,595,804,416 |
| \(K\) | 159,402,716,181,288,306 | 106,268,517,595,804,417 |

The last supported sum in \(W\) is \(159\,402\,776\,417\,966\,067\). At the preceding pass boundary \(x=106\,268\,477\,438\,019\,581\) it equals the number of accessible digits exactly. The directory has the same KOLWIDX2 format, with 2,681,902 variable steps including the initial zero and 30,109 driver cuts. It occupies 43,633,080 bytes. Its SHA-256 is

~~~text
56954bee0d157318490a914efdf20bf7486b735ebbe18a0d976edec6bc6b2573
~~~

The audit replayed 210 queries in this directory. It compared 39 queries with the original index, checked the stored lifts and run equations, and sampled the raw positions and endpoints on all four passes. Separate [sample checks](verify_high_samples.py) cover both choices of the first digit convention. These are checks at selected sites. Rebuilding the file from the raw cuts tests every stored value.

~~~sh
./word_index --data data/word_index_four.bin bounds
./word_index --k --data data/word_index_four.bin sum 100000000000000000
./word_index --data data/word_index_four.bin digits 159402716181288241 64
~~~

In the [offline explorer](reading/explorer.html) select **10¹⁷ digits of K** to compute the two counts. Its [builder](reading/build_explorer.py) reduces each 16-byte main record to nine bytes for the HTML file. With \(t\) the driver increment and \(x\) the image increment, store the signed residual \(x-287627t\). The multiplier is the nearest integer to \((3/2)^{31}\). The packing uses no floating-point arithmetic. In this file the residuals lie between \(-46\,707\,038\) and \(42\,492\,277\), so 27 signed bits suffice. The 1,032 distinct driver increments fit in a table indexed by 13 bits. The last 32 bits are the unchanged phase.

The [worker](reading/explorer_worker.js) adds back the product and accumulates absolute positions as big integers. The [JavaScript check](reading/verify_explorer.cjs) compares the entire restored file byte for byte and tests the limits against the C++ reader. It also runs the actual worker script to recheck both sums, a 33-letter window and a nested path at each of the four large samples. The explorer accepts blocks up to eight million digits. Its two count conventions differ only by the initial 1 of \(K\).
