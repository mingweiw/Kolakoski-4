# Measuring the pair sum with and without lookahead

17 December 2026 · Exact computation and algorithm

Take the first \(t=2\cdot3^N\) starts of \(W=221121\ldots\). [The pair criterion](stopped_discrepancy.md) uses the sum \(E_N\) of squared discrepancies for all stopping depths \(b=0,\ldots,N\) in every aligned block of width \(D_k=2\cdot3^k,\ 0\le k\le N\). The blocks start at multiples of their width. It suffices for ordinary half-density to show \(E_N=o(t^2)\). The stronger target \(E_N=t^{1+o(1)}\) would give a square-root exponent for all individual word counts, uniformly over lengths.

## 1. What is measured

For a site \(i\), let \(C_b(i)\) be the shortest ordinary word starting there whose trimmed derivative after \(b\) steps is a single digit, with all earlier lengths at least two. For \(b=0\) use just the digit. For each \(N,b,k\) the [raw count](data/stopped_pairs.csv) is
\[
 Q_{b,k}=\#\{(i,j)\in[0,t)^2:
     \lfloor i/D_k\rfloor=\lfloor j/D_k\rfloor,\ C_b(i)=C_b(j)\}.
\]
Every ordered pair is counted, including the diagonal. Its contribution to the sum of squared errors is \(E_{b,k}=Q_{b,k}-tD_k/D_b\) after summation and centering within that cell. The [energy table](data/stopped_energy.csv) gives \(E_N=\sum_{b,k}E_{b,k}\), the integer lower bound \(L_N\) from the criterion, and three sums according as \(b<k,\ b=k,\ b>k\).

For comparison, take independent samples at the \(t\) sites, each sample consisting of a fair digit and an infinite stream of fair ternary decisions. At depth \(b\) the labels are uniform among \(D_b\) possibilities. Diagonal pairs contribute \(t\) in expectation and the other \(t(D_k-1)\) pairs within blocks contribute \(1/D_b\) each. The reference value for the centered sum is therefore
\[
 I_N=(N+1)\left(t(N+1)-\frac{3^{N+1}-1}{2}\right).
\]
This model makes no prediction about dependence in the actual word.

| \(N\) | Starts | \(E_N\) | \(E_N/(tN^2)\) | \(E_N/I_N\) |
|---:|---:|---:|---:|---:|
| 5 | 486 | 8,328 | 0.685432 | 0.543887 |
| 10 | 118,098 | 8,729,352 | 0.739162 | 0.655576 |
| 12 | 1,062,882 | 119,781,030 | 0.782601 | 0.707658 |
| 14 | 9,565,938 | 1,523,826,688 | 0.812741 | 0.745250 |
| 16 | 86,093,442 | 19,044,359,324 | 0.864085 | 0.800745 |
| 18 | 774,840,978 | 217,610,638,942 | 0.866807 | 0.809937 |
| 19 | 2,324,522,934 | 725,938,909,900 | 0.865086 | 0.811158 |
| 20 | 6,973,568,802 | 2,430,107,878,184 | 0.871185 | 0.819457 |
| 21 | 20,920,706,406 | 8,052,602,869,196 | 0.872813 | 0.823338 |

At \(N=21\) even the uncentered sum, 492,385,459,113,027,426,028, exceeds the unsigned 64-bit range. All subtractions use exact integers. The lower bound is 4,618,245,939,124. In the single cell \(b=k=N\) the error is 20,940,249,802, about \(1.001t\). The finite ratios do not imply either target above.

## 2. A program using only the observed digits

Run [the standalone calculator](pair_score.py) with the integer \(N\). For a different finite smooth row supply a file of 1s and 2s. White space is ignored. The first command returns 2,233,578 and the second 2,322,486.

~~~sh
python3 pair_score.py 9 --test
python3 pair_score.py 9 --full
python3 pair_score.py 9 --input sample.txt
~~~

Here is the proof of the algorithm. Each ordinary suffix is labeled by its first digit, followed by at most \(N\) **completed** ternary decisions. The first decision is 0 for equal adjacent digits. If the next digit differs, it is 1 when the following digit equals the starting one and 2 otherwise. Until the necessary second or third digit is present, stop at the initial bit.

For a completed decision, the run containing the second site is retained in the derivative of the entire finite input. Its index there is the number of changes through that site minus one if the initial run of the entire input was a singleton. The retained length is 1 for decision 1 and 2 for either other decision. This is exactly the first digit of the derivative of the suffix. All subsequent decisions are those of the corresponding suffix in the derivative. At the right end both derivatives drop the same exposed singleton. Thus one recursive call on the whole derivative supplies the shorter labels for **all** starts. Across the successive rows the total number of sites is linear in the input length. Indeed three consecutive run lengths in a smooth derivative sum to at least four.

Represent each digit or decision in two bits and pad missing decisions by 3. Sort the starting positions once by these codes. For positions \(i,j\), the number \(B(i,j)\) of common completed symbols is the length of the common label prefix. Clip the comparison of the padded codes to both observed lengths. In sorted order, the common length of the two labels at the ends of any interval is the minimum of the common lengths of its adjacent pairs. For each prefix length, all labels carrying it form an interval, which proves the assertion including for equal codes and incomplete labels.

Use a stack to sum the minima of all nonempty intervals of the adjacent lengths in linear time. At the new right end, replace every previous minimum above the incoming value by that value and merge equal minima, carrying their multiplicities. The stack is increasing, so each entry is inserted once and removed at most once. The running total counts pairs with the later endpoint fixed. Double the sum and restore the diagonal. This computes the sum of \(B\) within a block.

Partition the sorted order stably by which third of the physical block contains a site. Recurse down to width two. Each pair is counted once per common block, giving exactly the positional weight \(A\) of the criterion. Subtract the same baseline \((3^{N+1}-1)^2/2\). The cost is \(O(t\log t)\) operations and \(O(t)\) storage in words of \(O(\log t)\) bits. A comparison sort suffices. The default score is \(\widetilde E_N\). To obtain \(E_N\) allow \(3\cdot2^N\) additional digits, enough since the maximum stopped length starts at one and grows by at most a factor of two plus two each step.

## 3. Large counts and independent checks

[The large calculation](stopped_pairs.cpp) uses the [shifted run cuts](shifted_clocks.md). At fixed \(b\) equality of labels means equality of tile type and offset. At widths \(D_k\ge D_b\), aggregate counts of tile starts by type. A type of length \(l\) with \(c\) starts contributes \(lc^2\) before adjusting the edges. If a tail of size \(r\) enters, add \(r(2c+1)\) for its type. If a tail of size \(s\) leaves, subtract \(s(2c-1)\) for that type. For the same type subtract also \(2\min(r,s)\) for their common offsets. Join groups of three blocks by adding the start counts before these corrections.

At smaller widths work inside a width-\(D_b\) block. Enumerate pairs of equal tiles that meet it, including the preceding partial tile. For gap \(g<D_k\) the shared offsets contribute just when the earlier site has residue below \(D_k-g\) modulo \(D_k\). The interval of shared offsets has length at most \(g\), so at most one wrap is needed. This method also recomputes the width-\(D_b\) count independently.

[The second calculation](visible_pairs.cpp) tabulates decisions at each position directly, with completion endpoints. For \(W\) the run row is \(W\) itself and the initial double stays. If the label in the derivative ends at the exclusive index \(x\), the corresponding last run begins at \(S(x-1)\) and is known after reading through the next site. The new exclusive end is \(S(x-1)+2\), where \(S(y)\) sums the first \(y\) digits of \(W\). Endpoints are nondecreasing in the start, by this recursion. Counting the completed part of each class separately gives the [prefix-only results](data/stopped_endpoints.csv). For example at \(N=15\) the change is 55,005,910, from 5,468,704,330 to 5,413,698,420.

The [verifier](verify_stopped_pairs.py) compares the 1,496 overlapping counts through \(N=15\), checks every unfinished suffix with a separate digit predictor, and recomputes the boundary terms. It checks the 3,795 cells through \(N=21\) against the partition identities and the available [single-depth counts](stopping_counts.md). The standalone program also has a direct comparison of 60 full and clipped samples with the quadratic definition.
