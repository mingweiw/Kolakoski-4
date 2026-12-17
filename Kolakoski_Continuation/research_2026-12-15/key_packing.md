# How often can one infinite key occur?

17 December 2026 · Proposed proof using finite enumerations

A key records a digit and the list of colors used on its successive integrations. The key at the next site is obtained by advancing the colors through the current digit, then inserting the next digit. For example, in \(W=221121\ldots\) the lists are the parities of \(i,S(i),S^2(i),\ldots\), with \(S\) the prefix sum. We distinguish two ways to sample a key.

* **A letter in a row.** In any horizontally stationary law on smooth rows of keys, each individual key has probability at most \(1/146\). This bound holds even for a digit and just 24 colors. For any interval of \(n\) sites the number of occurrences is at most \(2\lceil n/292\rceil\).
* **A state on a stationary path.** In the [path chain of a live key](key_renewal.md#4-weights-on-individual-paths), mixing the phases, the probability of that state is **less than \(1/65\)**. The mean return time \(M\) exceeds 65. In particular this applies to the initial key \(2^\infty\) if it satisfies the [two renewal tests](key_initial.md).

The second sampling gives more weight to some letters according to the long-term sizes of their descendant tiles. A bound for the first does not transfer with a known constant by mere passage to the limit in the finite growth bounds. We use a finite window in the return process instead. The results leave the existence of a live key open.

## 1. The shortest span of three equal keys

For a given distance \(d\), the [return enumeration](returns.md) counts the cases where the key at \(d\) agrees with the key at zero, first without and then with a restriction forbidding any earlier positive hit. The difference counts those with at least one interior hit. Every eligible finite smooth word has strictly positive cylinder weight, and every starting phase is included. Thus a zero difference excludes a triple in **any** such row at that span. This is an existence test, independent of whether a particular row is typical for the counting measure.

At height \(h\) the following table shows the first \(d\) for which the difference is positive, taken from [the full integer sums](data/returns.csv). Odd spans are impossible by the first bit.

| \(h\) | 1 | 2 | 3 | 4 | 5 | 6 | 7–11 | 12–14 | 15 | 16 | 17–19 | 20–23 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First span | 6 | 8 | 14 | 16 | 28 | 34 | 36 | 52 | 60 | 80 | 118 | 160 | 292 |

At 24 and span 292 the difference of the two cut numerators is \(51\,018\,336\). No interval of **292 sites** can contain three copies, since its span is only 291. Splitting into intervals proves the first bound. Taking expectations on a block of 292 sites proves the stationary version, including each separate horizontal phase of a cycle. By contrast a pair is possible at distance only 16.

## 2. Return counts in one expansion

Assume the [cycle tests](key_cycles.md) at \(k\) with growth \(R>1\). Write \(a_j\) for the number of length-\(j\) paths from \(k\) back to itself. They correspond to distinct positions of \(k\) in its \(j\)-fold expansion of length \(L_j(k)\). This sequence of descendants is a valid smooth row segment with the indicated keys. At any finite depth one can integrate a smooth row containing the given seed, with the entering colors fixed at the marked seed. The expansion gives exactly the same list of colors at all intervening cuts up to that depth.

Consequently, for every \(j\),
\[
                    a_j\le 2+L_j(k)/146 .                          \tag{1}
\]
For \(0\le j\le17\) we also have \(a_j\le1\), using the [periodic path enumeration](periodic_paths.md). Indeed every path of length \(j>0\) returning to \(k\) can be repeated forever, giving a periodic trit sequence starting at the marked time. Its primitive period is at most \(j\). Distinct paths of the same length give distinct infinite sequences because the trits and initial key specify the successive children. The tested prefixes of all these periodic sequences decode to distinct keys. The zero-step path is unique by definition.

## 3. A finite bound on the stationary probability

Start the stationary path chain at time zero with its stationary distribution. The expected number of visits to \(k\) at times \(0,\ldots,N-1\) is \(N/M\). At the first visit in the interval restart the chain. A visit exactly \(j\) steps later has conditional probability \(a_j R^{-j}\), since every returning path has probability \(R^{-j}\). There may be no visit, and after restarting there are at most \(N\) times including the restart. Therefore
\[
                     \frac{N}{M}\le\sum_{j=0}^{N-1} a_j R^{-j}.     \tag{2}
\]
This works with any period. The individual transition probabilities are those of the path law.

By the [height-33 growth bounds](growth.md), put
\[
       l=1.499984389662743,\quad u=1.500015600271525,\qquad
       B=2.058023 .
\]
Then \(R\ge l\), \(L_j(k)\le B u^j\). The upper bound for seed 1 follows by comparison with the longer seed-2 word with the same colors. For the growth rate, if the seed is 1, there is only one child until reaching seed 2. This happens in finite time by exponential growth. Apply the lower bound there and take roots, using the positive residue limits of the cycle tests.

Use \(a_j\le1\) through 17 and (1) thereafter. For \(N=4200\), the [integer comparison](verify_packing.py) gives
\[
 \frac{4200}{M}
   \le \frac{1+l^{-18}}{1-l^{-1}}
          +\frac B{146}\frac{(u/l)^{4200}-(u/l)^{18}}{u/l-1}
   <64.615<\frac{4200}{65}.
\]
This proves the result. Sending \(N\) to infinity in the right side after division by \(N\) would lose the estimate because \(u/l>1\). All constants in the displayed comparison are rational.

The checks behind this argument are separated. The return tables give the universal three-occurrence exclusion. The primitive cycles use a different decoder starting at the chosen trit. The growth inequality uses a finite stack search. The last arithmetic comparison does not repeat those searches.
