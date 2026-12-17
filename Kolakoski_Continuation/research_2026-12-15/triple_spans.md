# The possible spans of three copies

17 December 2026 · Finite proof and reproducible examples

This completes the [three-copy calculation](triple_returns.md). Throughout, \(n\) is the common block length and \(p\) the distance between the first and third starts. Every upper bound on \(n\) for the full smooth language holds for \(K\) and \(W\). A lower bound in a particular word requires an occurrence there.

## 1. A finite classification

Choose \(k\) in the table. Within \(74\,438\le n\le10^e\), count distinct spans for which **some** such \(n\) satisfies \(p\le kn\). The last column gives the span at the largest admissible length. All counts in this table are for smooth words.

| \(k\) | \(e\) | Spans | Largest \(n\) | Attaining \(p\) |
|---:|---:|---:|---:|---:|
| 46 | 10,067 | 0 | none | none |
| 47 | 9,885 | 4 | 105,228 | 4,919,783 |
| 50 | 9,361 | 12 | 105,228 | 4,919,783 |
| 55 | 8,555 | 16 | 105,546 | 5,351,037 |
| 58 | 8,105 | 32 | 338,618 | 19,595,661 |
| 60 | 7,818 | 48 | 371,402 | 22,204,879 |
| 100 | 3,495 | 320 | 371,402 | 22,204,879 |
| 130 | 1,275 | 1,171 | 371,402 | 22,204,879 |
| 140 | 647 | 1,521 | 456,337 | 63,481,676 |
| 150 | 64 | 2,231 | 1,070,159 | 156,114,429 |

For each \(k\), \(e=\lfloor19487\log_{10}(151.14/k)\rfloor\) is verified by integer powers. See the [longer table](data/triple_limits.csv). In every nonempty row the stated maximum also holds with the lower threshold \(74\,438\) replaced by one.

The [two-gap table](data/triple_gaps.csv) gives the full answer in those ranges. For a row \((p,a,b,m)\), keep precisely the lengths
\[
          \max(74\,438,\lceil p/k\rceil)\le n\le\min(m,10^e).
\]
Then \(a\) and \(b\) are the successive gaps and \(a+b=p\). No other pairs occur. For \(k=100\) this gives 640 ordered gap pairs. The reversal check interchanges \(a,b\) and preserves the maximum length.

A size-independent conclusion is
\[
                \boxed{n>1\,070\,159\ \Longrightarrow\
                        p>151.14\, n^{19486/19487}.}               \tag{1}
\]
Indeed this holds for \(d>1024\) by the preceding paper. At \(d\le1024\) the largest capacity with \(p\le151.14n\) is 1,070,159 by the finite test, so even \(p>151.14n\) holds on the remaining branches.

## 2. Accounting for all initial states

For \(n\ge74\,438\) the descent has \(j\ge24\). Use the table of [exact cut returns](returns.md) for \(d\le1024\) at height 24. Subtract the first-return numerator from the return numerator at each lag. This counts the event that the seed and the 24 colors return at \(d\) and have already returned at least once in the interior. It counts each such endpoint event once, independently of the number of interior returns.

For a smooth word \(v\) of length \(d+1\), let \(H\) be its derivative height and \(e\) its final length after descending to a singleton or the empty word. Use its positive integer weight \(2\cdot3^{24-H}/2^e\) for each individual entering list. The last two bits of the list can be set to zero with multiplicity four. Changing the last color leaves all lengths unchanged and complements the output. Changing the penultimate one complements the penultimate row, leaving its length unchanged. Consequently the parity tests before every integration are unchanged at every cut. This reasoning applies to interior returns as well.

There are 242 nonzero differences among 512 even lags. The [candidate file](data/triple_cases.csv.gz) gives 5,880 distinct pairs of driver and reduced list on 2,348 different drivers. The minimum lag is 292. For each candidate the [one-letter decoder](triple_lift.cpp) verifies the endpoint and **every** earlier return, finding exactly one interior return. The [Python check](verify_triples.py) verifies smoothness, distinctness, mass, equality of the three digits and the phase range. At every even lag, including zero-count lags, the weights times four sum to the exact difference above. Since each omitted case would carry positive weight, this proves completeness given the return table. The file order defines the one-based identifiers in the later files. The pair option of the preceding paper is available on 1,640 of these cases.

## 3. Lifting and stopping

At a node with \(j\) colors and two suppressed high bits, let \(a,b\) be the two gap lengths after \(j-2\) integrations, and \(a_1,b_1\) their lengths one step later. All four are even. With the penultimate entering color fixed to 1, let \(a_2,b_2\) be the final lengths. With that color switched to 2 the final lengths are \(3a_1-a_2,3b_1-b_2\). In either choice the two parities are the same. A new level is possible precisely if **both** are even. In that event try both penultimate colors as the next retained bit. A new return at a formerly nonmatching interior cut is impossible, since agreement at any height implies agreement at every smaller height.

Two implementations find the same [surviving states](data/triple_lift.csv.gz). One updates all colors after each digit. The other [integrates the actual two intervals](triple_images.cpp) in packed bytes, recording [the six lengths](data/triple_images.csv.gz) at each node. The Python check enforces both child tests, checking their inherited lengths and that every required node appears exactly once. All eight height-33 states fail to lift. Six have one odd gap and two have two odd gaps.

| Height \(j\) | Surviving states | Least span | Greatest capacity |
|---:|---:|---:|---:|
| 24 | 5,880 | 4,919,627 | 110,475 |
| 25 | 2,864 | 8,708,963 | 165,535 |
| 26 | 1,364 | 13,063,517 | 247,596 |
| 27 | 576 | 19,595,385 | 371,402 |
| 28 | 312 | 39,292,067 | 532,582 |
| 29 | 160 | 94,537,078 | 759,248 |
| 30 | 124 | 141,807,049 | 1,138,975 |
| 31 | 64 | 225,892,773 | 1,708,531 |
| 32 | 12 | 377,002,620 | 2,437,781 |
| 33 | 8 | 624,775,755 | 3,656,792 |

The greatest capacity is the longest possible common block among the parameters at this height. It need not occur at the least span. For each of the 11,364 states restore the penultimate bit in both ways. [The guard computation](triple_windows.cpp) keeps the left margin reversed, so its entering color is opposite to that of the tracked cut. It grows a right side from each seed, retaining one outer guard at each step. The [22,728 rows](data/triple_windows.csv.gz) give both lengths and the common left margin. With the appropriate seed choice these are attainable upper bounds by the containment argument. Joining them to the recorded gaps proves the table.

## 4. Minimum span as a function of length

Sort the cases by increasing span, retaining only increases of the greatest capacity \(m\) available so far. For \(74\,438\le n\le3\,656\,792\) the first row reaching \(n\) gives the least span restricted to \(d\le1024\). To test if it is the unrestricted answer, lower bound \(j\) by the first height for which the guarded word maximum reaches \(n\), using \(Yu^j\) after height 30. For larger \(d\) the span is at least \(X\ell^j\), with constants from [the previous paper](triple_returns.md). A candidate at most that lower bound is exact.

The [76 rows](data/triple_records.csv) record an attainable span on every indicated interval. The column **exact_from** gives the lower end of the subinterval certified by this test. The test proves equality for 2,674,033 individual lengths. In particular the first transitions are

| Inclusive length range | Minimum span in the smooth language |
|---:|---:|
| 74,438–105,213 | 4,919,627 |
| 105,214–105,228 | 4,919,783 |
| 105,229–105,542 | 5,350,950 |
| 105,543–105,546 | 5,351,037 |
| 105,547–110,017 | 6,579,020 |
| 110,018–110,046 | 6,579,382 |

The last interval through 371,402 is 338,619–371,402, with minimum span 22,204,879. For all \(n\ge74\,438\) through \(10^7\) the least attainable ratio \(p/n\) is \(4\,919\,783/105\,228\), by the same list and the long-driver exclusion at \(k=151\). The \(W\) witness gives equality in both classical words.

## 5. Reading a witness

The [standalone builder](triple_example.py) contains four short drivers. It uses the ordinary runs of the whole lifted word at each step, verifies every trimmed derivative, and compares the three complete strings. Its default output has length 22,576,281 and three equal length-371,402 blocks at \(0,8\,318\,922,22\,204\,879\). It proves existence in the smooth language.

The 50 case gives exactly the reversal of the stated \(W\) segment. To compare every digit using the [word index](word_index.md), run in the research directory with the binaries built.

~~~sh
python3 -B triple_example.py 50 --save /tmp/three50.txt
build/word_index digits 3234507896193233 5025011 | tr -d '\n' | rev | tr -d '\n' | cmp - /tmp/three50.txt
~~~

The SHA-256 of the 5,025,011 digits in their order in \(W\), without whitespace, is

~~~text
8d868d1c750eeead8edcb7f964fc6f470811e8d427f44e76de66d90799333a95
~~~

The underlying 105,228-digit match is at offsets \(0,4\,171\,563,4\,919\,783\) in this segment. No first-occurrence assertion is needed for sharpness.

The 55 case also occurs in both classical sequences. Reverse the full output and exchange 1 and 2. The resulting 5,456,583 digits occur at \(W\) position \(15\,708\,656\,117\,288\,421\), with the three copies at offsets \(0,4\,544\,566,5\,351\,037\). The SHA-256 of this segment is

~~~text
2e216799db3fbddd780f2b0422a7d5f8b80c4f41384b60b266d56aff3462cab3
~~~

## 6. Finding the examples in the prescribed word

Descend the short driver itself to a singleton, tracking its offset in each ancestor. During the ascent the entering color at the tracked cut is the color at the beginning of the retained runs, flipped if the intervening number of letters is odd. To combine this with the original \(j\) integrations, keep the driver prefix before this cut and integrate the prefix using the given colors. Its final length plus the guard margin is the offset of the ancestor image from the left end of the desired factor. [The key builder](triple_keys.py) applies this construction to twenty choices of driver and list, including the two orders of gaps.

The [scanner](span_scan.cpp) looks for these seeds and the first 31 entering colors at ordinary cuts. If the total required height is \(H>31\) and the initial cut is \(t\), first ask for its image \(u=S^{H-31}(t)\) with the corresponding colors, then ask for \(S^{31}(u)\). Concatenating the two lists gives all \(H\) colors. The final color may be flipped since complementation preserves equality. Subtract the offset to get a candidate position. [The checker](verify_triple_hits.py) compares the three complete strings at the [recorded positions](data/triple_hits.csv) by direct digit queries. All are examples. The search makes no assertion about later occurrences or about the absence of other patterns in the prescribed sequence.
