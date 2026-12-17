# The first prefix containing every smooth word of a given length

15 December 2026

Write \(W=221121\ldots\), \(K=1W\). For \(X=W,K\) define \(T_X(n)\) as the least prefix length of \(X\) containing **every smooth word of length \(n\)**. Count windows wholly inside the prefix and allow overlapping copies. Use infinity if a required word never occurs. Every length reported in [the interval table](data/appearance.csv) has a finite answer. We make no assumption about larger lengths.

A row with word \(X\), endpoints \(a,b\) and last start \(u\) means
\[
                 \boxed{T_X(n)=n+u\qquad(a\le n\le b).}           \tag{1}
\]
Positions begin at zero. For example \(T_W(1000)=104770374\) and \(T_K(1000)=104770375\). The two conventions need separate computations. At length 341 the last first starts are 8,440,208 in \(W\) and 7,571,191 in \(K\).

## 1. Why records suffice

Let \(f_X(v)\) be the first starting position of the finite word \(v\). Then
\[
                 T_X(n)-n=\max_{|v|=n} f_X(v) .
\]
The maximum is over smooth words. It is nondecreasing with \(n\). A smooth word has a smooth extension to the right of every longer length by [extendability](complexity.md). No extension can start earlier. Equivalently the maximum in the display can be taken over **all lengths through \(n\)**. If the shorter word is already present, one can use its actual continuation at its first occurrence. This explains why a record witnessed at one length remains a lower bound at every later length.

For the [cut code](coverage.md) \((h,\phi,s)\), let \(m\) be its shortest length, \(g\) its shortest left margin, and \(A,B\) the numbers of additional sites available at the left and right. All its words are indexed without repetition by \(0\le x\le A,\ 0\le y\le B\), with length \(m+x+y\). If a compatible driver cut is at \(p\), write \(z=S^h(p)\). For a fixed \((x,y)\) the start it gives is
\[
                 z+\sigma-g-x,\qquad
             \sigma=0\text{ in }W,\quad \sigma=1\text{ in }K .     \tag{2}
\]
This copy is possible precisely when the start is nonnegative. There is no upper bound on the right end in this first-occurrence problem. In particular **\(y\) has no effect on the first start**.

For a given code order all compatible cuts \(p=0,1,2\) and the first compatible cut \(p\ge3\) by increasing index. In the empty-terminal case either digit at the cut qualifies. This list suffices. The last cut already provides all possible left margins. Starting with \(r=0\), the next cut provides previously unseen left offsets from \(r\) through
\[
                      t=\min(A,z+\sigma-g).
\]
When \(t\ge r\), only the leftmost new value \(x=r\) with \(y=0\) can set a record. It has the largest first start among those offsets and the shortest length. Enter the candidate \((m+r,z+\sigma-g-r)\), and set \(r=t+1\). Stop when \(r>A\). For height zero the last new single digit begins at 2 in \(W\) and 1 in \(K\).

Thus only a few candidates per code are needed. Sort candidates on length and take successive strict maxima of the start coordinate. By (2) every candidate is attained, and every first start is bounded by a candidate at the same or a smaller length. This proves (1) provided all potentially relevant codes are included.

## 2. Omitting most of the codes before searching

Write \(D_N=2\cdot3^N\). At each \(h\ge13\) used in the computation set \(N=h+2\). The [finite prefix search](coverage.md) supplies the first gap \(m_N\), the shortest length with a missing word at \(D_N\). Here we use the following checked properties, specific to these scans.

* Both conventions have the same \(m_N\). A code attaining this minimum is missing in the interior, and its shortest word is missing in the full prefix.
* All eleven reserved keys also appear in the interior. At the next lower height every key is present.
* The list of interior omissions contains all missing single-seed codes and all phases for which both seeds are missing. In these computations only level \(h\) has any omissions.

Keep just two disjoint sets of codes at this height.

* **Omitted codes** are all interior omissions, irrespective of their shortest length.
* **Short codes** are all codes with \(m<m_N\).

A discarded code has every word present by \(D_N\), and every word in it has length at least \(m_N\). Its first start at length \(n\) is at most \(D_N-n\). But a missing word of length \(m_N\) has first start strictly greater than \(D_N-m_N\). This start remains a lower bound through all subsequent lengths by Section 1. Hence a discarded code cannot improve the record. This argument applies separately at each height, even when a shorter word later extends to a different code.

For \(h\le12\) keep every code. For heights above the largest one, \(H\), [the counting bound](coverage.md) gives length at least \(b_H+2\), where \(b_H\) is the minimum of row \(H-1\) in the [padded tree](data/strong_levels.csv). This is the reason for the exact cutoff \(b_H+1\).

## 3. A check that no short code was lost

The shortest-word histogram is available independently of the phase sweep. For \(h\ge2\) and fixed terminal \(s\), count the phases with shortest length \(m\). Let \(B_j(l)\) be the count at length \(l\) in [strong row \(j\)](data/strong_hist.csv.gz), starting at \(12,21\). Let \(C_j(l)\) be the analogous [singleton count](data/single_hist.csv.gz), starting at 1 or 2. Both trees use padded integration. Then
\[
 \#\{\phi:m(h,\phi,s)=m\}=
 \begin{cases}
     2B_{h-2}(m-2),&s=0,2,\\
     C_{h-1}(m-2),&s=1 .
 \end{cases}                                                    \tag{3}
\]
Indeed remove one letter at each end of a shortest realization. At the first step the interior is empty for \(s=0,2\), and a single letter, the first color, for \(s=1\). At each further step it evolves by padded integration. An exposed 1 gets a compulsory guard, and an exposed 2 supplies one extra copy without a guard. The orientation at the interior differs from the phase bit by the parity of a distance fixed before that bit is chosen. Therefore the orientation lists are in bijection, by successive bit flips. In the empty-interior case either first bit is possible for every remaining list, giving the factor two.

[The check](appearance.py) rejects duplicated short codes and compares the full count by height, seed and minimum with (3) below each \(m_N\). The omitted part is compared row by row with [the original missing-code table](data/missing.csv.gz). An [independent moving-window computation](verify_ranges.cpp) supplies the shortest left margin and literal seed width, testing all four endpoints of each rectangle.

## 4. Locating and replaying the first arrivals

Only the first compatible hit with \(p\ge3\) is needed. For a singleton the key is \(\phi+s-1\). For an empty terminal request both \(\phi,\phi+1\) and take the earlier returned hit. Deduplicate requests, but retain the two hits separately for verification.

[The first pass](first_after.cpp) reads the driver from zero, accumulates the physical position from the corresponding tile lengths, and removes a bit from the requested set on its first eligible visit. It records the key, the driver index, the exact physical position and the tile width. It also checks the physical location just after the first three cuts against the edge table. The three shallower walks run ahead to predict memory addresses. The low bits ultimately used must agree with the separately advanced walk. The program succeeds only after every requested key has appeared.

[The replay](first_replay.cpp) uses a second driver generator with groups of six runs and buffers of 48 bits. It uses the ordinary dictionary layout in place of the staged table. It receives checkpoints at gaps of at most 32,768 driver letters. Starting with the all-2 phase at zero, it verifies each segment's ending phase and physical position against the next checkpoint. It records all potential hits from the simultaneously processed segments, then tests them in chronological order. Thus a claimed hit with an earlier eligible copy would fail the replay. These scans share the mathematical tile recursion. The direct small cases additionally use literal raw windows.

The [first hits](data/first_hits.csv.gz) are ordered by height and then by driver index. The [retained codes](data/appearance_codes.csv.gz) give \(h,\phi,s,m,A,B,g\) and the literal width (zero for an empty seed). [The summary](data/appearance_summary.csv) records the two set sizes, number of distinct requested keys and stopping coordinates. The raw checkpoints are scratch data and are regenerated by the first pass. The search can be reproduced from the retained codes and the edge table.

[The record intervals](data/appearance.csv) give \(X,a,b,u,h,\phi,s,x,p,z,g,B\) in this order. At length \(a\) the indicated word starts for the first time at \(u\). To construct it, use the largest realization of the code, delete all but \(x\) optional left sites and all \(B\) optional right sites. At length \(a+i\) retain \(i\) additional right sites when \(i\le B\). Even if a record outlives that rectangle, the monotonicity argument still applies.

The table check also tests \(T_X(m_N-1)\le D_N<T_X(m_N)\) against every smaller measured prefix. Direct enumeration tests all smooth words through a selected short length against ordinary forward windows on both sequences. None of these finite computations establishes recurrence at unbounded length.

## 5. One million digits

The 486 intervals cover every length from 1 through **1,001,871** in both sequences. For \(701\,481\le n\le1\,001\,871\) the answer is especially simple.
\[
   T_W(n) = 31\,518\,785\,095\,253\,056+n,\qquad T_K(n)=T_W(n)+1.
\]
Thus the shortest prefix of the usual \(K=122112\ldots\) containing every smooth word of length one million has **31,518,785,096,253,057** digits. At length one million the smooth language contains 912,143,297,883,050 distinct words. At prefix length \(D_{33}=11\,118\,121\,133\,111\,046\) exactly 76,586,305,405 of these were [still missing](data/coverage_profile.csv).

The height-31 search retained 530,743 omitted codes and 7,552 short codes. The two passes agreed on the first hits of 542,050 keys through 109,582,353,885 driver digits. In the last interval, the seed 2 has phase code 460371282 in the shifted convention (the key is 460371283). Its first compatible cut occurs at driver index 109,582,353,884. The physical coordinate of the cut is 31,518,785,095,396,135 in \(W\). Moving back 143,079 sites gives the start in (1). The last first arrival lies a little past the end of this tile. The code supplies at least 509,223 optional right sites, so it determines the entire last interval. A separate direct comparison starting 1,500 tiles before this cut reproduced all [one million digits](data/million.txt.gz). The SHA-256 of the uncompressed ASCII digits is
`617ca7b554b71c2f549a054fa939a8155482f38fd863ac89db6ab9e9360aef8e`.

~~~sh
python3 -B lookup.py 1000000 1001871
python3 -B lookup.py --prefix 31518785096253056
python3 -B lookup.py --word K 1000000 --save /tmp/last.txt
build/window_stream cut 31 109582352384 31518784663586139 1951682202 \
    31518785095253056 31518785096253056 | cmp - /tmp/last.txt
~~~

The direct digit check verifies the occurrence. Its minimal position and the presence of all the other words use §§1–4. In particular this computation concerns finite appearance, without assuming that every smooth word occurs at arbitrarily large positions.
