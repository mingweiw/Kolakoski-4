# How much does moving the heights change the count?

17 December 2026 · Exact finite observations

The [two-height theorem](adaptive_pairs.md) allows both heights and the local interval to vary with the site. This experiment measures their joint effect. It has a particularly simple local test. Ask for a window containing the site and **no other copy** of its address. Moving that window already matters, so we keep it movable in both the fixed and variable height tests below.

## Rules

Use either the prefix of \(W=221121\ldots\) or that of \(K=1W\) of length \(n=D_N=2\cdot3^N\). Write \(t=\lfloor N/2\rfloor\) and \(a=t-2\). Take the address rule \(z_h\) alone.

* At local height \(k\) a site passes the full test if some interval of exactly \(D_k\) sites in the prefix contains that site and no other copy of its \(k\)-address. The short test asks the same at length \(\ell_k=\lceil D_k/(1.13675)^k\rceil\).
* At global height \(d\) and cap \(M\) a site passes if the total multiplicity of its \(d\)-address throughout the prefix is at most \(M3^{N-d}\). The cap applies to the ratio to the uniform count.
* Require both passes at the same site and \(d\ge2k\). The fixed pair is \((k,d)=(t,N)\). When allowed to move, \(k\) ranges from \(a\) to \(t\) and \(d\) from \(2a\) to \(N\), inclusive.

The short test certifies the local bound \(m_k\le(1.13675)^k\), since \(D_k/\ell_k\le(1.13675)^k\). It only uses windows with a single copy. A window with several copies could also meet the normalized bound in the theorem. Thus the measured passing fractions are rigorous lower bounds on the corresponding unrestricted tests.

## Results

Here are fractions in \(W\) at cap two. The first four columns of results use full windows. The last column allows both heights to move and uses short windows.

| \(N\) | Fixed pair | Move \(d\) | Move \(k\) | Move both | Short |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.5516690 | 0.5516690 | 0.6172840 | 0.9996952 | 0.9999238 |
| 12 | 0.5747270 | 0.5747270 | 0.7481818 | 0.9855741 | 0.9998137 |
| 16 | 0.5485857 | 0.5485857 | 0.7109134 | 0.9453873 | 0.9977990 |
| 17 | 0.5437025 | 0.6959893 | 0.7052457 | 0.9561941 | 0.9988943 |
| 18 | 0.5414158 | 0.5414158 | 0.6987776 | 0.9344568 | 0.9960484 |
| 19 | 0.5400396 | 0.6923186 | 0.6972384 | 0.9469302 | 0.9976974 |
| 20 | 0.5403509 | 0.5403509 | 0.6961358 | 0.9308409 | 0.9957334 |
| 21 | 0.5410817 | 0.6926936 | 0.6972567 | 0.9443011 | 0.9975067 |
| 22 | 0.5410170 | 0.5410170 | 0.6966972 | 0.9302352 | 0.9965821 |
| 23 | 0.5415102 | 0.6926609 | 0.6973169 | 0.9436754 | 0.9980007 |
| 24 | 0.5415512 | 0.5415512 | 0.6972449 | 0.9302408 | 0.9974603 |

When \(N\) is even, holding \(k=t\) forces \(d=N\), which explains the identical entries. As an example, at \(N=18\) there are \(774\,840\,978\) sites. Of these \(419\,511\,167\) pass the fixed full pair, \(724\,055\,396\) pass with both heights free and \(771\,779\,097\) pass the short version with both free. The corresponding counts in \(K\) are \(419\,511\,168,\ 724\,055\,395,\ 771\,779\,097\).

The [summary](data/adaptive_summary.csv) gives the counts, including tests without any global requirement. The [joint table](data/adaptive.csv) retains enough information to use a different allowed subset of the three local heights or impose a stronger minimum global height. Columns \(d1,\ldots,d4\) give zero for no global pass at the corresponding cap, otherwise \(d-2a+1\) at the **largest** passing height. Columns \(k0,k1,k2\) refer to \(a,a+1,a+2\) and give 0 for failure, 1 for a short pass alone and 2 for a full pass. Each nonempty cell has a positive site count.

The high observed fractions do not prove a positive limiting fraction. A positive upper limit at any fixed cap in this experiment would establish canonical ergodicity. One would still need a transfer argument to deduce the ordinary frequencies. For instance if for each tolerance one fixed cap gives limiting lower success probability at least one minus that tolerance, then [both conditions](adaptive_pairs.md#transfer-to-the-prescribed-word) follow.

## Exact computation by nearest copies

At a site \(x\) let \(r,s\) be the nearest strictly earlier and later starts with the same address, using \(-1,n\) when absent. The longest isolating interval is \([r+1,s)\). Every length from 1 through \(s-r-1\) is attainable by a subinterval containing \(x\).

In [the scanner](adaptive_scan.cpp) each oriented \(k\)-tile is processed as a whole. At its offset \(u\), the preceding and following copies are at offsets \(u\) of the previous and next occurrence of the same tile type. Write \(P,Q\) for their starts before applying the prefix boundaries. For a length \(L\le D_k\), the test is
\[
    \min(n,Q+u)-\max(-1,P+u)-1\ge L .
\]
Its passing offsets satisfy \(Q-P>L,\ u\ge L-Q,\ u<n-L-P\). A missing preceding or following tile may be treated as arbitrarily far away. Outside the two margins of width \(D_k\) the offset does not matter. When looking forward, a tile with start farther than \(D_k\) from the current start cannot affect this test, since all preceding starts are strictly smaller than the current one. The scanner keeps two adjacent batches of starts, each covering at least \(D_k\) physical sites except at the prefix end. It carries any unfinished tile across the batch boundary.

For each global height a first pass counts whole oriented tiles. If the last tile is cut, every offset present in that final partial tile adds one to the multiplicity for that type and offset, including its earlier occurrences. A second pass emits intervals on which the four cap decisions are constant. Merging their endpoints with those of the local decisions gives the full joint table. The initial 1 of \(K\) is a separate singleton tile at every level.

## Checks

[The independent calculation](verify_adaptive.py) builds the ancestral addresses one trit at a time from literal run positions. For each local height and each window length it slides the window through **every start**. It tracks the count and bitwise exclusive-or of the positions of each address. When the count is one this gives the unique position. After a shift only the departing and arriving addresses can supply a new isolated position. The global histograms are computed directly at each height. Through \(N=12\), over both starts and every \(6\le N\le12\), the two methods agree on the full joint distribution for a total of \(3\,187\,188\) sites. A different internal batch width also reproduces every cell through \(N=18\).

At larger sizes the verifier recovers the fixed global cap counts from the separate [harmonic histograms](data/harmonic.csv) wherever available. Every site with a unique address in its aligned local block must also pass the movable full test, giving another check at each local height. These checks use no stochastic model for the word.
