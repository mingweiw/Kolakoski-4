# The first possible return to the initial infinite key

17 December 2026 · Exact finite exclusion and conditional consequence

Let \(W=221121\ldots\) be numbered from zero. Write \(S(p)=\sum_{i<p} W_i\) and \(B_n=S^n(1)\). The [initial key](key_initial.md) is the infinite list of twos. A second occurrence at a positive position \(p\) requires digit 2 there and evenness of every \(S^i(p)\) for \(i\ge0\), including \(p\).

**Result.** The following implication uses the complete [finite return list](data/repeat_hits.csv) at height 31.
\[
 \boxed{\quad p>0,\quad x(p)=2^\infty \quad\Longrightarrow\quad
                         p\ge59\,646\,101\,846 .\quad}               \tag{1}
\]
Indeed some one of the first **37** parity conditions fails at every earlier positive position carrying digit 2. The bound at right is an unresolved candidate. Its first 33 parity conditions pass. The calculation has no implication that the orbit will keep passing.

## 1. An order identity

Put \(E_h=\{p>0:W_p=2,\ S^i(p)\text{ even for }0\le i<h\}\) as in the [initial-block calculation](prefix_repeats.md), with \(h\ge1\). There is an increasing bijection
\[
 \begin{split}
  \{p\in E_h:S^h(p)\ \text{even}\}
        &\ \longrightarrow\ \{q\in E_h:W[q:q+2]=22\},\\
  p&\ \longmapsto\ S(p).                                           \tag{2}
 \end{split}
\]
Indeed \(p\) even with \(W_p=2\) integrates to a run 22. The next \(h\) parities are those required at \(S(p)\). Conversely each 22 is a complete run beginning at \(S(p)\) for a unique even \(p\) with \(W_p=2\). The parity tests at the image pull back to all the required conditions. Positive positions have positive preimages.

Suppose the full list of \(E_h\) below a cutoff \(U\) is given, together with the parity of \(S^h(p)\) and the indicator of an initial 22 at each entry. List the two subsets of (2), truncated to the same range. Match their members in order until the right list ends. This works because \(S\) increases and \(S(p)>p\), so all preimages from the right are already present on the left. Every unused entry on the left maps to a position at least \(U\). This argument needs **no** new large prefix sums.

At a listed position \(p\), the first \(h\) tests have passed. If \(S^h(p)\) is odd, stop with a failure. Otherwise follow (2) to \(S(p)\) and gain one even test. Repeat until failure or exit from the list. For example at height 31 the first chain is
\[
\begin{aligned}
 1\,274\,206\,350&\to1\,911\,307\,904\to2\,866\,959\,044\\
 &\to4\,300\,436\,470\to6\,450\,653\,942\to9\,675\,978\,580 .
\end{aligned}
\]
At the last entry the cut \(S^{31}(9\,675\,978\,580)=2\,783\,069\,382\,940\,141\) is odd. This is also the first failed iterate \(S^{36}\) of the first position. The width-zero row gives \(U=109\,582\,353\,885\), excluded from the scan. Of 39 positive entries, the [chains](data/initial_chains.csv) eliminate 27. The smallest of the remaining twelve is the right side of (1). It goes to \(89\,469\,165\,604\) and then out of range.

## 2. Counts on expanded prefixes

Let \(C_{n,t}=1+\#(E_t\cap[1,B_n))\), including the site at zero. If \(B_n\le U\), every other possible contribution for \(t\ge h\) starts at a listed entry. Count those known to pass \(t\) tests for a lower bound, adding those that escaped before test \(t\) for an upper bound. The [compressed table](data/initial_counts.csv) starts at each scan height \(h\) and records changes until the lower bound is one. In the examples below each range uses only the list at height 31.

| \(n\) | \(B_n\) | \(t=31\) | 32 | 33 | 34 | 35 | 36 | 37 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 58 | 32,095,130,126 | 13 | 7 | 6 | 5 | 3 | 2 | 1 |
| 59 | 48,142,700,661 | 15 | 9 | 8 | 5 | 3 | 2 | 1 |
| 60 | 72,214,051,911 | 25 | 14 | 10 | 5–7 | 3–5 | 2–4 | 1–3 |
| 61 | 108,321,084,380 | 39 | 23 | 10–19 | 5–16 | 3–14 | 2–13 | 1–12 |

These numbers have finite quantifiers. The [criterion for ordinary frequencies](key_initial.md) needs the behavior at each fixed height as \(n\) tends to infinity.

## 3. A cost in return time

A trit path from \(k=2^\infty\) making its first return at depth \(j>1\) has to start by choosing the second child. The entire first-child block at depth \(j\) has length \(B_{j-1}\). Thus its endpoint \(p\) is in \([B_{j-1},B_j)\). The endpoint also cannot begin with 22. If it did, by the infinite version of (2) its parent would have key \(k\), making an earlier return. Among the twelve unresolved entries there are just two possible endpoints at depth 60, seven at depth 61 and one more in the scanned part of depth 62. Thus
\[
         f_1=1,\qquad f_2=\cdots=f_{59}=0,\qquad f_{60}\le2,\quad f_{61}\le7 .
\]
Under the [cycle tests](key_cycles.md), let \(R\) be the growth factor and \(M\) the expected first return time. Since \(R>1.49998\) by the [growth bounds](growth.md) and \(B_n/R^n\) has a finite positive limit,
\[
 M\ \ge\ 1+59(1-1/R)>20 .
\]
Consequently the stationary probability of \(k\) for the [path chain](key_renewal.md#4-weights-on-individual-paths) would be below \(1/20\). Its probability at a typical *letter* would instead be \(1/\beta_0\). This distinction matters for the interpretation of the return experiment.

## Checking the calculation

The [program](verify_initial.py) uses the [list of iterated sums](data/scale_orbits.csv) to read \(B_n\). At any entry in the chain file the field next_hit is the listed successor, or zero if there is none. The field last_hit gives the final listed entry reached. The count of initial even tests is exact when odd_found is one and a lower bound otherwise. The first depth is the least \(j\) with \(p<B_j\). As a separate check the [word index](word_index.md) can recompute the 39 cut positions, digit agreements and sums \(S(p)\) and follow the prefix iterates independently.

~~~sh
python3 -B verify_initial.py
python3 -B verify_initial.py --bin build/word_index
~~~

This short calculation checks the deduction from the list. Verifying completeness of the underlying scan requires the longer [first-arrival replay](REPRODUCE.md).
