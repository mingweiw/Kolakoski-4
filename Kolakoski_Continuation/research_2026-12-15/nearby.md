# Locating the first later copy of a block

15–16 December 2026

Write \(W=221121\ldots\) and \(K=1W\). Positions start at zero, endpoints on the right are excluded, and overlap is allowed. For a given start \(a\) and length \(n>0\), we want the **least** \(z>0\) for which the letters starting at \(a+z\) agree for \(n\) digits. The block could also occur before \(a\).

Run the following from this directory.

~~~sh
python3 -B repeat_at.py 234 918
python3 -B repeat_at.py 2000000 17389 --word K
~~~

The first query finds \(W[234:1152]\) at \(6\,029\,169\), a shift of \(6\,028\,935\). The second finds \(K[2000000:2017389]\) at \(11\,495\,096\,851\), a shift of \(11\,493\,096\,851\). They exercise the two distinct cases of the calculation, a letter and a gap. For repeated queries in Python use a single instance of `repeat_at.Returns` and its method `query(start, length, word)`. The method checks the guaranteed domain in the [scope table](data/near_scope.csv). The last **cap** is the inclusive length limit and the least **ratio** bounds \(a/n\).

## From an arbitrary interval to a later cut

Let \(S(x)=\sum_{i<x}W_i\), \(P(x)=\max(0,S(x)-1)\), \(R(x)=S(x)+1\). Set \(\theta_h(t)=(S^i(t)\bmod2)_{0\le i<h}\).

Take the trimmed run derivative of \(W[a:y]\), \(y=a+n\), stopping as soon as there is a singleton or an empty interval. Say the result after \(h\) steps occupies \([t,t+l)\), with \(l=1\) or 0. For \(l=0\) take the cut between the two unequal letters in the preceding step, then read its parent index. For \(h=0\) the input is already a singleton.

**All positive shifts** of the specified block are exactly the numbers
\[
 \boxed{\quad S^h(p)-S^h(t),\qquad p>t,\quad \theta_h(p)=\theta_h(t),
     \quad W_p=W_t\ \text{if }l=1 .\quad}                           \tag{1}
\]
This identity has no upper limit on \(h,t\) or \(p\). In particular the first usable \(p\) supplies the least shift. When \(l=0\) **either** digit at \(p\) works.

To see necessity, retain the literal cut \(S^h(t)\) inside the original word. Its offset and all the colors to the depth in question are intrinsic by the [cut lemma](coverage.md). In a later occurrence it is \(S^h(p)\) at exactly the same offset. Conversely, lift a matching terminal cut with the same choices of exposed flanks at each integration. The first core color in both copies is identical by the phase and the offset within that level. Alternation then forces the flank letters. Whenever a preceding letter is needed there is one available because the cut of the copy is farther to the right at every step. This last direction matters at the left boundary. No three-letter margin is needed here. The same offset argument gives (1).

## Two binary searches per level

Let \([f(a),g(y))\) be the first retained parent interval, before the stopping rule is triggered. Thus the input to this step has length at least two. For its left end and right end,
\[
  f(a)\ge t\quad\Longleftrightarrow\quad a\ge P(t),\qquad
  g(y)\le u\quad\Longleftrightarrow\quad y\le R(u).
\]
The final site before \(S(t)\) can at most be kept as a left flank, and the first site following the last complete run can at most be a right flank. Equivalently, two available letters before or after a cut guarantee that the retained interval extends in that direction. This covers a double touching an exposed end, which must be complete, and the unequal pair whose derivative is empty.

By iteration the interval after \(h\) steps has endpoints
\[
         t=\max\{i:P^h(i)\le a\},\qquad
         u=\min\{i:R^h(i)\ge y\}.
\]
Test \(h=0,1,\ldots\) until \(u-t\le1\). These formulas are only needed up to and including the stopping height. Both arrays are strictly increasing. The code stores indices \(0,\ldots,1024\). If the left endpoint is at least 1024, the level can be skipped under the guarantee below. A right endpoint beyond the list cannot give a terminal interval with \(t<1024\).

For \(K[a:a+n]\) at \(a>0\), subtract one from the starting index and use \(W\). For \(K[0:n]\) with \(n\ge3\), use \(W[0:n-1]\). Every later 22 at the beginning of such a match has to follow a 1. For \(n=1,2\) at this origin the shifts are 3 and 4.

## Why the finite table suffices

For a search through height \(H\), the [height cutoff](coverage.md) gives \(h\le H\) whenever \(n\le 1+\min B_{H-1}\), with \(B_j\) the lengths at generation \(j\) of the [strong-word tree](data/strong_levels.csv). Generation zero is the pair of words 12 and 21.

For \(h>0\) we also have \(n\le\max B_h\). Indeed the terminal singleton or gap is contained in 12 or 21. Lift that pair with both optional flanks retained at each step, choosing the initial color so that the subinterval is lifted with the desired orientation. The padded lift of the larger interval contains the lift of the smaller one. For \(h=0\) use \(n=1\).

Write \(U_h\) for this upper bound, using the length cap in its place at the last height if smaller or if the strong generation is unavailable. If \(t\ge1024\), then \(a\ge P^h(1024)\). Thus
\[
                a\le n\min_{0\le h\le H}
                 \left\lfloor\frac{P^h(1024)-1}{U_h}\right\rfloor
\]
excludes all such terminal positions. For \(K\) the same proof applies after decreasing the start, or using the special origin calculation above.

## Data and independent checks

The [visit lists](data/near_visits.csv.gz) record positions \(p<1024\) followed by the first subsequent visit to each requested key when found, including keys with the other digit at the same phase. A row of width zero gives the excluded stop of the scan. For the small heights [the raw implementation](raw_early.cpp) sums streams of literal digits. Larger heights use [the replay](first_replay.cpp) of the first-arrival searches. It advances at every driver position, even when the key is irrelevant to the first-arrival problem.

[The verifier](verify_nearby.py) recomputes the initial cuts, phases and widths by direct prefix sums. It compares the later hits to independent lists wherever the [other scans](near_origin.md) overlap. Working backwards through the first 1024 positions, it maintains the next position by phase and the next by phase and digit. Both have to be found for all requested entries. The resulting [return table](data/near_returns.csv.gz) includes the two endpoint thresholds, the literal cut and both answers, plus a boundary row at 1024 for each height. Height zero uses direct digits.

The checks also compare to raw substring searches and to the separate first-return computations for the [origin](prefix_repeats.md) and [first suffix](suffix_repeats.md). The [smoke test](smoke.py) compares the two implementations on the complete height-13 visit list. A fresh check of minimality at the largest heights requires repeating the large scans. A sparse list alone cannot certify the absence of an unreported earlier visit.
