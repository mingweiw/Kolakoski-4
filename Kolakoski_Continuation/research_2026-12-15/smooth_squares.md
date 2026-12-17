# Squares, overlaps and critical exponents

17 December 2026 · Derivation and finite checks

Let \(W=22112122\ldots\) and \(K=1W\). All three languages considered here, the factors of \(W\), the factors of \(K\), and the full smooth language, give the same answer to the following question. Which words \(w\ne\varnothing\) can occur twice in immediate succession?

| Length of \(w\) | Distinct \(ww\) | Roots allowing at least one more matching digit |
|---:|---:|---:|
| 1 | 2 | 0 |
| 2 | 2 | 0 |
| 3 | 6 | 6 |
| 9 | 12 | 4 |
| 27 | 24 | 8 |

There are **46 distinct square words**. The [list with zero-based first starts](data/smooth_squares.csv) is complete by prefix lengths 30,367 for \(W\) and 30,368 for \(K\). The critical exponent in each language is **\(8/3\)**. This short calculation recovers the square and power restrictions as a starting point for [the longer periods](near_squares.md). No priority claim is intended.

## From a match to a match one row higher

A period \(p\) of a length-\(p+n\) word means that its first and last \(n\) letters agree. Its exponent for this period is \(1+n/p\). The period need not be least. A square has \(n=p\), an overlap has \(n>p\). Any word of this form is forced by its first \(p\) letters and the match length \(n\), even if the two copies overlap.

Recall that smooth words have no triples of a single letter under any number of trimmed derivatives. The derivative reads run lengths after discarding exposed singletons and keeping exposed doubles. Each factor of \(W\) or \(K\) is smooth because the run-length row is again the same word. By [two-sided extendability](complexity.md), work in a smooth row, writing \(S(a)\) for the start of the run indexed by \(a\) in that row. Only differences of \(S\) matter.

Here is the extension argument. To extend a final double, append the opposite digit. The derivative stays fixed. After a final singleton of a word of length at least two, the two choices append 1 or 2 to the derivative. At least one works by induction on length. The empty word and a lone digit permit either letter. Reverse to handle the other side, then extend alternately to both sides forever. Factors stay smooth because the retained runs are consecutive complete runs also retained in the larger derivative. Every finite segment of a run row occurs in the derivative of a sufficiently large window, so every run row is smooth as well.

If \(n\ge5\), apply the trimmed derivative to each matching copy. The two resulting words have a common length \(m\ge2\), since at least \(n-2\) sites survive and every run has length at most two. The first retained runs have the same color. The distance \(d\) between their indices is positive and **even**. If those indices are \(a,a+d\), the two original left ends are
\[
                   S(a)-l,\qquad S(a+d)-l
\]
for one common \(l\in\{0,1\}\). The right ends are \(S(a+m)+r,S(a+d+m)+r\) for a common \(r\in\{0,1\}\). In particular
\[
              p=S(a+d)-S(a),\qquad
              n=S(a+m)-S(a)+l+r.                              \tag{1}
\]
Each three consecutive parent letters contain a 1 and a 2. Hence
\[
      d+\lfloor d/3\rfloor\le p\le 2d-\lfloor d/3\rfloor
                         \le (5d+2)/3 .
\]
Thus \(p/2\le d<p\) when \(p>4\). If the parent gap \(d-m\) is nonnegative, (1) also gives
\[
             p-n\ge d-m+\lfloor(d-m)/3\rfloor-2 .               \tag{2}
\]

## Where the descent ends

For \(p>55\), descend while \(p>55\) and \(n\ge5\). At the stopping point either \(p>55,\ n\le4\), or \(28\le p\le55\). The gap in the first case is at least 52. In the second case [the finite search](data/short_periods.csv) gives gap at least 15. From (2), every step back to the original row preserves this last lower bound. Thus
\[
                    p-n\ge15\qquad(p\ge28).                    \tag{3}
\]
In particular all possible square periods are below 28.

[The check](verify_squares.py) enumerates all 48,708 possible first words at lengths 1 through 55. It extends each periodically to the first failure of smoothness, using monotonicity under taking prefixes and explicitly testing a failing endpoint. No infinite power bound is needed to bracket this search. A second check appends letters by updating the entire derivative chain one letter at a time, as in [the period program](period_lengths.cpp).

The resulting maxima satisfy \(3n\le5p\) in this range. Equality occurs for \(12112112\), a word of length 8 and period 3. The check also searches for the 46 squares directly among the digits of \(W\) and \(K\). All occur, so no conjecture equating the full smooth language with either factor language is needed. Every maximum through period 55 is attained in a literal prefix of \(W\) of length \(2^{17}+118\). See [the list of optima](data/period_optima.csv) for individual starts.

The short bound (3) grows with the number of derivative steps via (2). A [stronger bound for the relative gap](near_squares.md) uses growth estimates on the two pieces separately.
