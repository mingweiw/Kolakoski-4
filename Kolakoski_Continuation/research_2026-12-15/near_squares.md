# How close can a long smooth word come to a square?

17 December 2026 · Proposed proof with finite inputs

A match of length \(n\) at positive displacement \(p\) is a word of length \(p+n\) and period \(p\). A square would have \(n=p\). Write \(g=p-n\). The full smooth language and the classical words \(W=221121\ldots,\ K=1W\) give the same answers to the following finite questions.

* Exactly **75** displacements \(p\le10^{1500}\) admit \(n\ge p/2\). The last is **4,633**, with maximum \(n=2,513\). See [the complete list](data/three_halves.csv).
* For \(28\le p\le10^{1500}\), the largest exponent \(1+n/p\) is **\(89/57\)**. The unique period attaining it is 57. The first example in \(W\) starts at 368.
* For **all** \(p\ge10,390\), irrespective of size,
\[
                 \boxed{\quad g>\frac35 p^{0.999948}.\quad}        \tag{1}
\]

The exponent in (1) is below one. The calculation leaves open whether a three-halves power can occur beyond the stated range. There is also a short version through \(10^{31}\) that uses only the small length searches. The [square calculation](smooth_squares.md) treats the unrestricted maximum exponent \(8/3\).

## 1. A test that stops a branch forever

Use a two-sided smooth row and its run rows. At a step of the [derivative descent](smooth_squares.md), the child match is the image of the parent match with at most one extra site on each side. The two child starts are the images of the two parent starts shifted left by a common zero or one. Their separation is the sum of the digits in the parent period word.

Suppose that at some stage a parent has displacement \(P\ge154\), match length \(N\), and
\[
                            20(N+6)\le 7P .                       \tag{2}
\]
We show that (1) holds for every descendant coming from such a descent, including the parent itself. Put
\[
                M=\lfloor 7P/20\rfloor,\qquad G=P-M.
\]
Then \(M\ge53,\ G\ge100,\ G/M\ge13/7\). Enclose the first copy in a segment of length \(M\) with at least three sites to spare on each side. The gap from the end of this copy to the beginning of the second has length \(P-N\ge G+6\). Place a length-\(G\) segment inside that gap, also with three spare sites at each end.

After \(j\) integrations, the complete image of the enclosing segment contains the child copy. The complete image of the inside segment lies in the child gap. In each case there are still three spare sites at both ends. Indeed three sites expand to at least four, and at most one is lost at a step at either end. This statement is about the actual rows of a match, with their induced entering colors. There is no requirement that the separate segments have the same colors.

Use [the interval bounds](interval_bounds.md) with \(\ell=1.499984389662743,\ u=1.500015600271525\). They give
\[
                 g\ge X\ell^j,\quad n\le Yu^j,\qquad
                 X=.900G,\quad Y=1.114M .
\]
Set \(\theta=\log\ell/\log u\). Then \(0.999948<\theta<1\). Since \(x/(x+y)^\theta\) increases with \(x>0\) and decreases with \(y\ge0\),
\[
 \frac{g}{p^\theta}
 \ge \frac{X\ell^j}{(X\ell^j+Yu^j)^\theta}
 \ge \frac{X}{(X+Y)^\theta}
 \ge \frac{X}{X+Y}
 \ge \frac{13\cdot900}{13\cdot900+7\cdot1114}>\frac35 .            \tag{3}
\]
Here \(X+Y>1\). The log comparison uses two rational bounds on the atanh series. This proves (1) on every branch satisfying (2).

## 2. One displacement escapes the test

Start at \(p>256\). Descend while the current displacement exceeds 256 and the match length is at least five. If we stop above 256, (2) holds. Otherwise the last derivative has **even** displacement \(P\) with \(154\le P\le256\), since the child displacement is at most \((5P+2)/3\).

[The direct search](data/period_lengths.csv) checks every initial period word through 256. For even \(P\) in the specified range the maximum \(N\) satisfies (2) except at \(P=180\). At that lag exactly **972** period words permit \(N\ge58\), the first integer violating (2). The [486 starting with 1](data/exception180.txt) are given with their maximum extensions. Interchanging 1 and 2 gives the rest.

One can verify the search with [a single C++ file](period_lengths.cpp). Append 1 and 2 whenever smoothness permits, using the symmetry to start with 1. Appending a digit to a final singleton either makes a double or makes the old singleton internal, which appends 2 or 1 to the derivative. For a one-letter word, changing the digit leaves two exposed singletons. Appending after a double is possible only with the other digit and the derivative is unchanged. Apply these rules recursively. At every accepted prefix try its own letters in periodic order until extension fails, then undo those additions. All counts of initial words agree with [the strong-word identity](complexity.md). The shorter independent search reads the run lengths of whole strings afresh.

## 3. Lifting the 972 cases

A state \((w,N)\) describes an initial word \(w\) of length \(P\) and an attainable match of length \(N<P\). A next step requires \(P\) even. Let \(E_c\) be integration with first color \(c\), alternating at every run. A maximal extension by one site at each end of the child match gives
\[
 \begin{split}
      v&=(3-c)\ E_c(w)[0:\,|E_c(w)|-1],\\
      P'&=\sum_{a\in w}a,\qquad
      N'=2+\sum_{i=0}^{N-1} w_i .                                 \tag{4}
 \end{split}
\]
Here \((3-c)\) is one digit. To see (4), integrate a two-sided realization of \(w\,w[0:N]\). The two cores begin in the same color because \(P\) is even. The letters immediately before the cores agree, and the letters immediately after them agree. The displacement is unchanged by adjoining both guards. Its first \(P'\) digits are exactly \(v\). Both choices of \(c\) are legal in the full smooth language. The [square exclusion](smooth_squares.md) guarantees \(N'<P'\).

**Why maximal extensions suffice.** In the actual derivative chain begin by retaining the actual parent match. At each lift, integrate this retained pair and take both guards. This larger pair exists in the same row and contains the desired child pair at a common offset. To continue this argument when an offset has appeared, note that the offset passes through identical initial strings of the two copies. Their sums are equal, so the new offsets agree and the displacement stays the required one. The extra guards cover either possible trim of the original child pair. The enlarged parent still has the required even displacement whenever a next step is needed.

The period word of the enlarged pair at a step depends only on the previous period word and the color, independently of the retained length. Thus the chain just constructed has the same successive period words as a chain begun with the maximum permissible \(N\) on that root. Its retained lengths are bounded above by that chain's lengths since (4) is strictly increasing in \(N\). It is safe to keep just the largest length at a repeated state word. If the upper length satisfies (2), the actual length satisfies it too. Finally, an actual global optimum above the bound in (3) cannot be strictly enlarged, since the bounding extension is itself attainable. This is why the search also finds **all** attaining words for those optima.

Apply (4) to the surviving states of even displacement, dropping states satisfying (2) before lifting further. [The full table](data/period_lifts.csv) ends as follows.

| Steps from 180 | States | Largest lag | Best \(n/p\) | Largest lag with \(2n\ge p\) |
|---:|---:|---:|---:|---:|
| 7 | 2,372 | 3,093 | 1,671/3,080 | 3,088 |
| 8 | 2,364 | 4,633 | 2,510/4,619 | 4,633 |
| 9 | 1,236 | 6,949 | 3,381/6,927 | none |
| 10 | 416 | 10,389 | 5,070/10,389 | none |

No state continues past step ten. This proves (1) for every \(p\ge10,390\). Each finite lifted state has \(n/p<32/57\). The direct search for \(28\le p\le256\) gives equality just at 57.

## 4. Explicit cutoffs and first occurrences

If \(p\le10^e\), (3) implies \(n/p<1-0.6\,10^{-52e/10^6}\). The following thresholds exceed this last quantity. Thus only the direct and lifted optima can reach the indicated fractions.

| Minimum \(n/p\) | Upper bound on \(p\) | Number of qualifying lags | Last lag | Maximum \(n\) there |
|---:|---:|---:|---:|---:|
| 0.41 | \(10^{140}\) | 145 | 10,389 | 5,070 |
| 0.45 | \(10^{700}\) | 139 | 10,389 | 5,070 |
| 0.50 | \(10^{1500}\) | 75 | 4,633 | 2,513 |

[The verifier](verify_period_lengths.py) compares integer powers after clearing rational exponents. The [optima file](data/period_optima.csv) includes all lags through 1,024 and all extra lags needed for these three rows. Filter it by the rational threshold. Its column 'attaining' counts distinct period words reaching the optimum. The column 'last_W' is the latest **first** appearance among those words with their matching extensions.

For each optimal word, [the cut lemma](coverage.md) gives its terminal digit or empty cut, the entering colors and the left offset. [The first-cut search](first_codes.cpp) walks the actual driver digits \(W_t\) in order and keeps the first compatible cut \(S^h(t)\) at least as large as the offset. Subtracting that offset gives the first start. This is recorded separately for every attaining word in [the hit table](data/period_hits.csv), with roots numbered in lexicographic order at each lag. A separate [digit index](word_index.md) reads the full word at each indicated position. For \(K\), also test the possibility of a start at zero. Otherwise increase the \(W\) start by one.

For clarity, the code test used here can be proved directly. Differentiate the entire desired factor, recording its single-site guards at each step, until a singleton or empty cut is reached. For a singleton we need its digit at the terminal position \(t\). For an empty cut either digit works. Now read the records in reverse. If the literal cut lies \(s\) positions into the parent, its entering color in the child equals the first core color flipped \(s\bmod2\) times. For an empty parent the core color is the right letter of the unequal pair. The new offset is the sum of the first \(s\) parent digits plus the left guard. These conditions are necessary and sufficient. Given the parent and entering color, alternating runs force the child core and the adjacent guard letters. At the initial edge, one may temporarily extend the driver to the left and integrate about the old origin with its actual colors. The resulting right half is unchanged in every row, so a nonnegative final start suffices. In \(W\) the required colors at the successive literal cuts are exactly the parities of \(t,S(t),\ldots,S^{h-1}(t)\), with 2 at an even cut and 1 at an odd cut.

For example, writing \(a=2\,696\,406\,246\),
\[
             W[a:a+2513]=W[a+4633:a+7146].
\]
Exactly four period words attain this maximum. All the optimum words at the 75 qualifying lags, with their corresponding extensions, occur by prefix length 14,475,846,730 in \(W\).

## 5. A shorter certificate

For a reproducible smaller search use only heights through 12 in [the length calculation](interval_bounds.md#3-an-alternative-using-only-height-12). When \(j\le12\), one already has \(g>n\) on the stopped branches. For \(j=12+t\), formula (4) there gives
\[
 \frac{g}{n}\ge \frac{13\cdot .92}{7\cdot1.10}(719/721)^t .
\]
This exceeds 1 through \(t=158\). At that step the lower bound on \(g\) already exceeds \(10^{31}\) and increases thereafter. Thus the entire three-halves classification through \(10^{31}\) needs only the small searches, the same lag-256 enumeration and the 972 initial states. The larger length searches extend the range without altering this list.

## 6. A self-contained check through \(10^{100}\)

[The standalone C++17 file](period_certificate.cpp) takes no input. Build it with assertions enabled. Its output can be compared directly with the 75-row file.

~~~sh
c++ -O3 -std=c++17 period_certificate.cpp -o periods
./periods >verified.csv
cmp verified.csv data/three_halves.csv
~~~

This check constructs both starting digits throughout the period enumeration, expands the exceptional states, and generates the \(W\) and \(K\) starts anew. It computes the short length ranges directly through height 12. For a height-\(h\) image let \(\Delta\) be its excess of twos over ones. To check the slope inequality for complete images, start with each possible entering color list. Grow a smooth driver letter by letter as long as **every** nonempty prefix has positive score \(Q\Delta-L\), where \(L\) is the image length. The search checks both signs since the last color can be flipped. A maximum score \(M\) bounds every driver, since one may delete the first nonpositive prefix and continue from the resulting entering list. Thus \(|\Delta|\le(L+M)/Q\). The next image has length \((3L+\Delta)/2\). This proves (2) of [the length note](interval_bounds.md) for the checked parameters.

The two searches here use \((h,Q,M)=(12,240,4291),(20,1450,214063)\). The code bounds the lengths of the two segments after rescaling by \(100/G\) and \(53/M_0\), where \(M_0\) denotes the enclosing length called \(M\) in Section 1. Both rescaling factors are at most one. Use the height-12 inequality for eight more steps, then decrease the lower estimate by 150 and increase the upper estimate by 150. Call the results \(x,y\). The adjustment covers the whole geometric tail at height 20 since \(214063/(1450-1)<150\).

At \(j=20+t\) this gives
\[
 \frac gn\ge\frac{13\cdot53x}{7\cdot100y}
                       \left(\frac{4349}{4351}\right)^t,\qquad
             g\ge x(4349/2900)^t .
\]
For \(t\le600\) the first right-hand side exceeds one even on replacing the power by \(1-1200/4351\). For \(t\ge600\), use \(x>1,\ 4349/2900>1.49,\ 1.49^6>10\). Thus \(g>10^{100}\). The code uses only small integer inequalities. Its guards on recursion and scan length abort on exhaustion, so the limits cannot silently discard a case.
