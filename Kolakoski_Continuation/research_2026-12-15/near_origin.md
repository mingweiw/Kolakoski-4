# Long blocks near the beginning cannot return quickly

15–16 December 2026

Write \(W=221121\ldots\), with positions starting at zero. Set \(S(x)=\sum_{i<x}W_i\), \(P(x)=S(x)-1\), \(R(x)=S(x)+1\). A repetition means
\[
                         W[a:y]=W[a+z:y+z],\quad 0\le a<y,\ z>0.
\]
The length of the block is \(n=y-a\). All exponents on these maps denote iteration.

**Two positions at height 33.** For every such repetition,
\[
 \boxed{\quad y\ge14\,238\,264,\quad y\ge1.5001\,a
       \quad\Longrightarrow\quad y+z\ge S^{49}(y),
                            \quad z\ge423\,694\,620\,y.\quad}
\]
The conclusion also holds for \(y\ge14\,238\,264,\ y\ge S(a)\).
In particular for \(n\ge14\,238\,264\) all length-\(n\) blocks starting
at \(0\le a\le n/0.5001\) occur just once in the first
\(423\,694\,621\,n-1\) letters. If there were another copy, apply the
bound to the earlier one. A separate [terminal test](return_rigidity.md)
gives bounds at smaller thresholds.

**An example with two tested positions.** For every repetition with
\[
                         y\ge375552,\qquad y\ge1.5001\,a
\]
we have
\[
                        \boxed{\,y+z\ge S^{25}(y),\qquad z\ge25208\,y.\,}     \tag{1}
\]
The first inequality also holds under the alternative condition \(y\ge S(a)\), retaining the length threshold. There is no upper cutoff on \(y\) or on the size of the word scanned for the copy.

In particular take \(n\ge375552\). Each \(n\)-letter word starting at \(0\le a\le n/0.5001\) occurs **only once** in the first \(25209n-1\) letters of \(W\). Indeed for two occurrences take the earlier start. It satisfies the same condition, and the later endpoint would be at least \(25209y\ge25209n\). This includes overlaps. This conclusion controls a number of starting positions proportional to \(n\). It applies without a recurrence or universality hypothesis on \(W\).

## 1. A test from finitely many cuts

Write \(\theta_h(t)\) for the parities of \(t,S(t),\ldots,S^{h-1}(t)\). The key consists of the digit \(W_t\) and \(\theta_h(t)\). For some fixed \(H\) let \(M_H(t)\) be a **lower bound** on the physical position \(S^H(p)\) of any later copy of that key, meaning \(p>t\) with the same digit and the same \(H\) parities. A verified scan with no such copy before the bound is sufficient.

We first give a statement involving only integer comparisons. Take \(d\ge1,\ k\ge1\) and an increasing list
\[
                 T=t_0<t_1<\cdots<t_b=R(T),\qquad T\ge2 .
\]
For each pair of successive entries \(t,u\), require
\[
 \begin{aligned}
 P^{H+d}(t+1)&\ge R^H(u)+6,\\
       M_H(t)&\ge S^k(R^H(u)+3).                                   \tag{2}
 \end{aligned}
\]
Then for all repetitions,
\[
   \boxed{\quad y>R^H(T),\quad y\ge S^d(a)
                    \quad\Longrightarrow\quad y+z\ge S^k(y).\quad}    \tag{3}
\]

**Retaining an interior digit.** The endpoint rules in [the extension proof](suffix_repeats.md) give
\[
     a<P^h(t+1),\qquad y>R^h(t)                                    \tag{4}
\]
as the test for the \(h\)-fold trimmed derivative of the interval to contain driver digit \(t\). Indeed the immediate left and right conditions are \(a\le S(t+1)-2\) and \(y\ge S(t-1)+2\) for inclusion of a specified start and exclusive end \(t\), respectively. On the left iterate the coordinate one past the starting index, on the right the coordinate one before the exclusive end. The same left formula includes start 0 because \(W\) starts in a full double. All intermediate retained portions exist. For instance \(P^i(t+1)\le S^i(t)+1\), and \(R^i(t)\ge S^i(t)\). The successive intervals thus contain the indicated descendant of \(t\).

Any copy at positive shift has a corresponding retained digit \(p>t\). The starting run colors are the same at each lift of the derivative, so the orientations at the interior cut agree as well. In particular
\[
         W_p=W_t,\qquad \theta_h(p)=\theta_h(t),\qquad
                      S^h(p)=S^h(t)+z.                             \tag{5}
\]
Here \(a\le S^h(t)<y\). The left endpoint of the original block need not be a cut.

**Choosing the scale.** Since the word has no triple,
\[
 S(x+6)\ge S(x)+8,\qquad S(x+3)\ge S(x)+4.
\]
The first implies \(P(x+6)\ge R(x)+6\), so the first test in (2) propagates to every \(h\ge H\). The second gives \(S^j(x+3)\ge R^j(x)+3\) for all \(j\ge0\).

Choose \(h\ge H\) with \(R^h(T)<y\le R^{h+1}(T)\). The list ends at \(R(T)\), so some adjacent pair satisfies \(R^h(t)<y\le R^h(u)\). In particular
\[
                    S^d(a)\le y\le P^{h+d}(t+1)-6.
\]
Since \(S^d\) is strictly increasing and dominates \(P^d\), this implies \(a<P^h(t+1)\), proving (4). By (5), \(p\) matches the key at height \(H\) too. Thus
\[
 \begin{aligned}
 y+z&>S^h(p)\ge S^{h-H}(M_H(t))\\
    &\ge S^k(S^{h-H}(R^H(u)+3))
     \ge S^k(R^h(u)+3)\ge S^k(y).
 \end{aligned}
\]
This proves (3).

## 2. Turning the inequalities into numerical bounds

Suppose \(\alpha x\le S(x)\le\beta x\) for all \(x\ge L\), with \(\alpha>1\). Require \(P^H(t+1),R^H(t)\ge L\) throughout the list. It is enough to check
\[
                         M_H(t)\ge \beta^k(R^H(u)+3)
\]
for the second test. One may replace \(y\ge S^d(a)\) by \(y\ge\beta^d a\), since \(P^{h+d}(t+1)\le\beta^d P^h(t+1)\). Finally \(z\ge(\alpha^k-1)y\).

For (1) take \(H=21,\ d=1,\ T=72,\ R(T)=109,\ k=25\). Use \((\alpha,\beta)=(1.4999,1.5001)\) and \(L=354294\) from the [prefix calculation](prefix_repeats.md). The initial endpoint \(R^{21}(72)\) is 375551. Here are all the checks.

| \(t\) | \(u\) | \(P^H(t+1)\) | \(P^{H+1}(t+1)\) | \(R^H(u)\) | Required cut, rounded up | First later cut |
|---:|---:|---:|---:|---:|---:|---:|
| 72 | 79 | 362001 | 542985 | 409917 | 10368224314 | 12171878943 |
| 79 | 109 | 397553 | 596324 | 563313 | 14248113407 | 19830134767 |

The two later cuts come from driver indices 2440382 and 3975835, respectively. The inequalities leave room for much coarser slope estimates.

* Using just the [small height-12 search](smooth_bound.md), \(240|2S(x)-3x|\le x+23971\), whence \(|2S(x)-3x|\le x/224\) for \(x\ge L\). Taking \(\alpha=671/448,\ \beta=673/448\) in this same calculation preserves \(k=25\), yielding \(z\ge24327y\) for \(y\ge(673/448)a\).
* Without any slope search, \(4x/3-2/3\le S(x)\le5x/3+2/3\). Thus \(P(x)\le5x/3\), \(S^k(x)+3\le(5/3)^k(x+3)\) and \(S^k(x)-3\ge(4/3)^k(x-3)\). Both observed cuts exceed \((5/3)^{20}(R^H(u)+6)\). Hence \(k=20\) works for \(y\ge5a/3\) and gives \(z\ge314y\). This version uses only the two positions and the elementary prohibition of triples.

For the larger result use \(H=33,\ T=19,\ R(T)=30\) and \(k=49\).
Here \(R^{33}(19)=14\,238\,263\), and both \(P^{33}(t+1)\)
exceed \(L\). Use the same \(\alpha,\beta\) as for (1).
Neither of the two starting keys returns with cut below
\(D_{33}=11\,118\,121\,133\,111\,046\). Hence the last column below
can be compared directly with this one cutoff.

| \(t\) | \(u\) | \(P^{34}(t+1)\) | \(R^{33}(u)\) | Required cut, rounded up |
|---:|---:|---:|---:|---:|
| 19 | 23 | 18,906,850 | 16,715,887 | 7,128,856,067,250,481 |
| 23 | 30 | 21,897,576 | 21,357,271 | 9,108,275,559,053,747 |

For \(d=2\) the single edge \(11\to19\) gives the same \(k\) and
factor for \(y\ge9\,492\,215\) with \(y\ge S^2(a)\) or
\(y\ge 1.5001^2a\). Its required cut is \(6\,072\,219\,245\,354\,345\)
and its first later cut is \(6\,984\,756\,889\,683\,874\).

## 3. Reproduction

[raw_early.cpp](raw_early.cpp) checks the finite data directly. For successive \(p\) keep the column \(x_j=S^j(p)\). Beginning at width \(w_0=1\), read the actual \(w_j\) digits from \(x_j\) in row \(j\). Their sum is \(w_{j+1}\). Advance \(x_j\) by \(w_j\). Each reader generates the same \(W\) from the defining recursion. For compactness the code emits 12 runs at a time from a table of 4096 binary patterns. No tables of high iterated integrations or phase transitions are involved. Each line includes the count of visits to that key so far.

~~~sh
make OUT=/tmp/early /tmp/early/raw_early
/tmp/early/raw_early 21 256 > /tmp/raw21.csv
awk -F, 'NR==1 || $1==21' data/early_hits.csv | cmp - /tmp/raw21.csv
python3 -B near_origin.py
~~~

The [accelerated calculation](wide_counts.cpp) records visits to the first 256 keys during the two-height census. It and the direct implementation produced identical files at heights 20 and 21. The larger searches use the accelerated method. [early_cuts.py](early_cuts.py) verifies the initial cut positions, all of (2) except for the long search itself, and the exact prefix-sum recursions using uncompressed digits. [near_origin.py](near_origin.py) verifies the cut data and comparisons, and chooses lists by finding paths from \(T\) to \(R(T)\) whose smallest certified \(k\) is as large as possible among the tested edges.

[The observations](data/early_hits.csv) are separated from [the bounds](data/early_bounds.csv) and [the comparisons for each edge](data/early_checks.csv). The column **from_end** gives the smallest endpoint \(y\) covered. The column **ratio_lower** is an integer lower bound on \(z/y\) under either of the two conditions \(y\ge S^d(a)\) or \(y\ge1.5001^d a\). Only improvements as \(T\) increases at fixed \(H,d\) are retained. This selection has no bearing on the validity of each separate certificate.

See [return rigidity](return_rigidity.md) for the corresponding infinite-depth question.
