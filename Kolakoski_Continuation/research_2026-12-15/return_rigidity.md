# When can a long block near the origin have a return at a bounded relative distance?

15–16 December 2026

Consider the fixed word \(W=221121\ldots\), zero-based, and write
\[
 S(x)=\sum_{i<x}W_i,\qquad
 \Theta(x)=(S^j(x)\bmod2)_{j\ge0},\qquad
 A(x)=(W_x,\Theta(x)).
\]
The first coordinate of \(\Theta\) is the parity of the position itself. A **phase return at \(t\)** means there is one integer \(p>t\) with \(\Theta(p)=\Theta(t)\). A **key return** requires \(A(p)=A(t)\). In both tests the *same* \(p\) must work at every depth.

For \(d\ge1\) consider repetitions
\[
 W[a:y]=W[a+z:y+z],\qquad 0\le a<y,\quad z>0,\quad y\ge S^d(a).       \tag{1}
\]
These are long relative to the starting point. There is an exact reduction of an asymptotic question about their return distances to a few tests at the beginning of the word.

**Theorem 1.** There exist repetitions (1) with \(y\) arbitrarily large and \(z/y\) bounded by a common finite constant if and only if at least one test in the corresponding row below has a positive answer.

| \(d\) | Phase return | Key return |
|---:|:---|:---|
| 1 | at 8 | at 9 or 10 |
| 2 | at 4 | |
| 3 | | at 3 |
| every fixed \(d\ge4\) | at 1 | |

If none of the tests in a row succeeds, \(z/y\) tends uniformly to infinity over the indicated repetitions. This includes the case where there are no repetitions at all past some point. **The tests themselves are unresolved.** A failure of the finite-depth search for the first million or billion candidate positions would not exclude an infinite-depth match at some later one.

For the last row one can use the even-orbit alternative for the [suffix beginning at 1](suffix_repeats.md). At the other end of the table the \(d=1\) statement concerns all blocks long enough to reach \(S(a)\), including those that do not determine the preceding letters back to the start of the word.

## 1. A scale-invariant return statistic

For \(y>0,\ z>0\), put
\[
                 k(y,z)=\max\{k\ge0:S^k(y)\le y+z\}.
\]
This is finite since \(S(x)>x\) for \(x>0\). A bounded \(k\) is equivalent to a bounded \(z/y\). Indeed \(S(x)\le2x\), and \(S(x)\ge x+\lfloor x/3\rfloor\) by the absence of triples, which is a uniform expansion factor above 1 for \(x\ge3\). Positions 1 and 2 have expansion factor 2.

Call (1) a repetition **with all phases** when \(\Theta(a)=\Theta(a+z)\). It then has matching phases at all positions of the two copies, including the exclusive endpoints. In fact on every finite phase list the update from one cut to the next is a permutation determined by the digit read, as in [the phase identities](phase_frequencies.md). Equality propagates both ways across matching letters. Equality of all the parities at a cut also gives equality of all the parities at its image by \(S\), by deleting the first coordinate.

Thus a repetition with all phases lifts to a repetition with all phases under
\[
  (a,y,z)\longmapsto\big(S(a),S(y),S(a+z)-S(a)\big).
\]
The orientations at the first run agree. The new right endpoint of the second copy is \(S(y+z)\) because both blocks have the same digit sum. The inequality in (1) persists by monotonicity, and **\(k(y,z)\) is unchanged** by strict monotonicity. Arbitrarily large endpoints with this same \(k\) follow from a single repetition with all phases.

Here is a converse, with an eventual statement about **every** repetition below a given bound.

**Rigidity lemma.** Fix \(B<\infty\). For all sufficiently large \(y\), every repetition (1) with \(k(y,z)<B\) has all phases.

**Proof.** Use an integer \(B\) by rounding up. Use the list \(72,79,109\) in [the two-cut proof](near_origin.md), with \(H=0\). Only the first comparison of (2) there is needed. Directly \(R(72)=109,\ P(73)=109\ge79+6,\ P(80)=120\ge109+6\), where \(P(x)=S(x)-1,\ R(x)=S(x)+1\). Since \(y\ge S(a)\), for \(y>72\) there is a choice of \(t,u\) equal to \(72,79\) or \(79,109\) and a height \(h\) with
\[
 R^h(t)<y\le R^h(u),\qquad a<P^h(t+1).
\]
The trimmed projection gives a later driver index \(p>t\) matching the digit at \(t\) and the first \(h\) parities. Its cut is \(S^h(p)=S^h(t)+z\). Also
\[
          S^h(p)<y+z<S^B(y)\le S^{h+B}(u+3).
\]
The last inequality uses \(R^h(u)+3\le S^h(u+3)\). Therefore \(p<S^B(u+3)\), independent of \(h\).

There are only finitely many possible pairs \(t,p\). For each pair either the phases agree forever, or they have a fixed first coordinate of disagreement. Since \(h\to\infty\) as \(y\to\infty\), only the former pairs remain. Deleting the first \(h\) coordinates gives equality at the cuts \(S^h(t),S^h(p)\). Both cuts are in the matching blocks. Invert the updates along the letters to their left to recover equality at \(a,a+z\). This proves the lemma.

## 2. Stabilization on every large interval of scales

Let \(\kappa_d\) be the least \(k(y,z)\) of a repetition (1) with all phases, with value \(+\infty\) for an empty set. The following discrete limit holds with no hypothesis:
\[
 \boxed{\quad
    \lim_{X\to\infty}\ \min_{\substack{(1)\\X\le y<S(X)}}k(y,z)
                         =\kappa_d .\quad}                          \tag{2}
\]
Here \(X\) is integer, and again an empty minimum is \(+\infty\).

If \(\kappa_d\) is finite, choose an attaining repetition. Its successive lifts have right endpoints \(S^j(y)\). For every \(X>y\) the first endpoint at least \(X\) is strictly below \(S(X)\). Hence the minimum is at most \(\kappa_d\), and the rigidity lemma rules out smaller values eventually. The minima actually become constant. If \(\kappa_d\) is infinite, apply the lemma separately at each finite \(B\). This proves (2).

Every bound \(k\) proved in [the early-position calculation](near_origin.md) or in Section 5 below therefore gives \(\kappa_d\ge k\) for the corresponding \(d\). It applies even to **short** repetitions with all phases. For instance any such repetition with \(y\ge S(a)\) must have \(y+z\ge S^{49}(y)\), without the endpoint threshold in the original bound.

## 3. Reducing a repetition to one digit or one cut

Take a repetition (1) with all phases and repeatedly take the trimmed derivative, stopping at an interval \([t,t+l)\) of length \(l=0\) or 1. Each step before stopping is on a word of at least two digits. Every such step shortens it. At a retained full run the change of color or the complete double identifies the corresponding cut in the other copy. In the last step with empty derivative the word is an unequal pair and one uses the cut between its digits. The corresponding driver cut \(p\) is strictly to the right of \(t\). Its first parity agrees by the orientation of the run. The remaining parities agree because the two physical cuts have matching infinite lists. Thus the projection preserves all phases, even in the empty case. A singleton gives a key return and the empty word gives a phase return. The only terminal case at \(t=0\) is a singleton, since \(W\) starts with 22 and every derivative of a nontrivial prefix retains the first digit.

Conversely suppose the indicated test is witnessed at \(p>t\) for a particular \((t,l)\). Integration with maximal flanks sends an interval \([a,b)\) to
\[
             [\max(0,P(a)),R(b)).                                   \tag{3}
\]
For an empty interval at a positive cut these are the two opposite colors on its sides. In general the final digit of the preceding run and the initial digit of the following run are forced by the orientations at the cuts. The same shift between corresponding run starts therefore works on the lifted interval, and the phase match propagates over it. When \(a=0\) omit the left flank in **both** copies. Repeated applications of (3) give repetitions with all phases.

The maximal interval after \(j\) such steps contains every interval that projected to \([t,t+l)\) in \(j\) steps. This follows from the inverse derivative rule that each end contributes at most one exposed singleton, and monotonicity. Thus this particular terminal test can generate (1) if and only if, starting from \(a=t,\ b=t+l\), some iteration of (3) satisfies \(S^d(a)\le b\) with \(a<b\).

## 4. The small integer calculation

Put \(D=S^d(a)-b\). Once \(D\le0\), the inequality persists. At a positive \(D\), after one lift,
\[
 \begin{aligned}
 D'&\ge S(S^d(a))-2^d-S(b)-1\\
   &\ge D+\lfloor D/3\rfloor-2^d-1 .
 \end{aligned}
\]
Indeed changing the starting index by one changes \(S^d\) by at most \(2^d\), and a block of \(D\) letters has at least \(\lfloor D/3\rfloor\) twos. Consequently a deficit of at least \(3(2^d+1)\) is a permanent obstruction. At \(d=1\) all \(t\ge30\) are immediately excluded since \(S(t)-t-l\ge\lfloor t/3\rfloor-1\ge9\). The larger \(d\) can only delete cases.

The [integer table](data/terminal_intervals.csv) proceeds to one or the other threshold. The case \(t=0,l=1\) is always admitted. The positive values of \(t\) admitted are

| \(d\) | \(l=0\) | \(l=1\) |
|---:|---|---|
| 1 | 1 through 8 | 1 through 10 |
| 2 | 1 through 4 | 1 through 4 |
| 3 | 1 through 2 | 1 through 3 |
| 4 | 1 | 1 |

For \(d>4\) the last row remains valid, since \(P(1)=1\) and \(R^j(1)\to\infty\). To see why the list simplifies further, any match with all phases on \([a,b)\) implies a phase return at each \(a\le t\le b\) and a key return at each \(a\le t<b\). Apply this also to its maximal lifts. Every entry above gives one of the tests in Theorem 1. For example at \(d=1\) the gap at 7 lifts to the interval \([10,12)\), which supplies the key at 10. At \(d=3\) the gap at 2 lifts to \([3,5)\), which supplies the key at 3. The last three columns of the integer table give an explicit number of lifts and target test for each admitted case. Every target itself is admitted. Together with (2) this proves Theorem 1.

## 5. Finite depth still gives a lower bound

For each admitted terminal interval in the second table, include \((0,1)\) as well. Put \(u=t+l\). At a test depth \(H\), search the beginning of \(W\) for a later position \(p\) matching the phase of \(t\) to depth \(H\), also matching the digit if \(l=1\). In [the comparison table](data/terminal_checks.csv) the first later cut \(S^H(p)\), or a verified lower bound if the search ends, is denoted by \(M_H\). Only when \(l=1\) does the seed bit of the displayed key restrict the search.

For each case find a \(k\) with
\[
                          M_H\ge S^k(R^H(u)+3).
\]
Take the least resulting \(k\) across all cases. Then **every** repetition (1) with \(y>\max R^{H-1}(u)\) over the same cases satisfies \(y+z\ge S^k(y)\). In fact the height \(h\) of the actual terminal interval must be at least \(H\), by the maximal endpoints. The proof of projection in Section 3 still gives matching phases to height \(h\) from the raw repeat, since every corresponding run color in the trimmed history agrees. Its marked terminal cut lies inside the block. Consequently
\[
 y+z\ge S^h(p)\ge S^{h-H}(M_H)
                  \ge S^k(R^h(u)+3)\ge S^k(y).
\]
The [summary](data/terminal_bounds.csv) gives the threshold from this calculation and the possibly larger endpoint at which the [prefix growth bounds](prefix_repeats.md) immediately give the displayed factor on \(z/y\). The exact condition on \(a\) in this calculation is \(S^d(a)\le y\).

[return_rigidity.py](return_rigidity.py) checks the finite table using only small forward sums for Section 4. It separately projects all qualifying pairs in a short uncompressed word, comparing their cut positions, seeds and phases at the calculated height. At 5,000 letters this gives 119,726 tests counting each eligible \(d\le4\). The estimates in Section 5 use the [early position scans](data/early_hits.csv), which include matches of the opposite seed as well. No finite bound obtained here establishes that \(\kappa_d\) is infinite.
