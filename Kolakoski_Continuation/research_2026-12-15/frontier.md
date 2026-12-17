# The exact left extension threshold

15–16 December 2026

Suppose a copy of the block \(W[a:y]\) in the Kolakoski word \(W=221121\ldots\) has been found. How far must one read to be certain it has the same preceding letters, all the way to position 1? There is a sharp answer in the full smooth language. It gives a bound at every position in \(W\) and determining sharpness **in \(W\)** reduces to one explicitly specified search per scale.

We use zero-based positions and an exclusive endpoint \(y>a\ge2\). Let
\[
 S(x)=\sum_{i<x}W_i,\qquad P(x)=S(x)-1,\quad R(x)=S(x)+1,
 \qquad c_h=P^h(2),\quad e_h=R^h(3).
\]
These start with
\[
 \begin{aligned}
 c_h &: 2,\ 3,\ 4,\ 5,\ 7,\ 10,\ 15,\ 22,\ 32,\ 47,\ 70,\ldots\\
 e_h &: 3,\ 6,\ 10,\ 17,\ 27,\ 42,\ 64,\ 98,\ 149,\ 225,\ 339,\ldots .
 \end{aligned}
\]
Since \(S(2)=4\), \(c_h\) increases to infinity. In the notation of [the first extension theorem](suffix_repeats.md), \(c_h=A_h+1\) and \(e_h=a_{h+1}=b_{h+2}-1\).

**Theorem.** Choose \(h\) with \(c_h\le a<c_{h+1}\). The letters \(W[1:a]\) are forced before every copy of \(W[a:y]\) in every bilateral smooth row **if and only if**
\[
                         y\ge e_h+1.                                  \tag{1}
\]
At \(y=e_h\), the copy still forces agreement back through position \(c_h\), with exactly two possibilities for the letter at \(c_h-1\). Both are legal. If the letter agrees with \(W\), then the entire past to position 1 agrees. If it differs, the next letter at \(e_h\) must differ as well.

Consequently for **all** positive shifts in \(W\) the return sets of \(W[a:y]\) and \(W[1:y]\) are equal above this threshold. The failure of equality at \(e_h\) is established below for a finite range of \(h\). Whenever failure at \(e_h\) is witnessed, the same witness works for every smaller \(y>a\), and for every start \(a\) in that range with \(a<y\).

## 1. Immediate predecessors

For \(j\ge2\) let \(U_j\) be the first exclusive endpoint making the immediate predecessor of \(W[j:y]\) unique among bilateral smooth rows. If \(W_j=W_{j+1}\), then \(U_j=j+2\). Either predecessor is possible for one digit, but the first letter of a full double forces the opposite predecessor.

Otherwise \(j=S(t)-1=P(t)\), where \(2\le t<j\). Then
\[
                   U_j=S(U_t-1)+2,\qquad U_j-1=R(U_t-1).             \tag{2}
\]
Here is the edge argument. For \(y\ge j+2\) the first two letters differ. The second starts a run. Its first parent is at \(t\) in the original word. The trimmed derivative of the copy gives exactly the parent block \(W[t:g(y)]\), allowing an empty block. As in the [endpoint rules](suffix_repeats.md), \(g(y)\ge u\) precisely when \(y\ge S(u-1)+2\) for the \(u>t\) at issue. The last digit of the run just before \(t\) is already specified. Its run length 1 or 2 is exactly the choice of predecessor in the child. Thus both predecessors are possible if and only if both parent digits can immediately precede the retained parent block. To lift a parent occurrence, choose the color of the run at \(t\) to match the second digit of the child. A dropped final singleton requires only the first digit of the next run. This also works when the parent is empty. This proves (2) by induction and in particular gives finite \(U_j\) for every \(j\).

## 2. The record sites

We claim
\[
      U_{c_h}-1=e_h,\qquad
      U_j-1<e_h\quad(c_h<j<c_{h+1}).                               \tag{3}
\]
The first equality starts at \(W_2=W_3=1\) and follows from (2). Since \(c_1=3=e_0\), strict increase of \(S\) gives \(c_{h+1}<e_h\) for \(h>0\). Within the open interval of (3), a double starts at \(j\) only with \(U_j-1=j+1\le c_{h+1}<e_h\). Every other \(j\) has \(j=P(t)\) with \(c_{h-1}<t<c_h\), and (2) propagates the strict inequality. The initial open interval is empty. This proves (3).

It follows that \(\max_{2\le j\le a} U_j=e_h+1\). Above or at this endpoint extend the occurrence one digit at a time to the left. At \(y=e_h\) the same extension still works from \(a\) down through \(c_h\), after which there are two choices. Since both occur in the full smooth language, restricting the same two contexts also proves necessity below \(e_h\). A legal finite smooth word has a bilateral realization by the extension argument in [the complexity note](complexity.md). The assertion about the following letter follows from (1) with one more digit.

A consequence requiring no individual thresholds is the uniform sufficient condition
\[
                          n=y-a\ \ge 4.064\,a .                       \tag{4}
\]
Indeed \(c_{10}=70=e_6+6\), so \(c_{h+4}\ge e_h+6\) for \(h\ge6\) since six digits have sum at least eight. For \(c_h\ge354294\) use [the proved prefix bound](prefix_repeats.md) \(S(x)\le1.5001x\) four times. As \(1.5001^4<5.064\), \(e_h<5.064a\). Check the earlier cases directly. For \(a=1\) agreement back to position 1 already holds.

## 3. Locating actual failures

Set \(T_h=W[c_h:e_h]\). This is the word obtained from the single digit 1 at position 2 by \(h\) integrations, adjoining a single flank at each end at every step. Its trimmed derivative is \(T_{h-1}\) for \(h>0\). The agreement test in \(W\) has a simple description. Let \(\theta_h(p)\) list the parities of \(p,S(p),\ldots,S^{h-1}(p)\). All the positive shifts of \(T_h\) are
\[
 \left\{S^h(p)-S^h(2):
        \ p>2,\ W_p=1,\ \theta_h(p)=\theta_h(2)\right\}.              \tag{5}
\]
To get just the failures in (1) at \(e_h\), add the condition \(W_{p-1}=1\).

For (5) take trimmed derivatives of a copy, marking the cut above the original digit at 2. The seed and orientations are intrinsic by the [cut lemma](coverage.md). Conversely begin with the matching digit and equal entering colors. Integrate, adding the flanks. Each time the prescribed portion left of the marked cut has matching letters, so the color at the start of the whole retained portion is fixed as well. The mark moves from \(S^i(p)\) to \(S^{i+1}(p)\). There is always room for the added left digit, since the marked copy is strictly to the right of the initial occurrence. This proves (5). At a lift the preceding parent digit gives the length of the run ending in the added left flank. The two lengths give opposite preceding letters. Thus disagreement with the original past is preserved at every lift. At the seed it means \(W_{p-1}\ne W_1=2\), as claimed.

For example \(c_{13}=234,\ c_{14}=351,\ e_{13}=1152\). The critical block at 234 has 918 digits. The first driver with the other past is \(p=30964\), giving shift \(6029508-573=6028935\). For every start from 234 through 350 the endpoint 1152 therefore still allows a different past. Endpoint 1153 forces the whole extension.

## 4. Checks and queries

The [record table](data/frontier.csv) includes the first alternative shift when found, and an exclusion bound when the exact flag is zero. Each row is one interval of starts. The antecedent in (5) is nested in \(h\), so any actual witness at a higher height supplies an actual witness at each lower height. This observation concerns existence, and does not assert that the projected driver is the first one.

The [raw hits](data/frontier_hits.csv) give driver ordinal, physical cut, width and preceding driver digit, with a zero-width end marker. Through height 31 the [replay](first_replay.cpp) checks the third key during the independent first-arrival scan. Its sublist with preceding 2 must match the [second-key list](data/suffix_hits.csv) one tile earlier and with at least two driver letters in agreement. Above height 31 use [the two-height scan](wide_counts.cpp). A final marker there gives a lower bound on the position of the next cut. The small thresholds are computed literally and overlap the key search at height 13.

[The checker](frontier.py) also derives the critical words and their addresses from uncompressed digits, tests (2) and (3), and compares (1) with all permitted short left contexts. Query any start \(a\ge2\) within available memory using, for example,

~~~sh
python3 -B frontier.py --start 234
~~~

The threshold in (1) is unconditional in the full language. Its sharpness for all heights in the particular word \(W\) remains open.
