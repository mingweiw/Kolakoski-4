# Two 2s expanding side by side

17 December 2026 · A necessary test and a finite search

Begin with \(22\), keeping a cut between the letters. At each step read the **entire** word as run lengths, choosing a starting color 1 or 2 and alternating throughout. Move the cut to the end of the portion coming from the left. Let \(x_j,y_j\) be the two resulting words after \(j\) steps and \(m\) their digit average. Set \(q=3/2\).

For a starting height \(t\ge1\) and a prescribed sign \(\sigma=\pm1\), require
\[
   \sigma(m(x_j)-q)>0,\qquad \sigma(m(y_j)-q)>0\qquad (t\le j\le h).       \tag{1}
\]
The first \(t-1\) colors are arbitrary. A tie on either side fails. Let \(F_\sigma(t)\) be the first \(h\ge t\) for which no choices pass (1), with value \(\infty\) if they never run out. The finite tree criterion is exact. An infinite value is equivalent to a single sequence passing forever, since there are finitely many initial choices and continuation after them is unique when possible.

## 1. What an ordinary limit would require

Write \(W=221121\ldots\), \(K=1W\), \(S(n)=\sum_{i<n}W_i\) and \(b_j=S^j(1)\). If \(b_{j+1}/b_j\) converges to \(r\ne q\), then
\[
             F_{\operatorname{sign}(r-q)}(t)=\infty
                         \qquad\text{for every sufficiently large }t.   \tag{2}
\]
This applies, in particular, if the ordinary digit mean of \(K\) or \(W\) exists and differs from \(q\).

Indeed, use color 2 at every step. The lengths of the two words are \(b_j\) and \(b_{j+1}-b_j\), since \(S(1)=2\) and reading \(W\) with starting color 2 reproduces \(W\). The mean of each is the ratio of its next length to its present length. The second ratio is
\[
       \frac{b_{j+1}}{b_j}\,
       \frac{b_{j+2}/b_{j+1}-1}{b_{j+1}/b_j-1}\ \longrightarrow\ r .
\]
Here \(b_j\to\infty\) and \(r>1\) by the absence of triples. Thus both means eventually stay on the strict side in (2). In terms of \(d_j=2b_{j+1}-3b_j\), both \(\sigma d_j\) and \(\sigma(d_{j+1}-d_j)\) must eventually be positive.

An extinction proof for arbitrarily late starts on both sides would therefore identify any existing limit of these ratios. **Existence of an ordinary mean would still need proof.** Checking the specific all-2 path is quicker for the ordinary test alone. The larger search also applies to [stationary laws](sibling_laws.md) whose entering colors are unknown.

## 2. The computation

At step \(j\) try starting with 1, giving excesses
\[
           u=2\sum x_j-3|x_j|,\qquad v=2\sum y_j-3|y_j|.
\]
Starting with 2 changes both signs. If \(uv=0\) record a tie, if \(uv<0\) record a disagreement, otherwise choose the unique continuation making \(\sigma u>0\). Thus the full enumeration starts from \(2^{t-1}\) candidates per sign. It has no branch splitting thereafter.

The [ledger](data/sibling_signs.csv) includes every intervening height. The last two columns below are the first impossible heights, so the test is sharp within these trees.

| First required height \(t\) | Initial choices | Below \(F_-(t)\) | Above \(F_+(t)\) |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 5 | 16 | 5 | 5 |
| 10 | 512 | 13 | 13 |
| 15 | 16,384 | 26 | 26 |
| 18 | 131,072 | 31 | 35 |
| 20 | 524,288 | 37 | 39 |
| 21 | 1,048,576 | 38 | 39 |
| 22 | 2,097,152 | 45 | 42 |
| 23 | 4,194,304 | 45 | 42 |
| 24 | 8,388,608 | 45 | 46 |
| 25 | 16,777,216 | 46 | 52 |
| 26 | 33,554,432 | 48 | 52 |

For example, at \(t=24\), 422,852 choices tie, 4,013,166 disagree and 3,952,590 continue at the first check. For the plus sign only two continue through 45. Both fail by disagreement at 46. The two smaller excess ratios at 45 are each \(29/147072207\), in units of excess per digit. The corresponding distance of the nearer mean from \(q\) is half that.

The [implementation](sibling_signs.cpp) represents a key by an odd integer. Bit 0 represents seed 2. Bit \(i\ge1\) indicates that color \(i\) in the list is 2. It obtains both lengths and digit sums by [the tile recursion](sum_index.hpp) and uses the **exit** from the left tile as the entrance on the right. The trial with last color 1 has bit \(j\) clear. The ledger gives the counts tried, tied, in disagreement and continuing. Among survivors it maximizes
\[
                     \min(|u|/|x_j|,\ |v|/|y_j|)
\]
at that height, retaining the smallest key among maximizers. The columns called peak and length give this fraction without cancellation, choosing the left side on equality. An empty layer has fraction \(0/1\) and key zero.

For \(t>1\), reversing the full word and swapping the halves is a free involution on the tested histories. At the next lift use the last run color as the new first one. The first integration of \(22\) already distinguishes the two histories by the starting color. In particular the three counts are even. The [Python check](verify_siblings.py) tests this pairing by count, checks tree accounting at every height and literally integrates concatenated digit strings for smaller trees. In extended mode it compares every column over 10,822 trials through starting height 12. A second native scan with a smaller table agrees through starting height 14. See the [reproduction instructions](REPRODUCE.md#sibling-sign-test).

The [independent witness replay](sibling_replay.cpp) uses a different representation. Literally expand one digit with every possible list of 16 entering colors. Keep all intermediate lengths and final color settings. For a longer trajectory, first build the upper part of the pair literally. Then pass its digits through the short table, carrying every color through the join. This gives both lengths at every height up to two beyond the record. It checks the claimed side at every required height, the exact minimum ratio of the two excesses, the reversed history and the next step. Through starting height 26 this checked 511 maximizing histories and their reversals, including the last two survivors at height 51 in the positive test. Replaying these witnesses alone verifies attainability. It takes the full sweep to exclude other choices.

All these exclusions have a prescribed **first** height. Taking longer and longer final heights with a fixed early start does not address the quantifier in (2).
