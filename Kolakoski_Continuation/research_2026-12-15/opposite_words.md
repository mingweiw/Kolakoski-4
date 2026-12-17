# First repetitions at an odd shift and first complementary pairs

16 December 2026

Use \(W=221121\ldots,\ K=1W\), positions starting at zero, and \(D=2\cdot 3^{33}=11\,118\,121\,133\,111\,046\). For each length \(n\) the following two searches minimize the second start \(b\), allowing any \(0\le a<b\) and allowing overlaps.

* **Odd shift.** The two length-\(n\) blocks agree, and \(b-a\) is odd.
* **Complement.** The length-\(n\) blocks are interchanged by \(1\leftrightarrow2\). The displacement is unrestricted.

These are the two finite tests suggested by [the morphicity criterion](complement_criterion.md). It would suffice for **nonmorphicity** that either kind of pair have unbounded lengths anywhere in the infinite word. No assumption on how quickly they must occur is needed.

**Records inside the first \(D\) digits of \(W\).** The first start of each displayed pair is a witness. The second start is the earliest possible for that length. Add one to both starts for the corresponding record in \(K\).

| Search | Greatest length | Earlier start | Earliest second start |
|---|---:|---:|---:|
| Equal at an odd shift | 1,091,958,409 | 3,484,264,169,199,252 | 5,026,978,404,986,403 |
| Complementary | 1,637,939,331 | 5,226,396,255,429,384 | 7,540,467,609,089,985 |

The first row happens to attain the [unrestricted repeat record](first_collisions.md). Therefore any rule deciding the parity of a position from the following digits, starting at that position, would need at least **1,091,958,410 digits**. The second row attains the complementary record by expanding the first. This pair already gives the earliest complementary pair of length one billion, and its last matching site finishes at prefix length \(7\,540\,469\,247\,029\,316\) for the full record.

~~~sh
python3 -B first_repeat.py --kind odd 1000000000
python3 -B first_repeat.py --kind complement --prefix 11118121133111046
python3 -B first_repeat.py --kind complement --word K 1000000
~~~

## 1. From a repeated word to its complementary expansion

Take a word of length \(n\ge2\) in \(W\) starting at \(a\) and \(b\) with \(b-a\) odd. Write \(S(p)=\sum_{i<p}W_i\) and \(l=S(a+n)-S(a)=S(b+n)-S(b)\). Its complete runs at \(S(a), S(b)\) form a complementary pair of length \(l\). The next digit can always be added. The preceding digit can be added if \(a>0\). For \(a>0\) this gives
\[
                 S(a)-1,\qquad S(b)-1,\qquad l+2              \tag{1}
\]
as the two starts and length. For \(a=0\) in \(W\) use \(0,S(b),l+1\). In \(K\) increase both starts of (1) by one. For \(a=0\) use \(0,S(b),l+2\) in \(K\), since the initial extra 1 is complementary to the 2 preceding the double 11.

Conversely take any complementary pair in \(W\) of length at least five. Its trimmed derivative is the same word in the two run-length rows, at opposite parities. The runs retained in the derivative are complete, and the two discarded flanks cost at most one site each. Thus at least two runs survive, and (1) or the origin case contains the original pair. The same argument for a pair starting at zero in \(K\) first discards the initial 1. Here the remaining block starts with a complete 22 (and its complement with 11), so even at length five at least two runs survive. The searches handle lengths up to four directly.

For equal words, use the [initial collision argument](first_collisions.md) and keep all candidates with odd displacement. Extending to the maximal flanks at fixed terminal cuts does not change the displacement. Increasing the extent in the driver also enlarges the complementary expansion and preserves its displacement **for the given two copies**. In particular the raw starting coordinates of the new enclosing expansion are no later. We use all candidates, since different driver words of the same length can have different digit sums. A table giving just one earliest pair per driver length would lose information.

## 2. Reusing the phase search

The [original list of collisions](data/initial_pairs.csv) includes the two driver cuts \(t,p\) at height \(h\), the literal positions \(S^h(t), S^h(p)\), the two keys and the maximum flanks for a gap or a singleton. For equal words the physical displacement is \(S^h(p)-S^h(t)\). This determines the odd test with no further digit generation. For complementary words take the surviving odd candidates in \(W\) and apply (1) and the origin conventions. Here the required sums can have 17 digits. For efficiency the test \(4\lfloor b/3\rfloor-1\ge D\) discards candidates whose expansions cannot start within the prefix. This uses only the absence of triples.

For targets \(x\) with \(S(x)\) needed we pair saved checkpoints of the two simultaneous expansions
\[
                  u=S^{30}(t),\qquad v=S^{31}(t)=S(u).
\]
Take the largest checkpoint \(u\le x\) and use its recorded 31 colors at \(t\). Read the driver from \(t\), skipping complete 30-tiles up to \(x\); their 31-tile lengths give their digit sums. For one partial tile descend the run tree, adding the sums of complete left children passed. [The C++ reader](sum_queries.cpp) generates the driver from the beginning via a further row of complete tiles so it need not store all the preceding digits. Only the selected [paired checkpoints](data/opposite_queries.csv) and [requested sums](data/opposite_sums.csv) are needed to replay the evaluation.

For a truncated phase scan let \(x\) be its last tested later literal cut. An untested cut is at least \(x+1\), and lies strictly before the end of the repeated block. The complementary expansion has the corresponding later cut strictly before its end, beyond \(S(x)\). As in the [unrestricted search](first_collisions.md), let \(U_h\) bound the length of any word of height \(h\) in the smooth language. Check that the odd table supplies length \(U_h\) by prefix length \(x+1\), and the complementary table supplies \(U_{h+1}\) by prefix length \(S(x)+1\). For \(K\) add one to the tested length. There is no need for a test when the omitted cuts lie outside the entire prefix. These checks exclude every improvement from the omitted part. At a full height with no collisions, higher equalities in the driver are also excluded by truncating the color lists.

The original scan cutoff suffices except at a few low heights. The [extra pairs](data/extra_pairs.csv) use twice the original ordinal cap at heights 5, 19 and 23. All originally reported pairs within these levels reappear. The [stopping tests](data/opposite_checks.csv) distinguish an exhaustive level from one where the upper bound is needed. In both searches the resulting candidates are sorted by second start, clipped at \(D\), and retained when they raise the length record. This gives the entire step functions in [the odd table](data/odd_collisions.csv) and [the complement table](data/bar_collisions.csv).

## 3. A digit comparison independent of the record search

For the last row above, the repeated words come from a gap at height 48. Expand the same gap one level further, starting with the actual 49th color at the earlier cut. This gives one stream. At each of the two predicted literal positions in \(W\), start again from the preceding stored checkpoint at height 31, and again at height 33. These are four more streams. The two checkpoint lists were generated by separate scans. All five streams use the same run-expansion code.

[The comparison](verify_bar.py) consumed each stream in blocks of at most \(2^{20}\) digits. **All 1,637,939,331 positions agreed** after swapping the two digits in the later copies. Immediately to the left both copies have a 1, and immediately to the right both have a 2. This proves maximality at the given alignment. The argument for earliest occurrence and absence of longer pairs in the prefix is the separate exhaustion in §2. [The hashes](data/bar_checks.csv) use plain ASCII digits with no newline. Agreement was checked on the bytes themselves.

Run these from this directory after building with the Makefile. The first two checks need only the published files. The final two recompute the cut sums and stream the full pair using the extracted checkpoints.

~~~sh
python3 -B verify_complements.py --direct 500
python3 -B verify_bar.py
python3 -B verify_complements.py --bin build/sum_queries --depth 23 --jump 18
python3 -B verify_bar.py --bin build/window_stream
~~~

[The finite horizon lemma](best_line.md) proves that unless a finite substitution follows the runs, all sufficiently long prefixes of length \(N\) contain complementary pairs of length at least \(c(\log N)^{0.5849587}\). The finite data alone do not decide which case holds.
