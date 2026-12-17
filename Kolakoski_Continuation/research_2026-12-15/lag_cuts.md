# Exact returns from sparse cuts of the classical sequence

16 December 2026

In the [height-31 search for first occurrences](appearance.md), 109,582,353,885 digits of the driver \(W=221121\ldots\) were scanned. The lag-16 search described here uses both endpoints strictly inside that interval, at zero-based indices \(a,b=a+16\). Its upper limits on the number of matches concern this interval only. Each positive answer is a witness in the infinite word. For the consequences over **all** positions see [the minimum lag table](returns.md).

## 1. Recovering additional entering colors

Write \(S(t)=\sum_{i<t}W_i\). Bit \(j\) in the list at the cut \(t\) is \(1-S^j(t)\bmod2\), with 1 meaning color 2. The stored key \(k_h(t)\) consists of these \(h\) bits shifted up one place and seed bit \(W_t-1\) in place zero. If \(p=S(t)\), then \(W_p=2-(t\bmod2)\). Hence
\[
      k_h(p) \bmod 2^h = \lfloor k_h(t)/2\rfloor,\qquad
      \lfloor k_h(p)/2^h\rfloor=1-(S^h(t)\bmod2).
      \tag{1}
\]
Each further application of \(S\) along this orbit supplies another bit of the original list. All lengths and indices in these tests are integers.

[The replay](first_replay.cpp) tests every \(b\ge16\) by comparing the **full** keys, retaining the last 16 keys across boundaries. For each match it saves the literal 17 digits and puts \(S(b)\) on a list of future cuts. The [orbit recorder](lag_lifts.hpp) processes those cuts by the same rule, inserting a further query every time. The [520 visits](data/lag_orbits.csv) cover the 171 original pairs and their later endpoints until the next index would fall outside the scan. The final row gives the stopping index and its image, with the second field set to zero. [The first check](verify_lags.py) verifies overlap of the keys and checks the isolated prefix \(2^{30}\) against the earlier [direct lag scan](data/native.csv).

Independently, [the checkpoint reader](sum_queries.cpp) starts at the nearest preceding sparse height-31 cut for each requested index and advances the driver. The [691 checks](data/lag_cuts.csv) cover both endpoints and every later visit. The 31-level lengths of the intervening words agree with the differences of the recomputed positions. This also tests the final bit in (1) at each intermediate cut, and supplies that bit for the last cut, where the next driver index is too large. Two choices of dictionary size and driver skip length gave the same values. [The small input](data/lag_queries.csv) is enough to recompute those intervals.

## 2. Only finitely many possible completions are needed

For equal endpoint seeds let \(L_j\) be the length of the intervening word \(W[a:b]\) after \(j\) integrations, using the colors at \(b\). Up to the first odd length these are the colors at \(a\) as well. The first odd \(L_m\) gives the **greatest matching height** \(m\). Indeed the colors agree through bit \(m-1\), then the difference of the two cut positions \(S^m(b)-S^m(a)\) is odd.

The last color cannot affect a length. If \(L_{j-1}\) is even, changing the penultimate color complements the entire row at level \(j-1\). The two values of \(L_j\) then sum to \(3L_{j-1}\) and have the same parity. Thus, assuming earlier tests have passed, \(j-2\) entering bits suffice to decide the parity of \(L_j\). [The search](lag_cuts.py) branches on the next unknown bit only when needed. This finite tree terminates for every case encountered. The [resulting possibilities](data/lag_ceiling.csv) are an upper bound on the actual possibilities, since they allow arbitrary continuations without imposing the infinite word.

Only two 17-digit words occur among the 171 hits. Of these, 92 are \(22112112212112122\) and 79 are \(22121121221121122\). With the information so far, 170 pairs have a unique last height. For the remaining pair, \(a=106\,767\,878\,814\), the list at \(b\) starts with 32 known bits representing \(3317716579\). The possible last heights are 35, 36 and 37. Exhausting also the penultimate choice with [a streaming decoder](fixed_witness.cpp) gave the same answers. At this stage 196 expansions cover all pairs and the necessary continuations.

## 3. Moving the checkpoint interval forward

Fix \(h=31\). At a cut \(t\) store its index, the coordinate \(u=S^h(t)\) and the shifted colors \(\phi=k_h(t)\mathbin{\&}(-2)\). At the new index \(d=S(t)\), (1) determines all the new colors, including the last one, from \(\phi\) and the parity of \(u\). Between neighboring cuts \(t<t'\), expand the original \(W[t:t']\) once with starting color \(2-(t\bmod2)\). This gives exactly \(W[d:S(t')]\). Summing its height-\(h\) tile lengths in the new orientation gives
\[
                   S^h(S(t'))-S^h(d).
\]
The computed exit colors must agree with the independently projected colors at the next cut. The absolute position at the new first cut is known if the old interval is \([T,S(T)]\), since the old last cut is the new first cut. This argument iterates. It supplies exact positions in successively larger ranges with the same number of checkpoints.

[The extension code](extend_cuts.cpp) uses
\[
 T=72\,981\,124\,181,\qquad b=106\,767\,878\,830,\qquad S(T)=109\,471\,694\,522 .
\]
These three original cuts are among the 691 positions in §1. It inserts them in the original partition before expanding. It also checks the previously known last cut at index 109,582,353,885 in the overlapping part. The two new interior coordinates are \(S^{32}(b)\) and \(S^{33}(b)\). The parity of the first determines the next bit and that of the second determines one more. This resolves the finite ambiguity of §2. The [test suite](smoke.py) compares three successive passes on small, irregular intervals with literal prefix sums at every generated checkpoint.

~~~sh
python3 -B verify_lags.py
python3 -B lag_cuts.py --bin build/sum_queries --depth 22 --jump 19
# The full height-31 checkpoint file is generated by first_after.
build/extend_cuts 31 series/33.cuts data/lag_cuts.csv \
    72981124181 106767878830 109471694522 2 > lifted.csv
python3 -B lag_paths.py --raw lifted.csv --bin build/fixed_witness
build/fixed_witness 2212112122112112 37 46057674339 --odd
~~~

The last command checks one instance without a phase permutation table. It generates the digits of each integration as a stream and requires the first odd length to be exactly the last reported one.

## 4. Complete classification in this prefix

The two [new coordinates](data/lag_lifts.csv) are
\[
  S^{32}(b)=46\,063\,900\,944\,802\,456,\qquad
  S^{33}(b)=69\,095\,851\,434\,681\,437 .
\]
Thus the next bits are 1 and 0, in order. The low 34 bits of the phase are \(7612683875\). For the intervening word \(2212112122112112\), the last even length is \(15\,320\,124\) at level 34 and the next length is \(22\,979\,785\). The uncertain pair therefore stops at height 35. [The verifier](lag_paths.py) tests all completions up to the bound from §2, including the penultimate choice. With the two additional bits it uses 184 trials. All agree with the streaming implementation. The [record](data/lag_results.csv) includes the range of possible first odd lengths where only the parity is fixed.

| Height \(h\) | Pairs agreeing at height \(h\) | Pairs stopping at \(h\) | First agreeing index \(a\) |
|---:|---:|---:|---:|
| 31 | 171 | 94 | 591,396,796 |
| 32 | 77 | 37 | 591,396,796 |
| 33 | 40 | 24 | 591,396,796 |
| 34 | 16 | 7 | 2,356,941,102 |
| 35 | 9 | 6 | 16,600,677,500 |
| 36 | 3 | 3 | 16,600,677,500 |
| 37 and higher | 0 | 0 | — |

The three starting indices at height 36 are \(16\,600\,677\,500\), \(28\,849\,219\,048\) and \(72\,981\,124\,165\). For \(K=1W\), add one to all indices and the prefix length. The exceptional possible pair starting at zero fails already at height 5 since \(S_K^4(16)=1+S^4(15)=81\) is odd. Beyond the searched prefix, whether there is a lag-16 match at height 37 remains open here.
