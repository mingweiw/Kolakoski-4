# Predicting the next digit from a smooth word

16 December 2026 · Proposed proof for review

How often does the observed word leave a choice of next digit? Work in the **full smooth language** on \(1,2\), with the [canonical stationary law](renyi.md) \(\rho\). This provides a prediction experiment even if the classical Kolakoski sequence has no limiting frequencies. A word is *right special* if it admits both next digits. Set

* \(R_m\) equal to the probability that the first \(m\) digits are right special,
* \(p_m\) equal to the minimum probability of a wrong prediction of digit \(m+1\) from these \(m\) digits, and
* \(h_m\) equal to the conditional entropy of that digit in nats.

Let \(B_i,C_i\) be the lengths after \(i\) padded integrations from the empty word and a fair singleton respectively. Pad with one site at each end, opposite to the adjacent run, and choose fresh fair orientations. The first images of the empty word are \(12,21\). Write \(q=3/2\) and set
\[
 b_m=E q^{-\min\{i:B_i\ge m\}},\qquad
 c_m=E q^{-\min\{i:C_i\ge m\}} .
\]

**Theorem.** For all \(m\ge0\),
\[
 \boxed{\begin{aligned}
      R_m&=c_m,\qquad p_m=b_m/2,\\
      h_m&=\log(32/27)b_m+\log(27/16)c_m,\\
      3&\le(m+4)R_m\le5,\qquad
      6/5\le(m+4)p_m\le2.
 \end{aligned}}                                                    \tag{1}
\]
In particular one of the two padded trees alone gives each probability. **The error falls strictly from \(m\) to \(m+1\) exactly when there is a strong bispecial word of length \(m\)**, meaning a word admitting all four pairs of enclosing letters. The probability of a choice falls strictly exactly at lengths of neutral bispecial words, which admit three pairs.

The [sequential prediction theorem](sequential.md) treats the mistakes made along an entire ray. The [chain theorem](forced_chains.md) counts the distinct groups of consecutive windows that can occur between choices.

## 1. Two kinds of branch

Write \(H(v)\) for the number of trimmed run derivatives needed to reach length zero or one and \(e(v)\) for that terminal length. The canonical probability of the cylinder is \(3^{-H(v)}2^{-e(v)}\). In particular a forced continuation has unchanged mass. At a right special word the two conditional probabilities are

* \(1/2,1/2\) when \(e=0\), a tie, or
* \(1/3,2/3\) when \(e=1\), a skew split.

At the empty word and a singleton this follows by inspecting words of lengths one and two. A final double forces a change. If a word of length at least two ends in a single, appending the same digit passes 2 to its trimmed derivative, and changing digit passes 1. The cylinder masses on all three words scale by \(1/3\) from those at the derivative, proving the assertion by induction. On a skew split the branch of probability \(1/3\) increases \(H\) by one and retains \(e=1\). The branch of probability \(2/3\) increases \(H\) by one and changes \(e\) to zero. On a tie only \(e\) changes, from zero to one. The three rules follow also by uniqueness of the representation of the new mass.

Let \(U_m,V_m\) be the masses of ties and skew splits at length \(m\). Let \(S_m,N_m\) be the masses of strong and neutral bispecial words. By the [extension bijections](complexity.md) all bispecial words are in the two padded trees. At height \(i\) the strong words have mass \(3^{-i}\) per word, and the neutral words have mass \(3^{-i}/2\) per word. Thus
\[
 S_m=\sum_{i\ge0}q^{-i}\Pr(B_i=m),\qquad
 N_m=\sum_{i\ge0}q^{-i}\Pr(C_i=m).
\]

To count branch points one step later, prepend a letter. A suffix with a forced next digit cannot contribute. At a right special suffix with a forced left letter, the full conditional probabilities are unchanged. At the empty suffix, the tie becomes two skew splits of half the mass each. At either singleton, the skew split becomes one tie of relative mass \(2/3\) and a forced choice elsewhere. The same transfers hold at every padded descendant, because the four enclosing pairs correspond under differentiation with all masses scaled by \(1/3\). Consequently
\[
 U_0=1,\quad V_0=0,\qquad
 U_{m+1}-U_m=-S_m+\tfrac23 N_m,\quad
 V_{m+1}-V_m=S_m-N_m.                                            \tag{2}
\]
Summing the geometric series gives \(\sum_{l<m} S_l=3(1-b_m)\) and \(\sum_{l<m}N_l=3(1-c_m)\). So
\[
 U_m=3b_m-2c_m,\qquad V_m=3(c_m-b_m).
\]
Use \(R_m=U_m+V_m\), \(p_m=U_m/2+V_m/3\) and \(h_m=U_m\log2+V_m(\log3-\tfrac23\log2)\). The drops of error and of ambiguity are \(S_m/6\) and \(N_m/3\), respectively.

## 2. Bounding the hitting times

For either padded process write \(L_i\) for its length. The process \((L_i+4)q^{-i}\) is a martingale when the latest orientation is still hidden. Specifically the length is known before the most recent orientation is chosen, and the two orientations give complementary words. The singleton's orientation is initially hidden. For the empty start, \(B_1=2\) gives the correct first step. The conditional mean at the next step is \(qL_i+2\).

The absence of triples, grouping into consecutive threes, gives
\[
      \tfrac43(L_i+4)\le L_{i+1}+4\le\tfrac53(L_i+4).
\]
At the first \(i\) with \(L_i\ge m\), the value of \(L_i+4\) lies between \(m+4\) and \(5(m+4)/3\), including a possible stop at zero. This stopping time is deterministically bounded for fixed \(m\). Optional sampling with initial mass 4 or 5 gives the bounds in (1).

## 3. Exact values

The [table](data/prediction.csv) uses the common denominator \(D=2\cdot3^{33}\) for masses and errors. These are canonical probabilities computed from the two **full** trees, independently of any empirical count of occurrences in the prescribed word. The last two columns below are rounded.

| Past length \(m\) | Right special words | \(mR_m\) | \(mp_m\) |
|---:|---:|---:|---:|
| 100 | 396 | 3.881522 | 1.595285 |
| 10,000 | 1,048,576 | 4.322974 | 1.503643 |
| 668,428 | 1,073,743,736 | 4.095325 | 1.742957 |
| 1,000,000 | 2,147,483,648 | 4.115507 | 1.738365 |

For example \(p_{1000000}=19\,327\,352\,832/D\). The [integer verifier](verify_prediction.py) uses the strong and singleton histograms separately. In addition to (1) and (2) it checks the classification, the actual one-step transitions, and the error sums using all short smooth prefixes. The last supported index is the least length in the height-31 strong tree. A padded singleton at the same height is strictly longer than the corresponding padded empty word by the prefix coupling, so neither histogram needs any missing levels at these queries.
