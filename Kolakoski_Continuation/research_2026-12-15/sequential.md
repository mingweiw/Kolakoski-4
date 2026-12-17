# One-pass prediction on every smooth ray

16 December 2026 · Proposed proof for review

A predictor reads a ray from left to right. Before seeing each new digit it guesses that digit and then learns the true answer. It gets the whole past from its starting point, with no access to future digits. Use the most likely digit under the canonical law and choose any fixed rule based on the past in case of a tie. Write \(M_n\) for the number of mistakes in the first \(n\) guesses, including the first guess. Write \(H_n,e_n\) for the trimmed derivative height and terminal length of the observed prefix, taking both zero at the empty prefix.

**Theorem.** The same predictor on every input has the following properties.

* For every smooth word,
  \[
           M_n\le H_n+e_n=O(\log(n+1)).
  \]
  Choosing 1 in a tie gives equality at **every** prefix of \(W=221121\ldots\).
* On a canonical ray with probability one,
  \[
      \frac{M_n}{\log n}\longrightarrow\frac{2}{3\chi},\qquad
      \frac{M_n-\tfrac23 H_n}{\sqrt{2H_n/9}}
               \ \Longrightarrow\ {\cal N}(0,1),                   \tag{1}
  \]
  where the second assertion denotes convergence in distribution. The parameter \(\chi=\log(3/2)+J\) is the [canonical length growth rate](fair_speed.md). Centering uses the **observed** height. No quantitative rate of convergence of \(H_n/\log n\) is assumed.
* The predictor can use \(O(\log(n+1))\) bits of working memory and \(O(n)\) total elementary operations through time \(n\). In the time-homogeneous finite-state model, even on just \(W\), \(O(\log n)\) mistakes through time \(n\) require at least \(\log_2 n-O(\log\log n)\) bits of state. In the worst case over smooth words every deterministic predictor, with arbitrary memory, makes at least \(c\log n\) errors for some such word at each large \(n\).

These are statements about individual guesses. Recovering an entire length-\(n\) word given the number \(n\) takes at most \(2H_n+e_n\) actual binary choices in the explicit code below.

## 1. A bit followed by ternary choices

Each right special prefix has one of the two [splits](next_digit.md). The sequence of all decisions, with forced steps deleted, is as follows.

1. Start with one fair choice, the first digit.
2. At a skew split either take the less likely branch and go to the next skew split, or take the more likely branch and make a fair choice before the next skew split. Each of the three outcomes has conditional probability \(1/3\).

To verify this, a skew split raises the height by one. Its less likely branch ends at terminal length one. Its more likely branch ends at terminal length zero and hence the next decision is a tie. A tie restores terminal length one at the same height. A forced step preserves both integers. A branch is always eventually reached, since a bounded number of derivatives can describe only bounded lengths. Indeed \(n+2\le 2^{H_n}(2+e_n)\) by lifting the trimmed derivative, including two possible flanks at each step. Conversely the derivative of an \(n\)-letter input is a consecutive block of complete runs. The sum of its \(m\) digits is at least \(4m/3-2/3\), hence \(m\le3n/4+1/2\). The derivative strictly shortens each word of length at least two, proving \(H_n=O(\log(n+1))\).

In each ternary choice exactly two of the three possibilities cost a mistake. The less likely branch costs one. The more likely branch costs zero at its first step and at most one at the tie. For a prefix terminating in the middle of such a choice, that last unfinished choice has cost zero. So \(M_n\le H_n+e_n\). In particular if \(e_n=0\) and \(n>0\), the initial bit's potential cost is offset by the unfinished choice at height \(H_n\). Counting the actual decisions gives at least \(H_n+e_n\) and at most \(2H_n+e_n\).

The same description can be read directly from a ray \(x\). Let \(D^+x\) list its run lengths after discarding the first run if it is a singleton. For fixed initial digit \(a\) the three possibilities are
\[
  aa\ldots,\qquad a\bar a a\ldots,\qquad a\bar a\bar a\ldots,
             \qquad \bar a=3-a .
\]
They give, in order, a double with next derivative digit 2, a singleton with derivative digit 1, and a singleton with derivative digit 2. The first case is the less likely branch of the first skew split. After that split or the following tie, the next choice is read on \(D^+x\). Indeed the derivative then begins with its first digit, and each subsequent decision on the derivative passes back to the input bijectively, with intervening forced steps. This follows from the final-run rule in §3. Iterating proves the description for all choices. In particular \(D^+W=W\), so \(W\) always uses the less likely branch. This proves the equality assertion with the stated initial choice.

Given any deterministic predictor, an adversary can always cause a mistake at a skew split, choosing either legal branch as needed. Extend the ray arbitrarily at the other steps. There are exactly \(H_n\) skew splits by time \(n\). The deterministic lower bound \(H_n\ge\log_2((n+2)/3)\) proves the worst-case claim, including for a predictor that is given the horizon in advance.

## 2. Probability laws

The complete ternary outcomes are independent uniform draws under canonical sampling. The tie rule can depend on the preceding raw digits. The indicator of a mistake in the \(j\)-th complete ternary choice still has conditional probability \(2/3\) given all preceding choices. These indicators \(Y_j\) are therefore independent Bernoulli variables of mean \(2/3\). For all \(n\),
\[
                  \left|M_n-\sum_{j=1}^{H_n}Y_j\right|\le 1 .
\]
Only the initial bit and a possible final unfinished choice contribute, with opposite signs. The [fixed-origin law](threshold_paths.md) gives \(H_n/\log n\to1/\chi\) almost surely. The strong law gives the first limit in (1). For the second use the central limit theorem at \(k=\lfloor\log n/\chi\rfloor\). Replacing \(k\) by \(H_n\) in the **centered** sum changes it by \(o_P(\sqrt k)\). Indeed outside an event of probability \(o(1)\) the index lies within \(\delta k\) of \(k\). The probabilities of a centered change exceeding \(\epsilon\sqrt{k}\) in either direction are \(O(\delta/\epsilon^2)\) by the maximal inequality for independent centered sums. Send \(\delta\) to zero and use \(H_n/k\to1\). This argument avoids conditioning the Bernoulli variables on their random number.

There is an exact identity for the expectation. The process
\[
                       M_n-\tfrac23 H_n-\tfrac12 e_n
\]
is a martingale. At a tie the expected increase in mistakes is \(1/2\). At a skew split it is \(1/3\), the height rises by one and the mean terminal change is \(-2/3\). At a forced step none of the three variables changes. If \({\cal H}(n)\) is the canonical Shannon entropy of length-\(n\) words, the [cylinder formula](renyi.md) yields
\[
 E M_n=\sum_{m=0}^{n-1}p_m
   =\frac{2{\cal H}(n)}{3\log3}
     +\left(\frac12-\frac{2\log2}{3\log3}\right)E e_n .             \tag{2}
\]
Thus a logarithmic entropy deficit can be measured through cumulative prediction error up to a bounded additive constant. For instance boundedness of \(\frac{2}{3\log q}\log n-E M_n\) along a sequence tending to infinity is equivalent to [length regularity](word_entropy.md), with \(q=3/2\).

## 3. Implementation and memory

At each derivative store the last digit, one of four cases (empty, singleton, longer ending in a single, longer ending in a double), and six times the conditional probability of the next digit being 2. The last number is in \(\{0,2,3,4,6\}\). On a new digit at the bottom row apply the following updates upwards.

* At an empty word form a singleton and stop.
* At a singleton, repeating it creates the terminal digit 2 above. Changing it creates the empty terminal above.
* A final double requires a change and leaves the derivative unchanged.
* At a final single of a longer word, a repeat appends 2 above and a change appends 1 above.

On the way down, recompute only the affected conditional probabilities using these same alternatives. There are \(H_n+1\) records, each of bounded size. The number of changes is bounded by a constant times one plus the sum of all the derivative lengths, hence \(O(n)\) by the shrinking estimate above. A sequential stack with the current raw state on top suffices, using a second stack while updating. Each push and pop is a constant number of bit operations. The Python [reference implementation](predict.py) uses a list for the same transitions.

For the converse, a deterministic machine with \(B\) states and no external clock, on a stretch of correct guesses, moves according to the map that feeds it its own prediction. After at most \(B\) digits it cycles with period at most \(B\). A stretch of \(16B\) correct guesses would include a fifteenth power, excluded by the [elementary power argument](macro_repeats.md) on \(W\). With \(E\) mistakes we have \(n-E<16B(E+1)\). This gives the claimed lower bound, counting every state of the machine, even if the machine is selected for the horizon.

## 4. Reproducible examples

In the printed code the length comes first. Each 0 means a correct unforced prediction and each 1 a wrong one. The decoder knows when a prediction is forced, so those steps need no data. The record uses text for readability.

~~~sh
printf 221121221221121122121121221121121221 | python3 -B predict.py encode
gzip -dc data/million.txt.gz | python3 -B predict.py encode
python3 -B predict.py decode <<'EOF' | cmp - <(gzip -dc data/million.txt.gz)
1000000 0100010001111000000100001011101100011000010110011
EOF
~~~

The last example uses the [last-arriving million-digit word](appearance.md), with 49 decisions and 20 mistakes. The [first repeated million-digit word](first_collisions.md) uses 61 decisions and 15 mistakes. These are code lengths given the raw length. The cost of storing the latter has to be added for variable-length transmission.

The [finite checks](verify_sequential.py) compare the streaming rule with literal derivatives on the entire short language, exercise illegal extensions and recover the long examples. No assertion about ordinary frequencies in \(W\) is used.
