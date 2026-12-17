# Measuring forward repetitions at six lengths

17 December 2026 · Exact finite census

Use the [single count test](single_count.md). At depth \(N\) take the first \(D_N=2\cdot3^N\) starts in \(W\), and stop at the first singleton after \(N\) trimmed derivatives, or at the cap
\[
                   n=\lfloor s(3/2)^N\rfloor,\qquad 1\le s\le6 .
\]
Denote the uncapped stopping string by \(C_N\). All starts include themselves as matches. The denominator is the number of **starts**, including those whose strings pass the end of the sample.

## 1. Two ways to average

If a word occurs \(m\) times it contributes once to the number of distinct words when \(m>0\), and \(m^2\) to the sum of match counts over the starts. Thus at a uniform start
\[
        E T_N=\frac{\sum m^2}{D_N},\qquad
        E(1/T_N)=\frac{\#\{m>0\}}{D_N}=a_N.
\]
The reciprocal of the second quantity is the mean multiplicity at a **uniform distinct observed word**. The theorem uses the first sampling rule.

At depth 28 the census uses 45,753,584,909,922 starts. All 1,165,099,248,314 possible strings of the first length occur. The next cap leaves 143,143,923,942 of its possible strings unobserved.

| Scale | Digit cap | Distinct observed | Mean | Peak | Full (%) |
|---:|---:|---:|---:|---:|---:|
| 1 | 85,222 | 1,165,099,248,314 | 47.49366257 | 133 | 0.0000 |
| 2 | 170,445 | 7,482,804,408,228 | 8.08722138 | 30 | 0.0000 |
| 3 | 255,668 | 18,562,316,153,695 | 3.36227814 | 18 | 18.1347 |
| 4 | 340,890 | 28,197,547,823,491 | 2.07921332 | 14 | 92.0604 |
| 5 | 426,113 | 28,923,346,231,877 | 1.99983173 | 11 | 100.0000 |
| 6 | 511,336 | 28,923,346,231,877 | 1.99983173 | 11 | 100.0000 |

Here “full” is the percentage of sites reaching \(C_N\) before or at the cap. The maximum is over starts, including the original. Equality of the last two rows is exact because both cap lengths allow every \(C_N\). The uncapped observations at a fixed depth have equal reference probabilities. The fixed-length observations usually have a mixture of them.

Here is the comparison between scales 1 and 6 over the last six depths. The two columns headed by \(a_N\) give the fraction of distinct stopped strings among the starts.

| \(N\) | Mean (1) | \(a_N\) (1) | Mean (6) | \(a_N\) (6) |
|---:|---:|---:|---:|---:|
| 23 | 47.4683283 | 0.0254755 | 1.9993982 | 0.6321923 |
| 24 | 47.4740184 | 0.0254737 | 1.9995957 | 0.6322230 |
| 25 | 47.4822062 | 0.0254700 | 2.0000244 | 0.6321204 |
| 26 | 47.4890691 | 0.0254667 | 1.9999934 | 0.6321178 |
| 27 | 47.4900495 | 0.0254661 | 2.0000648 | 0.6320763 |
| 28 | 47.4936626 | 0.0254647 | 1.9998317 | 0.6321548 |

For comparison, consider \(D_N\) independent draws from probabilities \(v/D_N\) on the same possible strings, with the weights \(v\) below. The expected mean multiplicity in such an experiment is
\[
        1+(1-1/D_N)\frac{\sum v^2}{D_N}.
\]
This is a reference calculation. The observed strings in \(W\) overlap and the sites are fixed. There is no independence argument here. In particular, fitting a model for the histogram of the last few rows would not establish the growth condition of the theorem.

## 2. Why there is a short enumeration

Use the shifted tiles and slots of the proof. The reference weight of a string is the number of depth-\(N\) slots producing it. To account for all possibilities, one can start with any smooth row, expand it with any chosen sequence of colors, and use any position in the image of a digit. Only rows with a prescribed finite number of integrations are needed here. Every digit, pair and triple used at the top can be taken inside \(W\), away from its initial boundary. The integrations can be performed in either entering color at each stage. The one-sided run-length row remains the preceding row, so all the local derivative tests apply.

Here are the details behind the enumeration. All endpoints are exclusive at the right. In a depth-\(j\) shifted tile beginning at \(P^j(i)\) put
\[
      L=P^j(i+1)-P^j(i),\qquad
      A=Q^j(i+1)-P^j(i),\qquad B=Q^j(i+2)-P^j(i).
\]
Write \(a,b\) for the top digits at \(i,i+1\). If \(a\ne b\), set \(C=Q^j(i+3)-P^j(i)\). At a start with offset \(o\) in this tile, the \(j\)-th derivative first reaches the lengths 1, 2 and 3 at \(A-o,B-o,C-o\), respectively, by the boundary test. When the first two digits are equal, their derivative already retains one digit. When unequal, their derivative is empty and adding the third gives a singleton, since the word is either \(aba\) or \(abb\).

The shortest prefix retaining one digit after \(j\) steps and the depth-\(j\) slot determine each other. In one direction use the construction in §1 of the proof. For the other, differentiate while recording the entering color of the first retained run and whether a left singleton was dropped. Track the ordinary cut at the retained digit, beginning with the last singleton. It lies a distance \(r\ge0\) **after** the start of the retained word, starting with \(r=0\). Descending one integration, replace \(r\) by the sum of the first \(r\) digits of that word plus the left singleton flag. The color at the tracked cut is the recorded color flipped when \(r\) was odd. This gives the final ordinary cut relative to the observed start, together with all ordinary entering colors. To find the difference from the shifted cut, start with an empty intervening word. Each time, integrate the intervening word with its end color known at the ordinary cut, then prepend the opposite of its first entering color. For the empty word use the color at the cut. Color transport over a word is invertible. This produces the intervening word at the next level, and the color at its beginning before prepending is the shifted entering color. Subtract the final ordinary gap from the length of the intervening word to recover \(o\).

The prefix retaining two digits likewise determines both its slot and the next digit. Given the slot and next digit it is reconstructed by integrating the pair with the same endpoint rules. Crucially there is only **one** possible continuation in between thresholds until the next branching letter. To see this directly, compare the two lifts from \(a1\) and \(a2\). Initially they differ only at the last digit. At each integration their identical initial parts lift identically, with identical left guards. At the end a 1 gives a run of one plus a right guard, while a 2 gives two copies of the same color. Their lengths agree and they still differ only on the last digit. The same argument applies from \(ab1\) and \(ab2\). These comparisons justify all intermediate caps.

## 3. Adding the lengths without writing the strings

For each slot at each \(0\le j\le N\) use the following disjoint cases. The integer \(v\) counts depth-\(N\) slots. It need not equal the number of observed starts.

| Depth | Condition | \(v\) |
|---|---|---:|
| \(j=N\) | \(A\le n+o\) | \(1\) |
| \(j<N\) | \(A\le n+o<B\) | \(3^{N-j}\) |
| \(j<N\) | \(a\ne b,\ B\le n+o<C\) | \(2\cdot3^{N-j-1}\) |

In the last row the unequal pair is known. A shifted integration of a digit in entering color \(c\) first gives the opposite color. This first child is followed by a different digit, whether or not it has a sibling. The optional second child has the same color as the next first child. Thus two of the three refinements give the unequal pair and the remaining one the equal pair. The stopping test is exhausted because the next singleton has already been reached for all other larger caps. Every allowed choice in this counting rule is realized in a row at the relevant finite height by choosing any of the corresponding lifts.

The three thresholds can be computed without a neighbor search. Write \(R_j=A\). At fixed entering colors this does not depend on the seed. At depth zero \(R_0=1\). At the first step of a deeper tree the interval extends from \(S(i)-1\) to \(S(i)+2\). Its first two letters are the opposite of the entering color and then the entering color. Sum their shifted widths at the remaining depth and add \(R\) at the transported colors after those two letters. This gives the recursion. Hence \(B=L+R_j\) with the second term at the colors just after the current digit. To get \(C\) use the additional width and transport through the forced opposite digit \(b\).

The program scans the top tiles once. Moving to the next lower depth replaces each observed tile by its one or two children with the corresponding multiplicities. It keeps the equal and unequal cases separate. The last partial tile is split exactly. Site zero is the final offset of the tile immediately preceding \(P^j(1)=1\). Its seed is 2 and the outgoing colors are all 1, since these are the entering colors at index 1. This determines the type uniquely by backward color transport. At each depth and cap the ranges of offsets in the table are integer intervals. Intersecting them with the counted pieces gives the histogram. The program exits a level loop only with both sums \(\sum m=\sum v=D_N\) checked.

## 4. Reading and checking the files

The [histogram](data/capped_hist.csv) counts strings in each bin, including multiplicity zero. Its “split” column selects the last case in the table when set to one. The [summary](data/capped_words.csv) lists the number of possible strings, distinct strings observed, words seen once, maximum multiplicity, sum of squares and numbers reaching \(C_N\). Its last two columns give \(\sum v^2\) and \(\sum|m-v|\), respectively.

The [standalone check](verify_single_count.py) builds the actual strings at small depths, compares the shifted cuts with the ordinary run sums, and uses exact fractions to check the counting and square estimates. The [native program](capped_words.cpp) and its local header enumerate the larger tables. A [separate verifier](verify_capped_words.py) in the complete edition also compares the possible classes with the mass spectrum of ordinary words, the rows reaching every \(C_N\) with the independent stopping census and the raw coverage with first-appearance records. The integer counts are finite observations. No uniform bound on \(T_N\) is claimed.
