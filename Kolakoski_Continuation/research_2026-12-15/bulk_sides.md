# Two overlapping pieces of a smooth word

17 December 2026 · Proposed proof for review

Suppose we want to control digit balance in a **uniform word of length \(n\)** by examining only words that admit both right continuations. There are much fewer such words. This note gives a bounded multiplicity comparison in one direction and disjoint extensions in the other. It works at individual lengths.

Let \(\mathcal L_n\) be the smooth language of length \(n\), with \(\mathcal R_n\) its right-special subset. Write \(P(n),R(n)\) for their sizes. Use \(\Delta(v)=\#_2(v)-\#_1(v)\). The letter exchange makes its signed mean zero in either set. We are interested in the **absolute** bias.

**Theorem.** For \(n\ge2\),
\[
 \boxed{\quad
   \sum_{w\in\mathcal L_n}|\Delta(w)|^3
    \ \le\ 90 n\sum_{m=1}^{n-1}
                     \sum_{v\in\mathcal R_m} (|\Delta(v)|+1)^2 .\quad}       \tag{1}
\]
For every \(1\le m<n\),
\[
  \boxed{\quad
   \sum_{w\in\mathcal L_n}\Delta(w)^2\ \ge\
   (n-m)\sum_{v\in\mathcal R_m}(|\Delta(v)|-(n-m))_+^2 .\quad}               \tag{2}
\]
Thus concentration of the digit proportion about one half at every large length for the uniform smooth word is equivalent to the same assertion for the uniform right-special word. The [change test at individual lengths](bulk_equivalence.md) relates both to a two-digit statistic on the full language.

## 1. Two sides and an overlap

Use the [rectangle decomposition](coverage.md) with the [four nested intervals](profile_corners.md). Here are details to identify the two particular sides needed. Begin with \(e\) empty or a single letter, integrate once with both pads, then integrate another \(h\ge0\) times with both pads. Write \(c\) for either color, \(d=3-c\). After the first step split the word into three consecutive pieces \(X,I,Y\) as follows.

| \(e\) | \(X\) | \(I\) | \(Y\) | \(XI\) |
|---|---|---|---|---|
| Empty | \(d\) | Empty | \(c\) | \(d\) |
| 1 | \(d\) | \(c\) | \(d\) | \(dc\) |
| 2 | \(dc\) | Empty | \(cd\) | \(dc\) |

Keep track of the four cuts in the fully padded word. At subsequent steps a left cut \(i\) goes to \(S(i)\) and a right cut \(i\) goes to \(S(i)+2\), where \(S(i)\) sums the first \(i\) digits before integration. In particular \(I,XI,IY\) each receive their padded integrations in the surrounding phase. The left and right pieces remain nonempty. Their lengths change by the sums of their old digits.

For the resulting \(X,I,Y\), the words represented are exactly
\[
    w=X' I Y',\qquad X'=\text{nonempty suffix of } X,\qquad
                       Y'=\text{nonempty prefix of } Y .
\]
The choices are independent. This holds in the starting table, including both optional guards at \(e=2\). At subsequent steps each possible start \(i\) yields exactly the consecutive indices \([S(i),S(i+1))\), since a guard is compulsory at a 1 and optional at a 2. Consecutive starts give adjacent intervals. Reversal handles the right end. The entering color at a chosen subword is a known parity flip of the phase at the full word, so both choices occur. Successive trimmed derivatives recover the seed and all the choices. To recover the full phases, reconstruct from the top down, since the earlier choices determine these flips. This gives all smooth words of length at least two once.

**Side lemma.** Use just \(u=X'I\), before choosing \(Y'\). Over all the families and all choices of \(X'\), each nonempty right-special word occurs exactly **twice**, and only right-special words occur. The same statement holds for \(v=(IY')^{\rm rev}\) before choosing \(X'\).

In the starting table the first row gives both single letters, the second gives both unequal pairs, and the third gives both pairs and both single letters. These are the four right-special roots with multiplicity two. When \(XI\) is integrated, the left choices partition the shifted image of \(X\) exactly as above, while the right pad is always present. These are precisely the [right-special integrations](bulk_changes.md). The color at \(XI\) takes both values, and each right-special word beyond the four roots has a unique right-special parent and integration data. This preserves the multiplicity. Reversal permutes the starting records and the subsequent color lists, proving the other assertion.

At fixed \(n\), choosing one side within a family determines the other length. In particular a valid left side is used **at most** twice at that length. The side lemma also counts cases where a prescribed \(n\) is impossible. This distinction will be useful in bounding the overlap.

## 2. Controlling the middle

We have
\[
            \Delta(w)=\Delta(u)+\Delta(v)-\Delta(I).
\]
Write \(E\) for the double sum on the right of (1), without \(90n\). Each of the first two terms has sum of absolute cubes at most \(2nE\), by the side lemma. For a family contributing \(M>0\) words at length \(n\), set \(a=|\Delta(I)|\). We have \(M\le\min(|X|,n-1-|I|)\). For \(1\le i\le M\) put \(u_i=(\text{last }i\text{ letters of }X)I\). All have length below \(n\). Even if a given \(u_i\) cannot be completed at length \(n\), its term is available in the side lemma.

For each \(i\), we have \(|\Delta(u_i)|+1\ge a+1-i\). If \(M\ge a\), the sum of squares is at least \(\sum_{j=1}^a j^2\ge a^3/3\). If \(M<a\), the average on the first \(M\) terms of the decreasing ramp \(a^2,(a-1)^2,\ldots,1\) is at least \(a^2/3\). In both cases \(Ma^3\) is at most \(3n\) times the sum of squares. Hence the middle term costs at most \(6nE\), after applying the side lemma. Finally \((r+s+t)^3\le9(r^3+s^3+t^3)\) for nonnegative reals gives \(9(2+2+6)nE=90nE\), as asserted.

## 3. Disjoint extensions

From each \(v\in\mathcal R_m\), prepend one digit at a time while staying right special, choosing one of the available digits deterministically. Existence follows from the [extension identity](complexity.md). At any fixed length \(t\ge m\) these paths remain distinct, since their suffixes distinguish them.

In the full language mark one right extension of every word as the continuing one, preferring 1. Every right-special word also has the other extension, a 2, which starts a new path. From the chosen right-special descendant at each length \(t=m,\ldots,n-1\), append that 2 and then follow continuing edges to length \(n\). These words are all distinct. The last new path edge recovers \(t\) and the right-special word at that length. Taking its suffix recovers \(v\). The word at length \(n\) contains \(v\), so its discrepancy magnitude is at least \((|\Delta(v)|-(n-m))_+\). This proves (2).

## 4. Consequences for a uniform word and a weighted sample

Write \(U_n,V_n\) for the respective means of \((\Delta/n)^2\) in \(\mathcal L_n,\mathcal R_n\). We have \(R(2m)\le8R(m)\) for \(m\ge1\). Indeed \(R(k)\) is two plus the number of nonempty strong words shorter than \(k\). A padded integration increases length by a factor of at least \(4/3\), using the absence of triples. Three steps more than double it. The first three levels beyond the empty word have \(2+4+8=14\) members, and later levels contribute at most \(8(R(m)-2)\) below \(2m\). Thus \(P(n)\asymp nR(n)\) by summing \(P(i+1)-P(i)=R(i)\).

If \(V_m\to0\), the double sum \(E\) is \(o(n^2 P(n))\), by splitting off bounded lengths and using \(\sum_{m<n}R(m)\le P(n)\). Hence (1) gives vanishing normalized third absolute moment, implying \(U_n\to0\). Conversely, for any fixed \(\epsilon\in(0,1)\) take \(n=m+\lceil\epsilon m/2\rceil\). A positive fraction with \(|\Delta(v)|\ge\epsilon m\) forces \(U_n\) bounded below by (2) and \(P(n)=O(mR(m))\). This proves the equivalence.

It also holds along any common sequence of parameters \(s\downarrow d\) in the [weighted sample](bulk_changes.md), with weights \(n^{-s-2}\) on all words and \(n^{-s-1}\) on right-special words. In fact multiply (1) by \(n^{-s-5}\), sum in \(n\) and use \(\sum_{n>m} n^{-s-4}=O(m^{-s-3})\). The extra 1 in the squared term costs \(O(1)\) after using \((a+1)^2\le2a^2+2\), and \(Z_R/Z_L\to d+1\). For the converse use (2) at the same \(n(m)\) as before. The map is injective, and the unnormalized mass in the full experiment of the resulting high-bias words is at least a fixed multiple of the corresponding right-special mass, apart from bounded lengths. Those have vanishing normalized mass. This proves the weighted assertion.

The [direct checker](verify_overlaps.py) verifies the two-to-one assertion on both sides, the entire word partition and the moment comparisons. Through length 64 it recovers 82,148 distinct words of lengths 2 to 64. The [moment table](data/bulk_balance.csv) records both unnormalized sums of squares.
