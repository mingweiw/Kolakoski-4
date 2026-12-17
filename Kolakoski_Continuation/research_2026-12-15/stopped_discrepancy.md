# A pair sum for every word and every cutoff

17 December 2026 · Proposed proof for review

Write \(W=221121\ldots,\ K=1W,\ D_j=2\cdot3^j\). Work with \(t=D_N\) starting sites of \(W\), numbered \(0,\ldots,t-1\). Count **ordered** pairs \(i,j\), including equal starts. Two elementary integers describe each pair.

* Write \(\lfloor i/2\rfloor,\lfloor j/2\rfloor\) in base three with \(N\) digits each. Let \(A\) be one plus the number of their common leading digits.
* Compare the two ordinary strings starting at \(i,j\). Different initial digits give \(B=0\). Otherwise take their common prefix, apply trimmed run derivatives until the length is at most one, and let \(h\) be the number of derivatives and \(e\) the final length. Set \(B=\min(N+1,h+e)\). One can stop comparing as soon as the common prefix reaches \(h+e=N+1\). In particular \(B(i,i)=N+1\).

The trimmed derivative lists the run lengths, omitting the left and right runs of length one if present. Starts before \(t\) may use digits past \(t\).

**Theorem 1.** The integer
\[
 \boxed{\displaystyle E_N=\sum_{i,j<t} A(i,j) B(i,j)-
                           \frac{(3^{N+1}-1)^2}{2}}                 \tag{1}
\]
is nonnegative. **All ordinary word frequencies in \(K\) are canonical if and only if \(E_N=o(t^2)\).** In particular that upper bound would imply ordinary half-density. The computation in (1) uses only how far the starts and the strings agree, with no table of canonical probabilities.

**Theorem 2.** Suppose \(E_N\le t^{s+o(1)}\), \(1\le s<2\). At *every* prefix length \(m\) of \(W\) or \(K\), count all occurrences starting before \(m\), writing \(c_v(m)\) for the result on word \(v\) and \(p_v\) for its canonical probability. Then
\[
 \boxed{\displaystyle
      \sup_{\ell\ge1}\ \sum_{|v|=\ell} (c_v(m)-mp_v)^2
                           \le m^{s+o(1)} .}                        \tag{2}
\]
This includes absent words. It implies \(O(m^{s/2+\epsilon})\) absolute error for every individual word with one constant for all lengths, for each fixed \(\epsilon>0\). The [threshold for growing windows](sharp_windows.md) satisfies
\[
              \beta\ge (2-s)\chi/\log3 .
\]
Here \(\chi\ge\log(3/2)\) is the canonical physical growth exponent. Thus \(s=1\) gives the largest possible threshold and a square-root exponent for the digit discrepancy.

There is an unavoidable contribution \(E_N\ge(\tfrac12+o(1))tN^2\). A bound \(E_N=O(tN^2)\) would put the left side of (2) at \(O(m\log^3 m)\). The [finite results](stopped_measurements.md) give no proof of any subquadratic bound.

## 1. Two nested partitions

Let \(C_b(i)\) be the first prefix at \(i\) with derivative height \(b\) and final length one. In particular \(C_0\) is the digit. The [forward code](sequential.md) proves the following facts.

1. A single initial bit is followed by ternary decisions. Complete decisions through level \(b\) specify \(C_b\), with \(D_b\) possible values, each of canonical probability \(1/D_b\).
2. Extending a nonempty prefix by one digit either leaves its \((h,e)\) unchanged, takes \((h,1)\) to \((h+1,1)\) or \((h+1,0)\), or takes \((h,0)\) to \((h,1)\). The middle of a ternary decision has \(e=0\) and two equiprobable continuations to its completion. A forced step retains the same cylinder.
3. A word of height \(b\) with \(e=1\) thus specifies one entire \(C_b\) class. A nonempty word at height \(b\) with \(e=0\) specifies a union of two entire \(C_b\) classes. Conversely each fixed \(C_b\) class is the cylinder of its stopped word.

So \(h+e\) is the number of complete labels so far, counting the initial bit. In particular
\[
     B(i,j)=\sum_{b=0}^N {\bf1}_{C_b(i)=C_b(j)} .
\]
Partition the sample into consecutive blocks \(I\) of length \(D_k\), starting at zero, for each \(0\le k\le N\). Then \(A(i,j)\) counts the levels at which they belong to the same block. For \(v\) a value of \(C_b\), let \(c_I(v)\) count the sites of \(I\) in that class. Expanding (1) gives
\[
 \begin{split}
 P_{N,b,k}&=\sum_{\text{blocks }I\text{ of size }D_k}\sum_v c_I(v)^2,\\
 E_{b,k}&=P_{N,b,k}-tD_k/D_b
           =\sum_I\sum_v(c_I(v)-D_k/D_b)^2,\\
 E_N&=\sum_{b,k=0}^N E_{b,k}.                                      \tag{3}
 \end{split}
\]
Indeed the sum of \(tD_k/D_b\) factors into two geometric sums, giving exactly the subtracted term. Each term in the last line is nonnegative.

When \(b>k\), the diagonal alone gives \(P_{N,b,k}\ge t\). Thus
\[
       E_N\ \ge\ L_N=t\sum_{r=1}^N (N+1-r)(1-3^{-r}).              \tag{4}
\]
This is the exact minimum for unrestricted assignments of a bit and \(N\) trits to the sites. Give each site its low bit \(i\bmod 2\) and then the **reversal** of the \(N\) base-three digits of \(\lfloor i/2\rfloor\). In any aligned block of size \(D_k\), all \(D_k\) labels through level \(k\) occur once. This attains every lower bound in (3)–(4). This construction is just a comparison. It has no required consistency between overlapping strings. For independent assignments, uniform in all the labels, the expectation is instead
\[
 E_{\rm ind}=t(N+1)\left(N+1-\sum_{b=0}^N\frac1{D_b}\right).
\]
For each level pair this follows by giving different starts in a common block probability \(1/D_b\) of label agreement.

## 2. Every prefix, including the gaps between powers

For \(0\le m\le t\) put
\[
       F_N(m)=\sum_{b=0}^N\sum_{v\text{ in }C_b}
                     (c_{[0,m)}(v)-m/D_b)^2 .
\]
The vector of all these centered counts is additive over disjoint intervals. A prefix is a disjoint union of at most \(2N+1\) whole aligned blocks and possibly one extra site. Use the ternary digits of \(\lfloor m/2\rfloor\), or the whole block when \(m=t\). A single site has squared norm \(\sum_{b\le N}(1-1/D_b)\le N+1\). Cauchy–Schwarz and (3) give
\[
           \sqrt{F_N(m)}\le\sqrt{(2N+1)E_N}+\sqrt{N+1}.             \tag{5}
\]
For a sharper bound when \(E_N/t^2\) tends to zero slowly, use just the largest \(a+1\) levels of blocks, \(0\le a\le N\). Every individual word of height at most \(N\) is specified by at most two labels at one depth. Its absolute centered count through \(m\) is at most
\[
                    \sqrt{2(2a+1)E_N}+t\,3^{-a}.                  \tag{6}
\]
Indeed the leftover interval has length less than \(D_{N-a}\), and the error in either direction for an event is at most the length.

Choose \(N\) least with \(t\ge m\), so \(t<3m\) for \(m>2\). If \(E_N=o(t^2)\), use (6) at fixed \(a\), divide by \(m\), then take \(a\) arbitrarily large. This proves canonical frequencies for every fixed word.

## 3. The converse uses separation

For each \(b\), distinct starts with the same \(C_b\) value have separation at least \(c(4/3)^b\), with \(c>0\) absolute. Here is a direct argument. In the two occurrences differentiate \(b\) times, retaining a singleton at the two top indices \(p,p'\) of the run-length row \(W\). The distance between the starts is exactly
\[
                        S^b(p')-S^b(p),\qquad S(i)=\sum_{j<i}W_j .
\]
Indeed, starting with the cut before the top letter, track its image down. If the cut has offset \(r\) in a retained derivative, its ordinary image has offset the sum of the first \(r\) retained letters plus the flag that a left singleton was discarded. These offsets depend only on the stopped word. Their final values are therefore the same for both occurrences. This reasoning also applies at site zero. Every retained letter corresponds to a complete run, even when a double is at an endpoint.

For \(b\ge1\), the two top indices have the same parity because the two retained runs in the last differentiation have the same color. Their positive separation is at least two. An interval of two sites expands to at least three within two steps. The only pair with first expansion of length two is \(11\), and then the two output sites have different digits. Longer intervals never shrink. For an interval of length \(u\) the next length \(v\) satisfies \(v-2\ge(4/3)(u-2)\), by summing groups of three digits. This proves the separation bound, with \(b=0,1\) covered by decreasing \(c\).

In particular the maximum count in a \(D_k\)-block is at most \(1+C D_k(3/4)^b\). With \(a=N-k\) this gives
\[
            0\le E_{b,k}/t^2\le 1/t+C\,3^{-a}(3/4)^b .             \tag{7}
\]
If the ordinary word frequencies are canonical, at each fixed \(a,b\) the counts on every one of the \(3^a\) blocks are asymptotically correct by subtraction at their endpoints. All the \(C_b\) classes are fixed ordinary words. Thus the left side in (7) tends to zero at those indices. The geometric bound is summable over \(a,b\), and the other terms total at most \((N+1)^2/t\). This proves the converse, including the growing depths in (1). The same fixed-frequency conclusion holds for \(K\), since prepending one digit changes counts by at most one.

## 4. A bound independent of word length

Take a fixed ordinary length \(\ell\). All words with height at most \(N\) use disjoint sets of at most two classes each, in their respective partitions. For these words the sum of the squared count errors is at most \(2F_N(m)\). Every remaining word refines one \(C_N\) cell. Its empirical and canonical counts are nonnegative, so the square of their difference is at most the sum of their squares. Summing within each cell and using the square of each total as an upper bound gives
\[
 \begin{split}
       \sum_{|v|=\ell}(c_v(m)-mp_v)^2
       &\le 2 F_N(m)+\sum_{z\text{ in }C_N}
                   \left(c_{[0,m)}(z)^2+(m/t)^2\right)\\
       &\le 3 F_N(m)+2m^2/t .                                      \tag{8}
 \end{split}
\]
This inequality is simultaneous over **all** lengths including those greater than \(t\). All probabilities here refer to starting sites. For \(K\) pass from the \(m-1\) starts of \(W\) to the \(m\) starts of \(K\) by adding one point and subtracting a probability vector, at Euclidean cost at most \(\sqrt2\). Equations (5) and (8) prove (2).

To get the window statement fix \(0<\alpha<(2-s)\chi/\log3\), take \(\ell=\lfloor m^\alpha\rfloor\), and choose \(\alpha\log3/\chi<r<2-s\). By the [canonical information limit](threshold_paths.md), the words with \(p_v\ge m^{-r}\) carry canonical probability tending to one. At most \(m^r\) words qualify. By (2) their total absolute probability error is at most
\[
                     m^{(r+s-2)/2+o(1)}=o(1).
\]
This also controls the empirical probability of the remaining words. Consequently the total variation distance tends to zero. For windows required to lie inside the observed prefix the change is \(O(\ell/m)\). This proves Theorem 2.

## 5. Reading only the first \(t\) digits

For **both theorems** it suffices to stop every comparison at the end of the available prefix. Include \(i=j\) with the same rule. Call the resulting integer \(\widetilde E_N\), with the same subtraction in (1). In fact, uniformly over smooth samples,
\[
 \boxed{\qquad 0\le E_N-\widetilde E_N,\qquad
          \widetilde E_N/E_N=1+O(1/N^2).\qquad}                     \tag{9}
\]
In particular the upper tests on \(\widetilde E_N\) are equivalent to the tests on \(E_N\). No lookahead and no correction at the right endpoint are needed.

To prove this let \(R_b\) be the number of starts for which \(C_b\) is unfinished. A preimage of \(u\) retained run lengths has at most \(5u/3+8/3\) letters by grouping the lengths in threes and restoring up to two singletons. Thus each \(C_b\) has length \(O((5/3)^b)\). The unfinished sites lie in a suffix of at most that length, so \(R_b=O((5/3)^b)\). Among them the count in any one class is at most \(1+C(5/4)^b\), by the separation estimate in §3. Let \(r_I(v)\) denote the unfinished class counts. We have
\[
 \begin{split}
       G&=\sum_{b,k,I,v} r_I(v)^2
           \le C'(N+1)\sum_{b=0}^N(25/12)^b=o(t),\\
       H&=2\sum_{b,k}R_b D_k/D_b
           \le C''t\sum_{b=0}^N(5/9)^b=O(t).
 \end{split}
\]
Write \(c_I(v)-r_I(v)\) for the completed count. A common label contributes to the available pair sum precisely when both starts have completed it. Expanding the difference of squares therefore gives
\[
           |E_N-\widetilde E_N-H|\le 2\sqrt{E_N G}+G.               \tag{10}
\]
The difference \(E_N-\widetilde E_N\) is nonnegative by the pair formula. Now \(G/t\) decays exponentially and \(E_N\ge L_N\), so division proves (9).

There is also a first-order boundary term along any sequence with \(E_N\le t^{1+o(1)}\). In that case \((E_N-\widetilde E_N-H)/t\to0\). The correction is explicitly
\[
            H=(3^{N+1}-1)\sum_{b=0}^N R_b/3^b .
\]
The finite integer tests record the unfinished counts and compare both versions directly.
