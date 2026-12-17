# Where two moving cuts have the same limit

16 December 2026 · Proposed proof for review

Number the digits of \(W=221121\ldots\) from zero. Interpolate the prefix sum \(S(n)=\sum_{i<n}W_i\) linearly between integers. This is an increasing homeomorphism of the nonnegative ray. Put
\[
 F(p)=S(p)+1\quad(p\ge0),\qquad G(q)=S(q)-1\quad(q\ge1)
\]
on integer cuts. These are the motions of a [first and a last difference](tail_network.md) under integration. The cut of a run start itself moves by \(S\). For example, if two run lengths first differ at \(p\), the runs of lengths 1 and 2 have their first site in common, which accounts for the \(+1\).

Pull both moving cuts back to the initial scale and define
\[
 f(p)=\lim_{j\to\infty} S^{-j}(F^j(p)),\qquad
 g(q)=\lim_{j\to\infty} S^{-j}(G^j(q)).
\]
All these limits exist. We give exact tests for coincidence, including what can go wrong with the test of bounded distance. The tests concern the single classical sequence. They do not require recurrence.

**Theorem.** Write \(p_j=F^j(p),\,q_j=G^j(q),\,d_j=q_j-p_j\).

* One has \(p+1\le f(p)\le p+3\) and \(q-3\le g(q)\le q-1\), with \(g(q)\ge0\). Both maps are nondecreasing. They intertwine their respective motions with \(S\).
* If ever \(d_j\le2\) then \(g(q)<f(p)\). If ever \(d_j\ge6\) then \(f(p)<g(q)\). These alternatives are permanent.
* If \(3\le d_j\le5\) forever, then \(f(p)=g(q)\) with exactly one exception. In that exception the intervening word is eventually **212** at every step and the entering color is always 2 from then on. Here \(f(p)<g(q)\).
* No value common to \(f\) and \(g\) is an integer. In the combined list of the \(f(p)\), the \(g(q)\) and the nonnegative integers, no value occurs more than four times. Any tie between consecutive entries of \(f\), or of \(g\), gives a fourfold tie after applying some iterate of \(S\).

In particular even an infinite bounded separation does not by itself constitute a proof of equality. The exceptional orbit exists for some positive starting cut if and only if the infinite key \(2^\infty\) occurs at a positive position of \(W\). This is left open. A [finite search](split_search.md) excludes all bounded separations in its range.

## 1. Orders and pullbacks

The first pullbacks are increasing in \(j\) and the second decreasing, by applying \(S^{-(j+1)}\) to the defining equations. In a length-three word there is at least one 2. Thus \(S(p+3)\ge F(p)+3\) and, for \(q\ge3\), \(S(q-3)\le G(q)-3\). Iteration gives the outer bounds \(f(p)\le p+3\), \(g(q)\ge\max(0,q-3)\). The limits exist and satisfy
\[
                f(F(p))=S(f(p)),\qquad g(G(q))=S(g(q)).
\]
They are nondecreasing in the initial cut. At every step the first pullback after the initial one already shows \(f(p)>p\), \(g(q)<q\).

For the sharper bound \(f(p)\ge p+1\), compare \(F^j(p)\) with \(S^j(p+1)\). The latter can be ahead by at most one, since a digit is at most two. Once it ceases to be ahead, strict inequality \(f(p)>p+1\) follows by the equations above. If it stays one ahead, every intervening digit is 2. Each of the unit intervals expands with slope two before taking the next aligned unit interval inside its image. The corresponding initial pullback intervals have lengths \(2^{-j}\). Thus \(f(p)=p+1\) in this case. The reflected argument gives \(g(q)\le q-1\). Here and below reflection means reading left from the right cut, interchanging the two ends and their signs of correction. The first run color from a cut \(q\) in that direction is \(3-c(q)\), where \(c(t)=2-(t\bmod2)\).

## 2. Why a bounded separation can leave a gap

A useful general observation is the following. If a nondegenerate closed interval \(J\) has \(|S^j J|\) bounded, then at all sufficiently large levels there is a unit interval of digit 1 moving exactly by \(S\) and meeting the interior of \(S^j J\). Indeed exclude the countable set of points ever mapped to an integer. Elsewhere the derivatives of \(S^j\) are increasing in the weak sense, with each step multiplying by 1 or 2. Their integrals over \(J\) are bounded by assumption. Thus at almost every point the product eventually stops changing. Choose such an interior point \(x\). Then \(a_j=\lfloor S^j x\rfloor\) has \(W_{a_j}=1\) and \(a_{j+1}=S(a_j)\) from some level on. Whenever \(S^j J\) is bracketed by integer cuts, the whole unit lies between the cuts.

Suppose \(d_j\) remains positive and bounded. Then \(f(p)\le g(q)\) by taking pullbacks. For strict inequality put \(J=[f(p),g(q)]\). Its iterates are inside \([p_j,q_j]\). The intervening word \(w=W[p_j:q_j]\) evolves by
\[
                w'= I_{c(p_j)}(w)[1:-1],                          \tag{1}
\]
where \(I_i\) integrates starting with color \(i\) and we delete one outer digit at each end. The unit obtained above has index \(r=a_j-p_j\) in \(w\), counted from zero. Neither end digit can serve since the unit would be lost at the next step. We have
\[
       1\le r\le |w|-2,\qquad w_r=1,\qquad
       r'=\sum_{k<r}w_k-1 .                                      \tag{2}
\]

For completeness the following finite checks suffice. A nonpositive distance decreases by at least two. A distance at least 9 increases by at least one. For distances from 1 through 8 use all words without triples, both colors in (1), and retain the arrows on directed cycles. This gives the [twelve words on thirteen arrows](tail_network.md#1-splits-and-a-central-interval), all of lengths 3 through 5. Repeating with a mark as in (2) gives **just one recurrent arrow**, \(212\) with mark 1 and color 2, returning to itself. The [checker](verify_split.py) enumerates these graphs. An infinite path in a finite graph uses only recurrent arrows from some time on, since each other arrow can occur at most once.

A distance at most 2 stays at most 2, so it must eventually be nonpositive. A distance at least 6 stays at least 6 by the triple condition, so it must eventually reach 9. These give the two strict orders by §1. This proves necessity of the exceptional case for a strict order with bounded positive distance.

Conversely, on the exceptional loop the middle unit remains inside every future interval. Its pullback to the initial level has positive length and lies between the limiting cuts. More precisely at the beginning of the loop the two limits are the **two ends** of that unit by §1. The key at \(a=p_j+2\) is then \(2^\infty\) since \(W_a=2\), \(a\) is even and \(S(a)=p_{j+1}+2\). Conversely if \(a>0\) has that key, then every \(S^j(a)\) is even with digit 2. The digit preceding \(S(a)\) is 1. Integrate once more and the three sites beginning at \(S^2(a)-2\) read 212 with entering color 2. This continues forever.

## 3. What happens at an integer

For \(f(p)=b\) an integer, the word between \(F^j(p)\) and \(S^j(b)\) always has length 1 through 3. Its rule is \(w'=I_c(w)[1:]\). The recurrent arrows for this rule even up to length 5 are
\[
 \begin{array}{c|c|c}
 \text{words in order} &\text{departing colors}&\text{colors at the far cut}\\ \hline
 2&2&1\\
 21&2&2\\
 112,\,211,\,121&112&221
 \end{array}
\]
as in the [persistent-cut calculation](boundary_orbits.md). The loop 21 retains the final unit of digit 1 and therefore gives strict inequality. In the two other cases no marked unit can persist. For the last cycle, at 112 the only possible unit away from the deleted end is at index 1 and its next index is zero. Thus the remaining two cases give equality whenever the trajectory eventually follows them.

It follows that \(c(S^j(b))\) is eventually all ones or eventually repeats a rotation of 221 when \(f(p)=b\). For \(g(q)=b\) the reflected choices are all twos or a rotation of 112. These are disjoint, proving the assertion on common values. The argument includes \(g(1)=0\), for which the interval is always the initial 2.

## 4. Repeated values on one side

The following test is exact.
\[
 \begin{split}
 f(p)=f(p+1)&\quad\Longleftrightarrow\quad
             W_p=1\ \text{and all } F^j(p) \text{ are even},\\
 g(q)=g(q+1)&\quad\Longleftrightarrow\quad
             W_q=1\ \text{and all } G^j(q) \text{ are even}.
 \end{split}                                                     \tag{3}
\]
Indeed the distance between two \(F\)-cuts never decreases. If their limits are equal it stays at most two. It cannot stay two since a pair of ones integrates to opposite colors, and the two cuts undergo the same correction. Thus it stays one, requiring digit 1 at the earlier cut forever. The digit at the next earlier cut is then \(3-c(p_j)\), proving the parity condition. For \(G\) the digit at \(G(q)\) is \(3-c(q)\), giving the second condition.

Conversely the stated conditions keep the distance one. If two limiting values differed, the unit argument of §2 would give a permanent unit to the right of the earlier \(F\)-cut and within four sites. Use the far end of that unit as the far cut in §3. The only possible cycle carrying such a unit is 21, which begins with 2, whereas the initial digit is always 1. For \(G\) read leftwards from the later cut, again starting with 1. This proves (3). It excludes triple occurrences in either list. It also excludes an integer repeated on one side, since neither remaining cycle in §3 begins with 1 throughout.

For a duplicate \(F\)-value, the right word starting at the earlier cut begins with 1 and the color is always 2. Under \(I_2(\cdot)[1:]\) its second digit toggles. Whenever the first two digits are 11 the third must be 2, giving 122 as a prefix after one step. After at most two more steps the first four digits alternate between 1221 and 1122. More explicitly, 122 gives 1122, and 1122 gives 12211. In this regime put \(q_j=p_j+4\). Then \(q_{j+1}=G(q_j)\), the word at \(q_j\) starts in 1 after the first step, and \(q_j\) is even. Equation (3) gives a duplicate \(G\)-value. By §2 it equals the duplicate \(F\)-value. Starting with a duplicate \(G\)-value the same reasoning uses the earlier digit read from the later cut and entering color \(3-c(q_j+1)=2\). There is room to do so since \(G^j(q)\to\infty\) for \(q>1\) and \(q=1\) fails (3). This proves the fourfold assertion.

These classifications give implications between exact infinite itineraries. Determining which nontrivial coincidences actually occur in \(W\) remains a further problem.
