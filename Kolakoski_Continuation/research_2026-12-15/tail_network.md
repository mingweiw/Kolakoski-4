# All connections by one-sided agreement

16 December 2026 · Proposed classification for review

Let \(X\) be the full two-sided smooth shift on \(1,2\). Work with shift orbits. Two orbits are left related if they agree sufficiently far to the left after an appropriate translation. Define right related by reversing direction. Both are equivalence relations. Form a bipartite multigraph. Its two sets of vertices are the left classes and the right classes. **Each orbit is one edge** joining its two classes. A path of three edges thus describes three orbits, with the middle one sharing its left tail with one neighbor and its right tail with the other.

**Theorem.** Every connected component is finite. The list of possibilities is as follows.

* Paths of one, two or three edges. There are continuum many of each.
* Cycles with \(2^j\) edges for \(j\ge1\), allowing two parallel edges as a cycle. Every such size occurs. There are countably many cycles in total.
* The countable family of cubic components from the [classical triples](classical_orbit.md). At level zero there is one component of three edges. At level \(n\ge1\) there are \(2^{\min(n-1,2)}\) components, each with \(3\cdot 2^{\max(0,n-3)}\) edges.

In particular a succession of tail matches can involve arbitrarily many distinct orbits, but it must eventually run out of new ones. The result is about the full language. We do not assume that the classical sequence contains all its finite words.

There is a simple test on a single branching ray. Record the successive colors of its last common digit, first in the given row and then in its run-length rows at their tightened splits, always looking into the past of the integrations. This is a binary list \(\alpha=(i_1,i_2,\ldots)\). The construction and uniqueness are recalled below. For a right ray use reversal.

| List, after deleting a finite prefix | Component containing this vertex |
|---|---|
| Constant | Cubic |
| Alternates forever | Cycle |
| Equal in successive disjoint pairs, with both colors occurring infinitely often | Path of three edges |
| None of these | Path of two edges |

The pair condition allows either alignment and only asks for one of them to work eventually. It is not a condition on the raw adjacent digits. For a fair independent color list almost surely the component has two edges. In the metric giving each length-\(h\) list cylinder diameter \(2^{-h}\), the exceptional lists together have Hausdorff dimension exactly \(1/2\).

## 1. Splits and a central interval

We give the details since a classification of pairs agreeing on **both** sides does not settle this question. Two different partners of an orbit may be involved.

By the [tail lemmas](tails.md#1-one-common-tail), there are no eventually periodic tails. Hence the relative alignment on a common ray is unique. Each class has at most three orbits. When the class has two members, place the left split at the cut just before the first difference. The two run lengths at that cut are 1 and 2, so after integration the split moves to one site after the corresponding run start. For a right match the cut just after the last difference moves to one site before the corresponding start.

Write \(I_c\) for integration starting in color \(c\), and \(\bar c=3-c\). Reading the common left ray outwards from its split gives
\[
             P(\alpha)=i_1 I_{\bar i_1}P(i_2,i_3,\ldots).
\]
The [ray parametrization](classical_orbit.md#individual-left-branching-rays) gives exactly one such ray for each binary list. The constant-tail case is exactly the case of a split in a triple. The same facts apply on the right. The triple computation also shows that every orbit incident with a triple at one end is incident with a triple at the other. This isolates all cubic components. Their counts use the [transitivity calculation](symmetry.md) after contracting the distinguished edge, including the identity action through depth three.

On shift orbits each row has exactly two lifts by integration, interchanged by complement. For a given lift, each partner at one end has a unique lift sharing that end. Existence follows by matching the orientation far along the common ray, and uniqueness by absence of eventually periodic rays. Differentiation cannot identify two different orbits sharing a tail, as complementary translates sharing a tail would give an eventually periodic ray. Thus either one-sided degree is preserved by differentiation and by either lift. There need not be a common choice of lift for two different agreements.

Outside the cubic components consider an orbit with both degrees two. On its row take the left split with its left partner and the right split with its right partner. Use their signed separation, right minus left. On integration the separation becomes the signed digit sum between the cuts minus two. The two corrections come from **different ends** even when the partners differ.

At every sufficiently distant ancestor the separation is between 1 and 8. A nonpositive value decreases by at least two per integration. A positive value of at least 9 increases by at least one because every triple contains a 2. Either behavior continuing from arbitrarily far back is impossible for a fixed final separation.

At these ancestors the central word \(u\) between the splits changes by
\[
                   u\longmapsto I_c(u)[1:-1],                    \tag{1}
\]
where the outer digit is deleted at each end. The color at the left match is \(c\). Read outwards on the right the corresponding color is \(c\) for odd lengths and \(\bar c\) for even lengths. The list of recurrent transitions is short.

| Successive words, cyclically | Colors on departure |
|---|:---:|
| 122, 221 | 11 |
| 212 | 2 |
| 1122, 1221 | 22 |
| 2211, 1221 | 11 |
| 11221, 12211 | 22 |
| 11212, 21121, 21211, 12112 | 1212 |

The two cycles through 1221 can be joined at that word. To reproduce this table, form all words of lengths 1 through 8 without triples. Try both colors in (1) and keep each arrow whose target reaches its source. There are 12 words on 13 surviving arrows. An infinite path going backwards in a finite graph eventually stays inside one strongly connected component, so this is sufficient. This is the same small graph as in the [calculation of junctions](junctions.md#3-the-persistent-central-words), used here for different partners.

## 2. Why three edges are possible but four in a path are not

Suppose the deep colors are neither constant nor alternating. At all sufficiently high ancestors we must use the two cycles through 1221. The colors in integration order are in identical pairs. At a change of color the intervening word is necessarily 1221. Since there are changes arbitrarily far back, the alignment of the pairs and then every word up to the end of this part of the ancestry are uniquely determined. Indeed from a 1221 the next word is determined by the departing color, and the second identical color returns it to 1221.

The left partner cannot itself have two partners, one on each side. If it did, at sufficiently high levels its own central path would use exactly the same left split and the same colors. The preceding uniqueness would give the same central word, contrary to the difference at its first digit. The argument at the other end is identical by reversal. Hence this component has exactly three edges.

For the converse start with any list having paired colors from the beginning, changing infinitely often. Use center 1221 and put the reversed outward ray \(P(\alpha)\) on the left and \(P(\bar\alpha)\) on the right. This gives an actual smooth row. Indeed give the center its paired ancestry in (1). When integrating, each flank receives the removed outer digit followed outwards by its own integration. These are exactly the two ray formulas, since all central lengths are even. The construction supplies arbitrarily many successive run derivatives. Each flank branches at the designated cut by the ray parametrization. Thus the central edge has both partners. An arbitrary initial part of the list is handled by integrating with those additional colors, in reverse list order, at the successive left splits. This proves the claim for every eventually paired list.

The only remaining class of deep colors in the noncubic case is the alternating one. Here the last line of the table forces the same deep alternatives as the [pairs D and E](tails.md#all-possible-remote-ancestors). At a specified alternating ray these already supply its two possible extensions, with different first digits. Thus each orbit at that vertex has a partner at the other end too. Both statements persist under every lift. The explicit finite covers in §3 show that these components are cycles.

If none of the three exceptional conditions holds, neither orbit at that branching ray can branch at the opposite end. This gives precisely the two-edge case.

## 3. The cycles and their exact maximum sizes

Use the two unordered pairs of centers
\[
       D=(11212,21211),\qquad E=(12112,21121).
\]
At depth zero take the associated rows with their alternating flanks. Each pair contributes a component of two parallel edges. Color 1 at the left split sends D to E. Color 2 sends E to D. Use the **other** color for the first step away from this two-cycle. At depth \(n\ge1\) from D the first entering color is therefore 2, and from E it is 1. Allow all \(n-1\) further colors.

Write \(u,v\) for the two centers of the chosen pair. Mark the start of each original center and propagate it to the beginning of the corresponding run at each lift, without any subsequent tightening. Use the end instead for indexing the right classes. The two edges from the left list \(\theta\) go to the right lists
\[
                       \theta g_u,\qquad \theta g_v ,
\]
where the marked list is advanced across a word in reading order. Each edge set is a bijection onto the lists with first color opposite to that of \(\theta\), since both center lengths are odd. Each step of lifting distinct orbits of a matched pair gives distinct pairs at that end. The two root pairs are disjoint, and the first departure records the first return to them under differentiation. This proves that the family and depth of these edges are unambiguous and that the graphs exhaust the alternating case.

Cross the first matching and return on the second. Every cycle of length \(l\) in
\[
                             T=g_u g_v^{-1}
\]
on the permitted lists gives a component of **\(2l\) orbits**. All periods are powers of two by the finite binary-tree action.

Here are exact largest sizes at every depth, including zero. Take \(d_D=4\) and \(d_E=6\). For \(R=D,E\),
\[
        \boxed{\quad 2^{1+\max(0,\lceil(n-d_R)/2\rceil)}.\quad}     \tag{2}
\]
At \(n=d_R+2j+1,\ j\ge1\), exactly eight components attain this size for D, and sixteen for E.

For a signed word \(w\) put \(e=|w|\bmod2\) and \(a=\sum w_i\bmod2\), treating an inverse digit as negative. The first two output flips are \(e,a\). To compute the section on an input color \(i\), replace a positive \(x\) by \(x\) copies of \(i\), a negative \(-x\) by \(x\) copies of \(-\bar i\), and switch \(i\) after each original letter. Applying this to \(u v^{-1}\) with the first input prescribed gives the following counts of sections. The columns count the indicated parities at the remaining root.

| Root | Depth already fixed | 00 | 01 | 10 | 11 |
|:---:|---:|---:|---:|---:|---:|
| D | 4 | 0 | 0 | 4 | 4 |
| E | 6 | 8 | 8 | 8 | 8 |

In obtaining each row the flip \(e\) vanishes at every earlier stage including the original root. Thus through depth \(d_R\) every permitted list is fixed. With \(h=n-d_R>0\) bits left, the general upper bound is \(2^{\lceil h/2\rceil}\) for the period. Indeed every square fixes two levels, and the sections are again signed words.

For clarity, on \(2j+1\) bits with \(j\ge1\), a section contributes two periods of maximum size if its pair is 11 and none otherwise. A fixed first bit excludes maximum size by the even-depth bound below it. When the root flips, follow two steps and look on just one of the two first-bit halves. This return word has parity pair \((0,a)\). The first parity is zero since both sections of the original word have the same length parity. For the second, corresponding letters over two readings use both colors, whose sum is odd. Its two sections therefore both have root flip \(a\), and their digit-sum parities add to \(a\) modulo two by the same two-color rule. If \(a=0\) another level is lost. If \(a=1\), at \(j=1\) both sections flip their single bit. At every larger \(j\) exactly one has pair 11, so induction gives two maximal periods again. Each return cycle gives one cycle twice as long at the original root. This proves both the count and attainment at odd remaining depths. At the first remaining bit any flip suffices. At even remaining depths \(2j\), the maximum from \(2j-1\) persists under projection and the upper bound is unchanged. This proves (2).

The [cycle counts](data/tail_cycles.csv) give all component sizes through depth 16. A component of two parallel edges is one pair agreeing on both tails. The alternating families give **240** such pairs. The cubic components supply 32 more pairs by counting equal endpoints among their three matchings. This reproduces the total of **272** found by following the paired centers directly. Depths above ten cannot contribute further pairs by the [paired exhaustion](tails.md#leaving-the-five-vertices). The [checker](verify_network.py) also compares at each depth and for each original pair separately.

## 4. Size of the exceptional sets

The eventually constant and eventually alternating lists are countable. For the others, fix a paired alignment after a particular prefix. There are \(2^m\) possibilities in the next \(2m\) places, proving the upper dimension bound and zero fair probability. For the lower bound choose the pairs by independent fair coins. The mass of a length-\(n\) cylinder is at most \(2^{-\lfloor n/2\rfloor}\). A cover by cylinders, or by arbitrary sets enlarged to cylinders of the same diameter, proves dimension at least \(1/2\). Thus there are continuum many lists for both the two-edge and three-edge cases. One orbit has only countably many cuts, so the component cardinalities follow.

Finally a canonical row has, with probability one, no branching cut on either side. At a fixed cut the probability of a branching left ray is bounded by the probability that the preceding \(m\) letters admit both continuations. This is at most \(5/(m+4)\) by the [prediction theorem](next_digit.md). Use reversal and countably many cuts. The canonical measure is nonatomic by the word probability formula and growth of derivative height with length. This gives continuum many single edges as well. The count of cycles follows from (2) and the finite covers.
