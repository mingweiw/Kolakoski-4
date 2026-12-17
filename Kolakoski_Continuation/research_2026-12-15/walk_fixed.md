# The same shift rule for every fixed column

17 December 2026 · Proposed computer-assisted proof for review

At each step of a [boundary walk](cut_walk.md), the two choices from site \(i\) are the start \(S(i)\) of the indicated run and the site \(P(i)=S(i)-1\) immediately to its left. Choose independently and fairly. **All runs and colors may now be fixed in advance.** In particular take \(W=22112122\ldots\), obtained by dropping the initial 1 of the Kolakoski word, and start anywhere in its positive sites.

Let \(\eta\) be any subsequential limit of the laws of the forward string observed at the endpoint as the number of steps grows. Even the starting law and the smooth hierarchy can change between trials. Write \(T\) for the horizontal shift by one site to the right. Let \(\nu\) denote the [comparison law](walk_law.md) which also randomizes the integration colors.

**Theorem 1.** Almost every ray for \(\eta\) has a unique two-sided smooth extension. The law is conservative and quasi-invariant under \(T\), with the **same local ratios** as \(\nu\). More explicitly let \(D_j(x)\) be the cylinder ratio in [the horizontal shift rule](walk_shift.md), computed from the two addresses through a common \(0202\) above a tile containing both positions. This prescription works \(\eta\)-almost surely and
\[
                         \eta(T^j B)=\int_B D_j\,d\eta .              \tag{1}
\]
For example, at digit 2 with trits \(100202\), moving one site right gives digit 1 with trits \(200202\) and multiplies mass by \(2/3\) on every measurable subset. This statement allows both cylinders to have zero mass under a particular limit.

For either sign, put \(H_\pm(r)=\sum_{j=0}^r D_{\pm j}\). With \(\varphi=(1+\sqrt5)/2\), almost surely
\[
 \begin{aligned}
   0< \frac{\log(2/\varphi)}{\log1.517}
       &\le\liminf_{r\to\infty}\frac{\log H_\pm(r)}{\log r}\\
       &\le\limsup_{r\to\infty}\frac{\log H_\pm(r)}{\log r}
              \le\frac{\log1.480}{\log1.483}<1 .                    \tag{2}
 \end{aligned}
\]
Thus the ratios are universal although the limiting probability has not been shown to be unique. These are laws at walk endpoints. They are singular to ordinary horizontal sampling by the [forward test](walk_words.md). The ordinary density problem remains open.

## 1. Counting paths with the same six matrices

The trits, nearest first, record the largest possible parent at each step. They are \(0,1,2\) for the left side of a singleton, the left side of a double and the right side of a double, respectively. Here left and right refer to the sides of its **starting boundary**. For an endpoint \(y\), write \(p\) for its largest ancestor \(n\) layers up, so \(P^n(p)\le y<P^n(p+1)\). Write \(w\) for the \(n\) trits. For \(i=p,p-1,p-2\), take the actual word from \(i\) to \(p\) inclusive, and let \(j(i)\) be its class up to complementation in
\[
                         (1,11,12,112,121,122).
\]

**Path identity.** The number of paths from \(i\) to \(y\) is
\[
                              (eM_w)_{j(i)} .                       \tag{3}
\]
Here \(e=(1,0,0,0,0,0)\) and the matrices are exactly those of [the random model](walk_law.md). No other start can reach the endpoint.

Indeed at each layer the ordinary path lies weakly to the left of the greedy one by monotonicity, and the gap is at most two by separation. Suppose the present word from the ordinary to the greedy site is \(v d\) and the greedy trit is \(t\) giving side \(b'\) and parent digit \(d\). On taking side \(b\) on the ordinary path the new distance is
\[
                            b+\sum_{a\in v}a-b'.
\]
Discard distances outside \(0,1,2\). For all others the new word up to complement is determined by \(v,b,b'\), since the actual run color and its opposite give complementary words. Thus the number of side choices giving each new class is exactly the appropriate column of \(M_t\). In the random derivation the one color giving a specified orientation was counted. Here the actual fixed color gives its class with that same multiplicity. Multiply in the expansion direction, then select distance zero at the bottom. This proves (3).

If \(w\) **ends** with \(0202\), then \(eM_w\) is a positive multiple of \(e\). Every path to the endpoint has to come through \(p\) at this depth. There is at least one path from \(p\) since the greedy path itself works. This is a stronger conclusion than independence of recent conditional choices.

Another consequence concerns information in a finite walk. From one specified start let \(\pi(y)\) be the terminal probability. Write \(A_n(y)\) for the initial digit and \(n\) trits, and \(Q(y)=2^n\nu[A_n(y)]\). Then
\[
        \pi(y)\le8Q(y),\qquad
        \Pr_\pi\{Q(y)>e^t\pi(y)\}\le(9/2)e^{-t}.                     \tag{4}
\]
The first follows by (3) and the formula \(Q=eM_w(16,4,12,4,5,7)^{\mathsf T}/(32\cdot2^n)\). For the second, all reachable sites are in at most three consecutive shifted tiles. Within one, distinct offsets give distinct addresses. A key has \(\nu\)-mass at most \(3\cdot2^{-n-1}\) by [the endpoint proof](walk_information.md), so summing \(Q\) over the support costs at most \(9/2\). The logarithm of the actual endpoint probability is thus estimated with a uniformly exponential error tail using only the observed word and the depth. Its asymptotic rate for \(W\) is still unknown.

## 2. Why a fixed column must produce resets along the walk

Start at any site. At step 14 call a path successful if its endpoint and **the next two sites to the right** each have \(0202\) somewhere in their own first 14 trits. The occurrences need not be at the same height.

**Finite lemma.** At least five of the \(16\,384\) paths are successful in every case.

Here is a reproducible exhaustive certificate. Three top letters beginning at the starting site suffice, since \(P^{14}(i+3)\ge S^{14}(i)+3\). They form one of six triples. At each of the fourteen integrations choose either run color at the left shifted cut. This gives \(98\,304\) cases. Maintain the entire interval consisting of the three shifted tiles. At each position store the digit, the four most recent trits, a flag for an occurrence already seen, and the count of actual paths arriving there.

* An input digit \(d\) at run color \(c\) produces one shifted child of color \(3-c\) with trit \(d-1\), and for \(d=2\) also one of color \(c\) with trit 2. Alternate the run colors. Prepend each trit to the parent's record and update the flag.
* Independently of these greedy labels, add the parent's path count to **both** consecutive destinations starting at its first shifted child. This can contribute to the next parent's first child. Initially only the leftmost site has a path.
* Add the weights at sites starting three consecutive flags. The minimum, maximum and sum over the cases are \(5,2060,37\,785\,456\). At depth 13 there are still 96 cases with no such path.

The [enumerator](walk_fixed.cpp) gives the [full table](data/walk_fixed.csv). Its first minimizing key at depth 14 is \(27846\). The high part is the triple encoded by the digits minus one, first digit in the low bit. The low 14 bits are the successive colors minus one, earliest in the high bit. An [independent calculation](verify_walk_fixed.py) concatenates bit sets for five states tracking the prefix of \(2020\) in expansion order and separately transports path counts on gap words. It also checks (3) on \(118\,098\) entries at depth eight.

Whatever happens after a successful block, the greedy ancestor of the later endpoint at the end of that block is one of those three flagged sites, by the same distance bound. The reset survives in the corresponding trit block. Therefore for every specified interval of \(m\) consecutive trits available within the walk,
\[
       \Pr\{\text{no }0202\text{ entirely in that interval}\}
                  \le (1-5/16384)^{\lfloor m/14\rfloor}.           \tag{5}
\]
Indeed condition successively at the beginnings of the disjoint fourteen-step trials in **time order**. No independence of the resulting trit strings is asserted. The same estimate holds in any weak limit for every finite interval, hence almost surely there are arbitrarily high resets.

## 3. Passing exact ratios to the limit

For each \(n\), the key \(K_n\) and offset \(O_n\) of the enclosing shifted tile give exactly the address \(A_n\). From any one site \(n\) steps up, at most three such tiles can be reached. The maximum path multiplicity at a site is \(F_{n+1}\), with \(F_1=F_2=1\). Thus a rule selecting at most \(L\) offsets per tile has endpoint probability at most
\[
                              3L F_{n+1}/2^n .                      \tag{6}
\]
This allows a different selection for each tile, even using all higher trits, which are common inside that tile. Condition on the start of the last \(n\) steps. The assertion applies to arbitrary earlier laws. It passes to \(\eta\) for rules on the key and any finite part of the higher tail by the cylinder property. In \(W\) only positive sites are used, with \(P(1)=1\). Missing preceding top sites may be assigned zero initial weights.

Taking the first and last \(k\) offsets in (6) gives summable probabilities for fixed \(k\). Both arms tend to infinity, giving unique bilateral extension by nested tiles. To translate by \(j\), take a containing tile and read higher trits through a reset as in [the shift calculation](walk_shift.md). At this higher depth both sites have the same greedy ancestor \(p\). Formula (3) forces all paths to each site through \(p\), with counts in exactly the ratio of their \(\nu\)-cylinder masses. This holds at **every occurrence** of such an address, multiplying both counts by the same prior weight at \(p\). It holds also if neither can be reached. Translating back in the same tile pairs the occurrences bijectively. Conditions on any finite additional upper trits are preserved.

Now pass these cylinder equalities to the weak limit. On each piece the substitution has a fixed positive ratio and preserves the rest of the trit tail. The identities extend from cylinders to measurable subsets by uniqueness of finite measures. Use the first suitable tile and reset to partition the full-measure set, or disjointify the countably many substitutions. The reverse construction is available almost surely as well, by (5)–(6). This proves (1).

## 4. Growth of the sums

Given the key and the upper trit tail, let \(w_n(o)\) be the conditional probability of offset \(o\). Once an upper reset has been read, the offset weights are proportional to the positive path counts in (3). The rest of the tail does not change them. Consequently the sum of the density ratios over the entire tile is \(1/w_n(O_n)\). The two sums to the respective edges, including the current site, have numerators equal to the corresponding one-sided conditional masses. As in [the random case](walk_shift.md), each numerator has probability at most \(e^{-\epsilon n}\) of being below \(e^{-\epsilon n}\).

For \(a<\log(2/\varphi)\), select the offsets of weight at least \(e^{-an}\). There are at most \(e^{an}\) of them. This is a rule in (6) by stopping at a reset, first imposing a finite cutoff and selecting nothing if it is missed. Its probabilities are summable in \(n\). Conversely for \(r>1.480\) use the [forward test](walk_words.md) with threshold \((2/r)^n\). Failure has summable probability by the power estimate. The number passing is at most \(12r^n\) per tile. Among them the chance to have weight below \(e^{-\epsilon n}r^{-n}\) is at most \(12e^{-\epsilon n}\), by conditioning on the key and tail. Thus almost surely
\[
     \log(2/\varphi)\le\liminf_n\frac{-\log w_n(O_n)}n
     \le\limsup_n\frac{-\log w_n(O_n)}n\le\log1.480 .
\]
In particular both sums diverge, giving conservativity by integration on any putative wandering set.

Finally the width of any shifted tile is at most \(C\,1.517^n\), and the width of any three consecutive ones at least \(c\,1.483^n\). Use the [interval estimate](cut_walk.md) and its complement, with the same affine growth argument. To bound the arms from below let \(m=\lfloor(1-\epsilon)n\rfloor\). Look \(m\) steps above the endpoint. Unless the greedy site there lies in the first or last three places of its enclosing shifted \((n-m)\)-tile, each arm below contains at least three full shifted \(m\)-tiles. In the exceptional case the **actual** walk site there is within five places of some tile boundary. The probability is \(O(F_{n-m+1}/2^{n-m})\) by (6) for the earlier walk, using the first and last six positions. The event about the greedy site is determined by the address, so its bound passes to the limit. These errors are summable. Thus each arm eventually has at least \(c\,1.483^m\) sites. Comparing radii with successive arm lengths and sending \(\epsilon\) down to zero gives (2).
