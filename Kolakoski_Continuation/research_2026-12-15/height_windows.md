# Window distributions at a fixed derivative height

17 December 2026 · Proposed proof for review

Take a **uniform smooth word of height \(H\)** from the full smooth language, with no fixed length. The height counts the trimmed run derivatives until at most one digit remains. Use a window of \(k\) digits at the first site, the last possible site, or a uniform admissible site of that word. In each experiment condition the word to have length at least \(k\). Write \(\mu_{H,k}\) for the resulting law and \(\rho_k\) for the canonical window law. We ask about the distribution over sampled words and sites. The theorem does not assert that the frequencies within each typical word converge.

As in [typical balance](height_intervals.md), let \(T_h\) be the ordinary tile from a fair seed with \(h\) independent fair entering colors, \(q=3/2\), and \(B_h=E(|T_h|/q^h)^2\). Use integers \(H=j+m\), \(j,m\ge1\). Put
\[
       \lambda^2=q^{-j}+\sum_{i=0}^j q^{-i/2}
                         \frac{B_{H-i}-B_{j-i}}{B_H}.
\]
The sequence \(B_h\) is nondecreasing, with \(B_0=1\).

**Theorem.** With an absolute constant \(C\) the three experiments satisfy
\[
       \boxed{\quad
       \|\mu_{H,k}-\rho_k\|_{\rm TV}
                  \le C\big(\lambda+kq^{-m}\big).\quad}             \tag{1}
\]
Here and below use a nonempty conditioning event. There is also a joint version. Write \(n\) for the sampled length, and \(Z\) for the window. For every function \(g(x,z)\) bounded by one in absolute value and 1-Lipschitz in its real argument uniformly in the word \(z\),
\[
 \left| E g(\log n,Z)-E g(\log n,Z_*)\right|
                   \le C\big(\lambda+kq^{-m}\big),                 \tag{2}
\]
where \(Z_*\) is an independent canonical window. The length on both sides has the same conditioned distribution. This expresses independence at the resolution of bounded Lipschitz tests of the log length.

Some consequences follow immediately.

* If \(B_h\) stays bounded, convergence holds for **every** \(k=o(q^H)\). Choose \(j\to\infty\) sufficiently slowly. For each fixed \(i\) the difference in \(\lambda^2\) tends to zero, and the geometric weights are summable.
* If the proportion of twos at height \(h\) tends to one half in probability, all fixed window laws converge. Indeed the individual-height test gives \(B_{h+1}/B_h\to1\). Keep \(m\) fixed first and let \(H\to\infty\), then increase \(m\).
* For the minimal positive second moment exponent \(\Psi(2)=2\log q\), the **average of the TV errors** from heights 1 to \(H\) tends to zero at every fixed \(k\). Ignore any finite initial set without length-\(k\) words. For fixed \(m,i\), the term \((B_{H-i}-B_{j-i})/B_H\) is bounded by the sum of \(m\) consecutive relative increments of \(B\), whose averages vanish by the same test. Truncate the geometric sum, average and then increase \(m\).

The [endpoint theorem](endpoint_test.md) gives tests for the first and third assumptions using just two digits of each word. None is proved for arbitrarily large heights.

## 1. Coordinates for the last integrations

Use the [rectangle representation](coverage.md). At height \(j\) there are \(3\cdot 2^j\) codes. Each specifies the terminal and the entering colors at its cut. Within a code let \(W\) be the longest realization, \(L=|W|\). The permitted start and last indices form two intervals
\[
                  U=[0,a),\qquad V=[b,L),\qquad a\le b .
\]
Every choice \(u\in U,\ v\in V\) gives one word of length \(l=v-u+1\), with no repetitions over all the codes and choices. We use integer indices, and also regard each site \(t\) as the real interval \([t,t+1)\). In particular the rectangle of real start and last coordinates has area equal to its number of words. The elementary bound
\[
                      \sum_{u,v}1/l\le L                          \tag{3}
\]
follows because at most \(l\) pairs have length \(l\). Indeed the length is the positive minimum plus two independent nonnegative offsets.

Append \(m\) more colors to the code, and use the origin at the left of the new longest word. Inside this word keep the ordinary expansion of \(W\). Write \(P_t\) for the position of the ordinary cut at the expanded image of \(t\), \(0\le t\le L\). Thus \(P_0\) includes the newly added left flanks. The input letter at \(t\) produces exactly the interval \([P_t,P_{t+1})\). Each of its output sites has a depth-\(m\) slot consisting of the input letter, the transported colors and the offset in its image. Extra sites outside the expansion are given any slots.

Denote the actual start and last intervals of the new rectangle by \(U',V'\), and set \(Q=q^m\). Let \(D\) be the maximum of the following errors and \(Q\) itself.

* All the distances \(|P_t-Qt|\).
* The distances of the endpoints of \(U'\) and \(V'\) from the corresponding endpoints of \(QU\) and \(QV\).

Write \(E\) for averaging over uniform upper codes and uniform appended colors, **before** weighting the rectangles by their areas. We will use
\[
               E L^2\le C_1 q^{2j} B_j,\qquad
               E D^2\le C_1 q^{2H} B_H \lambda^2.                  \tag{4}
\]

## 2. Controlling all cuts

Place the terminal in a smooth context of six extra letters on each side. At each integration a margin of three letters suffices for the padded expansions by the no-triple rule. The extra three letters give room for three sites beyond either end of \(W\) at height \(j\). Thus the needed context is inside at most thirteen ordinary depth-\(j\) tiles. At each context letter the entering colors are fair by transport past the preceding word, a permutation. Fixing a seed costs a factor at most two in any nonnegative expectation for a tile. The first assertion of (4) follows by squaring the sum.

For one ordinary tile in the context compare each subinterval of its upper output to the length of its ordinary expansion after \(m\) further integrations. Subtract \(Q\) times the upper length. Each subinterval splits into at most two complete pieces at each depth, as in §1 of the typical balance argument. At depth \(j-i\) these are among the expansions of the letters after the first \(i\) integrations. With a fair seed, the expected sum of **squared differences** over all such pieces is exactly
\[
               q^i q^{2(H-i)}(B_{H-i}-B_{j-i}).
\]
Indeed there are \(q^i\) letters in expectation. The orientation of their row is fair given its length and earlier bits. Each letter separately therefore has the fair seed law, with fair subsequent colors at its own cut. The normalized lengths on that one history are a martingale, so the mean square of an increment is the difference of the second moments. The fixed-seed estimate follows by doubling. This argument does not assume independence between pieces.

At each depth use \(\sqrt2\) times the square root of the sum of squares to bound the two pieces simultaneously for every interval. Sum their \(L^2\) norms over the depths and the at most thirteen context tiles. The norm of the maximum error over all intervals in the context is at most
\[
 C_2 q^H\sum_{i=0}^j q^{-i/2}\sqrt{B_{H-i}-B_{j-i}}.
\]
Cauchy–Schwarz with the same geometric weights bounds its square by the corresponding sum in (4).

It remains to relate the cut conventions. At one step an interval of possible starts \([c,d)\) becomes \([S(c)-1,S(d)-1)\), whereas an interval of possible last sites becomes \([S(c)+1,S(d)+1)\). Here \(S\) denotes ordinary expansion of cuts in the ambient row. Both formulas follow by applying the flank rule to a single parent position and joining consecutive ranges. After all \(m\) steps the shifted boundaries are within the ordinary images of the three neighboring letters on either side of the cut. Indeed a distance of three in one row gives at least four in the next, absorbing the unit shift. This applies to the outer boundaries of the longest word as well, in particular to \(P_0\). Any such correction has magnitude at most \(3Q\) plus the maximum ordinary interval error just bounded. This proves the second assertion in (4), since \(Q^2\le q^{2H}B_H q^{-j}\).

## 3. Replacing one rectangle

First test a depth-\(m\) slot rather than a window. At an integer site \(y\) let \(s(y)\) denote its slot, extended constantly across the unit interval. Use a test \(g(x,s)\) as in (2). In a height-\(H\) rectangle sum the test over all words, choosing the start or a uniform site in each. There is no length conditioning yet. Put
\[
                  G_l(y)=g(\log(Ql),s(y)).
\]

The following replacement has absolute error at most \(C_3D(QL+D)\) per rectangle. For each pair \(u,v\) in the **upper** rectangle add
\[
 \begin{cases}
       Q\displaystyle\int_{P_u}^{P_{u+1}} G_l(y)\,dy
                                  &\text{for a first site},\\[2mm]
       \displaystyle\frac Ql\int_{P_u}^{P_{v+1}}G_l(y)\,dy
                                  &\text{for a uniform site}.
 \end{cases}                                                       \tag{5}
\]
We give the details because the first site and a uniform site use different measures.

**Uniform site.** Integrate over the actual rectangle of real coordinates \(x,z\) for the start and last sites. The word interval is \([\lfloor x\rfloor,\lfloor z\rfloor+1)\) of length \(n\). Replace the coordinate ranges by \(QU,QV\), assigning arbitrary bounded tests off the realization. The area of the symmetric difference costs at most \(C_4D(QL+D)\). In the ideal cell for \(u,v\) both actual endpoints are within \(2D\) of \(P_u,P_{v+1}\). Also \(|n-Ql|\le 2D\) since \(D\ge Q\ge1\). The error from changing the integrand, endpoints and the averaging denominator from \(n\) to \(Ql\) is at most \(C_5D/(Ql)\). To see this, change the log argument first at cost at most \(\min(2,|\log(n/(Ql))|)\le C_6 |n-Ql|/(Ql)\). Change the denominator on the original interval and then change the endpoints. The same bounds apply if the actual word would run outside the realization, by extending the site function with arbitrary slots. Multiply by the cell area \(Q^2\) and sum using (3). This gives the second line of (5).

**First site.** Replace \(U'\) by \([P_0,P_a)\) and \(V'\) by \(QV\), again costing at most \(C_4D(QL+D)\). For \(x\in[P_u,P_{u+1})\) and \(z\in[Qv,Q(v+1))\), the cost of using \(\log(Ql)\) is at most \(C_7\min(1,D/(Ql))\). The bound includes any reversed pair off the actual rectangle, since such a reversal requires \(Ql\le C_8D\). For fixed \(v\), this bound without the constant is a nondecreasing function \(c_u\in[0,1]\). Summation by parts using \(|P_t-Qt|\le D\) gives
\[
           \sum_{u<a}(P_{u+1}-P_u)c_u\le Q\sum_{u<a}c_u+2D.
\]
After multiplying by \(Q\) for the last coordinate and summing in \(v\), (3) bounds the total by \(C_9 QDL\). The remaining expression is the first line of (5).

## 4. The averaged law

Average (5) over the appended colors and sum over upper codes. A specified upper digit gives the \(2^m\) possible lists of entering colors equally often, by the permutation at its cut. For **each fixed upper length** the first digit of a uniform word is fair by complement symmetry. So is a uniform digit of that word. Thus at either placement the answer in (5), after these averages and sums, is exactly
\[
             Q^2\sum_{H(w)=j} E_{s_*}g(\log(Q|w|),s_*),           \tag{6}
\]
where \(s_*\) is a uniform ordinary depth-\(m\) slot. Indeed each upper letter and each color list supplies one of every permitted offset. There are \(2\cdot3^m\) slots, and the mean output length of a fair upper digit is \(Q\). Formula (6) uses the average over the appended choices, with no additional factor \(2^m\).

The actual sum averaged over the same choices has mass \(A_H/2^m\). Its error from (6) is bounded by
\[
       3\cdot2^j C_3 E[D(QL+D)]
          \le C_{10} 2^j q^{2H} B_H \lambda
          \le C_{11}(A_H/2^m)\lambda .
\]
Here we used (4), \(B_j\le B_H\), boundedness of \(\lambda\) and \(A_H\asymp(2q^2)^H B_H\). Now replace the test by its average over \(s_*\) while keeping the log argument. This test has the same bounds, and (6) is unchanged. Subtracting the two comparisons gives (2) for slots before conditioning, at cost \(2C_{11}\lambda\). In particular the unconditioned ordinary slot law is close to uniform in TV.

A uniform slot fails to give the whole next \(k\)-digit window inside its tile on at most \((k-1)q^{-m}\) of its mass. Its window law with exterior context is the [canonical law](renyi.md). Map each slot that supplies the digits to them and give the others arbitrary values. Changing to this map costs at most the boundary probability in either law. We must also fit the window inside the sampled word. By (3) at height \(H\) and the length estimate of (4),
\[
              E(1/n)\le \frac{C_{12}2^H q^H\sqrt{B_H}}{A_H}
                           \le C_{13} q^{-H}.
\]
Excluding short words and changing the uniform mark to a uniform admissible start therefore cost \(O(kq^{-H})\). The last placement follows from the first by reversal of words and windows, since the canonical cylinder formula is reversal invariant. This proves (1) and (2).

The [integer and rational check](verify_height_windows.py) takes all 15 positive splits of heights two through six. It reconstructs the expanded rectangles and cuts, verifies the transported ordinary colors and checks the exact uniformity in (6) for the first, last and uniform upper sites. The [table](data/height_windows.csv) records 1,548 rectangles, 22,132 upper pairs with their appended colors and 6,568 cell comparisons for the smallest cases.
