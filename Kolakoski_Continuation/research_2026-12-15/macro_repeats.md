# Prefix density and the scales of repetitions

16 December 2026 · Proposed proof for review

Here \(W=221121\ldots\), \(K=1W\), and \(S(n)=\sum_{i<n}W_i\) with indices starting at zero. One step of \(S\) carries a position in the driver to its run start. Write \(P_W(n)\) for the number of distinct length-\(n\) factors of \(W\), allowing arbitrary positions.

**Main implication.** If the ordinary two-frequency of \(W\) exists and is rational, then
\[
                 W\text{ is not morphic},\qquad
                       \frac{P_W(n)}n\longrightarrow\infty .        \tag{1}
\]
The same assertions hold for \(K\). In particular these are consequences of the classical half-density conjecture. Neither uniform recurrence nor an estimate on **all** long intervals is assumed. We do not prove the density hypothesis.

There are two arguments. This note proves the obstruction to morphicity by comparing scales of repeated blocks. [The finite-rank argument](displacement_rank.md) proves the count assertion even when \(P_W(n)/n\) is small only on a subsequence. Both work with the following more general assumption for a fixed integer \(t\ge1\):
\[
                       S^t(n)/n\longrightarrow\Lambda .           \tag{2}
\]
Then \(1<\Lambda<2^t\) by the absence of triples, for example. Ordinary two-frequency \(f\) corresponds to \(t=1,\ \Lambda=1+f\).

## 1. A uniform bound on powers

We recall an elementary bounded-power argument to keep this proof self-contained. No factor of \(W\) is a fifteenth power of a nonempty word. The constant 15 is chosen for convenience. The [shorter derivative argument with a finite check](smooth_squares.md) gives the sharp critical exponent 8/3.

Suppose a factor is 15 copies of a word of length \(p\). Consider the bi-infinite periodic repetition with period \(p\), with a reference interval \([0,15p)\). Maintain the assertion that its central interval \([6,15p-6)\) occurs in \(W\). This interval has length at least \(p+2\), so the periodic word has no triple. Its run-length row is periodic of period \(p'\), the number of runs beginning in a period. Start this new period at the first run beginning at or after 0, a displacement of 0 or 1. The first \(15p'\) runs end at the same displacement past \(15p\).

The new central interval \([6,15p'-6)\) of run lengths occurs in \(W\). Indeed any six consecutive runs have total length at least eight if their lengths have no triple of 1's. To justify this last condition before using it, a triple of cyclic singleton runs would be visible with both surrounding letters in any window of length \(p+4\). For \(p\ge2\) our central interval has at least this length. It would give three consecutive 1's in the actual run-length row of \(W\), impossible. A constant period \(p=1\) was already excluded by the triple test. Thus six runs at each end leave the retained runs strictly inside the observed interval, even with the one-site displacement. They are true runs there and the run-length row of \(W\) is \(W\) itself. Finally \(p'<p\), since an all-singleton period would also give the forbidden triple. Repeating gives an impossible descending sequence of positive integers.

In particular a shift \(d>0\) repeating a word of length \(L\) must satisfy
\[
                                d>L/14.                            \tag{3}
\]
Otherwise the combined interval of length \(L+d\) has period \(d\) and contains 15 copies.

## 2. Only finitely many relative shifts at one scale

Consider pairs of equal blocks of length at least \(uN\), with both starting positions in \([0,vN]\), for fixed \(u,v>0\). There is a constant \(C(u,v)\) such that the **number of different positive displacements** of such pairs is at most \(C(u,v)\), independently of the scale \(N\).

Partition the range of first starts into intervals of length \(uN/4\). Within each part the first copies all cover the same interval of at least \(uN/2\) integer sites for large \(N\). Their translates at two distinct displacements are equal copies of that common word. Hence the displacements differ by more than \(uN/28\) by (3). They lie in \((0,vN]\), giving the bound. Adjust the constant for small \(N\).

## 3. Dividing a repeated block by the run decoder

Under (2), for each fixed integer \(j\ge0\) and each fixed \(C\), uniformly for \(0\le p\le CN\),
\[
       S^{tj}(p)=\Lambda^j p+o(N),\qquad
       G_{tj}(p)=\Lambda^{-j}p+o(N),                               \tag{4}
\]
where \(G_l(p)=\max\{i:S^l(i)\le p\}\). The first follows by iterating the limit, separating the bounded initial range, and the second by monotonicity and inversion.

For two equal words on \([a,a+L)\) and \([a+z,a+z+L)\), with \(L\) comparable to \(N\) and endpoints \(O(N)\), apply the trimmed derivative \(tj\) times. The trimmed derivative keeps the internal run lengths and exposed doubles, discarding exposed singletons. At each step the two resulting words are equal and occur in \(W\). Their endpoints differ from the corresponding inverse run cuts by at most two sites per step. Indeed only an exposed run at either side can be lost, and the inverse cut maps are 1-Lipschitz on integers. The inverse of an iterated cut is the corresponding iterate of the inverse cut. Thus by (4) the resulting length and displacement are
\[
                        L/\Lambda^j+o(N),\qquad z/\Lambda^j+o(N).    \tag{5}
\]
Their first starts are \(a/\Lambda^j+o(N)\). Here \(j\) is fixed before taking \(N\) large. There is no assertion of a joint estimate for arbitrarily deep derivatives of a fixed block.

## 4. A restriction on geometric families of repetitions

Suppose \(N_l\to\infty\), \(N_{l+1}/N_l\to\alpha>1\), and for all sufficiently large \(l\) there is a repeated word of length at least \(u N_l\) whose two starts are at most \(v N_l\), with displacement \(z_l\) such that
\[
                             z_l/N_l\longrightarrow z>0.
\]
Under (2) there exist positive integers \(i,j\) with
\[
                                 \alpha^i=\Lambda^j .              \tag{6}
\]

To prove this, fix any \(M\) and consider the repeats at \(l+i\) for \(0\le i<M\), shortening the words if needed to keep length comparable to \(N_{l+i}\). For each \(i\) take
\(j_i=\lfloor i\log\alpha/\log\Lambda\rfloor\) and differentiate \(t j_i\) times. At the common scale \(N_l\), the normalized displacements tend to
\[
                       z\alpha^i\Lambda^{-j_i}\in[z,z\Lambda].
\]
All the resulting lengths are at least \(uN_l/2\) for large \(l\), and their starts at most \(2v\Lambda N_l\), by (5). The constants are independent of \(M\). If (6) fails then all \(M\) limiting values are distinct. For fixed \(M\) they give \(M\) different actual displacements once \(l\) is large enough. This contradicts §2 for \(M>C(u/2,2v\Lambda)\).

## 5. A morphic presentation would supply such repetitions

Suppose \(W=\tau(\sigma^\infty(A))\), with \(\sigma\) a finite substitution prolongable on \(A\) and \(\tau\) a letter coding. The proof also permits an output morphism provided the encoded prefixes grow without bound. Discard unused letters. After replacing \(\sigma\) by a power, each sequence
\[
                              l_n(x)=|\tau\sigma^n(x)|
\]
is eventually zero or asymptotic to \(c_x n^{d_x}\alpha_x^n\) with \(c_x>0\), \(d_x\) a nonnegative integer and \(\alpha_x\ge1\) a spectral radius of an integer component matrix. In particular each \(\alpha_x\) is an algebraic integer. For clarity, take a common multiple of the cyclic periods of the nonzero irreducible components of the incidence matrix. Its diagonal blocks after powering are primitive or zero. Along a fixed path of blocks the generating function for lengths is a product of the block resolvents with the transition matrices and one factor of the variable per transition. Among the accessible nonzero blocks reaching a nonzero output, the largest Perron root gives the smallest pole modulus. The poles there are positive real by primitivity. The maximal number of such blocks on a contributing path gives the pole order, since their positive Perron projections have no cancellation along a nonzero path. The coefficient formula follows by partial fractions. Acyclic contributions are eventually zero.

Write \(N_n=l_n(A)\sim c n^d\alpha^n\). We have \(\alpha>1\). Otherwise a letter of least unbounded polynomial growth has, after the powering, a single self-loop and only bounded output on either side. More explicitly, follow a path to an unbounded letter in a terminal component among those with unbounded output. If that component had radius greater than one, \(A\) would also grow exponentially. An irreducible nonnegative integer matrix of radius one is a cycle, so after powering the letter has image \(u x v\) with \(u,v\) of bounded output growth. All accessible zero-output parts can be ignored. The two sequences \(\tau\sigma^n(u),\tau\sigma^n(v)\) are eventually periodic as finite words, since the tuple of images of letters with bounded output takes only finitely many values and evolves deterministically. At least one side has a nonempty period of concatenated output, or \(l_n(x)\) stays bounded. Iterating \(u x v\) would therefore give arbitrarily large exact powers in the output, contrary to §1.

For every letter \(x\) the limit \(l_n(x)/N_n=c'_x\) exists and is finite, by accessibility from \(A\) and the growth formulas. Fix \(k\). Adding lengths over the word \(\sigma^k(A)\) gives
\[
                       \sum_{x\text{ in }\sigma^k(A)} c'_x=\alpha^k
\]
with occurrences counted separately. Choose \(k\) so large that some letter with \(c'_x>0\) occurs at least twice. Its two images under \(\tau\sigma^n\) give equal words of length asymptotic to \(c'_x N_n\) in the prefix of length \(N_{n+k}\). Their displacement divided by \(N_n\) converges to the sum of \(c'_y\) over the fixed intervening word, including the first \(x\) and excluding the second. This is at least \(c'_x>0\). Section 4 applies.

Thus (2) and morphicity imply that \(\Lambda\) is multiplicatively dependent with \(\alpha\) and is an **algebraic integer**. Indeed \(\Lambda^j=\alpha^i\) is an algebraic integer and integrality is transitive. In particular at \(t=1\) the ordinary mean, if it exists, cannot be rational since it is strictly between 1 and 2. This proves the first assertion of (1). The argument is unchanged for a presentation of \(K\). One may discard the first site from both equal copies if needed, then view them in \(W\) after shifting the indices by one.

For a \(k\)-automatic presentation one may take \(\alpha\) to be an integer power of \(k\). [The stronger automatic restriction](automatic.md) also treats the possibility that the mean fails to exist. This is a different use of repeated words from [exact early returns](return_rigidity.md), which compares particular small terminal cuts at **all** heights.
