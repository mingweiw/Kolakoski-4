# A stationary digit error cannot have a finite-entropy record

17 December 2026 · Proposed proof for review

Consider a shift-invariant probability \(\mu\) on bilateral smooth rows. Suppose that reading the successive run lengths at a typical run start gives law \(\mu\) again. Let \(T\) denote the horizontal shift. Use natural logarithms.

**Theorem.** There is no invariant probability on triples \((x,u,P)\) projecting to \(\mu\), with the following properties.

* The coordinate \(u\) is real and \(P=(P_k)_{k\in\mathbb Z}\) is a list of nonnegative weights of sum at most one.
* The transformation preserving the probability is
\[
                \mathcal T(x,u,P)=(Tx,u+x_0-r,P)                    \tag{1}
\]
for some constant \(r\).
* The expected cost of the current integer bin is finite,
\[
                         E I<\infty,\qquad I=-\log P_{\lfloor u\rfloor}.    \tag{2}
\]

The weights are allowed to depend on the sample as long as they stay unchanged along the row. In particular, a real solution of \(f(Tx)-f(x)=x_0-r\) cannot have finite Shannon entropy of \(\lfloor f\rfloor\). Choose \(u=f(x)\) and take the bin probabilities as weights. This implies the [logarithmic obstruction](log_transfer.md), by comparison with weights proportional to \((1+|k|)^{-2}\). A distribution on extremely widely separated integers can have finite entropy and infinite logarithmic moment.

The result will be used with histograms that can change between [different segments of the classical sequence](entropy_lines.md). The important point is that (2) charges surprising values, regardless of their numerical size.

## 1. How far can an interval move in value?

Write \(\widetilde\mu\) for a proposed invariant law. As \(u\) is finite, telescoping (1) shows that the ordinary averages of \(x_i-r\) tend to zero in probability. They are bounded, so \(r=\int x_0\,d\mu\), and \(4/3\le r\le5/3\) by absence of triples. In particular each step of \(u\) has size at most one.

For an interval \([a,b)\) in an extended row, put \(\Delta=|u_b-u_a|\), \(u_i=u\circ\mathcal T^i\). For every real \(K\ge4\),
\[
                   \Delta\le K+
                 2\sum_{j=a}^{b-1}\mathbf1_{\{I_j\ge\log(K/4)\}} .     \tag{3}
\]
Indeed, if \(\Delta>K\), at least \(\Delta-1\) distinct bins must be visited at sites from \(a\) through \(b-1\), since an integer bin can change by at most one per step. There are at most \(K/4\) bins of weight greater than \(4/K\). Thus more than half of \(\Delta\) sites have cost at least \(\log(K/4)\). This argument works in both directions, including when the last endpoint enters a new bin.

## 2. Counting from a typical cut

Use a finite hierarchy of height \(H\) as in the [square-integrable proof](square_transfer.md#1-sampling-the-starts). The top row is numbered zero and the image of cut \(n\) on row \(i\) is \(p_i(n)\). For each row at the marked cut, take an extension from the conditional law of \((u,P)\) given the row. Follow (1) to all other sites on that row. Conditional extensions can be sampled independently given the marked rows. No relation between extensions of different rows is required.

For every fixed \(n\), row \(i\) marked at \(p_i(n)\), with its extension, has law \(\widetilde\mu\) conditioned on an \(i\)-cut. Indeed the row law at zero has this conditioning, and moving to the next \(i\)-cut preserves the induced probability, also on the extension. The cut intensity is \(r^{-i}\), by successive run induction. For a positive integer \(L\) put
\[
 \begin{split}
  J_i(n)&=[p_i(n),p_i(n+L)),\qquad l_i(n)=|J_i(n)|,\\
  e_i(n)&=l_{i+1}(n)-r l_i(n)
          =u^{(i)}_{p_i(n+L)}-u^{(i)}_{p_i(n)} .
 \end{split}
\]
In the last row define \(l_{H+1}\) by the digit sum. For nonnegative measurable \(a\) on the extension we have
\[
        E\sum_{j\in J_i(n)} a(\mathcal T^j\omega_i)
                              =L r^i\int a\,d\widetilde\mu ,       \tag{4}
\]
where \(\omega_i\) is row \(i\) marked at zero. Count from every \(i\)-cut through its next \(L\) tiles. Each physical site is counted exactly \(L\) times. Stationarity and division by the cut intensity give (4).

Using \(K_i=4\sqrt{Lr^i}\) in (3) and applying (4) gives
\[
 \frac1L\sum_{i=0}^H r^{-i}E|e_i(n)|
   \le \frac4{\sqrt L(1-r^{-1/2})}
              +2\sum_{i\ge0}\Pr\{I\ge(\log L+i\log r)/2\}.           \tag{5}
\]
This tends to zero as \(L\to\infty\), uniformly in \(H,n\). The number of thresholds exceeded is at most \(1+2I/\log r\), and tends to zero pointwise.

For any fixed \(\eta>0\) call \(n\) good if \(\sum_{i=0}^H r^{-i}|e_i(n)|\le\eta L\). A fixed sufficiently large \(L\) makes this event have probability at least \(3/4\) for each \(n,H\). On a good start, summing the successive normalized length changes gives
\[
      |l_i(n)-r^i L|\le\eta r^i L,\qquad
      |m(J_i(n))-r|\le\eta/(1-\eta) .                               \tag{6}
\]
The first estimate holds through \(H+1\), the second through \(H\). Here \(m\) is the average digit. With \(L=1\), (5) also gives summability of the expected absolute errors of the means of the tiles at a typical physical site, as in [the key argument](greedy_keys.md). This last fact does not require using the same \(L\) as in (6).

## 3. Away from the central slope

Assume \(r\ne3/2\), take \(\eta<\min(1/8,|r-3/2|/8)\) and use (6) with \(L\ge8\). In a block of \(B=4\cdot2^L\) top starts, with probability at least \(1/2\), at least half are good. Two such starts \(n<m\) have identical length-\(L\) words. Specify both starts and the entire top word on \([n,m+L)\) on some event \(E\) of probability at least \(\alpha>0\), uniformly in \(H\), by finite counting. The specification may change with \(H\).

Both intervals expand to the same word at every step. Indeed the next two candidate outputs from a common word are complementary. Only one has mean strictly on the prescribed side of \(3/2\). This also fixes the integration of the entire intervening word. Consequently \(d_i=p_i(m)-p_i(n)\) is deterministic on \(E\) through \(H\). At corresponding offsets in the two intervals the difference of the \(u\)'s is always \(d_{i+1}-rd_i\), for \(i<H\). This uses (1) along one and the same extended row.

Apply the [bounded clipping argument](log_transfer.md#3-bounded-functions-suffice-for-the-square-estimate) to \(g\) obtained by clipping \(u\) at \(\pm A\). Choose \(A\) so that \(\Pr(|u|>A)<\alpha/(32L)\). Use window lengths \(s_i=\lfloor r^i\rfloor\) and comparison radii \(k_i=\lceil Br^i/\alpha\rceil\). The expected displacement of the specified top positions is \((m-n)r^i\) by (4). As their displacement is deterministic on \(E\), its value there satisfies \(d_i\le k_i\).

The spectral bound on the squared differences of the \(s_i\)-site averages applies to the unitary shift on \(L^2(\widetilde\mu)\). Its multiplier at \(z\) on the unit circle is at most
\[
     \min(4,k_i^2|1-z|^2)\min(1,4/(s_i^2|1-z|^2)),
\]
summable uniformly in \(z\) by two geometric series, with zero contribution at 1. Comparing the two base points to common sites in their overlapping neighborhoods and averaging the first offset over \(0,\ldots,s_i-1\) gives an upper bound independent of \(H\). Indeed the restricted offset law at each end has density at most \(Lr^i/s_i\le2L\) by (4), since the full \(2s_i\) offsets fit on \(E\). This is [the matched-offset estimate](square_transfer.md#3-a-square-function-bound-at-matched-offsets).

On averaging over two independent offsets in \(0,\ldots,s_i-1\) the probability of \(E\) and any clipping at their sum on either side is at most \(4L\Pr(|u|>A)\), by (4). For at least \(\alpha/2\) of the joint samples of the event and the first offset, half or more of the second offsets retain the exact difference. All the other differences have the same weak sign by monotonicity. Thus the contribution at height \(i\) is at least \(\alpha(d_{i+1}-rd_i)^2/8\). This proves a uniform bound on \(\sum_{i<H}(d_{i+1}-rd_i)^2\). As \(1\le d_0<B\) and \(d_{i+1}\le2d_i\), a diagonal subsequence gives an infinite sequence with finite square sum. The [integer determinant argument](square_transfer.md#4-the-arithmetic-obstruction) forces \(r\) to be Pisot. The [stack interval](sibling_laws.md#1-counting-descendants) and the [integer exclusion](best_line.md#4-a-small-pisot-exclusion-with-integer-coefficients) contradict this.

## 4. At the central slope

Suppose \(r=3/2\). Put \(g=\lfloor2u\rfloor\), so the increment is \(2x_0-3\), always odd. The weights \(Q_k=P_{\lfloor k/2\rfloor}/2\) give the integer \(g\) a cost
\[
                   Z=-\log Q_g=I+\log2,\qquad EZ<\infty .
\]
Let \(b\) be the location of \(g\) conditional on the invariant field of the extended row, defined by \(E(\arctan(g-b)\mid\mathcal I)=0\). This uniquely specifies an invariant measurable real number almost surely. The empirical version on an interval is denoted \(\operatorname{loc}\). Both locations translate by a common additive shift of all the inputs.

For almost every extended row the location of \(g\) on every interval containing the origin tends to \(b\) as the length tends to infinity. Apply the two-sided ergodic theorem to the bounded functions \(\arctan(g-b\pm\epsilon)\) for positive rational \(\epsilon\). Their conditional means have opposite strict signs. This is the same location argument as in [the logarithmic proof](log_transfer.md#4-predicting-an-integer-at-the-central-slope), without any moment condition on the location itself.

Use good starts with \(\eta=1/8\), \(B=2^H\), and retain the event of at least \(B/2\) good starts among \(0,\ldots,B-1\). This event has probability at least \(1/2\). Conditional on the hierarchy with all extensions in this event, choose uniformly among its good starts. Record the top length-\(L\) word and the integers \(g^{(i)}_{p_i(n)}\), \(0\le i<H\).

The record identifies \(n\). Indeed equal integers at two starts give successive displacements \(d_{i+1}=3d_i/2\). Thus \(2^H\) divides their original separation. Given the preceding record, the current interval word is known. At each previous row the parity of the recorded integer relative to the reference at zero gave the initial run color, by the odd increments. Consequently all current \(g\)-values relative to the first value on the interval are known.

Predict the integer by rounding \(b\) for that row minus the location of the relative values. A mistake requires the empirical location of \(g\) on \(J_i(n)\) to differ from \(b\) by at least \(1/2\). From such a good interval, take a uniform offset, which is allowed since the number of offsets is already known. For any nonnegative test \(a\), the expectation at the offset under all the selections above is at most \(8\int a\,d\widetilde\mu\). Indeed restricting to retained hierarchies costs at most two, choosing among good starts costs at most two and the inverse interval length is at most \(2/(Lr^i)\). Apply (4), averaging over the \(B\) initial positions. A mistake therefore has probability \(\epsilon_{i,H,L}=o_L(1)\) uniformly in \(i,H\), since at the offset some interval of length at least \(L/2\) containing it must have the indicated location error.

Given the hierarchy and past record, the random offset is uniform on a known set, independently of the integer being predicted. It costs no conditional information about that integer. Encode the mistake indicator. On a mistake encode \(g\) at the offset using \(Q\) for that row. This determines the required integer by subtracting the known relative increment. By the entropy inequality and concavity the conditional entropy averaged over histories is at most
\[
       H_b(\epsilon_{i,H,L})+
                    M\epsilon_{i,H,L}+8 E[Z\mathbf1_{\{Z>M\}}]       \tag{7}
\]
for every \(M>0\), where \(H_b\) is binary entropy. The last two terms split the cost of a mistake at the cutoff \(M\). The weights are the same at every offset in a given row, as required for the conditional entropy bound. First increase \(M\) and then \(L\). Each integer costs \(o_L(1)\) in entropy, uniformly.

The entropy chain rule now gives
\[
                    (H-1)\log 2\le L\log 2+H o_L(1) .
\]
Choose \(L\) large and then \(H\) large to get the contradiction. This proves the theorem.
