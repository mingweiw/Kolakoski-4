# The probability of a full window of addresses

17 December 2026 · Proposed proof for review

Take a bilateral smooth hierarchy. At each physical site record its digit and its first \(h\) trits, or equivalently the key and offset of its enclosing \(h\)-tile. Write \(Z=Z_h(n)\) for \(n\) consecutive records, \(w\) for their ordinary digit word, \(U_h\) for the first record and \(D_h=2\cdot3^h\). We take \(n\ge1,\ h\ge0\). The canonical stationary probabilities of \(Z,w\) are denoted by \(p(Z),\rho[w]\). Every admissible window has positive mass.

**Theorem 1.** The two separate probabilities, of the ordinary window and of a single initial address, give a sharp estimate for the joint record of **all** the addresses.
\[
       \boxed{\quad
       \frac{1}{27}\min\{\rho[w],1/D_h\}
              \ \le\ p(Z)\ \le\ \min\{\rho[w],1/D_h\}.
       \quad}                                                     \tag{1}
\]
The constant 27 is best possible, even when restricting the test windows to those occurring in the classical sequence. This is a statement about canonical probabilities. It makes no assumption about the limiting frequencies in that sequence.

## 1. An exact probability

Let \(v\) be the interval in the driver row consisting of all digits whose \(h\)-tiles meet the observed window. Include a tile even if only one site is used. In particular \(v\) may be a singleton. Let \(H\) count trimmed derivatives to length at most one and \(e\) be the terminal length. Then
\[
              \boxed{p(Z)=3^{-h}\rho[v]
                       =3^{-h-H(v)}2^{-e(v)}.}                    \tag{2}
\]
Indeed the addresses determine each touched key, the offsets and all the boundaries, including those between identical types. Conversely it suffices to give \(v\), the \(h\) entering colors at its initial cut and the offset of the first site. We fix \(n\) and require that the last touched tile be exactly the last letter of \(v\). At a cut, the [canonical sampling rule](coincident_returns.md#2-one-top-row-and-one-infinite-path-of-colors) gives the driver law \(\rho\) and \(h\) independent fair colors. Cut intensity is \((3/2)^{-h}\). Shifting the cut by the specified offset preserves the probability of the event. This gives (2) by the [ordinary cylinder formula](renyi.md). In particular a single address has probability \(1/D_h\).

## 2. Bounding the number of steps still concealed

The upper bound in (1) follows by forgetting information. For the lower bound, extend the marks upward, if necessary, to
\[
                            j=\max(h,H(w)).
\]
The deeper cylinder is contained in the given one. At depth \(H(w)\) at most seven tiles touch the window, and at most six if \(e(w)=0\). This is the [window estimate](word_entropy.md#the-window-estimate). To recall its proof, the trimmed word loses at most three further driver letters at each end relative to the entire interval touched, uniformly over the levels. Given a margin of three, four omitted runs at one end would have to fit in the three sites of the margin plus a possible newly trimmed singleton. Even allowing just one site of the outermost run, the other three need at least four sites, since the driver has no triple. At the terminal level only the two margins and at most one surviving letter remain. The number of touching tiles cannot increase at larger depths.

Every smooth word of length at most seven has height at most three. Through length six the height is at most two. One can check these two facts by listing the binary words, trimming their run lengths and discarding illegal derivatives. The [finite check](verify_marked_mass.py) does this, so (2) gives
\[
 p(Z)\ge 3^{-j}/54,\qquad
 p(Z)\ge 3^{-j}/18\quad\text{if }e(w)=0 .
\]
If \(h\ge H(w)\), use \(1/D_h=3^{-j}/2\). If \(H(w)>h\), use \(\rho[w]=3^{-j}2^{-e(w)}\), with the better bound in the empty case. This proves (1). We have also proved
\[
               p(Z)\ge \rho[w]/27\qquad(H(w)\ge h),               \tag{3}
\]
including the case \(H(w)=h,\ e(w)=0\), when \(1/D_h\) is the smaller probability.

**Equality example.** From driver \(2212212\), integrate literally with entering colors \(2,1,1,2,2,2\), in that order. Of the resulting 91 sites, take indices 19 through 70 inclusive. These start and end at the last site of the first tile and the first site of the seventh tile. The driver has height 3 and ends at the singleton 2. The 52-digit window has height 6 and also ends at 2 under differentiation. Thus \(\rho[w]=1/D_6\) and \(p(Z)=1/(27D_6)\). In \(W=221121\ldots\) the driver starts at index 3,108 and its sixth cut image is 35,412. The marked example starts at **35,431** in zero-based indexing. Direct generation of 36,000 digits suffices to check the example.

## 3. Comparison valid even for arbitrary sampling

For \(h\ge1\) let \(V_h\) be the shortest digit prefix with derivative height \(h\). Height is monotone under extension and increases in steps of at most one. Define \(Y\) by taking the longer of \(w\) and \(V_h\). This is the join of those two ordinary prefix partitions. All statements concern marks realized in smooth hierarchies. They therefore also apply to empirical samples without assuming any invariance of the sampling law.

**Theorem 2.** For each \(Y\) there are at most 27 possible \(Z\). For each \(Z\) there are at most seven possible \(Y\). Hence at every Rényi order \(0\le s\le\infty\), including Shannon entropy,
\[
           -\log7\le H_s(Z)-H_s(Y)\le\log27 .                      \tag{4}
\]

Indeed, \(Y\) always has height at least \(h\). By (3) at most 27 fully marked versions of this entire prefix are possible, since their canonical probabilities sum to \(\rho[Y]\). Each restricts to one \(Z\). Conversely \(Z\) gives \(w\) and \(U_{h-1}\) by truncation. The [seven-prefix theorem](height_address.md) leaves at most seven possibilities for \(V_h\). This bounds the other degree. The joint partition refines either marginal partition with the indicated bound on splitting. Applying the power-mean inequalities within each cell proves (4), with the endpoint orders obtained by continuity.

For an arbitrary law \(\mu\) let \(I_\mu(A)\) denote the negative logarithm of the mass of the observed cell. Since ordinary prefix cylinders containing the same point are nested,
\[
 H_\mu(Y)=E_\mu\max\{I_\mu(w),I_\mu(V_h)\}.
\]
For the canonical law (1) gives the stronger pointwise estimate
\[
  0\le -\log p(Z)-\max\{-\log\rho[w],\log D_h\}\le\log27.           \tag{5}
\]
Thus the information in a marked window is, to bounded error, the larger of two ordinary quantities. The [exact histogram](marked_counts.md) and [moment analysis](marked_orders.md) investigate what happens near their transition.
