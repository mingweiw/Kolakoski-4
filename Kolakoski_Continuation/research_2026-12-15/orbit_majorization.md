# A sharp finite bound on classes of color lists

17 December 2026 · Proposed proof for review

Suppose the canonical row law is nonergodic. From a typical horizontal component, integrate \(h\) times with independent fair choices of color. How concentrated can the distribution on the final components be? The answer below bounds the largest mass of **any prescribed number of classes**, at every height, for every admissible starting component. A second version handles the actual reverse probabilities of the stationary component process.

For a fixed typical top row, a class consists of the color lists giving the same terminal component. These are also the orbits on the color lists of the [subgroup at this top row](orbit_products.md). One can read the whole argument without the subgroup interpretation.

## 1. A comparison tree

Use the [four parity types](mod8.md#phase-coordinates-and-the-component-input). In a component tree the allowed children are
\[
 P\longrightarrow U,V,\qquad U\longrightarrow D,\qquad
 V\longrightarrow P,\qquad D\longrightarrow P,P\ \text{or}\ D,D .   \tag{1}
\]
Here \(D\) denotes a parity type. A repeated type in a split denotes **distinct** children. Children at different branches cannot merge, because differentiation recovers the parent. A split consumes a choice of branch. A single child is reached with either entering color. These transitions hold on one common set of full measure for all finite choices by [absolute continuity](common_orbits.md#1-the-experiments-and-results).

Let \(1/2\le a<1\), \(b=1-a\). Allow either probability in \([b,a]\) at each split, subject to their sum being one. This includes the following two cases.

* Independent fair colors give \(a=1/2\).
* Under the [stationary component law](../background/985.md) each split has probabilities \(\lambda(f)/3\), where \(\lambda(f)\) is the mean of the child \(f\). The [height-28 interval certificate](smooth_bound.md) gives \(|\lambda(f)/(3/2)-1|\le1/24576\) by integration over a stationary row and passage to long intervals. Thus we can take
\[
                  a=\frac{24577}{49152}.                          \tag{2}
\]

Define four probability vectors of height \(h\), denoted by bold letters. Start with the single mass 1 at height zero in all four cases. Use concatenation in parentheses and the rules
\[
 \begin{split}
 \mathbf P_{h+1}&=(a\mathbf V_h,b\mathbf U_h),&
 \mathbf V_{h+1}&=\mathbf P_h,\\
 \mathbf D_{h+1}&=(a\mathbf P_h,b\mathbf P_h),&
 \mathbf U_{h+1}&=\mathbf D_h .
 \end{split}                                                       \tag{3}
\]
Thus the comparison always sends \(D\) to two copies of \(P\), and favors \(V\) at \(P\).

**Theorem.** From a root of type \(X\), the vector of probabilities of the distinct outcomes after \(h\) steps is majorized by \(\mathbf X_h\). That is, after sorting in decreasing order and padding with zeros, each partial sum is at most the corresponding partial sum for (3). With the starting type unspecified one can always use \(\mathbf V_h\).

Equality is possible in the abstract rules at every height simultaneously, simply by using (3). In the fair case the [four-label subgroup construction](section_models.md) realizes the orbit sizes at all depths with the actual section rules. We have no realization of this comparison tree by horizontal ergodic components.

## 2. The refinement behind the theorem

Run (3) with a stream of independent coins of probabilities \(a,b\). Use the first outcome for \(V\) at \(P\). At a \(D\) use the next coin for the choice between its two \(P\)'s. No coins are consumed at \(U,V\). A terminal event is a cylinder on the consumed coins.

First we show that \(\mathbf D_h\) is a **refinement** of \(\mathbf P_h\). This means its entries can be combined in disjoint groups giving exactly the entries of \(\mathbf P_h\). Run both processes against the identical coin stream. Call a step with a single child free. Each visit to \(P\) gives one free step just after it. The next visit to \(P\) comes two steps after this visit if the outcome was \(V\), three steps after it otherwise. If the \(k\)-th visit to \(P\) reads coin number \(i_k\) (numbering from one), then
\[
 i_{k+1}=i_k+1+\mathbf1_{\{\text{coin }i_k\text{ has the second outcome}\}},
 \qquad \text{time of free step } k=i_k+k.                         \tag{4}
\]
The initial indices are 1 from \(P\) and 2 from \(D\). The map on the right of the first equation is nondecreasing in the integer argument \(i_k\) for **every** stream. Thus the \(k\)-th free step comes at least as early from \(P\) as from \(D\). By any horizon \(h\) the latter process has consumed at least as many coins. Its cylinder is contained in the former cylinder. This proves the refinement.

It follows that \(\mathbf U_h\) refines \(\mathbf V_h\). Also \(\mathbf P_h\) refines \(\mathbf V_h\) by extending the observation by one step, and \(\mathbf D_h\) refines \(\mathbf P_h\). This proves the claimed comparison between the four reference vectors.

For any nonnegative vector \(x\) put \(T_z(x)=\sum_i(x_i-z)_+\), for \(z\ge0\). Comparing all \(T_z\) is equivalent to comparing all decreasing partial sums. Indeed \(T_z\) is the maximum over \(m\) of the first \(m\) sum minus \(mz\), and the first \(m\) sum is the minimum over \(z\) of \(T_z+mz\).

An elementary rearrangement will be useful. If \(y\) refines \(x\), then
\[
                 (b x,a y)\ \preceq\ (a x,b y).                    \tag{5}
\]
In fact \(((at-z)_+-(bt-z)_+)/t\) is nondecreasing for \(t>0\). Splitting an entry can only decrease the sum of these differences before division by \(t\). This proves (5) for each \(T_z\). Mere majorization in place of refinement would require a separate argument.

Now induct on height. Replacing either conditional child vector by its majorant increases every \(T_z\) after multiplication by its branch probability, since \(T_z(c x)=cT_{z/c}(x)\). For fixed child vectors the result is convex in the first branch probability, so an endpoint of \([b,a]\) is optimal. At \(D\), replace both conditional vectors by \(\mathbf P_h\), also permitted for \(D,D\) children by the refinement. At \(P\) apply (5) with \(x=\mathbf V_h,y=\mathbf U_h\). This gives exactly (3). The single-child steps are immediate.

## 3. Exact binomial formula for fair lists

For a class \(O\), let \(F\) count free steps on its path. It has \(|O|=2^F\) lists and fair probability \(2^{F-h}\). In the reference process from \(P\), (4) gives
\[
 \Pr\{F\ge k\}=\Pr\{\operatorname{Bin}(k-1,b)\le h-2k\},\qquad k\ge1 .     \tag{6}
\]
For arbitrary allowed choices the right side is an upper bound. At a visit to \(P\) the conditional probability of taking the longer route is at least \(b\). Use successive fresh uniform random numbers at the visits and count a compulsory long route whenever the number is below \(b\). A \(D,D\) choice only adds time, and infinite waiting is allowed. If starting from \(D\), subtract one from \(h\) on the right. From \(V\) or \(U\) take one free step first and continue from \(P\) or \(D\) respectively.

For \(a=b=1/2\) consecutive differences of (6), multiplied by \(2^{h-k}\), give the number of classes of size \(2^k\) in the reference vector. Thus even very large heights require only binomial sums to compute sharp list bounds. For any \(2/5<\beta<1/2\), uniformly for every allowed tree with fair colors,
\[
 \limsup_{h\to\infty}h^{-1}\log\Pr\{F\ge\beta h\}
 \le -\beta\,D_{\rm KL}(1/\beta-2\;\|\;1/2).
\]
Here \(D_{\rm KL}(s\|p)=s\log(s/p)+(1-s)\log((1-s)/(1-p))\). Rounding and a fixed change of starting type have no effect in this open range. Equality of the rate for (3) follows from the largest term of the binomial sum and Stirling's formula.

The [moment calculation](orbit_moments.md) turns the comparison into exponential estimates for pairs, triples and lists. The finite checks in [verify_majorization.py](verify_majorization.py) include direct optimization over the possible splits at each height.
