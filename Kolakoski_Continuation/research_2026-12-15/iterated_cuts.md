# Denominator restrictions and unbounded errors for repeated run cuts

16 December 2026 · Proposed proof for review

Put \(W=221121\ldots\), \(K=1W\), \(S(n)=\sum_{j<n}W_j\), indexing from zero. Superscripts denote iteration. Let \(t\ge1\) and let \(\Lambda=a/b>1\) be rational in lowest terms.

**Theorem.** Suppose
\[
                    \sup_{n\ge0}|S^t(n)-\Lambda n|<\infty .          \tag{1}
\]
Then \(b=2^k\) with \(0\le k\le\lfloor t/2\rfloor\). The prefix means \(S(n)/n\) have a **nondegenerate** interval of limit points. In fact there is an increasing bi-Lipschitz function \(F\) on the nonnegative half line satisfying
\[
           F^t(x)=\Lambda x,\qquad F(\Lambda x)=\Lambda F(x),
           \qquad S(n)=F(n)+O(1).                                  \tag{2}
\]
At almost every \(x>0\) all the derivatives
\[
                        r_i=F'(F^i(x)),\qquad 0\le i<t
\]
are rational. They multiply to \(\Lambda\), are not all equal and have at least \(k\) transitions from a value different from \(3/2\) to \(3/2\) in cyclic order.

In particular **unconditionally**, at every fixed \(t\ge1\),
\[
             \boxed{\quad \sup_{n\ge0}|S^t(n)-(3/2)^t n|=\infty .\quad}    \tag{3}
\]
The same results hold for \(K\). The implication from (1) to nonexistence of a digit frequency holds even for a real \(\Lambda>1\), by (2) and the [best-line theorem](best_line.md). The arithmetic conclusions use rationality and rule out (3)'s bounded-error alternative **even if there is no digit frequency**. The conclusions require no assumptions on factor complexity, recurrence, substitutions or automata.

## 1. Rescaling

Interpolate \(S\) linearly. Its increments on positive displacements are between one and two times the displacement. If (1) has bound \(M\), then
\[
                        |S(\Lambda n)-\Lambda S(n)|\le3M
\]
for integers \(n\), by comparing both terms with \(S^{t+1}(n)\). There is no integrality requirement on \(\Lambda n\). Rounding the input extends the bound to \(3M+4\Lambda\) for real arguments. As in the [automatic profile argument](automatic_profile.md), successive differences in
\[
                     F(x)=\lim_{m\to\infty}\Lambda^{-m} S(\Lambda^m x)
\]
are bounded by a summable geometric sequence uniformly on the half line. In particular \(E=\sup |F-S|<\infty\). The two Lipschitz bounds pass to \(F\), and the scaling identity follows by shifting the index. Iterating the approximants \(t\) times gives the dilates of \(S^t\) exactly. This iterate differs from \(\Lambda x\) by a bounded amount on real inputs by rounding, and the Lipschitz bounds allow passage to the limit in the composition. This gives (2).

For almost every \(x>0\), \(F\) is differentiable at every point of its forward orbit. Indeed \(F\) is Lipschitz and its inverse preserves null sets. At any such point the chain rule gives the slope product. By differentiating the scaling identity we have \(r_{i+t}=r_i\).

## 2. Rows at a differentiability point

Fix one such \(x\). Take \(p_0(m)=\lfloor\Lambda^m x\rfloor\) and \(p_i(m)=S^i(p_0(m))\). For each fixed \(i\),
\[
                      p_i(m)=\Lambda^m F^i(x)+O_i(1)
\]
by (2) and the Lipschitz bound. For every fixed pair of integer offsets \(v<w\), differentiability and exact scaling give
\[
      F(p_i(m)+w)-F(p_i(m)+v)=r_i(w-v)+o(1).
\]
Indeed divide the arguments by \(\Lambda^m\), linearize at \(F^i(x)\), then multiply back by \(\Lambda^m\). Replacing \(F\) by \(S\) on the left adds an error bounded by \(2E\), **independent** of \(i,v,w\).

Take a common subsequence on which the words of \(W\) around each \(p_i(m)\) converge on every fixed finite window and the parities of these cuts stabilize at each fixed height. All the centers tend to infinity. The limiting bilateral row at \(i+1\) is the integration of the limiting row at \(i\), with origin at the start of the run for letter zero. This holds on each finite window because it holds at the original cuts. The interval discrepancy relative to \(r_i\) is at most \(2E\) on every interval in every limiting row.

The [periodic balance theorem](periodic_balance.md) applies with \(C=2E\). Its conclusions prove all the restrictions on the slopes and denominator. In particular for \(\Lambda=(3/2)^t\) the reduced denominator is \(2^t\), giving (3).

## 3. Limit points and starting conventions

The limit points of \(S(n)/n\) form the range of \(F(x)/x\) on \([1,\Lambda]\). This follows by reducing arguments to that interval by scaling and approximating each \(x\) by \(\lfloor\Lambda^m x\rfloor/\Lambda^m\). If the range were a point, \(F\) would be linear everywhere and its derivatives would give a constant list. This is excluded by the same theorem. For arbitrary real \(\Lambda>1\) the rescaling in §1 still works. Linearity would give \(S(n)=rn+O(1)\) in contradiction with the best-line theorem. Continuity gives an interval.

The sum map \(S_K\) satisfies \(S_K(n+1)=1+S(n)\). The same identity holds for the iterates, so the bounded-error hypothesis and conclusion (3) are invariant under the change of convention. The functions \(S_K\) and \(S\) differ by at most one, giving the same profile when it exists.

For \(t=1\) the [best-line bound](best_line.md) already applies even to variable real slopes. The new point of (3) is that cancellations between successive levels cannot leave a bounded error at **any** fixed height. A [finite counting argument](iterated_range.md) strengthens (3) to a lower bound of order \(\log\log N\) on the maximum through \(N\). Unbounded error is compatible with a vanishing relative error, so this does not decide the ordinary Kolakoski frequency problem.

## 4. The first possible height for a rational fit

Use the [height-33 growth bounds](growth.md) for all successive expansions from digit 2. Under (1), \(S^{th}(1)^{1/(th)}\to\Lambda^{1/t}\). For the lower estimate if needed, first iterate until the length exceeds \(2M/(\Lambda-1)\), then apply (1) and sum its geometric errors. The initial lengths grow without bound since \(S(n)>n\) for \(n\ge1\). Hence
\[
               1.499984389662743\le\Lambda^{1/t}
                               \le1.500015600271525 .
\]
For each \(1\le t\le11\) and \(0\le k\le\lfloor t/2\rfloor\), raise these rational endpoints to power \(t\), multiply by \(2^k\) and keep the integers between them, discarding even ones if \(k>0\). The [exact comparison](verify_iterates.py) leaves just one triple, \(t=11,\ k=1,\ a=173\). Subject to the indicated finite growth calculation, **no rational slope has bounded error through height ten**, and at height eleven the only candidate is \(173/2\). Existence at this candidate is open.
