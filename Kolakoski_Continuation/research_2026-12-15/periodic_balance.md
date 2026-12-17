# Rational slopes in a periodic hierarchy of balanced rows

16 December 2026 · Proposed proof for review

A row is a two-sided sequence of 1 and 2. Its integration replaces consecutive digits by runs of those lengths, alternating the two colors. Use \(q=3/2\). Suppose we have rows \(y_0,y_1,\ldots\), each integrated to the next, with **one** constant \(C<\infty\) and periodic real numbers \(r_{i+t}=r_i\) such that
\[
              \left|\sum_{a\le j<b}(y_i)_j-r_i(b-a)\right|\le C
                       \quad(a<b,\ i\ge0).                         \tag{1}
\]
Different rows may have different origins and entering colors. We need no recurrence or frequency hypothesis beyond (1).

**Theorem.** Suppose \(\Lambda=r_0\cdots r_{t-1}=a/b\) is rational in lowest terms. Put
\[
            u=\#\{0\le i<t:r_i\ne q,\ r_{i+1}=q\}.
\]
Then **every** \(r_i\) is rational, and
\[
                 b=2^k,\qquad 0\le k\le u\le\lfloor t/2\rfloor .   \tag{2}
\]
In particular a constant list is impossible. The [application to the classical sequence](iterated_cuts.md) does not assume an automatic presentation.

It suffices that all rows are smooth, as will be assumed below. In fact we can always discard the first three rows to obtain the elementary bounds needed here. In a row after three integrations there are no triples and its run lengths cannot contain \(21212\) or \(12121\). Indeed the middle three singleton runs in such an alternating factor would force a triple two levels up. In any group of three 1-runs paired with their following 2-runs at least three eighths of the digits are 2. The only failure would have lengths \(212121\). Exchanging colors yields
\[
                  11/8\le r_i\le13/8,\qquad \Lambda>2^u.             \tag{3}
\]
For the strict inequality, the \(u\) disjoint pairs counted in its definition have product at least \(33/16\) each. If starting with arbitrary rows, the subsequent limiting construction uses only rows arbitrarily far down the chain, so that all their fixed numbers of derivatives are smooth in the limit.

## 1. Making the row laws periodic

A horizontal law is a probability invariant under the shift by one site. On such laws use the [linear run derivative](eigenlaws.md), \(A\mu\), which restricts to run starts and reads the run-length sequence there without normalizing. It is continuous on rows with bounded runs, with mass between \(1/2\) and 1 for inputs of mass one. Its first digit has integral 1, by counting every site in a run.

There are horizontal laws \(\mu_i\), periodic with period \(t\), supported on rows obeying (1) with their respective \(r_i\), such that
\[
                            A\mu_{i+1}=\mu_i/r_i .                 \tag{4}
\]
To see this, take a long finite stretch of the hierarchy. Form a horizontal law by averaging translates of its last row and taking a limit. Differentiating with normalization gives a horizontal law supported on the shift closure of the preceding row, since the run lengths of every translate are a translate of that row. Repeat, keeping the indices of the original rows. The means are \(r_i\), by integrating (1) and dividing by lengths tending to infinity. This gives (4) on the stretch, since the integral of the first digit under \(A\mu_{i+1}\) is 1. Average these lists over translates by multiples of \(t\) in stretches of length tending to infinity. For each residue one may average over the same number of complete periods and discard one last period. The end effects in the linear identity (4) vanish. Take a common weak limit. The interval inequalities are closed conditions. Every fixed number of differentiations is available in the limit, even if it was unavailable in the first few rows. This proves the assertion.

For a finite height \(H\) sample \(\mu_H\) at an \(H\)-cut, meaning condition on the origin being a start of an expansion through \(H\) integrations. Mark all the ancestors there. The law on row \(i\) is \(\mu_i\) conditioned on an \(i\)-cut, and the top row has law \(\mu_0\). Indeed successive restriction and reading of run lengths gives \(A^{H-i}\mu_H\), a constant multiple of \(\mu_i\), before the last \(i\) start conditions. The intensity of \(i\)-cuts under \(\mu_i\) is
\[
             1/P_i,\qquad P_i=\prod_{j<i}r_j,\quad P_0=1 .
\]
Moving the mark by any number of consecutive top letters and following it down to all its images preserves the joint law. This is invariance of the induced law under the next \(H\)-cut, also obtained by partitioning starts by their distance to the next start and shifting the pieces. No independence between heights is needed.

## 2. Recording nearly equal displacements at little cost

Fix \(\epsilon>0\) and any desired cost \(\tau>0\) in bits per step. Work in one sampled hierarchy. Write \(n_i\) for the cut on row \(i\) below a top cut \(n\). For \(L\) consecutive letters at \(n\), let \(I_i(n)\) be the interval they produce on row \(i\). Use the potential
\[
 R_i(0)=0,\qquad R_i(p+1)-R_i(p)=(y_i)_p-r_i,\qquad m_i=\inf_{p\in\mathbb Z}R_i(p).
\]
By (1) the range of \(R_i\) has width at most \(C\). Include both boundary cuts of an interval when taking its extrema. At step \(i<H\) record the integer
\[
                 z_i(n)=\left\lfloor
          \frac{\min_{I_i(n)}R_i-m_i}{\epsilon}\right\rfloor .
\]
If two top starts have the same \(z_i\) and the same word in their respective \(I_i\), then \(R_i(n_i)\) differs by less than \(\epsilon\) at these starts. Indeed the minimum of the internal prefix sums relative to the left endpoint is identical. Consequently with \(d_i=n'_i-n_i\) we have
\[
                         |d_{i+1}-r_i d_i|<\epsilon .               \tag{5}
\]
The colors used for the two next integrations are identical exactly when \(d_i\) is even.

**Cost lemma.** For a sufficiently large fixed \(L\), for arbitrary \(B,H\ge1\) one can choose one hierarchy in which, under a uniform top start \(0\le n<B\), the entropy of \((z_0,\ldots,z_{H-1})\) is at most \(\tau H\). Increasing \(L\) is allowed. This entropy is over the finite set of starts, with the hierarchy fixed.

First consider \(\mu_i\) at an ordinary site. Call it bad if the range width on the next \(\lfloor L/2\rfloor\) letters falls short of the full bilateral width by at least \(\epsilon\). The probability of this event tends to zero. Indeed almost surely every finite word found anywhere in a row occurs arbitrarily far to its right by recurrence, applied to the countably many cylinders and translates. The full width is the supremum of the widths on these words. The estimate is uniform in \(i\) by periodicity of the laws.

We must justify passage to an \(i\)-cut, since its intensity can be very small. Every \(l\)-letter interval expanded through \(i\) steps has length between \(P_i(l-C')\) and \(P_i(l+C')\), with \(C'=3C\). Divide the successive errors by \(P_j\) and use \(\sum_{j\ge1}P_j^{-1}\le3\) by (3). Fix an integer \(m>2C'+2\). For \(L\) sufficiently large, every site in the initial \(m\) expanded letters of \(I_i(n)\) has its next \(\lfloor L/2\rfloor\) letters inside \(I_i(n)\). If \(z_i(n)\ne0\), all those sites are bad. There are at least \(P_i m/2\) of them. Over all \(i\)-cuts a given site belongs to at most \(m\) such initial portions, since the consecutive tiles partition the line. Counting with the intensity \(1/P_i\) gives
\[
             \Pr_{\mu_i}(z_i\ne0\mid i\text{-cut})
                             \le 2\Pr_{\mu_i}(\text{bad}).
\]
Equivalently, send unit mass from each such cut to each of the sites in its portion. Translation invariance equates expected outgoing and incoming mass.

The expected proportion of nonzero entries over the \(BH\) choices of start and height can thus be made smaller than any fixed \(\eta>0\), using the induced invariance from §1. Fix a realization with at most that proportion. Each entry has at most \(1+\lfloor C/\epsilon\rfloor\) values. Entropy subadditivity and concavity of the binary entropy function bound the total by
\[
             H\big[h_2(\eta)+\eta\log_2(1+\lfloor C/\epsilon\rfloor)\big]
\]
for \(0<\eta<1/2\). Choosing \(\eta\) small enough proves the lemma. The same proof works for a chain of laws with just finitely many distinct laws in place of periodicity.

## 3. An exact rational dilation after each period

Take \(H=th\) and fix
\[
              0<\epsilon<\min\{1/2,\,1/[b(2^t-1)]\}.
\]
In addition to the \(z_i\), record the top \(L\)-word and the entering color at the \(uh\) steps with \(r_i\ne q,\ r_{i+1}=q\). Enlarge the fixed \(L\) so that \(L|r_j-q|>C\) for every noncentral \(r_j\).

Two equal records give identical words at all steps and (5) throughout, by induction. If \(r_i=q\), (5) forces \(d_i\) even by integrality. If \(r_{i+1}\ne q\), opposite orientations would give complementary words of the same length at least \(L\) on row \(i+1\). Their means average to \(q\), contradicting (1). In the remaining case the recorded bit gives the orientation. This proves the induction. Iterating (5) over **any** \(t\) successive steps gives
\[
             |d_{i+t}-\Lambda d_i|<(2^t-1)\epsilon<1/b .
\]
The left side is a multiple of \(1/b\), so
\[
                         d_{i+t}=\Lambda d_i\qquad(0\le i\le H-t). \tag{6}
\]

For an arbitrary \(\xi>0\) take \(\tau<\xi/t\) and \(B=\lceil2^{(u+\xi)h}\rceil\). For all sufficiently large \(h\) the entropy of the combined record is at most \(L+\tau th+uh<\log_2 B\). Hence two different starts have identical records. Order them so \(0<d_0<B\). Equation (6) implies \(b^h\mid d_0\), yielding \(\log_2 b\le u\) by letting \(\xi\) decrease.

## 4. Rationality of the individual slopes

Choose \(\xi>0\) with \(2^{u+\xi}<\Lambda\) using (3). For every sufficiently large \(h\) choose one of the pairs just obtained, writing its displacements as \(d_i(h)\). For \(0\le i<t\), (6) repeats the ratio \(d_{i+1}/d_i\) up to the last period, where (5) gives
\[
 \left|\frac{d_{i+1}(h)}{d_i(h)}-r_i\right|
             <\frac{\epsilon}{\Lambda^{h-1}d_i(h)},\qquad
                    0<d_i(h)\le 2^t\lceil2^{(u+\xi)h}\rceil .
\]
The ratios at \(h\) and \(h+1\) must agree eventually. Indeed their difference times \(d_i(h)d_i(h+1)\) is an integer of absolute value tending to zero. Their common eventual value is \(r_i\), proving rationality. No single hierarchy realizing all the pairs was required.

## 5. Removing the odd factors

Now decrease \(\epsilon\) to be smaller than the reciprocal of every reduced denominator of \(r_i\). Reapply the cost lemma, allowing a new fixed \(L\). At any step with equal words and offsets, (5) implies
\[
                              d_{i+1}=r_i d_i .                     \tag{7}
\]
Write \(v_2\) for the exponent of 2 in a nonzero rational number, \(k=v_2(b)\). Choose a fixed positive integer \(c\) so \(c+v_2(P_j)\ge1\) for \(0\le j<t\). Instead of orientation bits, record \(n\bmod 2^{kh+c}\). For equal records we get \(d_i=P_i d_0\) inductively, since \(P_{lt+j}=\Lambda^l P_j\) ensures \(d_i\) even for every \(i<H\). This supplies each next orientation. The entropy argument with \(B=\lceil2^{(k+\xi)h}\rceil\) now gives \(\log_2 b\le k\). Thus \(b=2^k\), proving (2).

For a constant list, \(u=0\), so \(r_0^t\) would be an integer. A rational \(r_0\) strictly between 1 and 2 cannot have that property. This last conclusion uses rationality of the **product** as a hypothesis. The argument does not exclude a constant irrational slope with irrational \(t\)-th power.
