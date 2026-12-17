# A sharp threshold for recovering digit sums from random probes

16 December 2026 · Computer-assisted proof for review

An unknown finite input over two fixed positive digits of opposite parity acts on the lists of \(2k\) entering colors. Keep each of the \(2^{2k}\) lists independently with probability \(t\), and for the retained lists observe the corresponding outputs. Can the observations determine the digit sum \(A\) and the alternating sum \(B\), both modulo \(2^k\)? Success means that **every** input consistent with the observations has the same residues. The probability in this experiment concerns the sample design alone. The input need not be random.

**Theorem.** There is a single threshold \(\theta\), independent of the alphabet, for recovering both sums. The same threshold works for either sum separately. It satisfies
\[
 \boxed{\quad
 0.113451531687983465500417<\theta<
 0.113451531687983465500418 .\quad}                                  \tag{1}
\]
For any of the three questions, the success probability tends to
\[
 \begin{cases}
    0 & t<\theta,\\
    (3-\sqrt5)/2 & t=\theta,\\
    1 & t>\theta .
 \end{cases}
\]
The convergence to zero or one off the threshold is at least doubly exponential in \(k\). In comparison, knowing the action at height \(2k-1\) beforehand gives a strictly smaller threshold \(0.11334822068\ldots\) by the [last-level code](phase_code.md). And [deliberately chosen probes](phase_probes.md) need only a vanishing fraction of the lists.

## 1. Two events with a small gap between them

Take the lattice \(L\) of possible errors in the two scaled sums from [the probe calculation](phase_probes.md#2-which-errors-are-consistent-with-given-probes). We test uniqueness for every input, equivalently on the identity transcript, since a nonempty observation fixes the root flip and the kernel argument there applies. For the empty observation all three tests fail. Use
\[
   E_k=R(k,k),\qquad O_{k-1}=D(k-1,k,+).
\]
Thus \(E_k\) describes the ambiguity of knowing the complete action at height \(2k\), and \(O_{k-1}\) that of height \(2k-1\). The odd coordinate multipliers do not affect either lattice. In particular \(E_k\subseteq L\) always. Write
\[
 G_k(t)=\Pr(L=E_k),\qquad U_k(t)=\Pr(L\not\supseteq O_{k-1}).
\]
The probability for both sums is \(G_k\). For either single sum it lies in \([G_k,U_k]\). Indeed \(O_{k-1}\) contains a vector with both entries of valuation \(k-1\). Call the event \(L=E_k\) good and the event \(L\supseteq O_{k-1}\) bad.

The gap between \(G_k\) and \(U_k\) can arise only for lattices not contained in \(O_{k-1}\), since \([O_{k-1}:E_k]=2\). Write \(d_k\) for the probability of that failure of containment. For \(k\ge2\) split at the first bit and project each half one level shorter. Each half now gives independent samples of depth \(2k-2\) with retention probability \(t'=1-(1-t)^2\). If both succeed for the two sums at precision \(k-1\), each section digit sum of a fixing action is a multiple of \(2^{k-1}\). Their sum and difference give \(L\subseteq O_{k-1}\). Hence, with \(a_k=1-G_k\),
\[
          0\le U_k-G_k\le d_k
             \le 2 a_{k-1}(t')\le 2 a_{k-1}(t)^2.                  \tag{2}
\]
The last inequality follows by taking the union of two independent samples of rate \(t\). Either success suffices.

## 2. A nearly scalar recursion

Let \(f(x)=(2x-x^2)^2\), \(\xi=(3-\sqrt5)/2\). At a merge of two height-\(2k\) children, the lattice rule sends
\[
 (E_k,E_k),\ (E_k,O_{k-1}),\ (O_{k-1},E_k)\ \longmapsto\ O_k,
 \qquad (O_{k-1},O_{k-1})\ \longmapsto\ E_k .
\]
At the next merge, two \(O_k\)'s give \(E_{k+1}\). A pair consisting of \(E_k\) and \(O_k\) gives \(O_k\). Larger input lattices can only enlarge the parent lattice. These statements apply also as inclusions if an entire sample is empty. For upper bounds on ambiguity we will only use merges with at least one good descendant.

Consequently
\[
   G_{k+1}\ge f(G_k)-4d_k,\qquad
   U_{k+1}\le f(U_k).                                             \tag{3}
\]
For the first inequality use four independent subtrees of height \(2k\). A good member in each sibling pair suffices unless one of the four fails the containment \(L\subseteq O_{k-1}\). For the second, two bad members in either sibling pair give a lattice containing \(E_k\) there. The other pair always gives a lattice containing \(O_k\). The parent is then bad. Combining with (2) and \(1-f(1-a)\le2a^2\) gives
\[
            a_{k+1}(t)\le 2a_k(t)^2+8a_{k-1}(t)^2,\qquad k\ge2.     \tag{4}
\]

At \(t=1/5\) the finite calculation below gives \(a_4,a_5<0.07\). Inequality (4) proves doubly exponential convergence to zero there and above. Indeed every successive pair has maximum at most ten times the square of the previous maximum once the maximum is less than \(1/10\). If \(t\ge0.11\), then \(t'>1/5\). The **first** bound on \(d_k\) in (2) therefore tends to zero doubly exponentially, uniformly for \(t\ge0.11\).

## 3. Existence, uniqueness and the critical probability

Below \(0.11\) the bound from the [code with the preceding level given](phase_code.md#4-the-new-bit-when-the-previous-level-is-known) already proves convergence to zero. For \(t\ge0.11\) use (3). If \(U_j<\xi\) at any index \(j\), iteration of \(f\) drives \(U_k\) to zero, eventually at least as fast as iteration of \(4x^2\). Otherwise \(U_k\ge\xi\) throughout, so \(\liminf G_k\ge\xi\). If \(\limsup G_k>\xi\), choose an intermediate \(z>\xi\). Once the error in (3) is below \(f(z)-z>0\), a value \(G_k\ge z\) keeps all later terms above \(z\). Taking the lower limit in (3) now gives \(\liminf G_k=1\) since \(f(x)>x\) on \((\xi,1)\). Then (4) gives the rate. The only other possibility is convergence of both sequences to \(\xi\).

To exclude an interval with this third limit we give a short product-measure argument. For an increasing event on finitely many independent bits let \(P(t)\) denote its probability. With zero times its logarithm interpreted as zero,
\[
                   t\log(1/t) P'(t)\ \ge\ P(t)\log(1/P(t)).        \tag{5}
\]
Indeed entropy of a nonnegative function \(Z\) is \(E[Z\log Z]-EZ\log EZ\). On a product it is at most the sum of the conditional entropies in individual coordinates averaged over the others. To see this, split off one coordinate by the identity for entropy of a conditional expectation plus mean conditional entropy. Apply induction to the conditional expectation and use convexity of entropy in the function, which follows from the log-sum inequality. For an indicator a bit contributes \(t\log(1/t)\) times its probability of being pivotal. The sum of those probabilities is \(P'(t)\) by differentiation of the product law and monotonicity. This proves (5).

Hence \(\log P(t)/\log t\) is nondecreasing where \(0<P(t)<1\). For \(0<t<u<1\) this gives \(P(u)\ge P(t)^{\log u/\log t}\). Apply it to \(G_k\). If the limit at \(t\) is \(\xi\), the lower limit at \(u\) is strictly larger. Thus at most one retention probability has the third limit.

Both basins of convergence to zero and one are open in \([0,1]\). For zero use the strict finite criterion \(U_j<\xi\), or the code bound near zero. For one use \(a_{j-1},a_j<1/10\) and (4). These are strict polynomial tests at fixed heights. Both basins are nonempty and monotone. Connectedness therefore gives a unique remaining point with limit \(\xi\). This proves all limiting assertions.

## 4. Integer certificate

At depth two the empty lattice state \(D(0,1,+)\) has probability \((1-t)^4\). All other outcomes there have state \(R(1,1)\). At greater depths merge two independent states by (3) of the [lattice proof](phase_probes.md), retaining the initial state if both are empty. This recursion is the same for all the alphabets in the theorem.

[verify_probes.py](verify_probes.py) uses the integer denominator \(10^{210}\). Round each starting probability down. At each merge, multiply the integers for the two states, sum these products for each resulting state, then divide by the denominator rounding down. Every stored value stays a lower bound, including after dropping zero entries. We never renormalize. To test badness it suffices to test membership of \((2^{k-1},2^{k-1})\) and \((0,2^k)\) in the output lattice.

Use the endpoints \(t_-,t_+\) in (1). The following are lower bounds rounded down again to six digits.

| Retention | Height \(2k\) | Good | Bad |
|---|---:|---:|---:|
| \(1/5\) | 8 | 0.936185 | 0.063795 |
| \(1/5\) | 10 | 0.991876 | 0.008123 |
| \(t_-\) | 236 | 0.379972 | 0.620027 |
| \(t_+\) | 258 | 0.958032 | 0.041967 |
| \(t_+\) | 260 | 0.996480 | 0.003519 |

At the lower endpoint \(U_{118}<0.38<\xi\). At the upper endpoint two consecutive failure probabilities are below \(0.08\). This proves (1) without estimating how the derivative of an iterated probability amplifies numerical errors.
