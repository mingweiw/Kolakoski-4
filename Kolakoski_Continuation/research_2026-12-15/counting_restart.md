# A power lower bound for the number of classical factors

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots\) be the Kolakoski word with its initial 1 removed. Let \(\mathcal L_n\) be the set of distinct length-\(n\) factors **anywhere in \(W\)**. With \(\rho\) the canonical probability on the full smooth language, put
\[
        M_s(n)=\sum_{w\in\mathcal L_n}\rho[w]^s,\qquad
        P_W(n)=M_0(n),\qquad C_W(n)=M_1(n).
\]
Here \(C_W(n)\) measures how much canonical probability is covered by the words occurring in \(W\). It is not an empirical frequency in one of its prefixes.

**Theorem 1.** Write \(1+d_W\) and \(1-\tau_W\) for the [known logarithmic exponents](classical_complexity.md) of \(P_W\) and \(C_W\) respectively. There is a constant \(c>0\) such that at every length \(n\ge1\)
\[
   \boxed{\qquad P_W(n)\ \ge c\,n^{1+d_W},\qquad
                       C_W(n)\ \ge c\,n^{1-\tau_W} .\qquad}          \tag{1}
\]
More generally, with \(b,a\) the logarithmic rates of sums of powers of actual tile lengths as defined there, take
\[
   \begin{array}{ll}
     s\le0,\quad t\le0,\quad b(t)=s\log3,&\text{or}\\
     s\ge1,\quad t\ge1,\quad a(t)=s\log3 .
   \end{array}
\]
Then \(M_s(n)\ge c_s n^{1-t}\) for some \(c_s>0\) independent of \(n\). The bounds hold for \(1W\) by inclusion, and also with every language and exponent replaced by the full smooth one.

This removes the factor \(1+\log n\) from the denominator in the earlier bounds. It gives no constant-factor upper estimate. In particular it does not assert the value of \(d_W\), full occurrence, or existence of an ordinary digit frequency.

The delicate case is the unweighted count at \(s=0\). A key can be read back from a containing word with a bounded number of choices **if its height is given**. The number of possible heights grows. We control the cost of recovering the height by sampling at a run start and charging the cost to the excess growth of the mean length over the length actually reached. Many successive restarts let us use a stationary entropy calculation even though each individual stopping rule changes the law at the next start. The argument for \(s\ge1\) uses a different estimate in §6.

## 1. Information available in one expansion

Work on the bilateral hull. A stationary horizontal row law is denoted by \(\eta\), its mean digit by \(\lambda(\eta)\), its complement by \(J\eta\), and its normalized derivative at run starts by \(D\eta\). We have \(4/3\le\lambda\le5/3\) by absence of triples. Use the [law formula](law_pressure.md) at \(t=-d\le0\). There exists a \(D\)-invariant distribution \(\pi\) on these laws such that
\[
       h_\pm(\pi)-s\log3=d\chi(\pi),\qquad
                 \chi(\pi)=\int\log\lambda\,d\pi .                 \tag{2}
\]
We may take it ergodic under \(D\), by [affinity over the ergodic decomposition](law_periods.md#1-extremal-slopes-and-symmetry). This is ergodicity of a probability **on laws**. No ergodicity of a horizontal law is assumed.

Start a stationary sequence \((\eta_i)_{i\ge0}\) in the direction of integration. Thus \(\eta_0\sim\pi\), \(D\eta_{i+1}=\eta_i\), and the transition is the conditional law of \(\eta_{i+1}\) given that derivative. This is the reverse direction of the stationary natural extension of the ergodic map \(D\). In generating a step, first sample the unordered pair of possible child laws, then choose within it with its conditional probabilities. For coincident children use two formal choices, each of probability \(1/2\). Let
\[
       I_i=-\log(\text{probability of the chosen side at step }i),
       \qquad g_i=\log\lambda(\eta_i).
\]
By construction \(E I_i=h_\pm(\pi)\). In particular \(I_i\) is integrable, with conditional mean at most \(\log2\). On a coincident pair it is exactly \(\log2\). The sequence \(I_i,g_i\) is stationary ergodic, since the information on a distinct pair is a function of the output law via the conditional density in the law formula.

Here is the extra randomness at the start of **one block** of steps. Given its starting law \(\eta_0\), take a root row with that law conditional on digit 2 at zero. Its conditioning event has probability at least \(1/3\). Integrate the row along the successive choices, marking the first site descended from its original zeroth digit. Use [the simultaneous construction](law_pressure.md#4-realizing-an-entire-tree-of-choices-at-a-single-site) for the two colors. At each node sample a color by the appropriate run-start kernel for one law and use the opposite color for its complement. When just one law is available take it first. This construction can be made on the whole finite tree of choices before the actual sides are drawn.

Two properties are important.

* Conditional on a fixed path of laws through step \(h\), before conditioning on seed 2, the resulting row is sampled from \(\eta_h\) at a typical \(h\)-cut. In particular the length \(L_h\) of the marked tile has mean
  \[
              G_h=\exp\left(\sum_{i=0}^{h-1}g_i\right).
  \]
  This uses the path of laws with formal fair choices averaged out at repeated laws. Seed conditioning can increase event probabilities and nonnegative expectations by at most three.
* Freeze the initial row, the unordered pairs, their probabilities and all color kernels as realized on the tree. At any height different paths give different keys at that **one root site**, because at their first split they choose opposite colors. The conditional information of a stopped path is \(\sum_{i<T} I_i\) if the stopping rule is determined along the realized path. In particular, conditioning on this tree does not condition on which sides will be used.

All expansions retained with positive probability are admissible. Reading any finite marked block from a row in the bilateral hull gives a factor in the original word.

## 2. The stopping time and its two errors

Fix large \(n\). Stop at the first \(T\) with \(L_T\ge n/4\). Then \(n/4\le L_T<n/2\). For fixed \(n\) this time is bounded by a deterministic \(B_n\) since the seed is 2. For example \(L_h\ge3+(4/3)^{h-4}\) for \(h\ge4\). Independently choose a uniform offset
\[
                      0\le r<\lfloor n/2\rfloor
\]
and take the \(n\)-word \(w\) starting \(r\) sites **before** the marked tile. Write \(H(w)\) for the number of trimmed derivatives until reaching at most one letter. Put \(\Delta=\log G_T-\log n\) and \(u^\pm=\max(\pm u,0)\).

All the estimates in this section are uniform in the starting law wherever the kernels are defined. In particular they do not require stationarity at a restart. We claim
\[
             E\Delta^-\le C,\qquad
             E(H(w)-T)^+\le E\Delta^++C .                          \tag{3}
\]
For the proof first condition on an entire path of laws to \(B_n\), independently of the root-row realizations. This is legitimate by generating the side choices and the laws first along the sampled path. Conditional distributions at a prefix are unaffected by the later law choices. For fixed \(h\),
\[
            \Pr(T=h\mid\text{laws})\le \min(1,12 G_h/n).
\]
Indeed \(L_h\ge n/4\) on the event. Since \(\log G_h\) increases by at least \(\log(4/3)\) per step, the sum over \(h\) with \(\log(G_h/n)\le -v\) is at most \(C e^{-v}\). Integration proves the first bound.

For an integer \(u\ge1\), if \(H(w)\ge h+u\), the \(h\)-th trimmed derivative has length at least \(c_0(4/3)^u\). To check this, reversing one trimmed derivative from length \(l\) gives at least \((4/3)l-1\) letters by grouping triples. The length increases strictly up to the stop in the reverse direction, so after four steps it is at least four. Iteration gives the claim, decreasing \(c_0\) for small \(u\). Each of the letters of that derivative comes from a complete \(h\)-tile in \(w\). Consequently on \(T=h,\ H(w)\ge h+u\), there are at least \(c_0(4/3)^u\) cuts of level \(h\) within distance \(n\) of the marked cut, which itself has a tile of length at least \(n/4\).

At a typical \(h\)-cut the latter joint event has probability at most \(C(3/4)^u\). Indeed, from every cut starting a tile of length at least \(n/4\), send one unit to every cut within distance \(n\). A cut receives at most nine units by disjointness of the tiles. Expected outgoing and incoming mass per cut agree by stationarity under moving to the next cut, or by summing ordered pairs by their relative cut index. Apply Markov's inequality and allow the factor three for conditioning the seed. This estimate is valid at a **fixed** level \(h\), before imposing the stopping rule.

Sum over \(h\) with \(\log(G_h/n)\le u\). For those with \(\log(G_h/n)<-u\) the preceding early-stop estimate suffices. At the remaining \(O(1+u)\) levels use the cut estimate. Thus
\[
  \Pr\{H(w)-T\ge u,\ \Delta^+\le u\}
                    \le C e^{-u}+C(1+u)(3/4)^u .
\]
Summing this bound together with \(\Pr(\Delta^+>u)\) proves (3). In particular no union bound over all \(O(\log n)\) heights is paid.

## 3. Recovering the stopped path

The [fixed-height reconstruction](classical_complexity.md#5-a-bounded-number-of-reconstructions-at-one-height) gives
\[
             H(w)\ge T-c_1,\qquad
  \#\{(\text{key},r)\text{ possible given }w,T\}\le C_1             \tag{4}
\]
with absolute constants. Briefly, fix the first \(c_1\) colors so the initial expansion has length \(l\ge10\). Its interior with three letters deleted at each end survives in the \((T-c_1)\)-st derivative of the window. At a candidate index for that interior, the derivative steps and the fixed first colors recover the key and the physical position. There are at most six overhanging indices. Among the rest, within any one residue class modulo \(l\) the candidate tiles are disjoint and have length at least \(n/4\), giving at most four. Sum over the boundedly many possible first colors.

Let \(\mathcal T\) denote the frozen tree of §1. By injectivity, for fixed \(w,T,\mathcal T\) there are at most \(C_1\) stopped paths and offsets. For every fixed \(\epsilon>0\) the price in entropy of specifying \(T\) given \(w,\mathcal T\) is at most
\[
                 C_\epsilon+\epsilon E(H(w)-T)^+ .
\]
Use the probability on integers \(j\ge-c_1\) proportional to \(\exp(-\epsilon j^+)\) as a code for \(j=H(w)-T\), by nonnegativity of relative entropy. Thus, with \({\rm H}\) denoting Shannon entropy in nats, (3) gives
\[
       {\rm H}(w\mid\mathcal T)
        \ \ge\ E\sum_{i<T} I_i+\log n-\epsilon E\Delta^+-C_\epsilon .
                                                                    \tag{5}
\]
The offset supplies the term \(\log n\) up to an absolute constant. The comparison is for the same input row across the whole tree. Otherwise the keys on different branches could coincide.

By the canonical formula \(\rho[w]=3^{-H(w)}2^{-e(w)}\) with \(e(w)\in\{0,1\}\). For \(s\le0\), the entropy bound for a finite weighted sum, applied conditionally and then averaged, gives
\[
 \begin{split}
   \log M_s(n)&\ge {\rm H}(w\mid\mathcal T)+s E\log\rho[w]\\
      &\ge\log n+E\sum_{i<T}(I_i-s\log3)
                          -\epsilon E\Delta^+-C_{\epsilon,s}.
 \end{split}                                                        \tag{6}
\]
This estimate holds with the starting law specified, at almost every starting law. The constants do not depend on that law, or on \(n\).

## 4. Restarting on the same stationary sequence of laws

At time \(T\) keep the **current law** and discard the row. Start a new block with a fresh draw from this law conditioned on a 2, following the same transition procedure. Repeat for \(m\) blocks. Equivalently, continue the underlying sequence of laws and side choices and renew only the auxiliary sampling at block starts. No step of the laws is skipped or used twice. Stopping uses only the realized past, so the future conditional law is the original transition kernel. The tree frozen for (5) can be generated afresh at each block, keeping just the path to its first stop. This is also a justification of (6) conditional on each starting state. Null sets for \(\pi\) remain null at these random starts because the latter take integer times in a stationary sequence.

Write \(N_m\) for the total number of steps. We have \(m\le N_m\le m B_n\). Keeping \(n\) fixed, (2) and the ergodic theorem yield
\[
     E\sum_{i<N_m}(I_i-s\log3-d g_i)=o(m).
\]
Indeed the sample averages converge almost surely also along these indices. For convergence in mean one can truncate the integrable summands. The expected absolute contribution of the tails after division by \(m\) is bounded by \(B_n\) times their one-step first moment by stationarity. This tends to zero as the truncation level increases.

Add (6) over the blocks. The sum of all \(g_i\)'s is \(m\log n+\sum_{j=1}^m\Delta_j\), where \(\Delta_j\) is the block error. Hence
\[
 m\log M_s(n)\ge m(1+d)\log n+
   (d-\epsilon)\sum_{j=1}^m E\Delta_j^+
      -d\sum_{j=1}^m E\Delta_j^- -m C_{\epsilon,s}+o(m).
\]
For \(d>0\) take \(\epsilon=d/2\), use (3), divide by \(m\) and let \(m\to\infty\). This proves the claimed power lower bound. No rate in the ergodic theorem was needed.

If \(d=0\) then (2) requires \(s=0\). The linear lower bound follows by Morse–Hedlund. Indeed eventual periodicity of \(W\) would give an eventually periodic run-length sequence of strictly smaller period, because the periodic tail contains doubles and both digits. This contradicts the minimal eventual period and the run identity. For the full space the same bound follows by inclusion. Bounded small values of \(n\) can be absorbed into the constants throughout.

## 5. A direct comparison at negative orders

For \(s<0\) there is a useful more direct comparison. Let \(\mathcal B_h\) be the actual height-\(h\) keys with seed 2, with the final entering color retained, and \(L(v)\) their lengths. Write \(\asymp_s\) for two inequalities with positive constants independent of \(n\). Then
\[
   \boxed{\quad M_s(n)\asymp_s
       n\sum_{h\ge0}3^{-hs}\#\{v\in\mathcal B_h:L(v)\le n\} .\quad}   \tag{7}
\]
The upper estimate is the [short-key assignment](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor) at height \(H(w)-3\).

For the lower estimate stop each seed-2 path on first reaching \(n/4\). The displayed sum without \(n\) is comparable to the total weight \(3^{-hs}\) of the stopped keys. Indeed each shorter prefix can be assigned to one such extension and the weights of all prefixes of one stopped key form a bounded geometric sum relative to its own weight. Descendants still of length at most \(n\) are a bounded number of steps further, by uniform growth from \(n/4\).

At a height with at least eight stopped keys, assign one occurrence to each. At most four start before position \(n\), by disjointness. Every remaining one gives \(\lfloor n/2\rfloor\) windows as in §2. At one height a window is charged boundedly often by (4). Across heights the total weight it is charged is at most \(C_s 3^{-s H(w)}\) by the geometric sum up to \(H(w)+c_1\). When fewer than eight keys occur at a height, it suffices to use the greatest such nonempty height, by the same geometric sum. The [one-sided boundary construction](classical_complexity.md#5-a-bounded-number-of-reconstructions-at-one-height) supplies a constant times \(n\) distinct windows of height at least that height minus a constant. This proves (7). Here the geometric summation would fail at \(s=0\).

## 6. Interior windows and positive orders

Let \(\mathcal A_h\) include both seeds. For \(s>1\), and also for \(s=1\) in a proper classical language, we have
\[
   \boxed{\quad M_s(n)\asymp_s
        n\sum_{h\ge0}3^{-hs}\#\{v\in\mathcal A_h:L(v)\ge2n\} .\quad} \tag{8}
\]
Constants may depend on the language. In the full language \(M_1(n)=1\) and the sum at \(s=1\) diverges. For the upper estimate the [long-key assignment](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor) uses threshold \(n/28\). Each such key can be continued for a fixed number of levels so that it reaches \(2n\), by uniform growth at large lengths. The map is injective at fixed height by prefix recovery and the weight cost is constant. The estimates are for large \(n\), which suffices since the series converge in the stated cases.

For the lower estimate use a canonical physical site. At level \(h\) take the event \(E_h\) that its key is observed, has length at least \(2n\), and the \(n\) digits beginning at the site lie in the tile. Each key contributes at least \(n\) addresses of mass \(r_h=1/(2\cdot3^h)\) each. On this event the \(n\)-word \(w\) is in \(\mathcal L_n\), and \(\rho[w]\ge r_h\).

For \(s>1\), a particular word accounts for addresses of total mass at most \(\rho[w]\) at each level, and its charge in \(s\)-th powers of address masses over all levels is at most
\[
              \rho[w]\sum_{h:r_h\le\rho[w]} r_h^{s-1}
                           \le C_s\rho[w]^s.
\]
This proves the lower estimate in (8).

For \(s=1\) in a proper language, \(a(1)<\log3\) by [the missing-pattern argument](classical_complexity.md#7-a-missing-word-forces-a-strict-change-at-order-one). Thus the number of possible length-\(k\) position strings inside observed \(k\)-tiles is at most \(\sum_{v\in\mathcal A_k} L(v)\le C 3^k e^{-\delta k}\) for some \(\delta>0\). At a canonical site, conditional on the full \(h\)-address, the next \(k\) ancestral trits are independent uniform. For \(E_{h+k}\) to hold, those trits must be one of just these strings, possibly read in reverse order according to convention. Indeed truncate the bottom \(h\) integrations of the observed larger key and retain the ancestral position. Since all \(E_i\) for \(i\le h\) are decided by the \(h\)-address, this also bounds the probability of \(E_{h+k}\) conditional on the first success being at \(h\). Summation after first success gives
\[
             \sum_h\Pr_\rho(E_h)
                  \le C'\Pr_\rho(\text{some }E_h)
                  \le C' M_1(n).
\]
This is the remaining case of (8).

To finish the power bound, take the [probability on seed-2 paths](classical_complexity.md#4-many-keys-at-one-scale) with cylinder bound \(C3^{-hs} L(v)^t\). Stop at \(2n\). Each resulting key has length below \(4n\). The cylinder probabilities sum to one, so the sum of their \(3^{-hs}\) is at least \(c_s n^{-t}\). Use **all** their heights together in (8). When \(s=1\) and every smooth word occurs, \(t=1\) and the assertion is automatic.

The [finite tests](verify_counting_restart.py) check cut counts, recovery, the integer address event and the block bookkeeping. They do not test the stationary variational or limiting arguments.

The [two entropy thresholds](moment_thresholds.md) extend the proof to additional positive orders. That argument also gives a probability on the classical suffix closure dominated on raw cylinders by a fixed power of canonical mass.
