# Choosing a substring and a comparison interval at each site

17 December 2026 · Proposed proof for review

Let \(W=221121\ldots,\ K=1W,\ D_N=2\cdot3^N,\ q=3/2\) and
\[
                      \gamma=\log3/\log q .
\]
Take a uniform start \(x\) in the first \(D_N\) sites of \(W\). The global count \(M\) counts matches of its [forward string at height \(N\)](single_count.md) in these \(D_N\) starts. One may use the uncapped rule or the cap \(\lfloor6q^N\rfloor\). In both cases include the original start.

The second observation uses just ordinary substrings. Choose **any** integer \(\ell\ge2\) and any interval \(I\) of starts containing \(x\), inside the sample, of size at most \(q^{4N/5}\). Count
\[
  c(x,\ell,I)=\#\{y\in I:W[y:y+\ell)=W[x:x+\ell)\}.
\]
Use natural logs, \(\log_+ r=\max(0,\log r)\), and a deterministic allowance \(B=B_N\ge1\). Minimize the score separately at each site,
\[
   R(x)=\inf_{\ell,I}
          \frac{1+\log B+\log_+\big(\ell^\gamma c(x,\ell,I)/|I|\big)}
               {\log\ell}.                                        \tag{1}
\]
Both the length and the entire interval can depend on the digits and all the counts. They need not increase according to a prescribed schedule. There is no derivative in this local test. Strings can continue beyond the chosen interval.

**Theorem 1.** If
\[
            \boxed{\quad\Pr(M>B)\to0,\qquad
                         B R(x)\to0\quad\text{in probability},\quad} \tag{2}
\]
then all fixed word frequencies in \(W\) and \(K\) are canonical. In particular the ordinary frequency of twos is one half. The hypotheses for the classical word remain open.

For example take \(B=N^\alpha,\ 0<\alpha<1\), with \(\Pr(M>N^\alpha)\to0\). Allow for each site lengths with \(aN\le\log\ell\le bN\), where \(0<a<b<(4/5)\log q/\gamma\). It suffices that at all but a vanishing fraction of sites some such length has at most \(\exp(o(N^{1-\alpha}))\) matches in some interval of \(\lceil\ell^\gamma\rceil\) starts containing that site. In particular the number of matches can grow faster than any fixed power of \(N\). Neither of the two estimates follows from the finite tables.

The proof combines [the conditional comparisons](fixed_letters.md) with a covering argument. There are three choices to account for. We cover the intervals in the physical row, round the substring lengths up, then cover a second set of intervals in a string of independent trits. Those last intervals can have different lengths. This avoids multiplying the main probability bound by the number of local heights tried.

## 1. The possible global counts

There is a more general version. Choose \(H=H_N\le N\) tending to infinity. In (1) replace the limit on \(|I|\) by \(q^{4H/5}\). At height \(r\) let \(C_r(x)\) be the shortest forward prefix first leaving a singleton after \(r\) trimmed run derivatives. Use the global count
\[
        G(x)=\inf_{r\ge H}\frac{D_r}{D_N}
          \#\{y<D_N:C_r(y)=C_r(x)\}.                              \tag{3}
\]
Here and below starts are nonnegative. As \(D_r\to\infty\), the minimum is attained. Theorem 1 remains true with \(G\) in place of \(M\) and these shorter allowed intervals. The original statement follows by using \(H=N\), since \(G\le M\).

Use the shifted tiles of [the marked-letter argument](marked_letter.md), indexed on the positive sites. At each depth \(u\le H\), for any set \(E\) of slots of depth \(u\),
\[
     \Pr\{x>0,\ G(x)\le B,\ \mathrm{slot}_u(x)\in E\}
                       \le B\,Q_u(E),                              \tag{4}
\]
where \(Q_u\) denotes the uniform slot law. In fact a depth-\(r\) slot determines \(C_r\). Whenever (3) passes, some such slot above depth \(u\) has positive-site sample mass at most \(B/D_r\). Retain the first passing slot after or at \(H\) on each path in \(E\). These cells are disjoint since each slot has three refinements and a unique predecessor. This proves (4). Thus the global height search does not add a union bound.

## 2. Discretizing the local choices

Use the version with \(G,H\). Choose \(\epsilon=\epsilon_N\downarrow0\) slowly so that outside a set of vanishing probability one has \(G\le B\) and there is a witness in (1) with score at most \(\epsilon/B\). Put \(h=\lceil\log_q\ell\rceil\). The following inequalities hold for every such witness and all sufficiently large \(N\), with fixed positive constants:
\[
    c_1 B(1+\log B)/\epsilon\ \le\ h\le H/3,\qquad
    \frac{D_h}{|I|}\#\{y\in I:W[y:y+\lfloor q^h\rfloor)
                        =W[x:x+\lfloor q^h\rfloor)\}
                     \le 6\exp(\epsilon h/B)=:A_h .                \tag{5}
\]
The lower bound follows from the numerator in (1). For the upper bound \(c\ge1\) gives
\((\gamma-\epsilon/B)\log\ell\le(4H/5)\log q\), and \(4/(5\gamma)<1/3\). Rounding the length up cannot increase the number of matches. Also \(D_h\le6\ell^\gamma\) and \(\log q<1\). In particular \(B\le H\) eventually if the witness condition holds.

Consider all integers \(h\) between these bounds, using \(c_1=1\). Set
\[
       k=k(h)=h+\lceil3\log_q(h+1)\rceil .
\]
All these \(k\) are at most \(H/2\) eventually. We will compare types of height \(k\), slightly larger than the height suggested by the raw length. The overhead is absorbed because
\[
       \sup_h\frac{B(1+\log h+\log B)}h\ \longrightarrow0 .        \tag{6}
\]
Indeed \(h/B\ge(1+\log B)/\epsilon\), and \(\log h=\log B+\log(h/B)\).

For a fixed raw string, each of its passing sites with the bound in (5) has a witnessing interval. In a region of \(L\) starts, all such intervals lie in the region enlarged by \(q^{4H/5}\) at both ends. Keep a minimal subcover of the passing sites. Its multiplicity is at most two, since among any three intervals with a common point one is covered by two others. Summing the match counts gives at most
\[
                   2(L+2q^{4H/5})\, A_h/D_h                       \tag{7}
\]
passing sites for that string in the region. In the entire sample the bound is \(2D_N A_h/D_h\), since there is no need to enlarge it.

## 3. The local costs

Put \(S=\lfloor H/10\rfloor\). Fix \(s\) between 0 and \(S\), and consider complete tiles \(T\) of depth \(a=H-s\). We bound the costs of excluding sites from **all possible** witness tests. Write \(U_h,R_h\) for cutoffs chosen below. Let \(c_v\) count copies of the depth-\(k\) type \(v\) in \(T\), and \(X_k\) be its length divided by \(q^k\).

* First omit \(|T|<q^{4H/5}\) at cost at most \(B q^{4H/5-a}\) by (4) and length weighting.
* With (4), omitting sites with fewer than \(\lfloor q^h\rfloor\) letters left in their depth-\(k\) tile costs at most \(Bq^{h-k}\) for this \(h\), since at most that many offsets per type are exposed. Away from these sites all \(c_v\) copies with a given offset supply identical raw strings. By (7), if \(D_k c_v/|T|>R_h\), the fraction of these copies passing (5) is at most \(6 A_h3^{k-h}/R_h\).
* Suppose \(X_k>U_h\). Split the depth-\(k\) tile into at most \(2^{k-h+j}\) tiles of depth \(h-j\), for an integer \(0\le j\le h\). Their last \(\lfloor q^h\rfloor\) positions together cost at most \(2^{k-h+j}/U_h\) as a fraction of the large tile. Elsewhere a depth-\((h-j)\) slot determines the raw string. There are at most \(D_{h-j}\) such strings. By (7) in the entire sample, the fraction of all sites passing in this part is at most \(2 A_h 3^{-j}\).

Use
\[
 j=\lceil\log_3(A_h h^3)\rceil,\qquad
 R_h=6 A_h3^{k-h} h^3,\qquad U_h=2^{k-h+j} h^3 .
\]
The integer \(j\le h\) eventually by (5) and (6). The total cost is \(o(1)\) uniformly in \(s\), since \(\sum_h (B+4)/h^3=o(1)\) over (5). Moreover \(\log(R_hU_h)=O(\epsilon h/B+\log h)\). All bounds are by fractions of the full sample, without any assumption about the distribution of heights chosen by its sites.

## 4. Greedy selection on the trits

Fix a desired slot depth \(m\) for the moment, \(d=m+1\), \(V=(4/3)^m\) and \(0<\eta\le1/4\). Use [the fixed-height proof](fixed_letters.md), §§2–4, with \(c=\eta^2/(256V)\). We recall the two estimates in precisely the form needed here.

1. In a given tile \(T\) consider the comparisons at **every** resolution \(l\) from \(m\) to \(\lfloor H/2\rfloor\). At resolution \(l\) the comparison tests the distribution of the last \(d\) type bits given the preceding bits among the depth-\(l\) letters of \(T\). By (4) there the total variation at depth \(m\) in \(T\) is at most \(3\eta\) plus the fraction of sites failing every comparison.
2. For a possible starting resolution \(k=k(h)\), follow the selected letter of the word obtained by undoing \(k\) integrations. Count failures \(C_k\) in the **precursors**, at resolutions \(k,k-d,k-2d,\ldots\) down to \(m\). Thus a term at \(i\) in \(C_k\) uses the site moved up \(k-i\) levels in the tile obtained by undoing \(k-i\) integrations. By (5) there, including the average over outer tiles, the uniform depth-\(a\) slot probability of
   \[
            D_k c_v/|T|\le R_h,\quad X_k\le U_h,\quad C_k>L_h
   \]
   is at most \(U_h\sqrt{R_h}\exp(-cL_h)\).

Take
\[
           L_h=c^{-1}\log(BU_h\sqrt{R_h}\,h^3).
\]
By (4) in this note we may discard the latter events for all \(h\) at cost at most \(\sum_h h^{-3}=o(1)\). By (6),
\[
                          B\sup_h L_h/k(h)=o(1).                   \tag{8}
\]
All remaining sites failing every comparison have a witness \(k=k(h)\) with \(C_k\le L_h\). Let \(E_s\) be the event of failing every comparison and having **some** such \(k\). It depends only on the depth-\(a\) slot, even after the marked digit is forgotten. No actual-word counts enter this event.

Use \(H\) independent uniform trits, taking the suffix of length \(H-s\) at \(s\). On each residue class of \(s\) modulo \(d\), start with the first \(s\) where \(E_s\) holds. Choose any witnessing \(k\). Up to \(s+k-m\), every \(t\ge s\) of this class with \(E_t\) contributes a failure at \(i=k-(t-s)\) in \(C_k\), because its list includes that resolution. This accounts for at most \(L_h\) occurrences including \(s\). Continue from the first occurrence strictly after this interval.

Consecutive selected starts in the class differ by at least \(k-m+1\ge k/2\) eventually. For all but the final interval, the sum of their \(k\)'s is at most \(2S\), and the last contributes at most \(H/2\). Therefore, on **each** trit string, the total number of occurrences across all classes is at most
\[
                       d(2S+H/2)\sup_h L_h/k(h).
\]
Take expectations and multiply by \(B/(S+1)\). By (4) and (8) the mean sample fraction to allow for these events tends to zero.

For every prefix of at most \(D_N\) starts, complete tiles of depth \(a\) omit at most \(1+2^H\) sites at its ends. Apply step 1 to their slot counts and charge exceptional sites in the entire sample. Averaging over \(s\) gives, uniformly over those prefixes and all events of depth-\(m\) slots, absolute count errors at most \((3\eta+o(1))D_N\). Decrease \(\eta\) to zero. For each fixed word length \(w\), a uniform slot determines those digits except on a set of probability at most \((w-1)/q^m\). Let \(m\to\infty\) after taking the upper limit in \(N\). The range \(D_N/3\le n\le D_N\) therefore has convergence to the canonical word laws, and restoring the first digit has vanishing effect.

## 5. Variants

* **No lookup beyond the sample.** In (1) require the \(\ell\) letters starting at every site of \(I\) to lie in the supplied prefix. Use the infimum of the empty set equal to infinity. These tests are a restriction of the original choices, so they suffice unchanged. For the original capped global count one can also discard all starts whose cap would overrun the sample. This removes an \(O(2^{-N})\) fraction of the starts. At most twice as many remaining sites can have original count greater than \(2B\) while their new count is at most \(B\), by counting deleted members of each such class. Replacing \(B\) by \(2B\) changes the scores by at most a constant factor.
* **Other interval lengths.** Any fixed exponent \(\theta<1\), \(\theta>0\), can replace \(4/5\) in the power of \(q^H\). Use \(S=\lfloor(1-\theta)H/2\rfloor\) and replace \(H/3\) in (5) by \(\beta H\) with \(\theta/\gamma<\beta<1/2\). The expanded heights still satisfy \(k\le H/2\). The final covering bound has a constant depending on \(\theta\).
* **Growing words.** In the score numerator add \(\log(1+\log\ell)\). Suppose \(m=m_N\), \(V=V_N\ge1,\ Q_m(X_m>V)\to0\) as in [the fixed test](fixed_letters.md), and require \(B(m+1)V\) times this modified score to tend to zero in probability. Then all word lengths \(w=o(q^m)\) are covered. Indeed the witnesses now satisfy \(B(m+1)V(\log h+1+\log B)/h=o(1)\) uniformly, with \(\epsilon h/B\) in the bound on \(\log A_h\) replaced by \(O(\epsilon h/(B(m+1)V))\). Thus \(k\ge2m\) eventually and (8) holds with an extra factor \(d\) on the left. The same argument applies, using the stated length tail for the conditional comparisons.

The [finite test](verify_interval_choice.py) checks the interval estimates on actual substrings and the selection bound on arbitrary short schedules. These are checks of the argument. They do not imply a decay rate for (1) in the classical sequence.
