# How one return with matching parities would force many more

15–16 December 2026

Use the notation of [return rigidity](return_rigidity.md). The digit word is \(W=221121\ldots\), \(S\) is its prefix sum, \(\Theta(t)\) lists the parities of **all** \(S^i(t)\) for \(i\ge0\), and \(A(t)=(W_t,\Theta(t))\). Each letter of \(A\) thus includes infinitely many bits. In particular two copies in \(A\) agree as words in \(W\) and have matching cuts at every depth.

**Theorem.** Fix \(d\ge1\). Assume that for some finite \(B\) there are arbitrarily large \(y\) for which
\[
  W[a:y]=W[a+z:y+z],\qquad y\ge S^d(a),\quad 0<z\le By.              \tag{1}
\]
Then for some \(C>1\) and every sufficiently large integer \(t\) there are \(d\) distinct targets \(t_0,\ldots,t_{d-1}\) in \((t,Ct]\). With \(\beta=0.99979\) and \(L_r(t)=S^r(t)-t+\lfloor t^\beta\rfloor\), they satisfy
\[
                      A[t:t+L_r(t)]=A[t_r:t_r+L_r(t)] .
\]
All targets, across **all** the source positions and choices of \(r\), can be taken distinct. For \(d\ge2\) the copy with \(r=1\) therefore includes the entire interval \([t,S(t))\) for every sufficiently large \(t\).

This is conditional. The equivalent tests for (1) involve only the first few positions of \(W\), but they ask for infinitely many matching parities at one and the same later position. We do not know if they succeed.

## A disjoint family of copies

By the [rigidity lemma](return_rigidity.md) choose one instance of (1) with matching infinite phase lists. Take \(y\) large enough that \(z\ge25208y\) by [the two-cut estimate](near_origin.md). If \(a=0\), restrict the matched interval to begin at 1, taking \(y\ge S^d(1)\) in advance. Equality of the phases propagates across the equal digits. Now \(a\ge1\) and \(S(a+z)\ge y+z+3\) since a block of three letters contains a 2.

Let \(R(x)=S(x)+1\). The source and target intervals
\[
 I_j=[S^j(a),R^j(y)),\qquad J_j=[S^j(a+z),R^j(y+z))\qquad (j\ge0)
\]
carry identical words of \(A\). At each step equality of the phases gives equality of the orientations, and the two digit sums are the same. One can keep the first digit of the next run on the right, since its color is forced at the common end. Equality of the phase lists at the new starting cuts follows by dropping the first parity. It then propagates to the ends. The translation between the two intervals is \(z_j=S^j(a+z)-S^j(a)>0\).

The \(J_j\) are disjoint. Indeed \(R^j(x)+3\le S^j(x+3)\), since the sum of any three letters is at least four. Hence
\[
                     R^j(y+z)+3\le S^{j+1}(a+z).
\]
Choose \(K\) with \(S^K(a)\ge y+z+3\). Every translated position from \(I_j\) is then less than \(S^{j+K}(a)\).

## Retaining room on the right

Put \(E_j=R^j(y)-S^j(y)\). We have \(E_{j+1}\ge E_j+1\). On all sufficiently long intervals the mean of the digits is in
\[
             [\,u,v\,]=[\,1.499937,\ 1.500063\,]
\]
by the [height-28 inequality](smooth_bound.md), since \(1/16384<0.000063\). The lower bound applies to the interval of length \(E_j\) between the two cuts, so eventually \(E_{j+1}\ge uE_j\). The upper bound gives \(S^j(a)=O(v^j)\). We have \(u>v^\beta\), as can be checked by the integer comparison
\[
                1499937^{100000}>1500063^{99979}10^{126}.
\]

For each large \(t\) choose \(m\) with \(S^m(a)\le t<S^{m+1}(a)\). Given \(0\le r<d\) take \(j=m+1-d+r\). For this choice
\[
       S^j(a)\le t,\qquad S^j(y)\ge S^{m+1+r}(a)> S^r(t).
\]
Also \(E_j\ge t^\beta\) eventually, uniformly in these finitely many \(r\), because \(j=m+O(1)\). This gives the required room in \(I_j\). Set \(t_r=t+z_j\). Since \(j\le m\),
\[
                 t_r < S^{j+K}(a)\le S^K(t)\le 2^K t .
\]
Take \(C=2^K\). Distinct \(j\) have disjoint target intervals. For the same \(j\) the translation is fixed, and \(r\) is determined by \(t,j\). This proves injectivity.

## Consequences for repetition counts

Draw an edge from every sufficiently large \(t\) to each of its chosen targets. Edges point strictly right and the indegree is at most one. In this forest every descendant of \(t\) carries the same block of length \(\lfloor t^\beta\rfloor\), since this minimum guaranteed length is nondecreasing. For \(X\ge t\) there are at least
\[
                    \sum_{i=0}^{\lfloor\log_C(X/t)\rfloor}d^i
\]
occurrences beginning at or before \(X\), including the original. The lower bound is logarithmic in \(X/t\) for \(d=1\), and at least \((X/t)^{\log_C d}/d\) for \(d\ge2\).

For any fixed \(0<\alpha<\beta\) and all sufficiently large \(N\), take the sources in \([N/(2C),N/C)\). Their minimum guaranteed length is at least \(N^\alpha\). All their targets are below \(N\) and distinct. For **every** \(1\le n\le N^\alpha\), at most
\[
                         N-dN/(2C)+O(1)
\]
distinct length-\(n\) words of \(A\) begin before \(N\). The same bound holds for raw digits, and for phase lists alone at any finite depth, even one depending on \(N\). Thus, for example, finding \(N-o(N)\) distinct lists at some depths along an unbounded sequence of \(N\) would rule out (1) for \(d=1\). The bound concerns starts before \(N\), so the counted words can extend beyond \(N\).

If (1) holds for \(d=4\), the phase at 1 repeats by [the finite list of tests](return_rigidity.md). A single such return lifts, keeping the left flank at 1, to arbitrarily long copies of \(A[1:\,]\). Hence **every** finite block from that suffix has arbitrarily late occurrences to which the forest count applies. In particular each such block has at least a positive power of \(X\) occurrences up to \(X\), with a common exponent and a block-dependent constant. To include the initial position 0 by this argument one needs a return of its full key, as in the [all-even test](prefix_repeats.md).
