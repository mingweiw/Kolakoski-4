# When sampling the ancestors gives an ordinary slow level

17 December 2026 · Proposed proof for review

Given an infinite integration history, probabilities on positions can be built as in the [fiber theorem](slow_fibres.md). At an ordinary physical site the successive tiles are read in the other direction. This note gives a test allowing that reversal. The stationary laws used as states may themselves have arbitrarily many horizontal ergodic components.

Use \(X\) for the full smooth language or the language of \(W\). Keep the notation of [the pressure of row laws](law_pressure.md). Let \(\pi\) be any \(D\)-invariant ergodic distribution on the space of horizontally stationary row laws, \(D\) being differentiation at a typical run start. Put
\[
        x=\int\log\lambda(e)\,d\pi(e),\quad
        h=h_\pm(\pi),\quad
        \mu=\int e\,d\pi(e),\qquad \lambda(e)=\int y_0\,de(y).
\]
Sample the stationary sequence of laws \((e_0,e_1,\ldots)\) with \(De_{i+1}=e_i\) and one top row with law \(e_0\). Integrate that row at the common left boundary, using the conditional kernel of each successive law at a run start. Denote the resulting probability by \(\zeta\), retaining all future integrations. At a typical top digit, of either value, let
\[
  L_n=\text{length of its expansion through }n\text{ steps},\quad
  G_n=\prod_{i=0}^{n-1}\lambda(e_i),\quad M_n=L_n/G_n .
\]
The cut identity gives \(E_\zeta M_n=1\). Use the test
\[
        \boxed{\quad
          \limsup_{N\to\infty}E_\zeta\min\left(1,
                     \frac1N\sum_{n=0}^{N-1}M_n\right)>0 .
                   \quad}                                          \tag{1}
\]
No bounded second moment is required.

**Theorem.** If (1) holds then there is a horizontally stationary probability \(\mu'\ll\mu\) carried by
\[
    E_X(x)=\{y:\ H(y[0:k])/\log k\longrightarrow 1/x\}.
\]
Here \(H\) is trimmed derivative height, and dimensions of ordinary rays use the inverse common-prefix length. Almost surely under \(\mu'\),
\[
      \liminf_k\frac{-\log\mu'[y[0:k]]}{\log k}\ \ge 1+h/x .          \tag{2}
\]
In particular \(\dim_H E_X(x)\ge1+h/x\).

Put \(b(t)=\lim_n n^{-1}\log Z_n^2(t)\) for \(t\le0\), with the sum of \(L_n^t\) over admissible keys at seed 2, and \(f(x)=\inf_{t\le0}(b(t)-tx)\). If \(h=f(x)\), then
\[
      \dim_H E_X(x)=\dim_P E_X(x)=1+f(x)/x,                          \tag{3}
\]
and (2) is an exact limit with equality. An ergodic maximizing distribution of laws with these \(h,x\) is available at all the slopes of [the cut theorem](law_cuts.md). Test (1) is an additional hypothesis. A [sufficient test directly on finite sums](law_defect.md) even gives \(\mu'=\mu\).

## 1. A transfer on the entire hierarchy

On a sample \(z\) of \(\zeta\), let \(T\) move the top mark one step horizontally, moving all its later marks to the corresponding starts. Let \(\Theta\) discard the top level, keeping the mark at the start of the zeroth run in the new row. Let \(P\) insert a parent level by taking run lengths at the run containing the top mark, with law label \(De_0\). Move the old row's mark to that run's first site and align its descendants accordingly. Then
\[
         P T^i\Theta z=z \quad(0\le i<L_1(z)).
\]
The analogous identity holds for \(P^n T^i\Theta^n\) on \(0\le i<L_n(z)\).

The horizontal shift preserves \(\zeta\). To see this up to any finite horizon, condition on the laws through that horizon. The bottom row is sampled at a typical cut of the specified depth, so shifting to the next such cut preserves its probability. This is the [cut construction](law_information.md#1-the-auxiliary-experiment). The same finite-horizon argument gives the integration rule
\[
  E_\zeta F=E_\zeta\left[\frac1{G_n}\sum_{i=0}^{L_n-1}
                                      F(T^i\Theta^n z)\right].       \tag{4}
\]
Indeed the law labels after dropping \(n\) entries have their original distribution. For a given sequence of labels the new top row is being read from an \(n\)-cut of intensity \(1/G_n\), and summing its consecutive sites restores the ordinary sampling law. The future integrations conditional on this row are unchanged. More explicitly, the conditional color kernel at a start is equivariant under a horizontal step of the input row, with the output mark moving to the next run. This follows from invariance of the induced probability under moving to the next run and uniqueness of conditional probabilities. The same holds for any fixed finite chain by iteration, simultaneously for all integer shifts outside a null set. Thus the shifts in (4) also give the correct conditional laws for future marks. Approximation by finite horizons proves the rule on the whole space.

It follows that
\[
       QF=\frac1{\lambda(e_0)}
                     \sum_{i=0}^{L_1-1} F(T^i\Theta z)
\]
is the transfer of \(P\) in \(L^1(\zeta)\), since \(E[(g\circ P)F]=E[gQF]\). It is a positive contraction preserving integrals. In particular \(P\) is nonsingular and
\[
                 \frac{dP^n_*\zeta}{d\zeta}=Q^n1=M_n .               \tag{5}
\]
The same identity with a variable integrand follows from (4). The law labels have been retained so that the product \(G_n\) in this formula is available even with nonergodic horizontal laws.

## 2. The meaning of the test

Condition (1) is equivalent to existence of a \(P\)-invariant probability \(m\ll\zeta\). Here is a proof adapted from [the ancestor argument](ancestor_law.md), with averages to allow arbitrary labels. Write \(A_N=N^{-1}\sum_{n<N}M_n\). Then
\[
              \|QA_N-A_N\|_1\le2/N,\qquad 0\le Q1\le2 .
\]
Along a subsequence witnessing (1), take simultaneous weak \(L^2\) limits \(g_c\) of \(A_N\wedge c\) at \(c=1,2,4,\ldots\). They increase, have integrals at most one and \(\int g_1>0\). Positivity gives
\[
             Q(A_N\wedge c)\le (QA_N)\wedge (2c).
\]
The right side differs from \(A_N\wedge (2c)\) by a term tending to zero in \(L^2\) by boundedness and the \(L^1\) estimate. The operator is bounded on \(L^2\) by \(|QF|^2\le 2Q(|F|^2)\). Thus \(Qg_c\le g_{2c}\). Their increasing limit \(g\) satisfies \(Qg\le g\), with equality by integration. Normalize to obtain \(m\).

Conversely if \(Qg=g\) is a probability density, take \(c\ge1\) with \(\int(g-c)_+<1/4\) and \(B\ge1\) with \(\int_{\{g>B\}}g<1/4\). The Cesàro averages of \(Q^n(g\wedge c)\) are bounded by both \(g\) and \(c A_N\), with integral greater than \(3/4\). At least \(1/2\) of this integral lies on \(\{g\le B\}\), where the averages are at most \(\max(c,B)\min(1,A_N)\). This proves a positive lower bound for every \(N\).

## 3. Reading the past from forward estimates

At an ordinary site of the top row write \(B_j\) for the size of the enclosing \(j\)-tile. Thus \(B_j(z)=L_j(P^j z)\). The [site inequalities](law_information.md#3-almost-sure-lower-bounds) give
\[
      \liminf_j j^{-1}\log B_j\ge x,\qquad
      \liminf_j -j^{-1}\log\mu(U_j)\ge h+x                           \tag{6}
\]
almost surely under \(\zeta\), where \(U_j\) is the marked address in this tile. On the other hand, the cut sampling satisfies
\[
                     \limsup_j j^{-1}\log L_j(z)\le x.              \tag{7}
\]
This uses Markov's inequality for \(M_j\), Borel–Cantelli and the ergodic theorem on the stationary reversed chain of laws. It allows seed 1. The measures \(\zeta\) and \(m\) both give full probability to (6) and (7).

For \(\epsilon>0\) let \(C_J\) consist of the hierarchies satisfying \(L_j\le e^{(x+\epsilon)j}\) for every \(j\ge J\). By (7) they increase to a set of full \(m\)-measure. Since \(P\) preserves \(m\), for almost every point **some** \(C_J\) has positive asymptotic frequency along its \(P\)-orbit. This follows by conditioning the increasing indicators on the invariant field. Hence, for all large \(j\) there is a visit at an index \(i\in[j,(1+\epsilon)j]\), by subtracting the two asymptotic counts. Nesting gives
\[
                   B_j(z)\le B_i(z)=L_i(P^i z)
                               \le e^{(1+\epsilon)(x+\epsilon)j}.
\]
Letting \(\epsilon\downarrow0\) proves \(j^{-1}\log B_j\to x\), \(m\)-almost surely. The event of this limit is a function just of the top digit row. Denote it by \(A\). By absolute continuity, \(\mu(A)>0\).

The event \(A\) is horizontally invariant modulo \(\mu\). At two adjacent sites the enclosing \(j\)-tiles coincide eventually almost surely, since the intensity of \(j\)-cuts is at most \((3/4)^j\), by successive conditioning at run starts. Define \(\mu'\) to be \(\mu\) conditioned on \(A\). This is the horizontal probability in the theorem. In particular the pressure argument does not require the probability \(m\) itself to be horizontally stationary.

## 4. Words and a matching upper bound

Under \(\mu'\) the right arm of the enclosing tile has log size \(jx+o(j)\), by horizontal stationarity and the uniform offset in the tile. Also
\[
       \Pr_{\mu'}\{H(y[0:k])\le j,\ B_j\le a\}\le 42a/k
                                     \qquad (a<k/7).
\]
Indeed the word in question touches at most seven tiles. One of the next six must have size at least \(k/7\), and at a typical cut they all have the same expected size. Changing to site sampling with the displayed size bound gives this inequality as in the [ordinary prefix argument](law_sites.md#3-ordinary-right-hand-words). Use \(a=e^{(x+\epsilon)j}\) and \(k=\lceil e^{(x+2\epsilon)j}\rceil\). Summability, the arm estimate and monotonicity imply \(\mu'(E_X(x))=1\).

Since \(\mu'\le\mu/\mu(A)\), the lower bound for address information in (6) holds also with \(\mu'\) in place of \(\mu\). At \(k=2^r\) use \(j=\lceil(1+\delta)\log k/x\rceil\). The prefix \(w\) is eventually contained in the tile. At most \(2\cdot3^{j-H(w)}\) addresses give \(w\) by containment, by summing their canonical probabilities \(1/(2\cdot3^j)\). Except on events of probability at most \(e^{-\delta j}\), among contained words
\[
                  \mu'[w]\le 2e^{\delta j}3^{j-H(w)}\mu'(U_j).
\]
Sum first over the offending addresses for each word to see this. Apply (6), send \(\delta\) to zero and use monotonicity between powers of two. This gives (2).

For completeness a direct upper bound works for all \(t\le0\), even when \(b(t)>0\). Each word of length \(k\) and height \(j>3\) has an assignment to a seed-2 key at height \(j-3\) of length at most \(k\), each key accounting for at most \(Ck\) words at that fixed length by the [short-key assignment](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor). It works in the full language as well by bilateral extension. Thus the number of words in question is at most
\[
                         C k^{1-t} Z_{j-3}^2(t).
\]
Summing over \(|j/\log k-1/x|\le\epsilon\) gives at most
\(k^{1-t+b(t)/x+\epsilon|b(t)|+o(1)}\) possibilities. Use upper box dimension on sets where this band holds beyond a fixed cutoff, then countable stability of packing dimension. Applying the same bound to probabilities at \(k=2^r\) excludes information exceeding the displayed exponent times \(\log k\) by any fixed positive multiple of \(\log k\), eventually almost surely on the band. Indeed the probabilities of these exceptions are summable. Let \(\epsilon\downarrow0\), interpolate and optimize. If \(h=f(x)\), the upper bounds coincide with (2), proving (3) and exact dimensionality.

The upper bound and implication from (1) are independent of any conjectured uniform rate for tile lengths.
