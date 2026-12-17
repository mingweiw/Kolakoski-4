# Ruling out transfers with just one logarithmic moment

17 December 2026 · Proposed proof for review

Let \(\mu\) be a probability on bilateral smooth rows, invariant under the horizontal shift \(T\) and fixed by the [normalized run derivative](eigenlaws.md). Thus, at a typical run start, the row of successive run lengths again has law \(\mu\).

**Theorem.** For any real \(r\) the equation
\[
                   x_0-r=f(Tx)-f(x)                              \tag{1}
\]
has no measurable real solution with
\[
                     \int\log(1+|f|)\,d\mu<\infty .
\]
In particular this excludes every positive power moment, including exponents below one. No horizontal ergodicity is required. The [consequence for the actual sequence](log_lines.md) holds even when fitting a new slope on each observed range.

The [square-integrable proof](square_transfer.md) is a useful introduction. Two changes are essential here. We first control what one sees at increasingly sparse sets of cuts. Away from the central slope we then find a fixed positive-probability event on which the **whole sequence of distances is deterministic**. This permits a bounded truncation in the square-function argument.

## 1. Sampling and a stopping estimate

Assume a solution. The averages of \(x_j-r\) tend to zero in probability by telescoping (1), since \(f\) is finite. By boundedness their expectations tend to zero, so \(r=\int x_0\,d\mu\) and \(4/3\le r\le5/3\) by absence of triples.

Use the hierarchy of [the square-integrable proof, §1](square_transfer.md#1-sampling-the-starts) for an arbitrary finite horizon \(H\). The event \(C_i\) that zero starts an \(i\)-tile has probability \(r^{-i}\). Sample the bottom at an \(H\)-cut and mark all the rows there. From the top, write \(x^{(i)}\) for row \(i\), \(p_i(n)\) for the image of top cut \(n\), and
\[
             f_i(n)=f(T^{p_i(n)}x^{(i)}).
\]
For each \(n\) the row at this cut has law \(\mu(\cdot\mid C_i)\). All earlier rows marked at the corresponding cuts can be recovered by differentiation. In particular tests involving only these rows and the present row can be made from the marked row at the \(i\)-cut. For \(d_i=p_i(m)-p_i(n)\), telescoping gives
\[
 \begin{split}
   d_{i+1}&=r d_i+f_i(m)-f_i(n),\\
   |r^{-i}d_i-(m-n)|&\le U_i(n)+U_i(m),\qquad
   U_i(n)=\sum_{j<i}r^{-j}|f_j(n)|.                              \tag{2}
 \end{split}
\]
These are pathwise formulas. We do not integrate the individual \(f_i\).

We claim that \(U_{H+1}(n)\) is tight, uniformly in \(H,n\). Fix a real \(b\ge4\). At level \(i\) call a cut active if \(U_i(n)\le b\) and set
\[
                 a_i(n)=\min\{b,r^{-i}|f_i(n)|\}.
\]
For any path on which \(U_{H+1}(n)>b\) the sum of \(a_i(n)\) over its active levels is at least \(b\), by stopping at the first crossing. The part where \(|f_i(n)|\le\sqrt b\,r^{i/2}\) contributes at most \(\sqrt b/(1-r^{-1/2})\).

At each remaining active cut put a neighborhood of integer sites of radius \(r^i a_i(n)/2\) around its position. There are at least \(r^i a_i(n)/2\) sites. Every one satisfies \(|f|>\sqrt b\,r^{i/2}/2\), by (1) and the bound of one on the absolute increments. Any site belongs to at most \(3b+1\) such neighborhoods. Indeed the extreme centers covering it are at most \(b r^i\) apart. Since both cuts are active, (2) puts their top indices at most \(3b\) apart.

To average, count from a fixed site of row \(i\) with law \(\mu\). The density of \(i\)-cuts is \(r^{-i}\), and the expectation of the size sent from a cut is taken in the conditional law just described. By shift invariance the expected number sent per site equals the expected number received. Thus
\[
 E\left[ a_i(n)\mathbf1_{\{U_i(n)\le b,\ |f_i(n)|>\sqrt b\,r^{i/2}\}}\right]
     \le 2(3b+1)\mu\{|f|>\sqrt b\,r^{i/2}/2\}.                      \tag{3}
\]
The cap makes every such count finite. After summing and dividing by \(b\) we have
\[
 \Pr\{U_{H+1}(n)>b\}
 \le \frac{b^{-1/2}}{1-r^{-1/2}}
       +7\sum_{i\ge0}\mu\{|f|>\sqrt b\,r^{i/2}/2\}.
\]
The series tends to zero as \(b\to\infty\). Pointwise the number of its thresholds exceeded goes to zero, and it is bounded by a constant times \(1+\log(1+|f|)\). This proves tightness.

## 2. A deterministic sequence of return lengths when \(r\ne3/2\)

Let \(q=3/2\). First suppose \(r\ne q\), and take \(0<\eta<\min(1/8,|r-q|/8)\). Call a start \(n\) good if
\[
              U_{H+1}(n)+U_{H+1}(n+L)\le\eta L
\]
for a fixed integer \(L\ge8\). By §1 we can choose \(L\) so the probability is at least \(3/4\), uniformly. Its image interval \(I_i(n)=[p_i(n),p_i(n+L))\) has length between \((1-\eta)Lr^i\) and \((1+\eta)Lr^i\) by (2). The mean digit on it differs from \(r\) by at most \(\eta/(1-\eta)\), by (1). In particular all these means are strictly on the same side of \(q\).

Among \(B=4\cdot2^L\) consecutive starts beginning at zero, with probability at least \(1/2\) there are at least \(B/2\) good ones. In this event two good starts \(n<m\) have identical length-\(L\) words. Specify such a pair and **also the whole top word from \(n\) through \(m+L-1\)**. There are only finitely many specifications independent of \(H\). For each horizon choose one whose event \(E\) has probability at least a common \(\alpha>0\).

On this event the two intervals carry identical words at every step. Moreover the full expanded word from \(p_i(n)\) through \(p_i(m+L)-1\) is determined by the specification. Indeed the first interval can expand in two complementary ways, and only one has mean on the prescribed side of \(q\). This determines its starting color, hence the integration of the entire intervening word. The other interval must expand the same way. Induction proves the assertion, also for overlapping top words. Consequently the integers \(d_i\) in (2) are deterministic on \(E\). For \(i<H\), at every offset \(0\le j<|I_i(n)|\), (1) gives
\[
    f(T^{p_i(m)+j}x^{(i)})-f(T^{p_i(n)+j}x^{(i)})=e_i,
                      \qquad e_i=d_{i+1}-r d_i .                   \tag{4}
\]

## 3. Bounded functions suffice for the square estimate

Choose \(A<\infty\) with \(\mu\{|f|>A\}<\alpha/(32L)\), and clip \(f\) to \([-A,A]\), obtaining \(g\). Put \(s_i=\lfloor r^i\rfloor\), \(k_i=\lceil 2(B+2L)r^i\rceil\), and use
\[
       F_i=\frac1{s_i}\sum_{t<s_i}g\circ T^t,\qquad
       G_i=\frac1{2k_i+1}\sum_{|a|\le k_i}|F_i\circ T^a-F_i|^2 ,
\]
where \(t\) starts at zero. The comparison and spectral estimates of [§3 of the square-integrable proof](square_transfer.md#3-a-square-function-bound-at-matched-offsets) give
\[
 \sum_{i<H} E\left[\mathbf1_E\frac1{s_i}\sum_{j<s_i}
       |F_i(T^{p_i(m)+j}x^{(i)})-F_i(T^{p_i(n)+j}x^{(i)})|^2\right]
          \le C(B,L,r) A^2 .                                     \tag{5}
\]
For clarity, \(d_i\le k_i\) on \(E\), so the squared difference costs at most four times the sum of \(G_i\) at the two sites. Each of the offset averages restricted to \(E\) costs at most \(2L\int G_i\,d\mu\). This follows by retaining just the length condition on the \(L\)-tile interval and using multiplicity at most \(L\) when counting its sites. The spectral bound sums these integrals for the bounded function \(g\).

Choose \(j,t\) independently uniformly in \(0,\ldots,s_i-1\). Both offsets \(j+t\) fit in the two intervals on \(E\). For either start, the probability of \(E\) and of clipping at this offset is at most \(2L\mu\{|f|>A\}\). Indeed each offset has mass at most \(1/s_i\), and we use the same covering argument, retaining only the condition that the span of the \(L\) tiles is at least \(2s_i\). Thus with joint probability at least \(\alpha/2\) over the hierarchy and \(j\), event \(E\) holds and at least half of the \(t\)'s require no clipping on either side. At those \(t\)'s the difference is \(e_i\). For all the rest it has the same weak sign by monotonicity of clipping. The summand in (5) is therefore at least \(\alpha e_i^2/8\). This step uses that \(e_i\) is fixed on \(E\).

We conclude that at every horizon there are positive integers \(d_i\) with \(1\le d_0<B\), \(d_i\le d_{i+1}\le2d_i\), and a uniform bound on \(\sum_{i<H} e_i^2\). A diagonal limit and [the integer argument](square_transfer.md#4-the-arithmetic-obstruction) force \(r\) to be Pisot.

The height-12 stack bound used there is applicable without integrability of \(f\). In row \(i\), the \(i\)-tiles partition the sites, with cut intensity \(r^{-i}\). Counting length and digit sum per tile gives expectations \(r^i\) and \(r^{i+1}\) in the conditional law, by the same shift counting as in (3). Add over any number of successive tiles and use the stack inequality as in that proof. Thus \(r\in[1199/800,1201/800]\), excluded by the [integer sign certificate](best_line.md#4-a-small-pisot-exclusion-with-integer-coefficients).

## 4. Predicting an integer at the central slope

Suppose \(r=q\). Then \(g=\lfloor2f\rfloor\) has integer increments \(2x_0-3\), which are odd. For any probability on the reals let its location be the unique \(u\) solving \(E\arctan(g-u)=0\). This is defined by continuity and strict monotonicity, even without moments, and translates by any common translation. Let \(u\) be the location in the conditional law of \(g\) given the horizontal invariant field. It is invariant within a row. Take \(v=g-u\). Its conditional location is zero, and \(\log(1+|v|)\) is integrable. Indeed if \(s\ge0\) is the three-quarter quantile of \(|g|\), the location has absolute value at most \(s+1\), by testing the two endpoints. Also \(\log(1+s)\le4 E\log(1+|g|)\). Apply these inequalities conditionally. They apply to empirical distributions as well.

Use good starts as in §2 with \(\eta=1/8\). We claim uniformly in \(i,H,n\) that
\[
 E\left[\mathbf1_{\{n\ {\rm good}\}}
       \log\left(1+10|\operatorname{loc}_{I_i(n)} v|\right)\right]
                          \longrightarrow 0\quad (L\to\infty).     \tag{6}
\]
Here the empirical location uses the sites of the interval. For almost every row all intervals containing the origin with length tending to infinity have location tending to zero. To see this, use the two-sided ergodic theorem on the bounded functions \(\arctan(v\pm\epsilon)\) for rational \(\epsilon>0\). Their conditional expectations have strict opposite signs. The average over an interval containing the origin is a length-weighted combination of the two one-sided averages, with bounded-length ends negligible.

On a good interval the length is at least \(Lr^i/2\). For nonnegative \(a\) the expectation of the average of \(a\) over such an interval, restricted to goodness, is at most \(2\int a\,d\mu\), by retaining just that length condition and using the same multiplicity \(L\). Apply this first to the indicator that some interval containing the site of length at least \(L/2\) has location outside \([-\epsilon,\epsilon]\). This proves convergence in probability on the good event. For uniform integrability the logarithm in (6) is bounded by an absolute constant plus four times the interval average of \(\log(1+|v|)\), by the quantile estimate. The expectation of the average of the part above any cutoff is bounded by twice its ordinary tail integral. The bounded part causes no difficulty. This proves (6).

Now fix a large \(L\) and take \(B=2^H\) starts. In a hierarchy with at least \(B/2\) good starts choose uniformly among those good starts. Hold the whole hierarchy fixed. Read the initial \(L\)-word, followed by the \(H\) integers \(g(T^{p_i(n)}x^{(i)})\) for \(0\le i<H\). Equal records give \(d_{i+1}=3d_i/2\), so \(2^H\) divides \(d_0\) and the start is unique. The earlier integers give the earlier starting parities by comparing to the reference integer at zero in each row. Before reading the next integer we thus know the current interval word, hence all its integer increments relative to its beginning.

Predict the current integer by the invariant \(u\) of that row minus the location of these relative values. The error is the location of \(v\) on that interval. The [integer entropy inequality](log_spread.md#3-integer-information-forces-a-cost-on-the-physical-line) bounds the conditional entropy in nats by \(\log(1.12)\) plus twice the expected logarithm in (6). Use the chain rule, then average over the selected hierarchies. They have probability at least \(1/2\) for large \(L\), and restricting to good starts within each costs at most a further factor two in (6). We obtain
\[
              (H-1)\log 2\le L\log 2+
                               H(\log(1.12)+o_L(1)).
\]
Taking \(L\) large and then \(H\) large is impossible. This completes the proof.

## 5. Checks

The [finite tests](verify_log_transfer.py) build both fixed words and apply exact rational slopes to the stopped neighborhoods. The extended run checks 1,710,802 sites of those neighborhoods, including multiplicities, and 90,112 central integer records. It also checks (4) and monotone clipping on 4,652 pairs with matching initial words and prescribed matching colors, a direct test of the offset identity independent of the sign argument. The [replay guide](REPRODUCE.md#mean-square-linear-fits) includes the stack, Pisot and entropy checks. The limiting arguments are analytic.
