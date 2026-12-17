# All stationary smooth laws from flows on phase graphs

16 December 2026 · Proposed proof for review

Write \(X\) for the compact space of bilateral smooth rows, with one-site shift \(H\). The results below concern the **whole** space. They do not presume that every finite word in these rows occurs in the classical word.

* A stationary law on \(X\) is specified exactly by a sequence of nonnegative circulations on the phase graphs related by one explicit linear map.
* Whether a circulation comes from the next graph can be checked by a single local inequality per edge. All lifts, including all the integral ones, have a simple parametrization.
* To test for half-density in **all** smooth rows one can use ordinary directed cycles. Even allowing each edge to be used backwards with the opposite discrepancy gives the same limiting test.

For an application to continuous changes of coordinates see [the cohomology calculation](cut_cohomology.md).

## 1. Graphs and cuts

Let \(V_h=\{1,2\}^h\). In \(G_h\) each pair \(e=(a,v)\), with \(a\in\{1,2\}\) and \(v\in V_h\), gives an edge \(v\to v g_a\). To move along it, expand \(a\) through the successive colors in \(v\), changing each entering color after each run at its level. The exit colors are \(v g_a\). Each update permutes the vertices, by reversing the calculation one level at a time. Write \(L_e,\Delta_e\) for the length and number of twos minus number of ones in the resulting word. At height zero there are two loops at one vertex. In the notation \(i v\) with \(i\) a single color, the recursion is
\[
                (i v)g_b=\bar i\,(v g_i^b),\qquad \bar i=3-i.
\]
Drop the first color at a vertex. Replace an edge \((b,i v)\) by the path
\[
               (i,v)\quad\text{and, if }b=2,\quad (i,v g_i).
\]
This concatenates correctly, preserving the output word. Denote the map on vectors of edge counts by \(P_h\), or \(P\), and the transpose on edge weights by \(J\). A circulation is a vector with equal incoming and outgoing sums at each vertex. We allow signs unless positivity is required.

A cut at height \(h\) is a boundary between \(h\)-tiles in the unique run hierarchy of the bilateral row. Its phase consists of the colors about to be used in the expansions to its right, in order from top to bottom. These data, including the seed and offset of the containing tile at a marked site, are determined by a finite window. Indeed run lengths are one or two and at each of finitely many levels one needs only a bounded number of successive runs around the mark. At cuts use the tile to the right. Every edge occurs. Start in a smooth bilateral row at a digit \(a\) and integrate \(h\) times with the required orientations at its propagated cut. Every such integration is again a smooth row.

Here are two useful topological facts.

1. **The phase alone at a cut specifies at least \(h\) digits on either side.** For the right side start with common prefix length zero. Integrating a common prefix of length \(t\) with prescribed first color determines at least \(t+1\) letters, since even the first letter of the next run is determined. For the left side read outwards with the opposite colors at each step.
2. **The partitions by marked tiles refine one another and generate the topology of \(X\).** A marked tile means its edge and offset. Its contents and the phases at both ends are known, so the preceding fact determines at least the centered window of radius \(h\). The child rule gives refinement. In particular any continuous function to a discrete set is constant on the cells at some single finite level.

No claim that the shortest tile itself grows is needed. Singleton tiles exist at every height.

## 2. An exact parametrization of stationary laws

**Theorem 1.** The invariant Borel probabilities on \(X\) are affinely homeomorphic to the compact set of sequences
\[
 \boxed{\qquad
       z_h\ge0,\quad z_h\text{ a circulation on }G_h,\quad
       \sum_e L_e z_h(e)=1,\qquad z_h=P_h z_{h+1}.\qquad}           \tag{1}
\]
Use weak convergence on laws and coordinatewise convergence on flows. Here \(z_h(e)\) is the probability of an \(h\)-cut with that edge starting there. Equivalently it is the probability of **each** offset in that tile. Ergodic laws correspond to extreme points. The canonical law has \(z_h(e)=1/(2\cdot3^h)\) for every edge.

For the forward direction, stationarity gives equal masses at all offsets, and the identity of the incoming and outgoing phases gives conservation by translating each end to the next start. The remaining conditions follow from the partition and the path rule. Conversely (1) specifies consistent masses on all the marked partitions, so by §1 it specifies a unique probability. For stationarity take a function depending only on a window of radius \(r\) and work at height \(h>r\). The difference of its values before and after one shift telescopes when summed over all offsets of a tile. At both endpoints its value depends only on the phase. Conservation now gives zero integral of the difference. Such functions are uniformly dense in the continuous ones. This proves stationarity, and the same finite partitions give continuity in both directions. The extreme-point assertion is the usual ergodic characterization. The canonical formula satisfies (1) because every edge occurs three times among children.

Exactly the same proof gives invariant finite signed measures on replacing the positivity and normalization in (1) by
\[
                  \sup_h\sum_e L_e|z_h(e)|<\infty .
\]
This supremum is the total variation norm. The masses define a bounded linear functional on the union of the finite partition spaces, which extends by continuity. Each partition gives the displayed sum as its norm there.

## 3. Deciding if one more level is possible

Fix \(h\), and abbreviate \(z(a,v)\) by \(z_a(v)\). For a circulation put
\[
 D_v=z_1(v)-z_2(vg_2^{-1})=z_1(vg_1^{-1})-z_2(v),\qquad
 s_1=1,\quad s_2=-1.
\]

**Theorem 2.** A nonnegative circulation \(z\) lifts to a nonnegative circulation on \(G_{h+1}\) if and only if
\[
 \boxed{\quad z_a(v)\le z_{\bar a}(v g_{\bar a}^{-1})
                         + z_{\bar a}(v g_a)\quad (a,v).\quad}       \tag{2}
\]
For integral \(z\), there is then an integral lift. The assertion is for edge counts, so an arbitrary common normalization can be restored afterwards.

Indeed write \(x_a(v)\) for the weight of double runs of \(a\) with the junction between their letters at \(v\). Every lift has the form
\[
 \begin{aligned}
  z'_2(a v)&=x_a(v g_a),\\
  z'_1(a v)&=z_a(v)-x_a(v)-x_a(v g_a).
 \end{aligned}                                                     \tag{3}
\]
These equations enforce exactly the projection condition. Outflow at \(a v\) is \(z_a(v)-x_a(v)\) and inflow is \(z_{\bar a}(v g_{\bar a}^{-1})-x_{\bar a}(v)\). Therefore conservation is equivalent to \(x_1(v)-x_2(v)=D_v\).

For nonnegative lifts set
\[
 x_a(v)=(s_aD_v)_+ + t_v,\qquad t_v\ge0,\qquad
 t_v+t_{v g_a}\le m_a(v),
\]
where
\[
 m_a(v)=z_a(v)-(s_aD_v)_+-(s_aD_{v g_a})_+ .
\]
This gives **all** the lifts. If \(A,B\) are the two terms on the right of (2) and \(Z=z_a(v)\), the same slack is \(\min(Z,A,B,A+B-Z)\), since the two positive parts are \((Z-A)_+,(Z-B)_+\). Thus (2) is exactly the condition that \(t=0\) works. This also proves integrality of this choice. In terms of letters, an occurrence of \(a\) must have a different letter on at least one side or there would be a triple. Equations (3) show why counting these possibilities suffices even though the same vertex can be visited many times.

Here are three consequences.

* At \(h\ge1\) the graph is bipartite, since every move flips the first bit. For integral counts every vertex of the lift polytope is integral. Negate the \(t\)'s on one side. Tight edges now specify integer differences, and each connected component of the tight edges must contain a zero coordinate at an extreme point. Otherwise its transformed coordinates can all move a little together in either direction. The exception at height zero is real. Counts \(1,1\) there allow the endpoint \(t=1/2\).
* The smallest possible number of double runs is \(\sum_v |D_v|\). At \(h\ge1\) the largest is that plus twice the minimum cost of an edge cover with costs \(m_a(v)\). This follows by linear programming duality for maximizing \(\sum t_v\). The dual is a fractional edge cover. An integral optimum exists because the bipartite incidence matrix is totally unimodular, as seen by changing signs on one side to get a directed incidence matrix. An integral optimum can be clipped to 1.
* For **signed** lifts everything is linear. Take \(x_1(v)=D_v,\ x_2(v)=0\) in (3), even over the integers. All other signed lifts add a common arbitrary number at each vertex to these two choices. Thus the map on integer circulations is a split surjection, with kernel free of rank \(2^h\).

One step of (2) is only a necessary condition for (1). All finite numbers of steps suffice by compactness, using a diagonal subsequence of the finite lifts.

## 4. Two decreasing bounds on the largest digit bias

Define
\[
 U_h=\max_\gamma \frac{\sum_{\gamma}\Delta_e}{\sum_{\gamma}L_e},
 \qquad
 V_h^*=\max_\eta \frac{\sum_{\eta}\epsilon_e\Delta_e}{\sum_{\eta}L_e}.
\]
Here \(\gamma\) is a directed cycle. A walk \(\eta\) is allowed to traverse edges in either direction and must close, and \(\epsilon_e\) is \(+1\) going forward and \(-1\) going backwards. Length is always charged positively. In both cases simple cycles suffice, including loops and two-edge cycles. One can equivalently compute
\[
 U_h=\min_f\max_e\frac{\Delta_e-\nabla f(e)}{L_e},\qquad
 V_h^*=\min_f\max_e\frac{|\Delta_e-\nabla f(e)|}{L_e},              \tag{4}
\]
where \(\nabla f\) subtracts the value at the target from that at the source. Indeed for a proposed ratio \(b\), put cost \(\epsilon_e\Delta_e-b L_e\) on each allowed directed traversal. If no cycle has positive cost, the maximum cost over paths starting at a vertex is finite and attained, by deleting cycles. These maxima form a feasible \(f\). The converse follows by summing around the cycle.

**Theorem 3.** Both sequences in (4) decrease weakly to the same number
\[
 \beta=\max_{\mu\ {\rm invariant}}\left|\int(2x_0-3)\,d\mu\right|
       =\lim_{n\to\infty}\ \max_{x\in X}
                    \frac{|\Delta(x[0:n])|}{n}.                    \tag{5}
\]
Thus \(\inf_h U_h=0\), or equivalently \(\inf_h V_h^*=0\), is exactly uniform half-density on the full smooth language.

Project a path one level, reversing the order and signs of the child path for a backwards traversal. This preserves numerator and denominator, proving monotonicity. Every nonnegative circulation of mass 1 in (1) decomposes as a positive combination of directed cycles by successively subtracting the minimum weight on a cycle. Thus \(U_h\ge\beta\), using complement symmetry to choose the sign.

Now take maximizing signed cycles at levels tending to infinity and divide their signed counts by their total lengths. At any lower level project these vectors by the successive \(P\)'s. They are circulations, and the sum of length times absolute weight stays at most 1, since positive and negative occurrences can cancel. Extract a diagonal limit. By Theorem 1 this gives an invariant **signed** measure \(\nu\) with variation at most 1 and \(\int(2x_0-3)\,d\nu=\lim V_h^*\). Its positive and negative parts are separately invariant since \(H\) is invertible. The integral is therefore at most \(\beta\). This proves equality of the two limits. For the last equality in (5), take weak limits of empirical measures along maximizing words, passing to one sign. Conversely integration against a maximizing invariant probability gives the lower bound at every length.

The directed bound has a direct interpretation. The cycles are exactly periodic runs of the decoder with the phases restored, and may be repeated to give periodic rows admitting \(h\) integrations from their top digit rows. Conversely periodic top digits always have a positive multiple of their period restoring any fixed beginning phase, by bijectivity. They need not themselves be smooth. This makes each \(U_h\) a finite outer bound, even when its witness fails the very next smoothness test.

The same argument works for any local real observable, summing its values over the offsets at some sufficient starting height and then lifting by \(J\). Use both signs in the directed maximum if there is no complement symmetry. Equality of the limiting upper and lower means for a generating family of indicators is equivalent to uniqueness of the invariant probability.

## 5. The role of the norm

Give each edge probability \(L_e/(2\cdot3^h)\), and put
\[
  R_h(p)=\min_f\left\|\frac{\Delta-\nabla f}{L}\right\|_{p},
                   \qquad 1\le p\le\infty .
\]
Thus \(R_h(2)^2\) is [the projected variance](phase_coboundaries.md) and \(R_h(\infty)=V_h^*\). All these quantities decrease by conditional averaging. At **every finite** \(p\) their limit is the \(L^p\) norm of the mean sign on the ergodic component of a canonical site. Indeed without the gradient the containing-tile averages converge almost surely to that component mean, by the two-sided ergodic theorem and the fact that bounded tile lengths have summable probabilities. Lift a fixed optimizer to greater heights. Its numerator contribution remains bounded by twice its maximum absolute value, so the term divided by length tends to zero in every finite norm by bounded convergence. The lifted residual has norm at most the original minimum, proving the other inequality.

By contrast, if \(p_h/h\to\infty\) then \(R_h(p_h)\to\beta\). Each individual edge has probability at least \(1/(2\cdot3^h)\), so
\[
          (2\cdot3^h)^{-1/p_h} V_h^*\le R_h(p_h)\le V_h^*.
\]
The statements concern different classes of stationary laws. No identity between the essential supremum for the canonical decomposition and the maximum over all invariant laws is assumed.

## 6. Exact finite values

The [cycle table](data/phase_cycles.csv) records rational maxima and attaining walks. The initial phase is encoded by bits, first color in the low bit and color 1 represented by zero. A digit means the forward edge of that seed. The letters A and B mean the reverse of the edge of seed 1 and 2 respectively.

| \(h\) | \(U_h\) | \(V_h^*\) |
|---:|---:|---:|
| 5 | \(1/23\) | \(1/23\) |
| 10 | \(1/51\) | \(1/51\) |
| 11 | \(7/617\) | \(7/617\) |
| 12 | \(7/765\) | \(15/1549\) |
| 15 | \(7/1173\) | \(7/1173\) |
| 16 | \(29/6579\) | \(127/28377\) |
| 18 | \(9/2941\) | \(113/34267\) |
| 20 | \(387/189367\) | \(154/72257\) |

The two maxima first differ at height 12. At height 20, the directed witness begins with a 2 followed by six 1's, so already fails the next row test. The [smooth interval bounds](fixed_cost.md) use extra levels and survival conditions and are much sharper numerical bounds on \(\beta\).

The [integer solver](phase_cycles.cpp) improves a trial ratio using positive cycles in the graph of most recent improving edges. At termination it verifies every inequality for the final integer potential after clearing the denominator, and replays the closed walk with exactly that ratio. These two checks suffice regardless of the search method. Use argument 20 to recompute all rows.

The [separate checker](verify_phase_flows.py) verifies all the lower bounds by literal expansion. To traverse an edge backwards, start with the complement of the exit colors and reverse the order of the resulting tile. Indeed each time one needs the color of the last run, opposite to the new color after the cut. The checker also solves the potential inequalities synchronously from scratch through height 12 in extended mode. For (2) it independently enumerates small integral circulations by eliminating tree edges. With entry bounds \(6,4,2,1\) at heights \(0,1,2,3\), respectively, exactly \(25,45,67,48\) of the \(49,85,115,114\) circulations lift. Every nonnegative lift obeys the same entry bound since every upper edge projects onto at least one lower edge.
